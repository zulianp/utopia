#include "utopia_DenseBlockInverse.hpp"

#include <petscblaslapack.h>
#include <petscsys.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>

#if defined(__FLT16_MAX__)
#define UTOPIA_WITH_FLOAT16
#endif

namespace utopia {

    namespace {

        /// Stored values of all blocks of one precision. T is the storage type, Acc the type of the sums.
        class Storage {
        public:
            virtual ~Storage() = default;
            virtual void resize(std::size_t n) = 0;
            virtual void set(std::size_t i, double value) = 0;
            virtual double get(std::size_t i) const = 0;
            virtual std::size_t bytes_per_value() const = 0;

            /// x and y are the scaled vectors of all blocks, ordered by block
            virtual void apply(const std::vector<std::int64_t> &block_offset,
                               const std::vector<std::size_t> &value_offset,
                               const double *x,
                               double *y) const = 0;
        };

        template <typename T, typename Acc>
        class StorageT final : public Storage {
        public:
            void resize(std::size_t n) override { values.assign(n, T(0)); }
            void set(std::size_t i, double value) override { values[i] = static_cast<T>(value); }
            double get(std::size_t i) const override { return static_cast<double>(values[i]); }
            std::size_t bytes_per_value() const override { return sizeof(T); }

            void apply(const std::vector<std::int64_t> &block_offset,
                       const std::vector<std::size_t> &value_offset,
                       const double *x,
                       double *y) const override {
                const std::int64_t n_blocks = static_cast<std::int64_t>(block_offset.size()) - 1;

                for (std::int64_t b = 0; b < n_blocks; ++b) {
                    const std::int64_t begin = block_offset[b];
                    const std::int64_t m = block_offset[b + 1] - begin;

                    xb.assign(x + begin, x + begin + m);
                    yb.assign(m, Acc(0));

                    symv_lower_packed(m, &values[value_offset[b]], xb.data(), yb.data());
                    std::copy(yb.begin(), yb.end(), y + begin);
                }
            }

            /**
             * y += A x, with A symmetric, of which the lower triangle is stored column by column. Every value is read
             * once and used twice: for the product with its column and for the dot product with its row. Four columns
             * are processed together, so that y is read and written once for four values. The dot products use
             * separate lanes, so that the compiler can vectorize them without reordering the sums.
             */
            static void symv_lower_packed(const std::int64_t m,
                                          const T *__restrict__ a,
                                          const Acc *__restrict__ x,
                                          Acc *__restrict__ y) {
                constexpr int Lanes = 8;
                // start of column j
                auto column = [m, a](const std::int64_t j) { return a + (j * m - j * (j - 1) / 2); };

                std::int64_t j0 = 0;
                for (; j0 + 4 <= m; j0 += 4) {
                    const T *c0 = column(j0), *c1 = column(j0 + 1), *c2 = column(j0 + 2), *c3 = column(j0 + 3);
                    const Acc x0 = x[j0], x1 = x[j0 + 1], x2 = x[j0 + 2], x3 = x[j0 + 3];

                    // The 4 x 4 diagonal block
                    const Acc a00 = c0[0], a10 = c0[1], a20 = c0[2], a30 = c0[3];
                    const Acc a11 = c1[0], a21 = c1[1], a31 = c1[2];
                    const Acc a22 = c2[0], a32 = c2[1];
                    const Acc a33 = c3[0];

                    Acc d0 = a00 * x0 + a10 * x1 + a20 * x2 + a30 * x3;
                    Acc d1 = a10 * x0 + a11 * x1 + a21 * x2 + a31 * x3;
                    Acc d2 = a20 * x0 + a21 * x1 + a22 * x2 + a32 * x3;
                    Acc d3 = a30 * x0 + a31 * x1 + a32 * x2 + a33 * x3;

                    // The rows below it
                    const std::int64_t begin = j0 + 4;
                    const std::int64_t len = m - begin;
                    const T *__restrict__ v0 = c0 + 4;
                    const T *__restrict__ v1 = c1 + 3;
                    const T *__restrict__ v2 = c2 + 2;
                    const T *__restrict__ v3 = c3 + 1;
                    const Acc *__restrict__ xb = x + begin;
                    Acc *__restrict__ yb = y + begin;

                    Acc l0[Lanes] = {}, l1[Lanes] = {}, l2[Lanes] = {}, l3[Lanes] = {};

                    std::int64_t k = 0;
                    for (; k + Lanes <= len; k += Lanes) {
                        for (int l = 0; l < Lanes; ++l) {
                            const Acc w0 = static_cast<Acc>(v0[k + l]);
                            const Acc w1 = static_cast<Acc>(v1[k + l]);
                            const Acc w2 = static_cast<Acc>(v2[k + l]);
                            const Acc w3 = static_cast<Acc>(v3[k + l]);
                            const Acc xi = xb[k + l];
                            yb[k + l] += w0 * x0 + w1 * x1 + w2 * x2 + w3 * x3;
                            l0[l] += w0 * xi;
                            l1[l] += w1 * xi;
                            l2[l] += w2 * xi;
                            l3[l] += w3 * xi;
                        }
                    }

                    for (; k < len; ++k) {
                        const Acc w0 = static_cast<Acc>(v0[k]);
                        const Acc w1 = static_cast<Acc>(v1[k]);
                        const Acc w2 = static_cast<Acc>(v2[k]);
                        const Acc w3 = static_cast<Acc>(v3[k]);
                        const Acc xi = xb[k];
                        yb[k] += w0 * x0 + w1 * x1 + w2 * x2 + w3 * x3;
                        l0[0] += w0 * xi;
                        l1[0] += w1 * xi;
                        l2[0] += w2 * xi;
                        l3[0] += w3 * xi;
                    }

                    for (int l = 0; l < Lanes; ++l) {
                        d0 += l0[l];
                        d1 += l1[l];
                        d2 += l2[l];
                        d3 += l3[l];
                    }

                    y[j0] += d0;
                    y[j0 + 1] += d1;
                    y[j0 + 2] += d2;
                    y[j0 + 3] += d3;
                }

                // The last columns, one by one
                for (std::int64_t j = j0; j < m; ++j) {
                    const T *c = column(j);
                    Acc dot = static_cast<Acc>(c[0]) * x[j];
                    for (std::int64_t i = j + 1; i < m; ++i) {
                        const Acc v = static_cast<Acc>(c[i - j]);
                        y[i] += v * x[j];
                        dot += v * x[i];
                    }
                    y[j] += dot;
                }
            }

            std::vector<T> values;
            mutable std::vector<Acc> xb, yb;
        };

        std::unique_ptr<Storage> make_storage(DenseBlockInverse::Precision precision) {
            switch (precision) {
                case DenseBlockInverse::Precision::Half:
#ifdef UTOPIA_WITH_FLOAT16
                    return std::unique_ptr<Storage>(new StorageT<_Float16, float>());
#else
                    return nullptr;
#endif
                case DenseBlockInverse::Precision::Single:
                    return std::unique_ptr<Storage>(new StorageT<float, float>());
                default:
                    return std::unique_ptr<Storage>(new StorageT<double, double>());
            }
        }

    }  // namespace

    class DenseBlockInverse::Impl {
    public:
        Precision precision{Precision::Double};
        std::int64_t max_block_size{2000};

        std::int64_t n{0};
        /// perm[p] is the row of the matrix at position p, the rows of each block being contiguous
        std::vector<std::int64_t> perm;
        std::vector<std::int64_t> block_offset;
        std::vector<std::size_t> value_offset;
        /// the scaling D, by position
        std::vector<double> scaling;
        std::unique_ptr<Storage> storage;

        mutable std::vector<double> x, y;
        std::string error;

        /// The blocks are the connected components of the graph of all entries, whichever triangle they are in, with
        /// the rows of each block in increasing order. Union-find works also for a pattern that is not symmetric.
        void find_blocks(const std::vector<std::int64_t> &row_ptr, const std::vector<std::int64_t> &colidx) {
            std::vector<std::int64_t> parent(n);
            for (std::int64_t i = 0; i < n; ++i) {
                parent[i] = i;
            }

            auto root = [&parent](std::int64_t i) {
                while (parent[i] != i) {
                    parent[i] = parent[parent[i]];
                    i = parent[i];
                }
                return i;
            };

            for (std::int64_t r = 0; r < n; ++r) {
                for (std::int64_t k = row_ptr[r]; k < row_ptr[r + 1]; ++k) {
                    const std::int64_t a = root(r), b = root(colidx[k]);
                    if (a != b) parent[std::max(a, b)] = std::min(a, b);
                }
            }

            // Blocks numbered by their first row
            std::vector<std::int64_t> block(n, -1);
            std::int64_t n_blocks = 0;
            for (std::int64_t i = 0; i < n; ++i) {
                const std::int64_t r = root(i);
                if (block[r] == -1) block[r] = n_blocks++;
                block[i] = block[r];
            }

            block_offset.assign(n_blocks + 1, 0);
            for (std::int64_t i = 0; i < n; ++i) {
                ++block_offset[block[i] + 1];
            }

            for (std::int64_t b = 0; b < n_blocks; ++b) {
                block_offset[b + 1] += block_offset[b];
            }

            perm.resize(n);
            std::vector<std::int64_t> next(block_offset.begin(), block_offset.end() - 1);
            for (std::int64_t i = 0; i < n; ++i) {
                perm[next[block[i]]++] = i;
            }
        }

        bool invert_blocks(const std::vector<std::int64_t> &row_ptr,
                           const std::vector<std::int64_t> &colidx,
                           const double *values) {
            const std::int64_t n_blocks = static_cast<std::int64_t>(block_offset.size()) - 1;

            std::int64_t largest = 0;
            value_offset.assign(n_blocks + 1, 0);

            for (std::int64_t b = 0; b < n_blocks; ++b) {
                const std::int64_t m = block_offset[b + 1] - block_offset[b];
                largest = std::max(largest, m);
                value_offset[b + 1] = value_offset[b] + static_cast<std::size_t>(m * (m + 1) / 2);
            }

            if (largest > max_block_size) {
                std::stringstream ss;
                ss << "a block has " << largest << " rows, more than max_block_size = " << max_block_size
                   << " (are the blocks too large, e.g., because target_block_size is not set?)";
                error = ss.str();
                return false;
            }

            bool has_upper = false, has_lower = false;
            for (std::int64_t r = 0; r < n; ++r) {
                for (std::int64_t k = row_ptr[r]; k < row_ptr[r + 1]; ++k) {
                    has_upper = has_upper || colidx[k] > r;
                    has_lower = has_lower || colidx[k] < r;
                }
            }

            if (has_lower && !has_upper) {
                error = "only the upper triangle of the matrix is used, but the matrix has only its lower triangle";
                return false;
            }

            storage = make_storage(precision);
            storage->resize(value_offset[n_blocks]);
            scaling.assign(n, 0.);

            std::vector<std::int64_t> position(n);
            for (std::int64_t p = 0; p < n; ++p) {
                position[perm[p]] = p;
            }

            std::vector<double> dense, inverse;

            for (std::int64_t b = 0; b < n_blocks; ++b) {
                const std::int64_t begin = block_offset[b];
                const std::int64_t m = block_offset[b + 1] - begin;

                // As CHOLMOD, only the upper triangle of the matrix is used (columns not smaller than the row).
                // Its values are written to both triangles of the dense block, column-major.
                dense.assign(static_cast<std::size_t>(m * m), 0.);

                for (std::int64_t p = begin; p < begin + m; ++p) {
                    const std::int64_t r = perm[p];
                    for (std::int64_t k = row_ptr[r]; k < row_ptr[r + 1]; ++k) {
                        if (colidx[k] < r) continue;

                        const std::int64_t i = p - begin;
                        const std::int64_t j = position[colidx[k]] - begin;
                        dense[i + j * m] = values[k];
                        dense[j + i * m] = values[k];
                    }
                }

#if defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
                PetscBLASInt bm = static_cast<PetscBLASInt>(m), info = 0;
                LAPACKpotrf_("L", &bm, dense.data(), &bm, &info);

                if (info == 0) {
                    // The inverse is computed by solving with the identity rather than with potri, which gives
                    // wrong results now and then with the multithreaded LAPACK of Accelerate (macOS 15)
                    inverse.assign(static_cast<std::size_t>(m * m), 0.);
                    for (std::int64_t i = 0; i < m; ++i) {
                        inverse[i + i * m] = 1.;
                    }

                    LAPACKpotrs_("L", &bm, &bm, dense.data(), &bm, inverse.data(), &bm, &info);
                    dense.swap(inverse);
                }
#else
                PetscBLASInt info = -1;
#endif

                if (info != 0) {
                    std::stringstream ss;
                    ss << "the inversion of block " << b << " (" << m << " rows) failed with info " << info
                       << " (is the matrix symmetric positive definite?)";
                    error = ss.str();
                    return false;
                }

                for (std::int64_t i = 0; i < m; ++i) {
                    // The diagonal of the inverse of a positive definite matrix is positive
                    scaling[begin + i] = std::sqrt(dense[i + i * m]);
                }

                std::size_t offset = value_offset[b];
                for (std::int64_t j = 0; j < m; ++j) {
                    const double dj = scaling[begin + j];
                    for (std::int64_t i = j; i < m; ++i) {
                        const double scaled = dense[i + j * m] / (scaling[begin + i] * dj);
                        // |scaled| <= 1 in exact arithmetic; the clamp only removes rounding
                        storage->set(offset++, std::max(-1., std::min(1., scaled)));
                    }
                }
            }

            return true;
        }
    };

    DenseBlockInverse::DenseBlockInverse() : impl_(new Impl()) {}
    DenseBlockInverse::~DenseBlockInverse() = default;

    bool DenseBlockInverse::is_half_available() {
#ifdef UTOPIA_WITH_FLOAT16
        return true;
#else
        return false;
#endif
    }

    DenseBlockInverse::Precision DenseBlockInverse::precision_from_string(const std::string &precision) {
        if (precision == "half") return Precision::Half;
        if (precision == "single") return Precision::Single;
        if (precision == "double") return Precision::Double;
        throw std::invalid_argument("DenseBlockInverse: precision has to be half, single or double, not " + precision);
    }

    std::string DenseBlockInverse::to_string(Precision precision) {
        switch (precision) {
            case Precision::Half:
                return "half";
            case Precision::Single:
                return "single";
            default:
                return "double";
        }
    }

    void DenseBlockInverse::set_precision(Precision precision) {
        if (precision == Precision::Half && !is_half_available()) {
            throw std::invalid_argument("DenseBlockInverse: the compiler does not support half precision (_Float16)");
        }

        impl_->precision = precision;
    }

    DenseBlockInverse::Precision DenseBlockInverse::precision() const { return impl_->precision; }

    void DenseBlockInverse::set_max_block_size(std::int64_t max_block_size) { impl_->max_block_size = max_block_size; }

    bool DenseBlockInverse::initialize_impl(std::int64_t n,
                                            const std::vector<std::int64_t> &row_ptr,
                                            const std::vector<std::int64_t> &colidx,
                                            const double *values) {
        impl_->n = n;
        impl_->error.clear();
        impl_->find_blocks(row_ptr, colidx);

        const bool ok = impl_->invert_blocks(row_ptr, colidx, values);

        if (!ok) {
            impl_->storage = nullptr;
        }

        impl_->x.assign(n, 0.);
        impl_->y.assign(n, 0.);
        return ok;
    }

    void DenseBlockInverse::apply(const double *rhs, double *sol) const {
        const auto &impl = *impl_;
        const std::int64_t n = impl.n;

        if (n == 0) return;

        for (std::int64_t p = 0; p < n; ++p) {
            impl.x[p] = impl.scaling[p] * rhs[impl.perm[p]];
        }

        impl.storage->apply(impl.block_offset, impl.value_offset, impl.x.data(), impl.y.data());

        for (std::int64_t p = 0; p < n; ++p) {
            sol[impl.perm[p]] = impl.scaling[p] * impl.y[p];
        }
    }

    std::int64_t DenseBlockInverse::size() const { return impl_->n; }

    std::int64_t DenseBlockInverse::n_blocks() const {
        return std::max<std::int64_t>(0, static_cast<std::int64_t>(impl_->block_offset.size()) - 1);
    }

    std::int64_t DenseBlockInverse::max_block() const {
        std::int64_t ret = 0;
        for (std::size_t b = 1; b < impl_->block_offset.size(); ++b) {
            ret = std::max(ret, impl_->block_offset[b] - impl_->block_offset[b - 1]);
        }
        return ret;
    }

    double DenseBlockInverse::stored_values() const {
        return impl_->value_offset.empty() ? 0. : static_cast<double>(impl_->value_offset.back());
    }

    double DenseBlockInverse::stored_bytes() const {
        return impl_->storage ? stored_values() * impl_->storage->bytes_per_value() : 0.;
    }

    const std::string &DenseBlockInverse::error() const { return impl_->error; }

}  // namespace utopia
