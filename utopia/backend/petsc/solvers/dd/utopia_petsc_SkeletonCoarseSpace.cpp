#include "utopia_petsc_SkeletonCoarseSpace.hpp"

#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"
#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Vector.hpp"

#include <petscblaslapack.h>

#include <algorithm>
#include <functional>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>

namespace utopia {

    namespace {

        /// Eigenvalues and eigenvectors of a small symmetric matrix (column major) with the cyclic Jacobi method
        void symmetric_eigen(const int n, std::vector<double> A, std::vector<double> &lambda, std::vector<double> &V) {
            V.assign(n * n, 0.);
            for (int i = 0; i < n; ++i) V[i + i * n] = 1.;

            for (int sweep = 0; sweep < 100; ++sweep) {
                double off = 0., all = 0.;
                for (int q = 0; q < n; ++q) {
                    for (int p = 0; p < n; ++p) {
                        all += A[p + q * n] * A[p + q * n];
                        if (p != q) off += A[p + q * n] * A[p + q * n];
                    }
                }

                if (off <= 1e-30 * all) break;

                for (int p = 0; p < n - 1; ++p) {
                    for (int q = p + 1; q < n; ++q) {
                        const double apq = A[p + q * n];
                        if (apq == 0.) continue;

                        const double theta = (A[q + q * n] - A[p + p * n]) / (2. * apq);
                        const double t = (theta >= 0 ? 1. : -1.) / (std::abs(theta) + std::sqrt(theta * theta + 1.));
                        const double c = 1. / std::sqrt(t * t + 1.), s = t * c;

                        for (int k = 0; k < n; ++k) {
                            const double akp = A[k + p * n], akq = A[k + q * n];
                            A[k + p * n] = c * akp - s * akq;
                            A[k + q * n] = s * akp + c * akq;
                        }

                        for (int k = 0; k < n; ++k) {
                            const double apk = A[p + k * n], aqk = A[q + k * n];
                            A[p + k * n] = c * apk - s * aqk;
                            A[q + k * n] = s * apk + c * aqk;
                        }

                        for (int k = 0; k < n; ++k) {
                            const double vkp = V[k + p * n], vkq = V[k + q * n];
                            V[k + p * n] = c * vkp - s * vkq;
                            V[k + q * n] = s * vkp + c * vkq;
                        }
                    }
                }
            }

            lambda.resize(n);
            for (int i = 0; i < n; ++i) lambda[i] = A[i + i * n];
        }

        /**
         * Orthonormalization of m functions from their Gram matrix G (m x m): the columns of T (m x k) give k
         * orthonormal functions. Directions with a small eigenvalue are dropped (e.g., rotations on a line of nodes).
         */
        int orthonormalize(const int m, const std::vector<double> &G, std::vector<double> &T) {
            std::vector<double> lambda, V;
            symmetric_eigen(m, G, lambda, V);

            double lambda_max = 0.;
            for (auto l : lambda) lambda_max = std::max(lambda_max, l);

            T.clear();
            int k = 0;
            if (lambda_max <= 0.) return 0;

            for (int i = 0; i < m; ++i) {
                if (lambda[i] <= 1e-10 * lambda_max) continue;

                const double scale = 1. / std::sqrt(lambda[i]);
                for (int p = 0; p < m; ++p) T.push_back(V[p + i * m] * scale);
                ++k;
            }

            return k;
        }

        /// Cholesky factorization (lower, column major). A small shift is added if the matrix is not definite.
        bool cholesky(const int n, std::vector<double> &A) {
            if (n == 0) return true;

            const std::vector<double> copy = A;
            double max_diag = 0.;
            for (int i = 0; i < n; ++i) max_diag = std::max(max_diag, std::abs(copy[i + i * n]));

            for (double shift : {0., 1e-12, 1e-8}) {
                A = copy;
                for (int i = 0; i < n; ++i) A[i + i * n] += shift * max_diag;

                PetscBLASInt bn = n, info = 0;
                LAPACKpotrf_("L", &bn, A.data(), &bn, &info);
                if (info == 0) return true;
            }

            return false;
        }

        void cholesky_solve(const int n, const std::vector<double> &L, double *b) {
            if (n == 0) return;
            PetscBLASInt bn = n, one = 1, info = 0;
            LAPACKpotrs_("L", &bn, &one, const_cast<double *>(L.data()), &bn, b, &bn, &info);
        }

        /**
         * Connected components of the graph of the matrix (e.g., the bodies of a contact problem), labeled with the
         * smallest global index of their dofs. A local union-find, then the labels are exchanged with the neighboring
         * processes (in both directions) until they do not change.
         */
        std::vector<PetscInt> component_labels(const PetscMatrix &matrix) {
            Mat A = matrix.raw_type(), A_diag = A, A_off = nullptr;
            const PetscInt *garray = nullptr;
            PetscBool is_mpiaij = PETSC_FALSE;
            PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(A), MATMPIAIJ, &is_mpiaij);
            if (is_mpiaij) MatMPIAIJGetSeqAIJ(A, &A_diag, &A_off, &garray);

            PetscInt begin = 0, end = 0;
            MatGetOwnershipRange(A, &begin, &end);
            const PetscInt n = end - begin;

            std::vector<PetscInt> parent(n);
            for (PetscInt i = 0; i < n; ++i) parent[i] = i;
            auto find = [&](PetscInt i) {
                while (parent[i] != i) {
                    parent[i] = parent[parent[i]];
                    i = parent[i];
                }
                return i;
            };

            {
                PetscInt nr = 0;
                const PetscInt *ia = nullptr, *ja = nullptr;
                PetscBool done = PETSC_FALSE;
                MatGetRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);
                for (PetscInt i = 0; i < nr && done; ++i) {
                    for (PetscInt k = ia[i]; k < ia[i + 1]; ++k) {
                        const PetscInt a = find(i), b = find(ja[k]);
                        if (a != b) parent[std::max(a, b)] = std::min(a, b);
                    }
                }
                MatRestoreRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);
            }

            std::vector<PetscInt> root_label(n, std::numeric_limits<PetscInt>::max());
            for (PetscInt i = 0; i < n; ++i) {
                const PetscInt r = find(i);
                root_label[r] = std::min(root_label[r], begin + i);
            }

            if (A_off) {
                MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(A));
                PetscInt n_ghosts = 0;
                MatGetSize(A_off, nullptr, &n_ghosts);

                Vec labels, ghost_labels;
                VecScatter scatter;
                IS is_ghosts;
                MatCreateVecs(A, nullptr, &labels);
                VecCreateSeq(PETSC_COMM_SELF, n_ghosts, &ghost_labels);
                ISCreateGeneral(PETSC_COMM_SELF, n_ghosts, garray, PETSC_COPY_VALUES, &is_ghosts);
                VecScatterCreate(labels, is_ghosts, ghost_labels, nullptr, &scatter);

                PetscInt nr = 0;
                const PetscInt *ia = nullptr, *ja = nullptr;
                PetscBool done = PETSC_FALSE;
                MatGetRowIJ(A_off, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);

                for (int iter = 0; iter < 10000; ++iter) {
                    PetscScalar *array = nullptr;
                    VecGetArray(labels, &array);
                    for (PetscInt i = 0; i < n; ++i) array[i] = root_label[find(i)];
                    VecRestoreArray(labels, &array);

                    VecScatterBegin(scatter, labels, ghost_labels, INSERT_VALUES, SCATTER_FORWARD);
                    VecScatterEnd(scatter, labels, ghost_labels, INSERT_VALUES, SCATTER_FORWARD);

                    // Both directions: the smallest label of the two sides of each coupling
                    int changed = 0;
                    PetscScalar *ghost_array = nullptr;
                    VecGetArray(ghost_labels, &ghost_array);
                    for (PetscInt i = 0; i < nr && done; ++i) {
                        const PetscInt r = find(i);
                        for (PetscInt k = ia[i]; k < ia[i + 1]; ++k) {
                            const PetscInt g = PetscInt(ghost_array[ja[k]]);
                            if (g < root_label[r]) {
                                root_label[r] = g;
                                changed = 1;
                            } else if (root_label[r] < g) {
                                ghost_array[ja[k]] = root_label[r];
                            }
                        }
                    }
                    VecRestoreArray(ghost_labels, &ghost_array);

                    VecScatterBegin(scatter, ghost_labels, labels, MIN_VALUES, SCATTER_REVERSE);
                    VecScatterEnd(scatter, ghost_labels, labels, MIN_VALUES, SCATTER_REVERSE);

                    const PetscScalar *result = nullptr;
                    VecGetArrayRead(labels, &result);
                    for (PetscInt i = 0; i < n; ++i) {
                        const PetscInt r = find(i);
                        if (PetscInt(result[i]) < root_label[r]) {
                            root_label[r] = PetscInt(result[i]);
                            changed = 1;
                        }
                    }
                    VecRestoreArrayRead(labels, &result);

                    MPI_Allreduce(MPI_IN_PLACE, &changed, 1, MPI_INT, MPI_MAX, comm);
                    if (!changed) break;
                }

                MatRestoreRowIJ(A_off, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);
                VecScatterDestroy(&scatter);
                ISDestroy(&is_ghosts);
                VecDestroy(&ghost_labels);
                VecDestroy(&labels);
            }

            std::vector<PetscInt> labels(n);
            for (PetscInt i = 0; i < n; ++i) labels[i] = root_label[find(i)];
            return labels;
        }

        std::vector<int> parse_sizes(const std::string &str) {
            std::vector<int> sizes;
            std::stringstream ss(str);
            std::string item;
            while (std::getline(ss, item, ',')) {
                if (item.find_first_not_of(" \t") == std::string::npos) continue;
                sizes.push_back(std::stoi(item));
            }
            return sizes;
        }

    }  // namespace

    class SkeletonCoarseSpace::Impl {
    public:
        /// One coarse problem per group of processes. The local rows of Z refer to the unknowns of the coarse problem.
        class Level {
        public:
            std::string name;
            MPI_Comm comm{MPI_COMM_SELF};
            int n{0};
            std::vector<double> factor;
            std::vector<int> rowptr;
            std::vector<int> colidx;
            std::vector<double> values;
            std::vector<double> buffer;

            // For the multiplicative combination: position of the functions of this process (or of its group) in the
            // coarse problem, and in the columns of Z owned by this process (-1 if it owns none)
            int own_offset{0};
            int own_count{0};
            int column_offset{-1};

            void free_comm() {
                if (comm != MPI_COMM_SELF && comm != MPI_COMM_NULL) MPI_Comm_free(&comm);
                comm = MPI_COMM_SELF;
            }
        };

        ~Impl() { clear(); }

        void clear() {
            for (auto &l : levels) l.free_comm();
            levels.clear();
            S_Z = nullptr;
            if (coefficients) VecDestroy(&coefficients);
            if (residual_coefficients) VecDestroy(&residual_coefficients);
            if (correction) VecDestroy(&correction);
        }

        bool block_modes{true};
        std::string groups;
        std::string combination{"additive"};
        bool verbose{false};
        bool profile{false};

        // Multiplicative combination
        std::shared_ptr<PetscMatrix> S_Z;
        Vec coefficients{nullptr}, residual_coefficients{nullptr}, correction{nullptr};
        std::vector<double> work;

        std::shared_ptr<PetscVector> inv_diag;
        std::vector<Level> levels;
    };

    SkeletonCoarseSpace::SkeletonCoarseSpace() : impl_(utopia::make_unique<Impl>()) {}

    SkeletonCoarseSpace::~SkeletonCoarseSpace() = default;

    void SkeletonCoarseSpace::read(Input &in) {
        in.get("block_modes", impl_->block_modes);
        in.get("groups", impl_->groups);
        in.get("combination", impl_->combination);
        in.get("verbose", impl_->verbose);
        in.get("profile", impl_->profile);

        if (impl_->combination != "additive" && impl_->combination != "multiplicative") {
            Utopia::Abort("SkeletonCoarseSpace: combination must be additive or multiplicative");
        }
    }

    SkeletonCoarseSpace *SkeletonCoarseSpace::clone() const {
        auto ptr = new SkeletonCoarseSpace();
        ptr->impl_->block_modes = impl_->block_modes;
        ptr->impl_->groups = impl_->groups;
        ptr->impl_->combination = impl_->combination;
        ptr->impl_->verbose = impl_->verbose;
        ptr->impl_->profile = impl_->profile;
        return ptr;
    }

    bool SkeletonCoarseSpace::init(const PetscMatrix &matrix,
                                   const SchurComplement<PetscMatrix> &schur,
                                   const IndexSet &skeleton_dofs,
                                   const std::vector<bool> &is_skeleton,
                                   const std::vector<bool> &is_constrained,
                                   const std::vector<int> &partitions,
                                   const std::vector<std::shared_ptr<PetscVector>> &modes,
                                   const std::shared_ptr<PetscVector> &inv_diag) {
        UTOPIA_TRACE_SCOPE("SkeletonCoarseSpace::init");
        const auto start = std::chrono::steady_clock::now();

        impl_->clear();
        impl_->inv_diag = inv_diag;

        MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(inv_diag->raw_type()));
        int rank = 0, size = 1;
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &size);

        const int n_modes = modes.size();
        const int n_skeleton = skeleton_dofs.size();
        const SizeType full_begin = matrix.row_range().begin();

        std::vector<int> sizes = parse_sizes(impl_->groups);
        for (std::size_t j = 0; j < sizes.size(); ++j) {
            const bool ok = sizes[j] > 0 && (j == 0 || sizes[j] % sizes[j - 1] == 0);
            if (!ok) {
                Utopia::Abort("SkeletonCoarseSpace: groups must be positive and multiples of the previous ones: " +
                              impl_->groups);
            }
        }

        // The modes on the skeleton, zero on the dofs with boundary conditions
        std::vector<std::vector<double>> z(n_modes, std::vector<double>(n_skeleton, 0.));
        for (int p = 0; p < n_modes; ++p) {
            const PetscScalar *array = nullptr;
            VecGetArrayRead(modes[p]->raw_type(), &array);
            for (int i = 0; i < n_skeleton; ++i) {
                const SizeType local = skeleton_dofs[i] - full_begin;
                if (!is_constrained[local]) z[p][i] = array[local];
            }
            VecRestoreArrayRead(modes[p]->raw_type(), &array);
        }

        // Each body (connected component of the matrix) gets its own coarse functions
        std::vector<PetscInt> row_label(n_skeleton, -1);
        SizeType n_bodies = 0;
        {
            const auto labels = component_labels(matrix);
            for (std::size_t i = 0; i < labels.size(); ++i) n_bodies += labels[i] == PetscInt(full_begin + i);

            for (int i = 0; i < n_skeleton; ++i) {
                const SizeType local = skeleton_dofs[i] - full_begin;
                if (!is_constrained[local]) row_label[i] = labels[local];
            }
        }

        // Blocks connected to each skeleton dof (through the local part of the matrix), one support per block and body
        std::vector<std::vector<int>> row_blocks(n_skeleton);
        std::map<std::pair<int, PetscInt>, int> block_ids;
        int n_blocks = 0;
        if (impl_->block_modes) {
            Mat A = matrix.raw_type(), A_diag = A;
            PetscBool is_mpiaij = PETSC_FALSE;
            PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(A), MATMPIAIJ, &is_mpiaij);
            if (is_mpiaij) MatMPIAIJGetSeqAIJ(A, &A_diag, nullptr, nullptr);

            PetscInt n = 0;
            const PetscInt *ia = nullptr, *ja = nullptr;
            PetscBool done = PETSC_FALSE;
            MatGetRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);

            for (int i = 0; i < n_skeleton && done; ++i) {
                const SizeType local = skeleton_dofs[i] - full_begin;
                if (is_constrained[local]) continue;

                auto &blocks = row_blocks[i];
                for (PetscInt k = ia[local]; k < ia[local + 1]; ++k) {
                    const PetscInt j = ja[k];
                    if (is_skeleton[j]) continue;

                    const int partition = partitions.empty() ? 0 : partitions[j];
                    if (partition < 0) continue;

                    auto it = block_ids.emplace(std::make_pair(partition, row_label[i]), n_blocks).first;
                    if (it->second == n_blocks) ++n_blocks;

                    const int b = it->second;
                    if (std::find(blocks.begin(), blocks.end(), b) == blocks.end()) blocks.push_back(b);
                }
            }

            MatRestoreRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
        }

        // Block level: orthonormal modes for each block, weighted with a partition of unity
        std::vector<std::vector<double>> block_T(n_blocks);
        std::vector<int> block_k(n_blocks, 0), block_offset(n_blocks + 1, 0);
        {
            std::vector<std::vector<double>> gram(n_blocks, std::vector<double>(n_modes * n_modes, 0.));
            for (int i = 0; i < n_skeleton; ++i) {
                if (row_blocks[i].empty()) continue;
                const double w2 = 1. / (row_blocks[i].size() * row_blocks[i].size());
                for (int b : row_blocks[i]) {
                    for (int q = 0; q < n_modes; ++q) {
                        for (int p = 0; p < n_modes; ++p) {
                            gram[b][p + q * n_modes] += w2 * z[p][i] * z[q][i];
                        }
                    }
                }
            }

            for (int b = 0; b < n_blocks; ++b) {
                block_k[b] = orthonormalize(n_modes, gram[b], block_T[b]);
                block_offset[b + 1] = block_offset[b] + block_k[b];
            }
        }

        const int n_block_functions = block_offset[n_blocks];

        // Group levels: orthonormal modes for each group of processes and each body in it
        const int n_group_levels = sizes.size();
        std::vector<std::vector<PetscInt>> group_labels(n_group_levels);
        std::vector<std::vector<std::vector<double>>> group_T(n_group_levels);
        std::vector<std::vector<int>> group_label_k(n_group_levels), group_label_offset(n_group_levels);
        std::vector<int> group_k(n_group_levels, 0);
        std::vector<bool> is_leader(n_group_levels, false);
        std::vector<MPI_Comm> group_comms(n_group_levels, MPI_COMM_NULL), coupling_comms(n_group_levels, MPI_COMM_NULL);

        std::vector<PetscInt> local_labels;
        for (int i = 0; i < n_skeleton; ++i) {
            if (row_label[i] >= 0) local_labels.push_back(row_label[i]);
        }
        std::sort(local_labels.begin(), local_labels.end());
        local_labels.erase(std::unique(local_labels.begin(), local_labels.end()), local_labels.end());

        for (int j = 0; j < n_group_levels; ++j) {
            const int coupling = j + 1 < n_group_levels ? sizes[j + 1] : size;
            MPI_Comm_split(comm, rank / sizes[j], rank, &group_comms[j]);
            MPI_Comm_split(comm, rank / coupling, rank, &coupling_comms[j]);

            int group_rank = 0, group_size = 1;
            MPI_Comm_rank(group_comms[j], &group_rank);
            MPI_Comm_size(group_comms[j], &group_size);
            is_leader[j] = group_rank == 0;

            // The bodies of the group
            int n_local_labels = local_labels.size();
            std::vector<int> label_counts(group_size), label_displs(group_size + 1, 0);
            MPI_Allgather(&n_local_labels, 1, MPI_INT, label_counts.data(), 1, MPI_INT, group_comms[j]);
            for (int r = 0; r < group_size; ++r) label_displs[r + 1] = label_displs[r] + label_counts[r];

            auto &labels = group_labels[j];
            labels.resize(label_displs[group_size]);
            MPI_Allgatherv(local_labels.data(),
                           n_local_labels,
                           MPIU_INT,
                           labels.data(),
                           label_counts.data(),
                           label_displs.data(),
                           MPIU_INT,
                           group_comms[j]);
            std::sort(labels.begin(), labels.end());
            labels.erase(std::unique(labels.begin(), labels.end()), labels.end());

            const int n_labels = labels.size();
            const int mm = n_modes * n_modes;
            std::vector<double> gram(n_labels * mm, 0.), gram_sum(n_labels * mm, 0.);
            for (int i = 0; i < n_skeleton; ++i) {
                if (row_label[i] < 0) continue;
                const int l = std::lower_bound(labels.begin(), labels.end(), row_label[i]) - labels.begin();
                for (int q = 0; q < n_modes; ++q) {
                    for (int p = 0; p < n_modes; ++p) {
                        gram[l * mm + p + q * n_modes] += z[p][i] * z[q][i];
                    }
                }
            }

            MPI_Reduce(gram.data(), gram_sum.data(), n_labels * mm, MPI_DOUBLE, MPI_SUM, 0, group_comms[j]);

            // Computed by the leader only, so that all processes of the group use the same functions
            std::vector<double> T(n_labels * mm, 0.);
            std::vector<int> k(n_labels, 0);
            if (is_leader[j]) {
                for (int l = 0; l < n_labels; ++l) {
                    std::vector<double> G(gram_sum.begin() + l * mm, gram_sum.begin() + (l + 1) * mm), T_l;
                    k[l] = orthonormalize(n_modes, G, T_l);
                    std::copy(T_l.begin(), T_l.end(), T.begin() + l * mm);
                }
            }

            MPI_Bcast(k.data(), n_labels, MPI_INT, 0, group_comms[j]);
            MPI_Bcast(T.data(), n_labels * mm, MPI_DOUBLE, 0, group_comms[j]);

            group_T[j].resize(n_labels);
            group_label_k[j] = k;
            group_label_offset[j].assign(n_labels + 1, 0);
            for (int l = 0; l < n_labels; ++l) {
                group_T[j][l].assign(T.begin() + l * mm, T.begin() + l * mm + n_modes * k[l]);
                group_label_offset[j][l + 1] = group_label_offset[j][l] + k[l];
            }

            group_k[j] = group_label_offset[j][n_labels];
        }

        // Body of a skeleton dof in the list of a group level (-1 for the dofs with boundary conditions)
        auto group_label = [&](const int j, const int i) {
            if (row_label[i] < 0) return -1;
            const auto &labels = group_labels[j];
            return int(std::lower_bound(labels.begin(), labels.end(), row_label[i]) - labels.begin());
        };

        // Columns of Z: the block functions of each process, then the functions of the groups it leads
        int n_local_columns = n_block_functions;
        for (int j = 0; j < n_group_levels; ++j) {
            if (is_leader[j]) n_local_columns += group_k[j];
        }

        int column_start = 0;
        MPI_Exscan(&n_local_columns, &column_start, 1, MPI_INT, MPI_SUM, comm);
        if (rank == 0) column_start = 0;

        std::vector<int> group_start(n_group_levels, 0);
        {
            int offset = column_start + n_block_functions;
            for (int j = 0; j < n_group_levels; ++j) {
                group_start[j] = offset;
                if (is_leader[j]) offset += group_k[j];
                MPI_Bcast(&group_start[j], 1, MPI_INT, 0, group_comms[j]);
            }
        }

        // Value of function m of a block or group at a skeleton dof
        auto value = [&](const std::vector<double> &T, const int m, const int i) {
            double v = 0.;
            for (int p = 0; p < n_modes; ++p) v += z[p][i] * T[p + m * n_modes];
            return v;
        };

        // Assemble Z
        Mat Z = nullptr;
        {
            std::vector<PetscInt> d_nnz(n_skeleton, 0), o_nnz(n_skeleton, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                for (int b : row_blocks[i]) d_nnz[i] += block_k[b];
                for (int j = 0; j < n_group_levels; ++j) {
                    const int l = group_label(j, i);
                    if (l < 0) continue;
                    if (is_leader[j]) {
                        d_nnz[i] += group_label_k[j][l];
                    } else {
                        o_nnz[i] += group_label_k[j][l];
                    }
                }
            }

            MatCreate(comm, &Z);
            MatSetSizes(Z, n_skeleton, n_local_columns, PETSC_DETERMINE, PETSC_DETERMINE);
            MatSetType(Z, MATAIJ);
            MatSeqAIJSetPreallocation(Z, 0, d_nnz.data());
            MatMPIAIJSetPreallocation(Z, 0, d_nnz.data(), 0, o_nnz.data());

            PetscInt row_begin = 0;
            MatGetOwnershipRange(Z, &row_begin, nullptr);

            std::vector<PetscInt> cols;
            std::vector<PetscScalar> vals;
            for (int i = 0; i < n_skeleton; ++i) {
                cols.clear();
                vals.clear();

                const double w = row_blocks[i].empty() ? 0. : 1. / row_blocks[i].size();
                for (int b : row_blocks[i]) {
                    for (int m = 0; m < block_k[b]; ++m) {
                        cols.push_back(column_start + block_offset[b] + m);
                        vals.push_back(w * value(block_T[b], m, i));
                    }
                }

                for (int j = 0; j < n_group_levels; ++j) {
                    const int l = group_label(j, i);
                    if (l < 0) continue;
                    for (int m = 0; m < group_label_k[j][l]; ++m) {
                        cols.push_back(group_start[j] + group_label_offset[j][l] + m);
                        vals.push_back(value(group_T[j][l], m, i));
                    }
                }

                const PetscInt row = row_begin + i;
                MatSetValues(Z, 1, &row, PetscInt(cols.size()), cols.data(), vals.data(), INSERT_VALUES);
            }

            MatAssemblyBegin(Z, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(Z, MAT_FINAL_ASSEMBLY);
        }

        PetscMatrix Z_wrapper{PetscCommunicator(comm)};
        Z_wrapper.own(Z);

        // S Z, from which each level forms its own block of Z^T S Z. The couplings between levels, which the
        // combinations do not use, are never formed: for functions spread over many processes they would have to be
        // gathered on their owners.
        const bool multiplicative = impl_->combination == "multiplicative";
        auto S_Z = std::make_shared<PetscMatrix>(PetscCommunicator(comm));

        if (!schur.multiply(Z_wrapper, *S_Z)) {
            for (int j = 0; j < n_group_levels; ++j) {
                MPI_Comm_free(&group_comms[j]);
                MPI_Comm_free(&coupling_comms[j]);
            }
            return false;
        }

        Mat sz = S_Z->raw_type();
        PetscInt sz_row_begin = 0;
        MatGetOwnershipRange(sz, &sz_row_begin, nullptr);
        bool ok = true;

        // Z_l^T (S Z_l) from the rows of this process. to_level maps a column of Z to the level, or returns -1.
        auto local_block = [&](const Impl::Level &level, const std::function<int(PetscInt)> &to_level) {
            std::vector<double> dense(level.n * level.n, 0.);
            std::vector<std::pair<int, double>> row;
            for (int i = 0; i < n_skeleton; ++i) {
                if (level.rowptr[i] == level.rowptr[i + 1]) continue;

                PetscInt ncols = 0;
                const PetscInt *cols = nullptr;
                const PetscScalar *vals = nullptr;
                const PetscInt r = sz_row_begin + i;
                MatGetRow(sz, r, &ncols, &cols, &vals);
                row.clear();
                for (PetscInt k = 0; k < ncols; ++k) {
                    const int c = to_level(cols[k]);
                    if (c >= 0) row.emplace_back(c, vals[k]);
                }
                MatRestoreRow(sz, r, &ncols, &cols, &vals);

                for (int k = level.rowptr[i]; k < level.rowptr[i + 1]; ++k) {
                    const int a = level.colidx[k];
                    const double z_a = level.values[k];
                    for (auto &e : row) dense[a + e.first * level.n] += z_a * e.second;
                }
            }
            return dense;
        };

        // Symmetric part, then Cholesky
        auto factorize = [&](Impl::Level &level) {
            const int n = level.n;
            for (int r = 0; r < n; ++r) {
                for (int c = r + 1; c < n; ++c) {
                    const double v = 0.5 * (level.factor[r + c * n] + level.factor[c + r * n]);
                    level.factor[r + c * n] = level.factor[c + r * n] = v;
                }
            }
            return cholesky(n, level.factor);
        };

        // Block level: the block functions of this process, coupled within the process
        if (n_block_functions > 0 || impl_->block_modes) {
            Impl::Level level;
            level.name = "blocks";
            level.n = n_block_functions;
            level.own_offset = 0;
            level.own_count = n_block_functions;
            level.column_offset = 0;

            level.rowptr.assign(1, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                const double w = row_blocks[i].empty() ? 0. : 1. / row_blocks[i].size();
                for (int b : row_blocks[i]) {
                    for (int m = 0; m < block_k[b]; ++m) {
                        level.colidx.push_back(block_offset[b] + m);
                        level.values.push_back(w * value(block_T[b], m, i));
                    }
                }
                level.rowptr.push_back(level.colidx.size());
            }

            level.factor = local_block(level, [&](const PetscInt c) {
                const PetscInt local = c - column_start;
                return local >= 0 && local < n_block_functions ? int(local) : -1;
            });
            ok = factorize(level) && ok;

            level.buffer.resize(level.n);
            impl_->levels.push_back(std::move(level));
        }

        // Group levels: the coarse problem of the groups within each coupling group, the same on all its processes
        for (int j = 0; j < n_group_levels; ++j) {
            MPI_Comm cc = coupling_comms[j];
            int cc_size = 1;
            MPI_Comm_size(cc, &cc_size);

            int mine[2] = {is_leader[j] ? group_start[j] : -1, is_leader[j] ? group_k[j] : 0};
            std::vector<int> all(2 * cc_size);
            MPI_Allgather(mine, 2, MPI_INT, all.data(), 2, MPI_INT, cc);

            std::vector<int> starts, counts, offsets;
            int n = 0, own_offset = -1;
            for (int r = 0; r < cc_size; ++r) {
                if (all[2 * r] < 0 || all[2 * r + 1] == 0) continue;
                starts.push_back(all[2 * r]);
                counts.push_back(all[2 * r + 1]);
                offsets.push_back(n);
                if (group_k[j] > 0 && all[2 * r] == group_start[j]) own_offset = n;
                n += all[2 * r + 1];
            }

            // A group without functions (e.g., without skeleton) does not contribute
            const int own_k = own_offset < 0 ? 0 : group_k[j];

            Impl::Level level;
            level.name = "groups of " + std::to_string(sizes[j]);
            level.comm = cc;
            level.n = n;
            level.own_offset = std::max(own_offset, 0);
            level.own_count = own_k;
            if (is_leader[j] && own_k > 0) {
                level.column_offset = n_block_functions;
                for (int jj = 0; jj < j; ++jj) {
                    if (is_leader[jj]) level.column_offset += group_k[jj];
                }
            }

            level.rowptr.assign(1, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                const int l = group_label(j, i);
                if (l >= 0 && own_k > 0) {
                    for (int m = 0; m < group_label_k[j][l]; ++m) {
                        level.colidx.push_back(own_offset + group_label_offset[j][l] + m);
                        level.values.push_back(value(group_T[j][l], m, i));
                    }
                }
                level.rowptr.push_back(level.colidx.size());
            }

            const auto dense = local_block(level, [&](const PetscInt c) {
                const auto it = std::upper_bound(starts.begin(), starts.end(), int(c));
                if (it == starts.begin()) return -1;
                const int a = int(it - starts.begin()) - 1;
                const int local = int(c) - starts[a];
                return local < counts[a] ? offsets[a] + local : -1;
            });

            level.factor.resize(n * n);
            MPI_Allreduce(dense.data(), level.factor.data(), n * n, MPI_DOUBLE, MPI_SUM, cc);
            ok = factorize(level) && ok;

            level.buffer.resize(n);
            impl_->levels.push_back(std::move(level));
            MPI_Comm_free(&group_comms[j]);
        }

        if (multiplicative) impl_->S_Z = S_Z;

        ok = PetscCommunicator(comm).min(int(ok));

        if (multiplicative) {
            MatCreateVecs(impl_->S_Z->raw_type(), &impl_->coefficients, &impl_->correction);
            VecDuplicate(impl_->coefficients, &impl_->residual_coefficients);
        }

        if (impl_->verbose) {
            const double seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            PetscCommunicator pc(comm);

            std::stringstream ss;
            ss << "Coarse space (setup " << pc.max(seconds) << " s, " << pc.sum(n_bodies) << " connected components):";
            for (auto &l : impl_->levels) {
                if (l.comm == MPI_COMM_SELF) {
                    ss << " " << l.name << ": " << pc.sum(SizeType(l.n)) << " functions, at most "
                       << pc.max(SizeType(l.n)) << " per process;";
                } else {
                    ss << " " << l.name << ": coarse problems of up to " << pc.max(SizeType(l.n)) << " unknowns;";
                }
            }
            ss << "\n";
            pc.root_print(ss.str(), utopia::out().stream());
        }

        if (!ok) {
            PetscCommunicator(comm).root_print("SkeletonCoarseSpace: a coarse matrix is not positive definite\n");
        }

        return ok;
    }

    /**
     * Additive:       P r = D^{-1} r + Q r, with Q = sum_l Z_l inv(A_l) Z_l^T.
     * Multiplicative: P r = Q r + (I - Q S) D^{-1} (I - S Q) r (balancing form). The products with S are the ones
     *                 with S Z from the setup, hence no additional local solves are needed. P is symmetric positive
     *                 definite for any coarse matrices.
     */
    bool SkeletonCoarseSpace::apply(const PetscVector &rhs, PetscVector &sol) {
        UTOPIA_TRACE_SCOPE("SkeletonCoarseSpace::apply");

        auto &impl = *impl_;
        const bool multiplicative = impl.combination == "multiplicative";
        const int n_rows = rhs.local_size();

        // Coarse correction: s += sign * Q r, the coefficients are kept in each level's buffer
        // With profile, each phase of each level is timed, and a barrier before the sum separates the waiting for
        // the other processes of the group from the communication itself
        const bool profile = impl.profile;
        auto begin = [&](const char *phase, const Impl::Level &l) {
            if (profile) UTOPIA_TRACE_REGION_BEGIN(std::string("SkeletonCoarseSpace::") + phase + "(" + l.name + ")");
        };
        auto end = [&]() {
            if (profile) UTOPIA_TRACE_REGION_END("");
        };

        auto coarse_correction = [&](const PetscScalar *r, PetscScalar *s, const double sign) {
            for (auto &l : impl.levels) {
                if (l.n == 0) continue;

                begin("restrict", l);
                std::fill(l.buffer.begin(), l.buffer.end(), 0.);
                for (int i = 0; i < n_rows; ++i) {
                    for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) {
                        l.buffer[l.colidx[k]] += l.values[k] * r[i];
                    }
                }
                end();

                if (l.comm != MPI_COMM_SELF) {
                    if (profile) {
                        begin("wait", l);
                        MPI_Barrier(l.comm);
                        end();
                    }

                    begin("allreduce", l);
                    MPI_Allreduce(MPI_IN_PLACE, l.buffer.data(), l.n, MPI_DOUBLE, MPI_SUM, l.comm);
                    end();
                }

                begin("solve", l);
                cholesky_solve(l.n, l.factor, l.buffer.data());
                end();

                begin("prolong", l);
                for (int i = 0; i < n_rows; ++i) {
                    for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) {
                        s[i] += sign * l.values[k] * l.buffer[l.colidx[k]];
                    }
                }
                end();
            }
        };

        if (!multiplicative) {
            sol = e_mul(*impl.inv_diag, rhs);

            const PetscScalar *r = nullptr;
            PetscScalar *s = nullptr;
            VecGetArrayRead(rhs.raw_type(), &r);
            VecGetArray(sol.raw_type(), &s);
            coarse_correction(r, s, 1.);
            VecRestoreArray(sol.raw_type(), &s);
            VecRestoreArrayRead(rhs.raw_type(), &r);
            return true;
        }

        if (empty(sol) || sol.local_size() != rhs.local_size()) sol.zeros(layout(rhs));
        sol.set(0.);

        // x0 = Q r
        {
            const PetscScalar *r = nullptr;
            PetscScalar *s = nullptr;
            VecGetArrayRead(rhs.raw_type(), &r);
            VecGetArray(sol.raw_type(), &s);
            coarse_correction(r, s, 1.);
            VecRestoreArray(sol.raw_type(), &s);
            VecRestoreArrayRead(rhs.raw_type(), &r);
        }

        // The coefficients owned by this process, then S Q r = (S Z) y
        {
            PetscScalar *y = nullptr;
            VecGetArray(impl.coefficients, &y);
            for (auto &l : impl.levels) {
                if (l.column_offset < 0) continue;
                for (int m = 0; m < l.own_count; ++m) y[l.column_offset + m] = l.buffer[l.own_offset + m];
            }
            VecRestoreArray(impl.coefficients, &y);
        }

        MatMult(impl.S_Z->raw_type(), impl.coefficients, impl.correction);

        // v = D^{-1} (r - S Q r)
        PetscVector v = rhs;
        VecAXPY(v.raw_type(), -1., impl.correction);
        VecPointwiseMult(v.raw_type(), v.raw_type(), impl.inv_diag->raw_type());

        // (S Z)^T v = Z^T S v, the restriction of S v to each level
        MatMultTranspose(impl.S_Z->raw_type(), v.raw_type(), impl.residual_coefficients);

        const PetscScalar *w = nullptr;
        PetscScalar *s = nullptr;
        VecGetArrayRead(impl.residual_coefficients, &w);
        VecGetArray(sol.raw_type(), &s);

        {
            const PetscScalar *v_array = nullptr;
            VecGetArrayRead(v.raw_type(), &v_array);
            for (int i = 0; i < n_rows; ++i) s[i] += v_array[i];
            VecRestoreArrayRead(v.raw_type(), &v_array);
        }

        // x = x0 + v - Q S v
        for (auto &l : impl.levels) {
            if (l.n == 0) continue;

            std::fill(l.buffer.begin(), l.buffer.end(), 0.);
            if (l.column_offset >= 0) {
                for (int m = 0; m < l.own_count; ++m) l.buffer[l.own_offset + m] = w[l.column_offset + m];
            }

            if (l.comm != MPI_COMM_SELF) {
                MPI_Allreduce(MPI_IN_PLACE, l.buffer.data(), l.n, MPI_DOUBLE, MPI_SUM, l.comm);
            }

            cholesky_solve(l.n, l.factor, l.buffer.data());

            for (int i = 0; i < n_rows; ++i) {
                for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) {
                    s[i] -= l.values[k] * l.buffer[l.colidx[k]];
                }
            }
        }

        VecRestoreArray(sol.raw_type(), &s);
        VecRestoreArrayRead(impl.residual_coefficients, &w);
        return true;
    }

}  // namespace utopia
