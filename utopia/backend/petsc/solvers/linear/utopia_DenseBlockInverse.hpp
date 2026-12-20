#ifndef UTOPIA_DENSE_BLOCK_INVERSE_HPP
#define UTOPIA_DENSE_BLOCK_INVERSE_HPP

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace utopia {

    /**
     * @brief Explicit inverses of the diagonal blocks of a block diagonal symmetric positive definite matrix.
     *
     * The blocks are the connected components of the graph of the matrix, e.g., the subdomains of the Schur
     * complement once the skeleton between them is removed. Each block is inverted in double precision, scaled
     * symmetrically by the diagonal of its inverse and stored as the lower triangle in the chosen precision:
     *
     *     inv(A_k) = D_k S_k D_k,  D_k = diag(inv(A_k))^(1/2),  |(S_k)_ij| <= 1,
     *
     * the bound holding because inv(A_k) is symmetric positive definite. Hence the stored values cannot overflow,
     * not even in half precision, and the relative precision is spent where the values are. The solve is one
     * symmetric dense matrix-vector product per block, with sums in single precision for half and single storage.
     *
     * Storing the inverse in reduced precision gives the inverse of a slightly perturbed symmetric matrix, hence it
     * should be used where an outer iteration computes the residual in double precision, e.g., within a Newton method.
     *
     * The memory grows with the square of the block size: blocks larger than max_block_size are refused.
     */
    class DenseBlockInverse {
    public:
        enum class Precision { Half, Single, Double };

        DenseBlockInverse();
        ~DenseBlockInverse();

        DenseBlockInverse(const DenseBlockInverse &) = delete;
        DenseBlockInverse &operator=(const DenseBlockInverse &) = delete;

        /// @return true if the compiler supports half precision storage (_Float16)
        static bool is_half_available();

        /// @param precision half, single or double
        static Precision precision_from_string(const std::string &precision);
        static std::string to_string(Precision precision);

        void set_precision(Precision precision);
        Precision precision() const;

        void set_max_block_size(std::int64_t max_block_size);

        /**
         * @brief Finds the blocks and computes their inverses. The matrix is given in compressed row format with
         * 0-based indices. The blocks are found from all entries; as with CHOLMOD, the values are taken from the upper
         * triangle (columns not smaller than the row), so the full matrix or its upper triangle can be given.
         * @return false if a block is not positive definite or larger than max_block_size; see error()
         */
        template <typename Index>
        bool initialize(std::int64_t n, const Index *row_ptr, const Index *colidx, const double *values);

        /// sol = inv(A) * rhs. rhs and sol must not overlap.
        void apply(const double *rhs, double *sol) const;

        std::int64_t size() const;
        std::int64_t n_blocks() const;
        std::int64_t max_block() const;
        /// @return the number of values stored (the lower triangles of all blocks)
        double stored_values() const;
        /// @return the bytes of the stored values
        double stored_bytes() const;
        const std::string &error() const;

    private:
        class Impl;
        std::unique_ptr<Impl> impl_;

        bool initialize_impl(std::int64_t n,
                             const std::vector<std::int64_t> &row_ptr,
                             const std::vector<std::int64_t> &colidx,
                             const double *values);
    };

    template <typename Index>
    bool DenseBlockInverse::initialize(std::int64_t n,
                                       const Index *row_ptr,
                                       const Index *colidx,
                                       const double *values) {
        std::vector<std::int64_t> rp(row_ptr, row_ptr + n + 1);
        std::vector<std::int64_t> ci(colidx, colidx + (n > 0 ? row_ptr[n] : 0));
        return initialize_impl(n, rp, ci, values);
    }

}  // namespace utopia

#endif  // UTOPIA_DENSE_BLOCK_INVERSE_HPP
