#ifndef UTOPIA_PETSC_BLOCK_INVERSE_SOLVER_HPP
#define UTOPIA_PETSC_BLOCK_INVERSE_SOLVER_HPP

#include "utopia_LinearSolver.hpp"

#include "utopia_petsc_ForwardDeclarations.hpp"
#include "utopia_petsc_Traits.hpp"

#include <memory>
#include <string>

namespace utopia {

    class DenseBlockInverse;

    /**
     * @brief Sequential solver for block diagonal symmetric positive definite matrices, with explicit inverses of
     * the blocks stored in half, single or double precision (see DenseBlockInverse).
     *
     * Meant for the subdomains of the Schur complement: once the skeleton is removed, the blocks are decoupled and
     * small (see target_block_size of the BDDOperator), so that each solve is one dense product per block.
     *
     * Options:
     * - precision:      half, single or double (default)
     * - max_block_size: blocks with more rows are refused (default 2000)
     */
    class BlockInverseSolver final : public LinearSolver<PetscMatrix, PetscVector> {
    public:
        BlockInverseSolver();
        ~BlockInverseSolver() override;

        /// @return true if the compiler supports half precision
        static bool is_half_precision_available();

        void read(Input &in) override;
        void update(const std::shared_ptr<const PetscMatrix> &op) override;
        bool apply(const PetscVector &rhs, PetscVector &sol) override;
        BlockInverseSolver *clone() const override;

        void set_precision(const std::string &precision);
        void set_max_block_size(const PetscInt max_block_size);

        PetscInt n_blocks() const;
        PetscInt max_block() const;
        /// @return the bytes of the stored inverses
        double stored_bytes() const;

    private:
        std::unique_ptr<DenseBlockInverse> impl_;
        std::string precision_{"double"};
        PetscInt max_block_size_{2000};
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_BLOCK_INVERSE_SOLVER_HPP
