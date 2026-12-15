#ifndef UTOPIA_PETSC_SKELETON_MULTIGRID_HPP
#define UTOPIA_PETSC_SKELETON_MULTIGRID_HPP

#include "utopia_Input.hpp"
#include "utopia_Preconditioner.hpp"

#include "utopia_petsc_ForwardDeclarations.hpp"
#include "utopia_petsc_Traits.hpp"

#include <memory>
#include <string>
#include <vector>

namespace utopia {

    /**
     * @brief Preconditioner for the Schur complement S = A_GG - A_GI inv(A_II) A_IG based on algebraic multigrid for A.
     *
     * The inverse of S is the skeleton block of inv(A), i.e., inv(S) = R inv(A) R^T, where R selects the skeleton dofs.
     * Here, inv(A) is replaced by one cycle of algebraic multigrid for the whole matrix. The quality of the
     * preconditioner is the one of the multigrid method, hence it does not degrade with the number of subdomains.
     *
     * The decoupled dofs (e.g., the ones with bounds or boundary conditions) are removed from the multigrid hierarchy
     * and handled with the inverse of the diagonal. With a symmetric cycle the preconditioner is symmetric positive
     * definite, also when it is restricted to a face of the feasible set.
     *
     * The petsc options of the multigrid have the prefix "skeleton_mg_", e.g., -skeleton_mg_pc_gamg_threshold.
     */
    class SkeletonMultigrid final : public Preconditioner<PetscVector> {
    public:
        using Scalar = Traits<PetscVector>::Scalar;
        using SizeType = Traits<PetscVector>::SizeType;
        using IndexSet = Traits<PetscMatrix>::IndexSet;

        SkeletonMultigrid();
        ~SkeletonMultigrid() override;

        /// pc_type: gamg (default), hypre, or any other symmetric multigrid of petsc
        void read(Input &in) override;

        /**
         * @param matrix        the matrix of the whole problem
         * @param skeleton_dofs the skeleton dofs owned by this process (global indexing)
         * @param decoupled     flags for all dofs owned by this process. All the flagged dofs must be in the skeleton.
         * @param block_size    number of components per node
         */
        bool init(const PetscMatrix &matrix,
                  const IndexSet &skeleton_dofs,
                  const std::vector<bool> &decoupled,
                  const int block_size);

        bool apply(const PetscVector &rhs, PetscVector &sol) override;

        /// Settings are copied, init has to be called again.
        SkeletonMultigrid *clone() const override;

    private:
        class Impl;
        std::unique_ptr<Impl> impl_;
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_SKELETON_MULTIGRID_HPP
