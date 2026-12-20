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
     * If the skeleton contains all dofs, this is a preconditioner for A (see MultigridMPRGP).
     *
     * The setup of the multigrid is expensive. With reuse (default) the hierarchy is kept for the next matrices, and it
     * is built again when the iterations grow too much (see report_iterations). An outdated hierarchy is still a
     * symmetric positive definite preconditioner, hence it has no effect on the solution.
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

        /**
         * pc_type:     gamg (default), hypre, or any other symmetric multigrid of petsc
         * reuse:       keep the hierarchy for the next matrices (default true)
         * max_growth:  the hierarchy is built again if a solve needs max_growth times the iterations of the first solve
         *              with this hierarchy (default 1.5)
         * finest_level: "full" (default) or "skeleton". With "full" one complete cycle is applied to the whole matrix.
         * With "skeleton" the finest level is replaced by a smoother for the skeleton block A_GG, which is added to the
         * correction of the coarser levels. Since the interior dofs are eliminated exactly, their smoothing is not
         * needed, and the matrix of the whole problem is never applied. smoother:    petsc type of the smoother for
         * A_GG, if finest_level is "skeleton" (default sor)
         */
        void read(Input &in) override;

        /**
         * @param matrix        the matrix of the whole problem
         * @param skeleton_matrix the block A_GG. Needed only if finest_level is "skeleton".
         * @param skeleton_dofs the skeleton dofs owned by this process (global indexing)
         * @param decoupled     flags for all dofs owned by this process. All the flagged dofs must be in the skeleton.
         * @param block_size    number of components per node
         */
        bool init(const PetscMatrix &matrix,
                  const PetscMatrix &skeleton_matrix,
                  const IndexSet &skeleton_dofs,
                  const std::vector<bool> &decoupled,
                  const int block_size);

        bool apply(const PetscVector &rhs, PetscVector &sol) override;

        /**
         * Displacements with (almost) no energy, e.g., the rigid body modes. GAMG builds its coarser levels from them.
         * Without them it uses only the constant vectors, which is a poor choice for elasticity. They are used the next
         * time that the hierarchy is built.
         */
        void set_near_null_space(const std::vector<std::shared_ptr<PetscVector>> &modes);

        /// To be called after each solve. It decides if the hierarchy has to be built again in the next call of init.
        void report_iterations(const SizeType iterations);

        /// Settings are copied, init has to be called again.
        SkeletonMultigrid *clone() const override;

        void copy_settings(const SkeletonMultigrid &other);

    private:
        class Impl;
        std::unique_ptr<Impl> impl_;
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_SKELETON_MULTIGRID_HPP
