#ifndef UTOPIA_PETSC_SKELETON_COARSE_SPACE_HPP
#define UTOPIA_PETSC_SKELETON_COARSE_SPACE_HPP

#include "utopia_Input.hpp"
#include "utopia_Preconditioner.hpp"

#include "utopia_petsc_ForwardDeclarations.hpp"
#include "utopia_petsc_SchurComplement.hpp"
#include "utopia_petsc_Traits.hpp"

#include <memory>
#include <string>
#include <vector>

namespace utopia {

    /**
     * @brief Diagonal scaling plus a hierarchy of coarse spaces for the Schur complement S of the skeleton.
     *
     * The coarse functions are built from the near null space of the problem (e.g., the rigid body modes), restricted
     * to the skeleton:
     *  - blocks: for each block of the interior of a process, the modes on the skeleton dofs of this process that are
     *    connected to the block, weighted with a partition of unity. They are coupled within the process only, hence
     *    their coarse problem needs no communication.
     *  - groups: for each size a in groups (e.g., "1,72"), the modes on the skeleton of each group of a consecutive
     *    processes. The functions of a level are coupled within the groups of the next level, the last level is coupled
     *    over all processes. With "1,72" the modes of each process are coupled within groups of 72 processes (e.g., a
     *    socket), and the modes of each group of 72 processes are coupled over all processes.
     *
     * The coarse matrix of each level is its own block Z_l^T S Z_l of the Galerkin product, computed once per matrix
     * from S Z: each process forms its part from its rows, and the groups of the level sum them. With
     * Q = sum_l Z_l inv(A_l) Z_l^T and D = diag(A_GG) the preconditioner is
     *    additive:        P = inv(D) + Q
     *    multiplicative:  P = Q + (I - Q S) inv(D) (I - S Q)   (balancing form)
     * Both are symmetric positive definite. Each level with groups costs one allreduce in its groups per application
     * (two for multiplicative). The multiplicative form keeps S Z from the setup, so that its products with S need no
     * local solves.
     * Consecutive processes have to own neighboring parts of the domain (e.g., recursive bisection).
     */
    class SkeletonCoarseSpace final : public Preconditioner<PetscVector> {
    public:
        using Scalar = Traits<PetscVector>::Scalar;
        using SizeType = Traits<PetscVector>::SizeType;
        using IndexSet = Traits<PetscMatrix>::IndexSet;

        SkeletonCoarseSpace();
        ~SkeletonCoarseSpace() override;

        /**
         * block_modes: coarse functions for the blocks of each process (default true)
         * combination: additive (default) or multiplicative
         * groups:      the levels of groups of processes, separated by commas: a number of consecutive processes,
         *              socket (the processes on the cores of one NUMA node, which is a socket on Alps; needs the
         *              processes bound to cores) or node (the processes sharing memory). Each group has to lie within
         *              one group of the next level (default empty: no groups). With "1" the modes of each process are
         *              coupled over all processes, with "1,socket,node" within sockets, then sockets within nodes, then
         *              nodes over all processes.
         * verbose:     print the number of coarse functions and the time of the setup
         * exchange:    of the levels with groups, additive combination only. auto (default): within a node through
         *              shared memory (one barrier per application), otherwise an allgather of the entries of the
         *              coarse functions of each process, if they are fewer than twice the coarse problem; allgather:
         *              never shared memory; allreduce: sum of the whole right-hand side, every process solves the
         *              whole coarse problem
         *              nested: one exchange for all levels. Each process adds up (mode times residual) over its rows
         *              once, and the sums of a group follow from those of its processes or smaller groups. Within a
         *              node through shared memory, without barriers: a process works on the diagonal and the blocks
         *              until the sums of the others arrive. One process of each group, another one for each level,
         *              adds up the sums of its group, communicates with the other nodes and computes the coefficients
         *              of the group. The groups have to lie within a node, otherwise auto is used.
         * block_inverse: how the coarse problem of the blocks of a process is solved. none (default): Cholesky factor;
         *              double, single, half: the inverse in this precision, of which half is stored because it is
         *              symmetric. The solution of the problem does not depend on it, since only the preconditioner
         *              changes.
         * factor_processes: for nested, the number of processes of a node that factorize a coarse matrix coupled within
         *              the node together. They are on one socket as long as it has enough processes. 0 (default):
         *              depends on the size of the matrix, and never more than one socket has. The solution does not
         *              depend on it.
         * profile:     time each phase of each level in the application (restriction, waiting for the group, exchange,
         *              solve, prolongation), with an additional barrier per level with groups, except for
         *              nested (default false)
         * reuse:       keep the coarse functions and matrices of the last setup while the skeleton and its constrained
         *              dofs stay the same on all processes, and update only the diagonal (default false). For sequences
         *              of similar matrices (e.g., Newton or contact iterations). The solution does not depend on it:
         *              the preconditioner is symmetric positive definite for any coarse matrices, but the number of
         *              iterations may grow if the matrix changes much. Calling read again discards the last setup.
         */
        void read(Input &in) override;

        /**
         * @param matrix          the matrix of the whole problem
         * @param schur           the Schur complement of the skeleton
         * @param skeleton_dofs   the skeleton dofs owned by this process (global indexing)
         * @param is_skeleton     flags for all dofs owned by this process
         * @param is_constrained  flags for the dofs with boundary conditions or bounds, which get no coarse functions.
         *                        They must be in the skeleton.
         * @param partitions      block of each dof owned by this process (empty for one block)
         * @param modes           the near null space, with the layout of the matrix
         * @param inv_diag        the inverse of the diagonal of A_GG
         */
        bool init(const PetscMatrix &matrix,
                  const SchurComplement<PetscMatrix> &schur,
                  const IndexSet &skeleton_dofs,
                  const std::vector<bool> &is_skeleton,
                  const std::vector<bool> &is_constrained,
                  const std::vector<int> &partitions,
                  const std::vector<std::shared_ptr<PetscVector>> &modes,
                  const std::shared_ptr<PetscVector> &inv_diag);

        bool apply(const PetscVector &rhs, PetscVector &sol) override;

        /// Number of times init computed the coarse spaces instead of reusing them
        int num_setups() const;

        /// The diagonal part of the last init, its layout is that of the skeleton
        std::shared_ptr<const PetscVector> inverse_diagonal() const;

        /// Settings are copied, init has to be called again.
        SkeletonCoarseSpace *clone() const override;

    private:
        class Impl;
        std::unique_ptr<Impl> impl_;
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_SKELETON_COARSE_SPACE_HPP
