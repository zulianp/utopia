#ifndef UTOPIA_PETSC_SCHUR_COMPLEMENT_HPP
#define UTOPIA_PETSC_SCHUR_COMPLEMENT_HPP

#include "utopia_Operator.hpp"
#include "utopia_petsc_ForwardDeclarations.hpp"

#include "utopia_Input.hpp"
#include "utopia_LinearSolver.hpp"
#include "utopia_petsc_Communicator.hpp"
#include "utopia_petsc_Traits.hpp"

#include <memory>

namespace utopia {

    template <class Matrix>
    class SchurComplement {};

    template <>
    class SchurComplement<PetscMatrix> : public Operator<PetscVector>, public Configurable {
    public:
        using IndexSet = typename Traits<PetscMatrix>::IndexSet;
        using IndexArray = typename Traits<PetscMatrix>::IndexArray;
        using Communicator = typename Traits<PetscMatrix>::Communicator;
        using SizeType = typename Traits<PetscMatrix>::SizeType;
        using Scalar = typename Traits<PetscMatrix>::Scalar;

        bool apply(const PetscVector &x, PetscVector &y) const override;

        bool apply_righthand_side(const PetscVector &rhs, PetscVector &out_eliminated, PetscVector &out_restricted);
        bool initialize_from_selection(const PetscMatrix &matrix, const IndexArray &eliminated_dofs);
        bool finalize(const PetscVector &rhs, const PetscVector &x_restricted, PetscVector &x);

        // Vector eliminated_rhs is changed inside!
        bool finalize_from_eliminated_rhs(PetscVector &eliminated_rhs, const PetscVector &x_restricted, PetscVector &x);

        void select(const PetscVector &x, PetscVector &x_free) const;
        std::shared_ptr<PetscMatrix> reduced_matrix() const;

        /**
         * @brief Galerkin product Z^T S Z, e.g., for a coarse space of the skeleton.
         *
         * Z has the rows of the skeleton (the layout of reduced_matrix()) and one column per coarse function. It is
         * computed as Z^T A_GG Z - W^T inv(A_II) W with W = A_IG Z. Each process solves with its interior block once
         * for each column of W that is nonzero on its interior. The solves use the solver of A_II, hence the product
         * has the same precision as the operator.
         *
         * If S_Z is given, it gets the product S Z = A_GG Z - A_GI inv(A_II) W, and the coarse matrix is Z^T (S Z).
         */
        bool galerkin(const PetscMatrix &Z, PetscMatrix &coarse, PetscMatrix *S_Z = nullptr) const;

        /**
         * @brief The product S Z = A_GG Z - A_GI inv(A_II) A_IG Z alone, with the same local solves as galerkin. Its rows
         * are those of the skeleton owned by this process, so that each process can form Z^T S Z for selected columns
         * from its own rows, without the products of PETSc that gather the rows of columns spread over many processes.
         */
        bool multiply(const PetscMatrix &Z, PetscMatrix &S_Z) const;

        void set_solver(const std::shared_ptr<LinearSolver<PetscMatrix, PetscVector>> &solver);

        /**
         * solver_package, type, precision, factorization, max_block_size: of the local solver for A_II
         * verbose: describe the local problems
         * profile: time the phases of apply: for each of the products with A_IG, A_GG and A_GI the waiting for the other
         *          processes, the exchange of the ghost values and the local product, and the local solve in between.
         *          The waiting is measured with an additional barrier before each product. Also prints the size of the
         *          blocks for each matrix (default false)
         * shared_exchange: A_IG and A_GG multiply the same vector and need the same ghost values. Exchange them once, and
         *          compute the products with the own values in the meantime. With false, each product has its own exchange.
         *          The result is the same (default true)
         */
        void read(Input &in) override;

        Size size() const override;
        Size local_size() const override;
        Communicator &comm() override;
        const Communicator &comm() const override;

        ~SchurComplement();
        SchurComplement();

        class Impl;
        std::unique_ptr<Impl> impl_;

        bool products(const PetscMatrix &Z, PetscMatrix *coarse, PetscMatrix *S_Z) const;
    };
}  // namespace utopia

#endif  // UTOPIA_PETSC_SCHUR_COMPLEMENT_HPP
