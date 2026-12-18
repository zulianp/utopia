#ifndef UTOPIA_PETSC_CHOLMOD_SOLVER_HPP
#define UTOPIA_PETSC_CHOLMOD_SOLVER_HPP

#include "utopia_LinearSolver.hpp"

#include "utopia_petsc_ForwardDeclarations.hpp"
#include "utopia_petsc_Traits.hpp"

#include <memory>
#include <string>

namespace utopia {

    /**
     * @brief Sequential sparse Cholesky factorization with CHOLMOD, in double or single precision.
     *
     * With respect to the petsc interface to CHOLMOD, the factor can be computed and stored in single precision, while
     * matrix and vectors are in double precision. This halves the memory traffic of the triangular solves. The result
     * is the inverse of a slightly perturbed matrix, hence it should be used where an outer iteration computes the
     * residual in double precision, e.g., for the subdomains of the Schur complement within a Newton method.
     *
     * Only one triangle of the matrix is used. The matrix has to be symmetric positive definite.
     *
     * Options:
     * - precision:     double (default) or single (requires CHOLMOD 5.1)
     * - factorization: auto (default, chosen by CHOLMOD depending on the fill-in), simplicial, or supernodal
     */
    class CholmodSolver final : public LinearSolver<PetscMatrix, PetscVector> {
    public:
        CholmodSolver();
        ~CholmodSolver() override;

        /// @return true if utopia is compiled with CHOLMOD
        static bool is_available();

        /// @return true if CHOLMOD supports the single precision factorization
        static bool is_single_precision_available();

        void read(Input &in) override;
        void update(const std::shared_ptr<const PetscMatrix> &op) override;
        bool apply(const PetscVector &rhs, PetscVector &sol) override;
        CholmodSolver *clone() const override;

        void set_precision(const std::string &precision);
        void set_factorization(const std::string &factorization);

        /// @return the number of entries in the factor
        double factor_nnz() const;
        bool is_supernodal() const;

    private:
        class Impl;
        std::unique_ptr<Impl> impl_;
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_CHOLMOD_SOLVER_HPP
