#ifndef UTOPIA_PETSC_MULTIGRID_MPRGP_HPP
#define UTOPIA_PETSC_MULTIGRID_MPRGP_HPP

#include "utopia_MPRGP.hpp"
#include "utopia_petsc_SkeletonMultigrid.hpp"
#include "utopia_petsc_Types.hpp"

#include <memory>
#include <vector>

namespace utopia {

    /**
     * @brief MPRGP for the whole problem (no substructuring), where the conjugate gradient steps are preconditioned
     * with one cycle of algebraic multigrid. No factorization of the subdomains is needed.
     *
     * The dofs with bounds or boundary conditions are handled with the inverse of the diagonal. The multigrid hierarchy
     * does not depend on the active set.
     */
    class MultigridMPRGP final : public MPRGP<PetscMatrix, PetscVector> {
    public:
        using Super = utopia::MPRGP<PetscMatrix, PetscVector>;
        using Scalar = Traits<PetscVector>::Scalar;
        using SizeType = Traits<PetscVector>::SizeType;
        using IndexSet = Traits<PetscMatrix>::IndexSet;

        using Super::solve;
        using Super::update;

        void read(Input &in) override;
        void print_usage(std::ostream &os) const override;
        MultigridMPRGP *clone() const override;

        bool apply(const PetscVector &rhs, PetscVector &x) override;

        /// The modes (e.g., the rigid body modes) are represented exactly by the coarser levels of the multigrid
        void set_near_null_space(const std::vector<std::shared_ptr<PetscVector>> &modes) override;

    private:
        // Bounds with a larger absolute value are treated as if they were not there
        Scalar infinity_{1000};
        int block_size_{1};
        std::shared_ptr<SkeletonMultigrid> multigrid_{std::make_shared<SkeletonMultigrid>()};

        void init_multigrid();
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_MULTIGRID_MPRGP_HPP
