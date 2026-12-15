#include "utopia_petsc_SkeletonMultigrid.hpp"

#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"

#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Vector.hpp"

#include <petscpc.h>

namespace utopia {

    class SkeletonMultigrid::Impl {
    public:
        std::string pc_type{PCGAMG};

        Mat mat{nullptr};
        PC pc{nullptr};
        Vec rhs{nullptr}, sol{nullptr};

        // Local indices of the skeleton dofs
        std::vector<PetscInt> skeleton;

        // Local indices with respect to the skeleton and corresponding inverse of the diagonal
        std::vector<PetscInt> decoupled;
        std::vector<PetscScalar> decoupled_inv_diag;

        ~Impl() { destroy(); }

        void destroy() {
            PCDestroy(&pc);
            VecDestroy(&rhs);
            VecDestroy(&sol);
            MatDestroy(&mat);
        }

        static void check(const PetscErrorCode ierr) {
            if (ierr != 0) {
                Utopia::Abort("SkeletonMultigrid: petsc error!");
            }
        }
    };

    SkeletonMultigrid::SkeletonMultigrid() : impl_(utopia::make_unique<Impl>()) {}
    SkeletonMultigrid::~SkeletonMultigrid() = default;

    void SkeletonMultigrid::read(Input &in) { in.get("pc_type", impl_->pc_type); }

    SkeletonMultigrid *SkeletonMultigrid::clone() const {
        auto ret = utopia::make_unique<SkeletonMultigrid>();
        ret->impl_->pc_type = impl_->pc_type;
        return ret.release();
    }

    bool SkeletonMultigrid::init(const PetscMatrix &matrix,
                                 const IndexSet &skeleton_dofs,
                                 const std::vector<bool> &decoupled,
                                 const int block_size) {
        UTOPIA_TRACE_SCOPE("SkeletonMultigrid::init");

        auto &impl = *impl_;
        impl.destroy();

        const PetscInt offset = matrix.row_range().begin();
        const PetscInt n_skeleton = skeleton_dofs.size();

        Impl::check(MatDuplicate(matrix.raw_type(), MAT_COPY_VALUES, &impl.mat));
        Impl::check(MatCreateVecs(impl.mat, &impl.sol, &impl.rhs));
        Impl::check(MatGetDiagonal(impl.mat, impl.rhs));

        impl.skeleton.resize(n_skeleton);
        impl.decoupled.clear();
        impl.decoupled_inv_diag.clear();

        std::vector<PetscInt> removed_dofs;

        const PetscScalar *diag = nullptr;
        Impl::check(VecGetArrayRead(impl.rhs, &diag));

        for (PetscInt i = 0; i < n_skeleton; ++i) {
            const PetscInt local_dof = skeleton_dofs[i] - offset;
            impl.skeleton[i] = local_dof;

            if (decoupled[local_dof]) {
                removed_dofs.push_back(skeleton_dofs[i]);
                impl.decoupled.push_back(i);
                impl.decoupled_inv_diag.push_back(1. / diag[local_dof]);
            }
        }

        Impl::check(VecRestoreArrayRead(impl.rhs, &diag));

        // Keep the symmetry of the matrix, which might have been destroyed by imposing the boundary conditions
        Impl::check(MatZeroRowsColumns(impl.mat, removed_dofs.size(), removed_dofs.data(), 1., nullptr, nullptr));
        Impl::check(MatSetOption(impl.mat, MAT_SPD, PETSC_TRUE));

        if (block_size > 1) {
            Impl::check(MatSetBlockSize(impl.mat, block_size));
        }

        Impl::check(PCCreate(PetscObjectComm(reinterpret_cast<PetscObject>(impl.mat)), &impl.pc));
        Impl::check(PCSetOptionsPrefix(impl.pc, "skeleton_mg_"));
        Impl::check(PCSetType(impl.pc, impl.pc_type.c_str()));
        Impl::check(PCSetOperators(impl.pc, impl.mat, impl.mat));
        Impl::check(PCSetFromOptions(impl.pc));
        Impl::check(PCSetUp(impl.pc));
        return true;
    }

    bool SkeletonMultigrid::apply(const PetscVector &rhs, PetscVector &sol) {
        UTOPIA_TRACE_SCOPE("SkeletonMultigrid::apply");

        auto &impl = *impl_;

        if (!impl.pc) {
            Utopia::Abort("SkeletonMultigrid::apply: init has to be called first!");
        }

        if (sol.empty()) {
            sol.zeros(layout(rhs));
        }

        const PetscInt n_skeleton = impl.skeleton.size();
        const PetscInt n_decoupled = impl.decoupled.size();

        const PetscScalar *in = nullptr;
        PetscScalar *out = nullptr;

        // Extend by zero
        Impl::check(VecSet(impl.rhs, 0.));
        Impl::check(VecGetArrayRead(rhs.raw_type(), &in));
        Impl::check(VecGetArray(impl.rhs, &out));

        for (PetscInt i = 0; i < n_skeleton; ++i) {
            out[impl.skeleton[i]] = in[i];
        }

        Impl::check(VecRestoreArray(impl.rhs, &out));
        Impl::check(VecRestoreArrayRead(rhs.raw_type(), &in));

        Impl::check(PCApply(impl.pc, impl.rhs, impl.sol));

        // Restrict to the skeleton
        Impl::check(VecGetArrayRead(impl.sol, &in));
        Impl::check(VecGetArray(sol.raw_type(), &out));

        for (PetscInt i = 0; i < n_skeleton; ++i) {
            out[i] = in[impl.skeleton[i]];
        }

        // The multigrid acts as the identity on the decoupled dofs
        for (PetscInt i = 0; i < n_decoupled; ++i) {
            out[impl.decoupled[i]] *= impl.decoupled_inv_diag[i];
        }

        Impl::check(VecRestoreArray(sol.raw_type(), &out));
        Impl::check(VecRestoreArrayRead(impl.sol, &in));
        return true;
    }

}  // namespace utopia
