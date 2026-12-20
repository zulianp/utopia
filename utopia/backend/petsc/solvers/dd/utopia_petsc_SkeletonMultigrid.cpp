#include "utopia_petsc_SkeletonMultigrid.hpp"

#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"

#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Vector.hpp"

#include <petscksp.h>
#include <petscpc.h>

namespace utopia {

    class SkeletonMultigrid::Impl {
    public:
        std::string pc_type{PCGAMG};
        bool reuse{true};
        Scalar max_growth{1.5};

        bool is_outdated{false};
        SizeType reference_iterations{-1};

        std::vector<std::shared_ptr<PetscVector>> near_null_space;

        // Dofs that are not part of the hierarchy
        std::vector<bool> is_removed;

        bool skeleton_only{false};
        std::string smoother_type{PCSOR};

        Mat mat{nullptr};
        PC pc{nullptr};
        PC smoother{nullptr};
        Vec smoother_rhs{nullptr};
        Vec rhs{nullptr}, sol{nullptr};

        // Local indices of the skeleton dofs
        std::vector<PetscInt> skeleton;

        // Local indices with respect to the skeleton and corresponding inverse of the diagonal
        std::vector<PetscInt> decoupled;
        std::vector<PetscScalar> decoupled_inv_diag;

        ~Impl() { destroy(); }

        void destroy() {
            destroy_smoother();
            destroy_level_vectors();
            PCDestroy(&pc);
            VecDestroy(&rhs);
            VecDestroy(&sol);
            MatDestroy(&mat);
        }

        void destroy_smoother() {
            PCDestroy(&smoother);
            VecDestroy(&smoother_rhs);
        }

        // Vectors for the coarser levels
        std::vector<Vec> level_rhs, level_sol, level_res;

        void destroy_level_vectors() {
            for (auto *vectors : {&level_rhs, &level_sol, &level_res}) {
                for (auto &v : *vectors) {
                    VecDestroy(&v);
                }
                vectors->clear();
            }
        }

        void create_level_vectors() {
            PetscInt n_levels = 0;
            check(PCMGGetLevels(pc, &n_levels));

            if (n_levels < 2) {
                Utopia::Abort("SkeletonMultigrid: finest_level \"skeleton\" needs at least two levels!");
            }

            level_rhs.resize(n_levels - 1);
            level_sol.resize(n_levels - 1);
            level_res.resize(n_levels - 1);

            for (PetscInt l = 0; l < n_levels - 1; ++l) {
                KSP ksp;
                Mat A;
                check(PCMGGetSmoother(pc, l, &ksp));
                check(KSPGetOperators(ksp, &A, nullptr));
                check(MatCreateVecs(A, &level_sol[l], &level_rhs[l]));
                check(VecDuplicate(level_rhs[l], &level_res[l]));
            }
        }

        void init_smoother(Mat skeleton_mat) {
            destroy_smoother();
            check(PCCreate(PetscObjectComm(reinterpret_cast<PetscObject>(skeleton_mat)), &smoother));
            check(PCSetOptionsPrefix(smoother, "skeleton_smoother_"));
            check(PCSetType(smoother, smoother_type.c_str()));
            check(PCSetOperators(smoother, skeleton_mat, skeleton_mat));
            check(PCSetFromOptions(smoother));
            check(PCSetUp(smoother));
            check(MatCreateVecs(skeleton_mat, nullptr, &smoother_rhs));
        }

        // Symmetric V-cycle from the given level (0 is the coarsest) for level_rhs. The result is in level_sol.
        void cycle(const PetscInt level) {
            KSP ksp;
            check(PCMGGetSmoother(pc, level, &ksp));

            Vec b = level_rhs[level], x = level_sol[level];

            check(KSPSetInitialGuessNonzero(ksp, PETSC_FALSE));
            check(KSPSolve(ksp, b, x));

            if (level == 0) return;

            Mat A, P;
            Vec r = level_res[level];
            check(KSPGetOperators(ksp, &A, nullptr));
            check(PCMGGetInterpolation(pc, level, &P));

            check(MatMult(A, x, r));
            check(VecAYPX(r, -1., b));
            check(MatMultTranspose(P, r, level_rhs[level - 1]));
            cycle(level - 1);
            check(MatMultAdd(P, level_sol[level - 1], x, x));

            check(KSPSetInitialGuessNonzero(ksp, PETSC_TRUE));
            check(KSPSolve(ksp, b, x));
        }

        // Uses rhs as input and sol as output
        void coarse_correction() {
            const PetscInt finest = level_rhs.size();

            Mat P;
            check(PCMGGetInterpolation(pc, finest, &P));
            check(MatMultTranspose(P, rhs, level_rhs[finest - 1]));
            cycle(finest - 1);
            check(MatMult(P, level_sol[finest - 1], sol));
        }

        bool can_reuse(const PetscMatrix &matrix) const {
            int ret = reuse && pc && !is_outdated && SizeType(is_removed.size()) == matrix.local_rows();
            return matrix.comm().min(ret);
        }

        // The modes without the removed dofs, orthonormalized as required by petsc
        void attach_near_null_space(const std::vector<PetscInt> &removed_dofs) {
            if (near_null_space.empty()) return;

            std::vector<Vec> basis;
            for (auto &mode : near_null_space) {
                Vec v;
                check(VecDuplicate(rhs, &v));
                check(VecCopy(mode->raw_type(), v));

                std::vector<PetscScalar> zeros(removed_dofs.size(), 0.);
                check(VecSetValues(v, removed_dofs.size(), removed_dofs.data(), zeros.data(), INSERT_VALUES));
                check(VecAssemblyBegin(v));
                check(VecAssemblyEnd(v));

                PetscReal norm_before = 0., norm_after = 0.;
                check(VecNorm(v, NORM_2, &norm_before));

                // Twice, for the orthogonality in floating-point arithmetic
                for (int pass = 0; pass < 2; ++pass) {
                    for (auto &b : basis) {
                        PetscScalar dot = 0.;
                        check(VecDot(v, b, &dot));
                        check(VecAXPY(v, -dot, b));
                    }
                }

                check(VecNorm(v, NORM_2, &norm_after));
                if (norm_after > 1e-8 * norm_before) {
                    check(VecScale(v, 1. / norm_after));
                    basis.push_back(v);
                } else {
                    check(VecDestroy(&v));
                }
            }

            MatNullSpace null_space;
            check(MatNullSpaceCreate(PetscObjectComm(reinterpret_cast<PetscObject>(mat)),
                                     PETSC_FALSE,
                                     basis.size(),
                                     basis.data(),
                                     &null_space));
            check(MatSetNearNullSpace(mat, null_space));
            check(MatNullSpaceDestroy(&null_space));

            for (auto &b : basis) {
                check(VecDestroy(&b));
            }
        }

        void build(const PetscMatrix &matrix, const std::vector<PetscInt> &removed_dofs, const int block_size) {
            UTOPIA_TRACE_SCOPE("SkeletonMultigrid::build");

            destroy();

            check(MatDuplicate(matrix.raw_type(), MAT_COPY_VALUES, &mat));
            check(MatCreateVecs(mat, &sol, &rhs));

            // Keep the symmetry of the matrix, which might have been destroyed by imposing the boundary conditions
            check(MatZeroRowsColumns(mat, removed_dofs.size(), removed_dofs.data(), 1., nullptr, nullptr));
            check(MatSetOption(mat, MAT_SPD, PETSC_TRUE));

            if (block_size > 1) {
                check(MatSetBlockSize(mat, block_size));
            }

            attach_near_null_space(removed_dofs);

            check(PCCreate(PetscObjectComm(reinterpret_cast<PetscObject>(mat)), &pc));
            check(PCSetOptionsPrefix(pc, "skeleton_mg_"));
            check(PCSetType(pc, pc_type.c_str()));
            check(PCSetOperators(pc, mat, mat));

            // The zeroed entries are still stored in the matrix. With the default (negative) threshold they would
            // aggregate the removed dofs with their neighbors. Ignored if it is not GAMG.
            PetscReal threshold = 0.;
            check(PCGAMGSetThreshold(pc, &threshold, 1));

            check(PCSetFromOptions(pc));
            check(PCSetUp(pc));

            if (skeleton_only) {
                create_level_vectors();
            }

            is_outdated = false;
            reference_iterations = -1;
        }

        static void check(const PetscErrorCode ierr) {
            if (ierr != 0) {
                Utopia::Abort("SkeletonMultigrid: petsc error!");
            }
        }
    };

    SkeletonMultigrid::SkeletonMultigrid() : impl_(utopia::make_unique<Impl>()) {}
    SkeletonMultigrid::~SkeletonMultigrid() = default;

    void SkeletonMultigrid::read(Input &in) {
        in.get("pc_type", impl_->pc_type);
        in.get("reuse", impl_->reuse);
        in.get("max_growth", impl_->max_growth);
        in.get("smoother", impl_->smoother_type);

        std::string finest_level = impl_->skeleton_only ? "skeleton" : "full";
        in.get("finest_level", finest_level);
        impl_->skeleton_only = finest_level == "skeleton";

        if (!impl_->skeleton_only && finest_level != "full") {
            Utopia::Abort("SkeletonMultigrid: finest_level has to be full or skeleton!");
        }
    }

    void SkeletonMultigrid::set_near_null_space(const std::vector<std::shared_ptr<PetscVector>> &modes) {
        impl_->near_null_space = modes;
    }

    void SkeletonMultigrid::report_iterations(const SizeType iterations) {
        auto &impl = *impl_;

        if (impl.reference_iterations < 0) {
            impl.reference_iterations = iterations;
        } else if (iterations > impl.max_growth * impl.reference_iterations) {
            impl.is_outdated = true;
        }
    }

    SkeletonMultigrid *SkeletonMultigrid::clone() const {
        auto ret = utopia::make_unique<SkeletonMultigrid>();
        ret->copy_settings(*this);
        return ret.release();
    }

    void SkeletonMultigrid::copy_settings(const SkeletonMultigrid &other) {
        impl_->pc_type = other.impl_->pc_type;
        impl_->reuse = other.impl_->reuse;
        impl_->max_growth = other.impl_->max_growth;
        impl_->skeleton_only = other.impl_->skeleton_only;
        impl_->smoother_type = other.impl_->smoother_type;
    }

    bool SkeletonMultigrid::init(const PetscMatrix &matrix,
                                 const PetscMatrix &skeleton_matrix,
                                 const IndexSet &skeleton_dofs,
                                 const std::vector<bool> &decoupled,
                                 const int block_size) {
        UTOPIA_TRACE_SCOPE("SkeletonMultigrid::init");

        auto &impl = *impl_;

        const PetscInt offset = matrix.row_range().begin();
        const PetscInt n_skeleton = skeleton_dofs.size();

        const bool reuse = impl.can_reuse(matrix);

        if (!reuse) {
            std::vector<PetscInt> removed_dofs;
            for (auto dof : skeleton_dofs) {
                if (decoupled[dof - offset]) removed_dofs.push_back(dof);
            }

            impl.build(matrix, removed_dofs, block_size);
            impl.is_removed = decoupled;
        }

        impl.skeleton.resize(n_skeleton);
        impl.decoupled.clear();
        impl.decoupled_inv_diag.clear();

        Impl::check(MatGetDiagonal(matrix.raw_type(), impl.rhs));

        const PetscScalar *diag = nullptr;
        Impl::check(VecGetArrayRead(impl.rhs, &diag));

        for (PetscInt i = 0; i < n_skeleton; ++i) {
            const PetscInt local_dof = skeleton_dofs[i] - offset;
            impl.skeleton[i] = local_dof;

            // Also the dofs that were decoupled when the hierarchy was built
            if (decoupled[local_dof] || impl.is_removed[local_dof]) {
                impl.decoupled.push_back(i);
                impl.decoupled_inv_diag.push_back(1. / diag[local_dof]);
            }
        }

        Impl::check(VecRestoreArrayRead(impl.rhs, &diag));

        if (impl.skeleton_only) {
            impl.init_smoother(skeleton_matrix.raw_type());
        }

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

        // The decoupled dofs must not interact with the others, whatever the multigrid does with them
        for (PetscInt i = 0; i < n_decoupled; ++i) {
            out[impl.skeleton[impl.decoupled[i]]] = 0.;
        }

        Impl::check(VecRestoreArray(impl.rhs, &out));
        Impl::check(VecRestoreArrayRead(rhs.raw_type(), &in));

        if (impl.skeleton_only) {
            impl.coarse_correction();

            // The same for the smoother
            Impl::check(VecCopy(rhs.raw_type(), impl.smoother_rhs));
            Impl::check(VecGetArray(impl.smoother_rhs, &out));
            for (PetscInt i = 0; i < n_decoupled; ++i) {
                out[impl.decoupled[i]] = 0.;
            }
            Impl::check(VecRestoreArray(impl.smoother_rhs, &out));
            Impl::check(PCApply(impl.smoother, impl.smoother_rhs, sol.raw_type()));
        } else {
            Impl::check(VecSet(sol.raw_type(), 0.));
            Impl::check(PCApply(impl.pc, impl.rhs, impl.sol));
        }

        // Restrict to the skeleton
        const PetscScalar *residual = nullptr;
        Impl::check(VecGetArrayRead(rhs.raw_type(), &residual));
        Impl::check(VecGetArrayRead(impl.sol, &in));
        Impl::check(VecGetArray(sol.raw_type(), &out));

        for (PetscInt i = 0; i < n_skeleton; ++i) {
            out[i] += in[impl.skeleton[i]];
        }

        for (PetscInt i = 0; i < n_decoupled; ++i) {
            out[impl.decoupled[i]] = residual[impl.decoupled[i]] * impl.decoupled_inv_diag[i];
        }

        Impl::check(VecRestoreArray(sol.raw_type(), &out));
        Impl::check(VecRestoreArrayRead(impl.sol, &in));
        Impl::check(VecRestoreArrayRead(rhs.raw_type(), &residual));
        return true;
    }

}  // namespace utopia
