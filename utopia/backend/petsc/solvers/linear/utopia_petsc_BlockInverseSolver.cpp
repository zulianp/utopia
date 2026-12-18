#include "utopia_petsc_BlockInverseSolver.hpp"

#include "utopia_DenseBlockInverse.hpp"

#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"

#include "utopia_petsc_CrsView.hpp"
#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Vector.hpp"

namespace utopia {

    BlockInverseSolver::BlockInverseSolver() : impl_(utopia::make_unique<DenseBlockInverse>()) {}
    BlockInverseSolver::~BlockInverseSolver() = default;

    bool BlockInverseSolver::is_half_precision_available() { return DenseBlockInverse::is_half_available(); }

    void BlockInverseSolver::read(Input &in) {
        LinearSolver<PetscMatrix, PetscVector>::read(in);

        std::string precision;
        in.get("precision", precision);
        if (!precision.empty()) set_precision(precision);

        PetscInt max_block_size = max_block_size_;
        in.get("max_block_size", max_block_size);
        set_max_block_size(max_block_size);
    }

    void BlockInverseSolver::set_precision(const std::string &precision) {
        if (precision != "half" && precision != "single" && precision != "double") {
            Utopia::Abort("BlockInverseSolver: precision has to be half, single or double, not " + precision);
        }

        if (precision == "half" && !is_half_precision_available()) {
            Utopia::Abort("BlockInverseSolver: the compiler does not support half precision (_Float16)");
        }

        precision_ = precision;
    }

    void BlockInverseSolver::set_max_block_size(const PetscInt max_block_size) { max_block_size_ = max_block_size; }

    void BlockInverseSolver::update(const std::shared_ptr<const PetscMatrix> &op) {
        UTOPIA_TRACE_SCOPE("BlockInverseSolver::update");

        if (op->comm().size() != 1) {
            Utopia::Abort("BlockInverseSolver works only with sequential matrices!");
        }

        LinearSolver<PetscMatrix, PetscVector>::update(op);

        impl_->set_precision(DenseBlockInverse::precision_from_string(precision_));
        impl_->set_max_block_size(max_block_size_);

        const PetscInt n = op->rows();
        bool ok = true;

        if (n == 0) {
            const PetscInt empty_row_ptr[1] = {0};
            ok = impl_->initialize(0, empty_row_ptr, empty_row_ptr, nullptr);
        } else {
            auto view = crs_view(*op);
            auto row_ptr = view.row_ptr();
            auto colidx = view.colidx();
            auto values = static_cast<const PetscCrsView &>(view).values();
            ok = impl_->initialize(n, &row_ptr[0], &colidx[0], &values[0]);
        }

        if (!ok) {
            Utopia::Abort("BlockInverseSolver: " + impl_->error());
        }
    }

    bool BlockInverseSolver::apply(const PetscVector &rhs, PetscVector &sol) {
        UTOPIA_TRACE_SCOPE("BlockInverseSolver::apply");

        if (empty(sol)) {
            sol.zeros(layout(rhs));
        }

        const PetscScalar *rhs_array = nullptr;
        PetscScalar *sol_array = nullptr;

        VecGetArrayRead(rhs.raw_type(), &rhs_array);
        VecGetArrayWrite(sol.raw_type(), &sol_array);

        impl_->apply(rhs_array, sol_array);

        VecRestoreArrayWrite(sol.raw_type(), &sol_array);
        VecRestoreArrayRead(rhs.raw_type(), &rhs_array);
        return true;
    }

    BlockInverseSolver *BlockInverseSolver::clone() const {
        auto ret = utopia::make_unique<BlockInverseSolver>();
        ret->precision_ = precision_;
        ret->max_block_size_ = max_block_size_;
        return ret.release();
    }

    PetscInt BlockInverseSolver::n_blocks() const { return impl_->n_blocks(); }
    PetscInt BlockInverseSolver::max_block() const { return impl_->max_block(); }
    double BlockInverseSolver::stored_bytes() const { return impl_->stored_bytes(); }

}  // namespace utopia
