#include "utopia_petsc_MultigridMPRGP.hpp"

#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"

#include "utopia_petsc_Matrix_impl.hpp"
#include "utopia_petsc_Vector_impl.hpp"

#include "utopia_DeviceView.hpp"

#include <numeric>

namespace utopia {

    void MultigridMPRGP::read(Input &in) {
        Super::read(in);
        in.get("infinity", infinity_);
        in.get("block_size", block_size_);
        in.get("multigrid", *multigrid_);
    }

    void MultigridMPRGP::print_usage(std::ostream &os) const {
        Super::print_usage(os);
        this->print_param_usage(
            os, "infinity", "double", "Larger bounds are treated as if they were not there.", "1000");
        this->print_param_usage(os, "block_size", "int", "Number of components per node.", "1");
        this->print_param_usage(os, "multigrid", "SkeletonMultigrid", "Options of the multigrid.", "-");
    }

    MultigridMPRGP *MultigridMPRGP::clone() const {
        auto ret = utopia::make_unique<MultigridMPRGP>();
        static_cast<Super &>(*ret) = *this;
        ret->set_face_preconditioner(nullptr);

        ret->infinity_ = infinity_;
        ret->block_size_ = block_size_;
        ret->multigrid_->copy_settings(*multigrid_);
        return ret.release();
    }

    bool MultigridMPRGP::apply(const PetscVector &rhs, PetscVector &x) {
        init_multigrid();
        this->set_face_preconditioner(multigrid_);

        const bool ok = Super::apply(rhs, x);
        multigrid_->report_iterations(this->solution_status().iterates);
        return ok;
    }

    void MultigridMPRGP::set_near_null_space(const std::vector<std::shared_ptr<PetscVector>> &modes) {
        multigrid_->set_near_null_space(modes);
    }

    void MultigridMPRGP::init_multigrid() {
        UTOPIA_TRACE_SCOPE("MultigridMPRGP::init_multigrid");

        auto &&A = *this->get_operator();
        const SizeType n_local = A.local_rows();

        std::vector<bool> decoupled(n_local, false);

        {
            auto n_off_diag = const_local_view_device(this->n_off_diag());
            for (SizeType i = 0; i < n_local; ++i) {
                decoupled[i] = n_off_diag.get(i) == 0.;
            }
        }

        if (this->has_upper_bound()) {
            auto ub = const_local_view_device(*this->upper_bound());
            for (SizeType i = 0; i < n_local; ++i) {
                decoupled[i] = decoupled[i] || ub.get(i) < infinity_;
            }
        }

        if (this->has_lower_bound()) {
            auto lb = const_local_view_device(*this->lower_bound());
            for (SizeType i = 0; i < n_local; ++i) {
                decoupled[i] = decoupled[i] || lb.get(i) > -infinity_;
            }
        }

        IndexSet all_dofs(n_local);
        std::iota(all_dofs.begin(), all_dofs.end(), A.row_range().begin());

        multigrid_->init(A, A, all_dofs, decoupled, block_size_);
    }

}  // namespace utopia
