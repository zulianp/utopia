#include "utopia_petsc_CholmodSolver.hpp"

#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"

#include "utopia_petsc_CrsView.hpp"
#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Vector.hpp"

#include <algorithm>
#include <vector>

#if defined(UTOPIA_ENABLE_CHOLMOD) && !defined(PETSC_USE_COMPLEX) && defined(PETSC_USE_REAL_DOUBLE)
#define UTOPIA_WITH_CHOLMOD_SOLVER
#include <cholmod.h>

#if (CHOLMOD_MAIN_VERSION * 1000 + CHOLMOD_SUB_VERSION) >= 5001
#define UTOPIA_WITH_CHOLMOD_SINGLE
#endif

#ifdef PETSC_USE_64BIT_INDICES
#define UTOPIA_CHOLMOD(name) cholmod_l_##name
#define UTOPIA_CHOLMOD_ITYPE CHOLMOD_LONG
#else
#define UTOPIA_CHOLMOD(name) cholmod_##name
#define UTOPIA_CHOLMOD_ITYPE CHOLMOD_INT
#endif
#endif

namespace utopia {

#ifdef UTOPIA_WITH_CHOLMOD_SOLVER

    class CholmodSolver::Impl {
    public:
        Impl() { UTOPIA_CHOLMOD(start)(&common); }

        ~Impl() {
            clear();
            UTOPIA_CHOLMOD(finish)(&common);
        }

        Impl(const Impl &) = delete;
        Impl &operator=(const Impl &) = delete;

        void clear() {
            if (factor) UTOPIA_CHOLMOD(free_factor)(&factor, &common);
            if (x) UTOPIA_CHOLMOD(free_dense)(&x, &common);
            if (y) UTOPIA_CHOLMOD(free_dense)(&y, &common);
            if (e) UTOPIA_CHOLMOD(free_dense)(&e, &common);
        }

        void factorize(const PetscMatrix &mat) {
            clear();

            n = mat.rows();
            if (n == 0) return;

            auto view = crs_view(mat);
            auto row_ptr = view.row_ptr();
            auto colidx = view.colidx();
            auto values = static_cast<const PetscCrsView &>(view).values();
            const PetscInt nnz = view.nnz();

            std::vector<float> single_values;

            // The matrix is symmetric: its rows are the columns of the CHOLMOD matrix
            cholmod_sparse a{};
            a.nrow = n;
            a.ncol = n;
            a.nzmax = nnz;
            a.p = const_cast<PetscInt *>(&row_ptr[0]);
            a.i = const_cast<PetscInt *>(&colidx[0]);
            a.stype = 1;  // only the entries of the upper triangle are used
            a.itype = UTOPIA_CHOLMOD_ITYPE;
            a.xtype = CHOLMOD_REAL;
            a.sorted = 1;
            a.packed = 1;

            if (single) {
                single_values.assign(&values[0], &values[0] + nnz);
                a.x = single_values.data();
                a.dtype = CHOLMOD_SINGLE;
            } else {
                a.x = const_cast<PetscScalar *>(&values[0]);
                a.dtype = CHOLMOD_DOUBLE;
            }

            factor = UTOPIA_CHOLMOD(analyze)(&a, &common);

            if (factor) {
                UTOPIA_CHOLMOD(factorize)(&a, factor, &common);
            }

            if (!factor || common.status != CHOLMOD_OK || factor->minor != factor->n) {
                utopia::err() << "CholmodSolver: the factorization failed with status " << common.status
                              << (single ? " (single precision)" : "") << "\n";
                Utopia::Abort("CholmodSolver: is the matrix symmetric positive definite?");
            }

            factor_nnz = common.lnz;
        }

        bool solve(const PetscScalar *rhs, PetscScalar *sol) {
            if (n == 0) return true;

            cholmod_dense b{};
            b.nrow = n;
            b.ncol = 1;
            b.nzmax = n;
            b.d = n;
            b.xtype = CHOLMOD_REAL;

            if (single) {
                single_rhs.assign(rhs, rhs + n);
                b.x = single_rhs.data();
                b.dtype = CHOLMOD_SINGLE;
            } else {
                b.x = const_cast<PetscScalar *>(rhs);
                b.dtype = CHOLMOD_DOUBLE;
            }

            // The workspace x, y and e is reused by the next solves
            if (!UTOPIA_CHOLMOD(solve2)(CHOLMOD_A, factor, &b, nullptr, &x, nullptr, &y, &e, &common)) return false;

            if (single) {
                const auto *x_values = static_cast<const float *>(x->x);
                std::copy(x_values, x_values + n, sol);
            } else {
                const auto *x_values = static_cast<const double *>(x->x);
                std::copy(x_values, x_values + n, sol);
            }

            return true;
        }

        cholmod_common common;
        cholmod_factor *factor{nullptr};
        cholmod_dense *x{nullptr}, *y{nullptr}, *e{nullptr};
        std::vector<float> single_rhs;

        PetscInt n{0};
        double factor_nnz{0};
        bool single{false};
    };

    bool CholmodSolver::is_available() { return true; }

    bool CholmodSolver::is_single_precision_available() {
#ifdef UTOPIA_WITH_CHOLMOD_SINGLE
        return true;
#else
        return false;
#endif
    }

    void CholmodSolver::update(const std::shared_ptr<const PetscMatrix> &op) {
        UTOPIA_TRACE_SCOPE("CholmodSolver::update");

        if (op->comm().size() != 1) {
            Utopia::Abort("CholmodSolver works only with sequential matrices!");
        }

        LinearSolver<PetscMatrix, PetscVector>::update(op);
        impl_->factorize(*op);
    }

    bool CholmodSolver::apply(const PetscVector &rhs, PetscVector &sol) {
        UTOPIA_TRACE_SCOPE("CholmodSolver::apply");

        if (empty(sol)) {
            sol.zeros(layout(rhs));
        }

        const PetscScalar *rhs_array = nullptr;
        PetscScalar *sol_array = nullptr;

        VecGetArrayRead(rhs.raw_type(), &rhs_array);
        VecGetArrayWrite(sol.raw_type(), &sol_array);

        const bool ok = impl_->solve(rhs_array, sol_array);

        VecRestoreArrayWrite(sol.raw_type(), &sol_array);
        VecRestoreArrayRead(rhs.raw_type(), &rhs_array);

        if (!ok) {
            Utopia::Abort("CholmodSolver: the solve failed!");
        }

        return ok;
    }

    void CholmodSolver::set_precision(const std::string &precision) {
        if (precision != "single" && precision != "double") {
            Utopia::Abort("CholmodSolver: precision has to be single or double, not " + precision);
        }

        if (precision == "single" && !is_single_precision_available()) {
            Utopia::Abort("CholmodSolver: single precision requires CHOLMOD 5.1");
        }

        impl_->single = precision == "single";
    }

    void CholmodSolver::set_factorization(const std::string &factorization) {
        if (factorization == "auto") {
            impl_->common.supernodal = CHOLMOD_AUTO;
        } else if (factorization == "simplicial") {
            impl_->common.supernodal = CHOLMOD_SIMPLICIAL;
        } else if (factorization == "supernodal") {
            impl_->common.supernodal = CHOLMOD_SUPERNODAL;
        } else {
            Utopia::Abort("CholmodSolver: factorization has to be auto, simplicial or supernodal, not " +
                          factorization);
        }
    }

    CholmodSolver *CholmodSolver::clone() const {
        auto ret = utopia::make_unique<CholmodSolver>();
        ret->impl_->single = impl_->single;
        ret->impl_->common.supernodal = impl_->common.supernodal;
        return ret.release();
    }

    double CholmodSolver::factor_nnz() const { return impl_->factor_nnz; }
    bool CholmodSolver::is_supernodal() const { return impl_->factor && impl_->factor->is_super; }

#else

    class CholmodSolver::Impl {};

    static void cholmod_not_available() { Utopia::Abort("CholmodSolver requires petsc with SuiteSparse!"); }

    bool CholmodSolver::is_available() { return false; }
    bool CholmodSolver::is_single_precision_available() { return false; }
    void CholmodSolver::update(const std::shared_ptr<const PetscMatrix> &) { cholmod_not_available(); }

    bool CholmodSolver::apply(const PetscVector &, PetscVector &) {
        cholmod_not_available();
        return false;
    }

    void CholmodSolver::set_precision(const std::string &) { cholmod_not_available(); }
    void CholmodSolver::set_factorization(const std::string &) { cholmod_not_available(); }
    CholmodSolver *CholmodSolver::clone() const { return new CholmodSolver(); }
    double CholmodSolver::factor_nnz() const { return 0; }
    bool CholmodSolver::is_supernodal() const { return false; }

#endif  // UTOPIA_WITH_CHOLMOD_SOLVER

    CholmodSolver::CholmodSolver() : impl_(utopia::make_unique<Impl>()) {}
    CholmodSolver::~CholmodSolver() = default;

    void CholmodSolver::read(Input &in) {
        LinearSolver<PetscMatrix, PetscVector>::read(in);

        std::string precision, factorization;
        in.get("precision", precision);
        in.get("factorization", factorization);

        if (!precision.empty()) set_precision(precision);
        if (!factorization.empty()) set_factorization(factorization);
    }

}  // namespace utopia
