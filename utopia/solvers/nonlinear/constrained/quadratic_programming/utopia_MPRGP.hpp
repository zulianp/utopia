#ifndef UTOPIA_CONSTRAINT_QP_MPRGP
#define UTOPIA_CONSTRAINT_QP_MPRGP

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include "utopia_Algorithms.hpp"
#include "utopia_Allocations.hpp"
#include "utopia_BoxConstraints.hpp"
#include "utopia_DeviceView.hpp"
#include "utopia_For.hpp"
#include "utopia_MPRGPKernels.hpp"
#include "utopia_QPSolver.hpp"
#include "utopia_TrivialPreconditioners.hpp"
#include "utopia_make_unique.hpp"

namespace utopia {

    /**
     * @brief Modified Proportioning with Reduced Gradient Projections for bound-constrained quadratic programs.
     *
     * Two independent ways of using a preconditioner are available:
     *
     * 1) set_preconditioner: the preconditioner is used as a bound-aware smoothing step on the iterate
     *    (see PMPRGP), or just for the initial guess.
     *
     * 2) set_face_preconditioner: the conjugate gradient steps are preconditioned in the current face, i.e., the
     *    direction is built from z = P M^{-1} P phi, where phi is the free gradient and P drops the active
     *    components. If M is symmetric positive definite the conjugacy is preserved, the iterates stay feasible, and
     *    the stopping criterion does not change (it is always based on the projected gradient).
     *
     * Boundary conditions are typically imposed by changing only the rows of the matrix, which is then not symmetric.
     * When the matrix is available (solve with a matrix, or update and apply), the values of these dofs are set in the
     * initial guess. Their gradient is zero in all iterations, hence only the symmetric part of the matrix is used.
     * This is not possible in the matrix-free case, where the operator has to be symmetric.
     */
    template <class Matrix, class Vector>
    class MPRGP : public OperatorBasedQPSolver<Matrix, Vector> {
        using Scalar = typename Traits<Vector>::Scalar;
        using SizeType = typename Traits<Vector>::SizeType;
        using Layout = typename Traits<Vector>::Layout;
        using Solver = utopia::LinearSolver<Matrix, Vector>;
        using Super = utopia::OperatorBasedQPSolver<Matrix, Vector>;

        // Fused loops and reductions, if the backend has them
        using Kernels = utopia::MPRGPKernels<Vector>;
        using Fused = std::integral_constant<bool, Kernels::enabled>;

    public:
        static constexpr int negative_curvature = -10;
        static constexpr int zero_curvature = -2;

        using Super::solve;
        using Super::update;

        virtual ~MPRGP() = default;
        MPRGP() : eps_eig_est_(1e-1), power_method_max_it_(10) {}

        void read(Input &in) override {
            OperatorBasedQPSolver<Matrix, Vector>::read(in);
            in.get("eig_comp_tol", eps_eig_est_);
            in.get("curvature_infinity", curvature_infinity_);
            in.get("power_method_max_it", power_method_max_it_);
            in.get("hardik_variant", hardik_variant_);
            in.get("use_right_preconditioner", use_right_preconditioner_);
            in.get("use_diagonal_scaling", use_diagonal_scaling_);
            in.get("print_every", print_every_);
            in.get("single_reduction", single_reduction_);
            in.get("recompute_every", recompute_every_);
        }

        void print_usage(std::ostream &os) const override {
            OperatorBasedQPSolver<Matrix, Vector>::print_usage(os);
            this->print_param_usage(os, "curvature_infinity", "double", "No-bound sentinel for flat steps.", "9e9");
            this->print_param_usage(os, "eig_comp_tol", "double", "Tolerance of eigen solver.", "1e-1");
            this->print_param_usage(
                os, "power_method_max_it", "int", "Maximum number of iterations used inside of power method.", "10");
            this->print_param_usage(
                os,
                "use_diagonal_scaling",
                "bool",
                "Precondition the conjugate gradient steps with the inverse of the matrix diagonal.",
                "false");
            this->print_param_usage(
                os, "print_every", "int", "With verbose, print one of this number of iterations, and the last.", "1");
            this->print_param_usage(os,
                                    "single_reduction",
                                    "bool",
                                    "One global reduction for each conjugate gradient step (PETSc backend).",
                                    "false");
            this->print_param_usage(
                os,
                "recompute_every",
                "int",
                "With single_reduction, compute A p with the operator after this number of recurrences.",
                "50");
        }

        MPRGP *clone() const override {
            auto ret = utopia::make_unique<MPRGP>(*this);
            // The face preconditioner depends on the operator, hence it is not shared with the clone.
            ret->face_preconditioner_ = nullptr;
            return ret.release();
        }

        /// The preconditioner has to be symmetric positive definite and up-to-date with the operator.
        void set_face_preconditioner(const std::shared_ptr<Preconditioner<Vector>> &preconditioner) {
            face_preconditioner_ = preconditioner;
        }

        const std::shared_ptr<Preconditioner<Vector>> &face_preconditioner() const { return face_preconditioner_; }

        void update(const std::shared_ptr<const Matrix> &op) override {
            Super::update(op);

            if (use_diagonal_scaling_) {
                auto preconditioner = std::make_shared<InvDiagPreconditioner<Matrix, Vector>>();
                preconditioner->update(op);
                set_face_preconditioner(preconditioner);
            }

            find_constrained_rows(*op);
        }

        bool solve(const Matrix &A, const Vector &rhs, Vector &x) override {
            update(make_ref(A));
            return apply(rhs, x);
        }

        bool apply(const Vector &rhs, Vector &x) override {
            set_constrained_values(rhs, x);
            return Super::apply(rhs, x);
        }

        void update(const Operator<Vector> &A) override {
            UTOPIA_TRACE_REGION_BEGIN("MPRGP::update");

            const auto layout_rhs = row_layout(A);
            if (!initialized_ || !layout_rhs.same(layout_)) {
                init_memory(layout_rhs);
            }

            UTOPIA_TRACE_REGION_END("MPRGP::update");
        }

        bool solve(const Operator<Vector> &A, const Vector &rhs, Vector &x) override {
            UTOPIA_TRACE_SCOPE("MPRGP::solve(...)");

            if (this->verbose()) {
                this->init_solver("MPRGP comm_size: " + std::to_string(rhs.comm().size()), {"it", "|| g ||", "|| g/g_0 ||"});
            }

            if (this->has_empty_bounds()) {
                this->fill_empty_bounds(layout(rhs));
            } else {
                assert(this->get_box_constraints().valid(layout(rhs)));
            }

            auto &&box = this->get_box_constraints();

            this->update(A);

            auto preconditioner = this->get_preconditioner();

            // as it is not clear ATM, how to apply preconditioner, we use it at least
            // to obtain initial guess
            if (preconditioner && !use_right_preconditioner_) {
                // this is unconstrained step
                preconditioner->apply(rhs, x);
                // projection to feasible set
                this->make_iterate_feasible(x);
            }

            auto ub = box.upper_bound();
            auto lb = box.lower_bound();

            const Scalar gamma = 1.0;

            Scalar pAp, beta_beta, fi_fi, gp_dot, g_betta, beta_Abeta, d_Ap;

            SizeType it = 0;
            bool converged = false;
            Scalar gnorm = -1, gnorm0 = -1;

            Scalar alpha_cg, alpha_f;

            assert(lb);
            assert(ub);

            this->project(*lb, *ub, x);

            const bool rprecond = preconditioner && use_right_preconditioner_;

            if (Kernels::enabled && single_reduction_ && !rprecond && !hardik_variant_) {
                return solve_single_reduction(Fused(), A, rhs, *lb, *ub, x);
            }

            if (rprecond) {
                // Preconditioning 1)
                preconditioner->apply(rhs, x);
            }

            A.apply(x, Ax);
            g = Ax - rhs;

            this->get_fi(x, g, *lb, *ub, fi);
            this->get_beta(x, g, *lb, *ub, beta);

            // Search direction before conjugation: (preconditioned) free gradient
            const Vector &d = face_preconditioner_ ? z : fi;

            precondition_in_face(x, *lb, *ub);
            p = d;

            dots(beta, beta, beta_beta, fi, fi, fi_fi);

            gnorm = std::sqrt(beta_beta + fi_fi);
            if (gnorm == 0) return this->check_convergence(0, 0, 1, 1);

            // Use the same operator scale for the first and later directions, including rigid modes.
            const Scalar scale = std::abs(this->power_method(A));
            Scalar alpha_bar = scale > 0 ? 1.95 / scale : std::numeric_limits<Scalar>::max();
            auto step_length = [&](Scalar dAd, Scalar dd, Scalar gd, const Vector &direction, bool &flat) {
                const Scalar tol = 64 * std::numeric_limits<Scalar>::epsilon() * scale * dd;
                flat = dAd <= tol;
                if (dd > 0 && std::isfinite(dd) && std::isfinite(dAd) && std::isfinite(gd) &&
                    std::isfinite(scale)) {
                    if (!flat) {
                        alpha_cg = gd / dAd;
                        if (std::isfinite(alpha_cg)) return true;
                    } else if (dAd >= -tol) {
                        const Scalar feasible = get_alpha_f(x, direction, *lb, *ub, help_f1, help_f2);
                        if (feasible > 0 && feasible < curvature_infinity_ &&
                            feasible * std::sqrt(dd) < curvature_infinity_ / 2) {
                            alpha_cg = std::min(feasible, alpha_bar);
                            return true;
                        }
                    }
                }

                auto &status = this->solution_status_;
                status.iterates = it;
                status.gradient_norm = gnorm;
                status.relative_gradient_norm = it ? gnorm / gnorm0 : 1;
                status.reason = dAd < -tol ? negative_curvature : zero_curvature;
                if (rhs.comm().rank() == 0) {
                    utopia::err() << "MPRGP: " << (dAd < -tol ? "negative" : "zero")
                                  << " curvature at iteration " << it << ", projected gradient " << gnorm << "\n";
                }
                return false;
            };

            while (!converged) {
                // If true the next direction is conjugated with the current one, otherwise we restart
                bool conjugate = false;

                // If true x and g still have to be updated with the step alpha_cg along p
                bool pending_step = false;

                if (beta_beta <= (gamma * gamma * fi_fi)) {
                    A.apply(p, Ap);

                    Scalar pp;
                    curvature(Fused(), x, *lb, *ub, pAp, gp_dot, pp, alpha_f);
                    bool flat;
                    if (!step_length(pAp, pp, gp_dot, p, flat)) return false;
                    conjugate = !flat && alpha_cg <= alpha_f;

                    if (flat) {
                        // Restart on the new face without dividing by pAp.
                        x -= alpha_cg * p;
                        this->project(*lb, *ub, x);
                        A.apply(x, g);
                        g -= rhs;
                    } else if (hardik_variant_) {
                        x -= alpha_cg * p;

                        if (rprecond) {
                            // Preconditioning 2a)
                            preconditioner->apply(rhs, x);
                        }

                        if (conjugate) {
                            if (rprecond) {
                                A.apply(x, g);
                                g -= rhs;
                            } else {
                                g -= alpha_cg * Ap;
                            }
                        } else {
                            this->project(*lb, *ub, x);
                            A.apply(x, g);
                            g -= rhs;
                        }

                    } else if (conjugate) {
                        if (rprecond) {
                            x -= alpha_cg * p;

                            // Preconditioning 2b)
                            preconditioner->apply(rhs, x);
                            A.apply(x, g);
                            g -= rhs;
                        } else {
                            pending_step = true;
                        }
                    } else {
                        // Expansion step: go to the boundary of the face, then projected gradient with fixed step
                        x -= alpha_f * p;
                        g -= alpha_f * Ap;

                        this->get_fi(x, g, *lb, *ub, fi);

                        if (rprecond) {
                            help_f1 = x - (alpha_bar * fi);
                            this->project(help_f1, *lb, *ub, x);

                            // Preconditioning 2.1c)
                            preconditioner->apply(rhs, x);
                            A.apply(x, Ax);
                            g = Ax - rhs;
                        } else {
                            projected_gradient_step(A, *lb, *ub, x, alpha_bar);
                        }
                    }
                } else {
                    // Proportioning step
                    A.apply(beta, Abeta);

                    dots(g, beta, g_betta, beta, Abeta, beta_Abeta);
                    bool flat;
                    if (!step_length(beta_Abeta, beta_beta, g_betta, beta, flat)) return false;
                    x -= alpha_cg * beta;

                    if (flat) {
                        this->project(*lb, *ub, x);
                        A.apply(x, g);
                        g -= rhs;
                    } else if (rprecond) {
                        // Preconditioning 3)
                        preconditioner->apply(rhs, x);
                        A.apply(x, g);
                        g -= rhs;
                    } else {
                        g -= alpha_cg * Abeta;
                    }
                }

                update_gradients(
                    Fused(), pending_step, alpha_cg, conjugate, *lb, *ub, x, beta_beta, fi_fi, d_Ap);

                if (conjugate) {
                    update_direction(Fused(), d_Ap / pAp);
                } else {
                    p = d;
                }

                // The free and the chopped gradient have disjoint supports
                gnorm = std::sqrt(beta_beta + fi_fi);

                if (it == 0) {
                    gnorm0 = gnorm == 0 ? 1 : gnorm;
                }

                it++;

                print_iteration(it, gnorm, gnorm / gnorm0);
                converged = this->check_convergence(it, gnorm, gnorm / gnorm0, 1);
            }

            return this->solution_status().reason > 0;
        }

        /// The constrained rows have only the diagonal entry
        void find_constrained_rows(const Matrix &A) {
            UTOPIA_TRACE_SCOPE("MPRGP::find_constrained_rows");

            const Scalar off_diag_tol = std::numeric_limits<Scalar>::epsilon();

            n_off_diag_.zeros(row_layout(A));
            matrix_diag_.zeros(row_layout(A));
            A.build_diag(matrix_diag_);

            auto d_n_off_diag = view_device(n_off_diag_);

            A.read(UTOPIA_LAMBDA(const SizeType &i, const SizeType &j, const Scalar &value) {
                if (i != j && device::abs(value) > off_diag_tol) {
                    d_n_off_diag.atomic_add(i, 1.);
                }
            });
        }

        /// Number of nonzero off-diagonal entries in each row of the matrix. It is zero for the constrained rows.
        const Vector &n_off_diag() const { return n_off_diag_; }

        void set_constrained_values(const Vector &rhs, Vector &x) const {
            if (empty(x)) {
                x.zeros(layout(rhs));
            }

            auto d_n_off_diag = const_local_view_device(n_off_diag_);
            auto d_diag = const_local_view_device(matrix_diag_);
            auto d_rhs = const_local_view_device(rhs);
            auto d_x = local_view_device(x);

            parallel_for(
                local_range_device(x), UTOPIA_LAMBDA(const SizeType i) {
                    const Scalar di = d_diag.get(i);

                    if (d_n_off_diag.get(i) == 0. && di != 0.) {
                        d_x.set(i, d_rhs.get(i) / di);
                    }
                });
        }

        void set_eig_comp_tol(const Scalar &eps_eig_est) { eps_eig_est_ = eps_eig_est; }

        void get_fi(const Vector &x, const Vector &g, const Vector &lb, const Vector &ub, Vector &fi) const {
            assert(!empty(fi));

            {
                auto d_lb = const_local_view_device(lb);
                auto d_ub = const_local_view_device(ub);
                auto d_x = const_local_view_device(x);
                auto d_g = const_local_view_device(g);
                auto d_fi = local_view_device(fi);

                parallel_for(
                    local_range_device(fi), UTOPIA_LAMBDA(const SizeType i) {
                        // read all
                        const Scalar li = d_lb.get(i);
                        const Scalar ui = d_ub.get(i);
                        const Scalar xi = d_x.get(i);
                        const Scalar gi = d_g.get(i);

                        d_fi.set(i, (li < xi && xi < ui) ? gi : Scalar(0.0));
                    });
            }
        }

        Scalar get_alpha_f(const Vector &x,
                           const Vector &p,
                           const Vector &lb,
                           const Vector &ub,
                           Vector &help_f1,
                           Vector &help_f2) const {
            assert(!empty(help_f1));
            assert(!empty(help_f2));

            {
                auto d_lb = const_local_view_device(lb);
                auto d_ub = const_local_view_device(ub);
                auto d_x = const_local_view_device(x);
                auto d_p = const_local_view_device(p);

                auto h1 = local_view_device(help_f1);
                auto h2 = local_view_device(help_f2);

                parallel_for(
                    local_range_device(x), UTOPIA_LAMBDA(const SizeType i) {
                        // read all for quantities
                        const Scalar li = d_lb.get(i);
                        const Scalar ui = d_ub.get(i);
                        const Scalar xi = d_x.get(i);
                        const Scalar pi = d_p.get(i);

                        // write both helpers
                        h1.set(i, (pi > 0) ? ((xi - li) / pi) : Scalar(1e15));
                        h2.set(i, (pi < 0) ? ((xi - ui) / pi) : Scalar(1e15));
                    });
            }

            return multi_min(help_f1, help_f2);
        }

        void get_beta(const Vector &x, const Vector &g, const Vector &lb, const Vector &ub, Vector &beta) const {
            assert(!empty(beta));

            {
                auto d_lb = const_local_view_device(lb);
                auto d_ub = const_local_view_device(ub);
                auto d_x = const_local_view_device(x);
                auto d_g = const_local_view_device(g);
                auto d_beta = local_view_device(beta);

                parallel_for(
                    local_range_device(beta), UTOPIA_LAMBDA(const SizeType i) {
                        const Scalar li = d_lb.get(i);
                        const Scalar ui = d_ub.get(i);
                        const Scalar xi = d_x.get(i);
                        const Scalar gi = d_g.get(i);

                        const Scalar val = (device::abs(li - xi) < 1e-14)
                                               ? device::min(0.0, gi)
                                               : ((device::abs(ui - xi) < 1e-14) ? device::max(0.0, gi) : 0.0);

                        d_beta.set(i, val);
                    });
            }
        }

        /// z = P M^{-1} fi, where P sets to zero the components that are at the bounds (fi is zero there).
        void precondition_in_face(const Vector &x, const Vector &lb, const Vector &ub) {
            if (!face_preconditioner_) return;

            UTOPIA_TRACE_SCOPE("MPRGP::precondition_in_face");

            face_preconditioner_->apply(fi, z);

            auto d_lb = const_local_view_device(lb);
            auto d_ub = const_local_view_device(ub);
            auto d_x = const_local_view_device(x);
            auto d_z = local_view_device(z);

            parallel_for(
                local_range_device(z), UTOPIA_LAMBDA(const SizeType i) {
                    const Scalar xi = d_x.get(i);

                    if (!(d_lb.get(i) < xi && xi < d_ub.get(i))) {
                        d_z.set(i, Scalar(0.0));
                    }
                });
        }

    private:
        /// The other processes wait for the one that prints, hence the output can be reduced with print_every
        void print_iteration(const SizeType it, const Scalar gnorm, const Scalar rel_norm) const {
            if (!this->verbose()) return;

            const bool is_last = gnorm < this->atol() || rel_norm < this->rtol() || it >= this->max_it();
            if (it == 1 || is_last || print_every_ <= 1 || it % print_every_ == 0) {
                PrintInfo::print_iter_status(it, {gnorm, rel_norm});
            }
        }

        bool solve_single_reduction(std::false_type,
                                    const Operator<Vector> &,
                                    const Vector &,
                                    const Vector &,
                                    const Vector &,
                                    Vector &) {
            assert(false);
            return false;
        }

        /**
         * The same steps as in solve, with one global reduction for each conjugate gradient step instead of two.
         *
         * The operator is applied to the preconditioned free gradient d, and A p follows from the recurrence of p:
         *   p = d - c p_old,  A p = A d - c A p_old,  p^T A p = d^T A d - c d^T A p_old,  c = d^T A p_old / p_old^T A p_old
         * Hence all the scalar products of a step are available after A d. Whether the step is feasible is only known
         * after a reduction. Therefore, the step is taken, and the next reduction tells if any process has found a
         * shorter limit. In this case the step is shortened and followed by the expansion step. After an expansion, the
         * limit of the next step is computed in advance, since expansion steps tend to come one after the other.
         *
         * A p is computed with the operator after recompute_every recurrences, and the gradient before returning, which
         * limits the accumulation of rounding errors.
         *
         * A step that has to be shortened wastes one product with the operator and one application of the
         * preconditioner. Hence this is slower than two reductions if many steps reach the bounds.
         */
        bool solve_single_reduction(std::true_type,
                                    const Operator<Vector> &A,
                                    const Vector &rhs,
                                    const Vector &lb,
                                    const Vector &ub,
                                    Vector &x) {
            const Vector &d = face_preconditioner_ ? z : fi;
            Vector &Ad = Abeta;

            Scalar alpha = 0, alpha_bar = -1, pAp = 0, local_bb = 0, local_ff = 0, gnorm0 = -1;
            Scalar too_long = 0;             // 1 if the last step is infeasible for this process
            bool conjugate = false;          // the last step was a conjugate gradient step
            bool is_checked = true;          // compute the limit of the next step in advance
            bool is_first = true, is_exact = true;
            SizeType it = 0, n_recurrences = 0;
            SizeType n_expansion = 0, n_proportioning = 0, n_shortened = 0, n_recomputed = 0;

            auto gradients = [&]() {
                Kernels::split(lb, ub, x, g, fi, beta, local_ff, local_bb);
                precondition_in_face(x, lb, ub);
            };

            auto exact_gradient = [&]() {
                A.apply(x, Ax);
                g = Ax - rhs;
            };

            // From the boundary of the face
            auto expansion = [&]() {
                if (alpha_bar < 0) alpha_bar = 1.95 / this->power_method(A);
                this->get_fi(x, g, lb, ub, fi);
                projected_gradient_step(A, lb, ub, x, alpha_bar);
                conjugate = false;
                is_checked = true;
                ++n_expansion;
            };

            auto finish = [&](const bool ret) {
                if (this->verbose() && mpi_world_rank() == 0) {
                    utopia::out() << "MPRGP steps: " << it << ", expansion " << n_expansion << " (" << n_shortened
                                  << " after the step), proportioning " << n_proportioning << ", A p recomputed "
                                  << n_recomputed << "\n";
                }
                return ret;
            };

            exact_gradient();
            gradients();

            while (true) {
                A.apply(d, Ad);

                Scalar v[7] = {local_bb, local_ff, too_long, 0, 0, 0, 0};
                Kernels::products(d, Ad, p, Ap, g, &v[3]);
                Kernels::sum(x, 7, v);
                const Scalar beta_beta = v[0], fi_fi = v[1], d_Ap = v[3], d_Ad = v[4], g_d = v[5], g_p = v[6];

                if (v[2] > 0) {
                    // Back to the boundary of the face. The local limit was kept in limit_
                    const Scalar alpha_f = Kernels::min(x, limit_);
                    x += (alpha - alpha_f) * p;
                    g += (alpha - alpha_f) * Ap;
                    too_long = 0;
                    ++n_shortened;
                    expansion();
                    gradients();
                    continue;
                }

                const Scalar gnorm = std::sqrt(beta_beta + fi_fi);

                if (is_first && gnorm == 0) return finish(this->check_convergence(0, 0, 1, 1));
                if (!is_first) {
                    if (it == 0) gnorm0 = gnorm == 0 ? 1 : gnorm;
                    const bool is_small = gnorm < this->atol() || gnorm < this->rtol() * gnorm0;

                    if (is_small && !is_exact) {
                        // The recurrences might have lost accuracy: continue from the exact gradient in this case
                        exact_gradient();
                        Kernels::split(lb, ub, x, g, fi, beta, local_ff, local_bb);
                        Scalar exact[2] = {local_bb, local_ff};
                        Kernels::sum(x, 2, exact);
                        is_exact = true;

                        if (std::sqrt(exact[0] + exact[1]) > 2 * gnorm) {
                            precondition_in_face(x, lb, ub);
                            conjugate = false;
                            continue;
                        }
                    }

                    ++it;
                    print_iteration(it, gnorm, gnorm / gnorm0);
                    if (this->check_convergence(it, gnorm, gnorm / gnorm0, 1)) {
                        return finish(this->solution_status().reason > 0);
                    }
                }

                is_first = false;

                auto curvature_failure = [&](Scalar value) {
                    auto &status = this->solution_status_;
                    status.iterates = it;
                    status.gradient_norm = gnorm;
                    status.relative_gradient_norm = it ? gnorm / gnorm0 : 1;
                    status.reason = value < 0 ? negative_curvature : zero_curvature;
                    return finish(false);
                };

                if (beta_beta <= fi_fi) {
                    const Scalar c = conjugate ? d_Ap / pAp : Scalar(0);
                    pAp = d_Ad - c * d_Ap;
                    Scalar gp = g_d - c * g_p;

                    if (conjugate) {
                        Kernels::direction(d, c, p);
                    } else {
                        p = d;
                        n_recurrences = 0;
                    }

                    // The difference loses digits if d is almost parallel to the old direction
                    if (conjugate && (++n_recurrences >= recompute_every_ || pAp <= 1e-8 * d_Ad)) {
                        A.apply(p, Ap);
                        dots(p, Ap, pAp, g, p, gp);
                        n_recurrences = 0;
                        ++n_recomputed;
                    } else if (conjugate) {
                        Kernels::direction(Ad, c, Ap);
                    } else {
                        Ap = Ad;
                    }

                    // detecting negative curvature
                    if (!std::isfinite(pAp) || pAp <= 0.0) return curvature_failure(pAp);

                    alpha = gp / pAp;
                    limit_ = Kernels::max_step(x, p, lb, ub);
                    is_exact = false;

                    if (is_checked) {
                        const Scalar alpha_f = Kernels::min(x, limit_);
                        is_checked = false;

                        if (alpha > alpha_f) {
                            x -= alpha_f * p;
                            g -= alpha_f * Ap;
                            expansion();
                            gradients();
                            continue;
                        }
                    }

                    Kernels::step(alpha, p, Ap, lb, ub, x, g, fi, beta, local_ff, local_bb);
                    too_long = alpha > limit_ ? 1 : 0;
                    conjugate = true;
                    precondition_in_face(x, lb, ub);
                } else {
                    // Proportioning step, Ad is not needed
                    A.apply(beta, Ax);

                    Scalar g_beta, beta_Abeta;
                    dots(g, beta, g_beta, beta, Ax, beta_Abeta);
                    if (!std::isfinite(beta_Abeta) || beta_Abeta <= 0.0) return curvature_failure(beta_Abeta);

                    x -= (g_beta / beta_Abeta) * beta;
                    g -= (g_beta / beta_Abeta) * Ax;
                    conjugate = false;
                    is_exact = false;
                    ++n_proportioning;
                    gradients();
                }
            }
        }

        /// Scalar products for the step along p, and the longest step that is feasible
        void curvature(std::false_type,
                       const Vector &x,
                       const Vector &lb,
                       const Vector &ub,
                       Scalar &pAp,
                       Scalar &g_p,
                       Scalar &pp,
                       Scalar &alpha_f) {
            dots(p, Ap, pAp, g, p, g_p, p, p, pp);
            alpha_f = get_alpha_f(x, p, lb, ub, help_f1, help_f2);
        }

        void curvature(std::true_type,
                       const Vector &x,
                       const Vector &lb,
                       const Vector &ub,
                       Scalar &pAp,
                       Scalar &g_p,
                       Scalar &pp,
                       Scalar &alpha_f) {
            Kernels::curvature(x, g, p, Ap, lb, ub, pAp, g_p, pp, alpha_f);
        }

        /**
         * The step along p (if pending_step == true), the free and the chopped gradient, the preconditioned free gradient
         * d, and their scalar products with one global reduction. d_Ap is computed only if conjugate == true.
         */
        void update_gradients(std::false_type,
                              const bool pending_step,
                              const Scalar alpha,
                              const bool conjugate,
                              const Vector &lb,
                              const Vector &ub,
                              Vector &x,
                              Scalar &beta_beta,
                              Scalar &fi_fi,
                              Scalar &d_Ap) {
            if (pending_step) {
                x -= alpha * p;
                g -= alpha * Ap;
            }

            get_fi(x, g, lb, ub, fi);
            get_beta(x, g, lb, ub, beta);
            precondition_in_face(x, lb, ub);

            if (conjugate) {
                const Vector &d = face_preconditioner_ ? z : fi;
                dots(beta, beta, beta_beta, fi, fi, fi_fi, d, Ap, d_Ap);
            } else {
                dots(beta, beta, beta_beta, fi, fi, fi_fi);
            }
        }

        void update_gradients(std::true_type,
                              const bool pending_step,
                              const Scalar alpha,
                              const bool conjugate,
                              const Vector &lb,
                              const Vector &ub,
                              Vector &x,
                              Scalar &beta_beta,
                              Scalar &fi_fi,
                              Scalar &d_Ap) {
            if (pending_step) {
                Kernels::step(alpha, p, Ap, lb, ub, x, g, fi, beta, fi_fi, beta_beta);
            } else {
                Kernels::split(lb, ub, x, g, fi, beta, fi_fi, beta_beta);
            }

            Scalar values[3] = {beta_beta, fi_fi, 0};

            if (face_preconditioner_) {
                UTOPIA_TRACE_SCOPE("MPRGP::precondition_in_face");
                face_preconditioner_->apply(fi, z);
                values[2] = Kernels::mask_and_dot(true, x, lb, ub, Ap, z);
            } else if (conjugate) {
                values[2] = Kernels::mask_and_dot(false, x, lb, ub, Ap, fi);
            }

            Kernels::sum(x, conjugate ? 3 : 2, values);
            beta_beta = values[0];
            fi_fi = values[1];
            if (conjugate) d_Ap = values[2];
        }

        /// p = d - c p
        void update_direction(std::false_type, const Scalar c) {
            const Vector &d = face_preconditioner_ ? z : fi;
            p = d - c * p;
        }

        void update_direction(std::true_type, const Scalar c) {
            Kernels::direction(face_preconditioner_ ? z : fi, c, p);
        }

        /**
         * x_new = P(x - alpha * fi), and g is updated accordingly.
         *
         * The power method provides a lower bound of the largest eigenvalue, hence alpha might be too long, and the
         * iteration diverges. The Rayleigh quotient of each step s = x_new - x is also a lower bound, which is used for
         * improving alpha. If the energy increases the step is repeated. This can only happen with
         * alpha > 2 / rayleigh_quotient, hence alpha becomes shorter each time.
         *
         * Uses help_f1, help_f2, and Ax as buffers.
         */
        void projected_gradient_step(const Operator<Vector> &A,
                                     const Vector &lb,
                                     const Vector &ub,
                                     Vector &x,
                                     Scalar &alpha) {
            const Scalar safety_factor = 1.95;

            help_f2 = x;

            while (true) {
                help_f1 = help_f2 - (alpha * fi);
                this->project(help_f1, lb, ub, x);

                help_f1 = x - help_f2;
                A.apply(help_f1, Ax);

                Scalar s_s, s_As, g_s;
                dots(help_f1, help_f1, s_s, help_f1, Ax, s_As, g, help_f1, g_s);

                // Change of the energy. It is computed from the step to avoid cancellation.
                const bool decreased = g_s + 0.5 * s_As <= 0;

                if (s_As * alpha > safety_factor * s_s) {
                    alpha = safety_factor * s_s / s_As;
                }

                // The negation handles also NaN
                if (decreased || !(s_s > 0) || !(s_As > 0)) break;
            }

            g += Ax;
        }

        Scalar power_method(const Operator<Vector> &A) {
            UTOPIA_TRACE_SCOPE("MPRGP::power_method");

            // Super simple power method to estimate the biggest eigenvalue
            assert(!empty(help_f2));
            help_f2.set(1.0);

            SizeType it = 0;
            bool converged = false;
            Scalar gnorm, lambda = 0.0, lambda_old;

            A.apply(help_f2, help_f1);

            while (!converged) {
                const Scalar length = norm2(help_f1);
                if (length == 0) {
                    if (it != 0) return 0;
                    // A constant seed can be a rigid mode. Retry with a nonconstant seed.
                    {
                        auto seed = view_device(help_f2);
                        parallel_for(range_device(help_f2), UTOPIA_LAMBDA(const SizeType i) {
                            seed.set(i, Scalar(1 + i % 17));
                        });
                    }
                    A.apply(help_f2, help_f1);
                    ++it;
                    continue;
                }
                help_f2 = Scalar(1.0 / length) * help_f1;

                lambda_old = lambda;

                // This product is used for both the Rayleigh quotient and the next iterate
                A.apply(help_f2, help_f1);
                lambda = dot(help_f2, help_f1);

                Ax = help_f2 - help_f1;
                gnorm = norm2(Ax);

                converged = ((gnorm < eps_eig_est_) || (std::abs(lambda_old - lambda) < eps_eig_est_) ||
                             it > power_method_max_it_)
                                ? true
                                : false;

                it = it + 1;
            }

            if (this->verbose() && mpi_world_rank() == 0)
                utopia::out() << "Power method converged in " << it << " iterations. Largest eig: " << lambda << "  \n";

            return lambda;
        }

    public:
        void init_memory(const Layout &layout) override {
            OperatorBasedQPSolver<Matrix, Vector>::init_memory(layout);

            fi.zeros(layout);
            beta.zeros(layout);
            p.zeros(layout);
            z.zeros(layout);
            Ap.zeros(layout);
            Abeta.zeros(layout);
            Ax.zeros(layout);
            g.zeros(layout);
            help_f1.zeros(layout);
            help_f2.zeros(layout);

            initialized_ = true;
            layout_ = layout;
        }

    private:
        Vector fi, beta, p, z, Ap, Abeta, Ax, g, help_f1, help_f2;

        // Description of the rows with linear constraints
        Vector n_off_diag_, matrix_diag_;

        Scalar curvature_infinity_{9e9};  // Default placeholder in BoxConstraints
        Scalar eps_eig_est_;
        SizeType power_method_max_it_;

        bool initialized_{false};
        Layout layout_;

        bool hardik_variant_{false};
        bool use_right_preconditioner_{true};
        bool use_diagonal_scaling_{false};

        SizeType print_every_{1};
        bool single_reduction_{false};
        SizeType recompute_every_{50};
        Scalar limit_{0};

        std::shared_ptr<Preconditioner<Vector>> face_preconditioner_;
    };
}  // namespace utopia

#endif  // UTOPIA_CONSTRAINT_QP_MPRGP
