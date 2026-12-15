#ifndef UTOPIA_FRAC_NET_FLOW_HPP
#define UTOPIA_FRAC_NET_FLOW_HPP

#include "utopia_CoupledFEFunction.hpp"
#include "utopia_ImplicitEulerIntegrator.hpp"
#include "utopia_NCFunctionSpace.hpp"
#include "utopia_NLSolve.hpp"
#include "utopia_QuadraticFEFunction.hpp"

#include "utopia_petsc_CrsView.hpp"

#include <algorithm>
#include <cmath>

namespace utopia {
    template <class FunctionSpace>
    class StabilizeTransport final : public MatrixTransformer<typename Traits<FunctionSpace>::Matrix> {
    public:
        using Scalar = typename Traits<FunctionSpace>::Scalar;
        using SizeType = typename Traits<FunctionSpace>::SizeType;
        using Matrix = typename Traits<FunctionSpace>::Matrix;
        using Vector = typename Traits<FunctionSpace>::Vector;
        using IndexArray = typename Traits<Vector>::IndexArray;

        StabilizeTransport(const std::shared_ptr<FunctionSpace> &space) : space_(space) {}

        static void create_matrices(Matrix &in_out, Matrix &diff) {
            Matrix op_transpose = transpose(in_out);
            // Include both directions even if the operator's sparsity pattern is asymmetric.
            diff = in_out;
            diff += op_transpose;
            diff.transform([&](const SizeType i, const SizeType j, const Scalar &) {
                if (i == j) return Scalar(0);
                return -std::max({Scalar(0), in_out.get(i, j), op_transpose.get(i, j)});
            });

            Vector diagonal = -1.0 * sum(diff, 1);
            diff += diag(diagonal);
            in_out += diff;
        }

        void apply(Matrix &mat) override {
            UTOPIA_TRACE_REGION_BEGIN("StabilizeTransport::apply");

            Matrix mat_diff;
            create_matrices(mat, mat_diff);

            UTOPIA_TRACE_REGION_END("StabilizeTransport::apply");
        }

        void apply_to_matrices(Matrix &mass_matrix, Matrix &op) override {
            UTOPIA_TRACE_SCOPE("StabilizeTransport::apply_to_matrices");

            assert(!mass_matrix.empty());
            assert(!op.empty());

            A_diff_ = std::make_shared<Matrix>();
            create_matrices(op, *A_diff_);
            mass_matrix.lump();
        }

        void prepare_mass(Matrix &mass_matrix) {
            // Capture the consistent mass once, before any Hessian assembly lumps it.
            M_diff_ = std::make_shared<Matrix>(mass_matrix);
            mass_matrix.lump();
            *M_diff_ -= mass_matrix;
            lumped_mass_ = diag(mass_matrix);
            const Scalar minimum_mass = min(lumped_mass_);
            if (!(minimum_mass > 0) || lumped_mass_.has_nan_or_inf()) {
                Utopia::Abort("AFC requires positive, finite lumped masses.");
            }
        }

        void set_time(const std::shared_ptr<SimulationTime<Scalar>> &) override {}

        static void form_flux(Matrix &matrix, const Vector &x, const Scalar factor) {
            IndexArray ghosts;
            matrix.ghosts(ghosts);
            Vector x_ghosts;
            x.select(ghosts, x_ghosts);
            auto x_d = local_view_host(x);
            auto x_o = local_view_host(x_ghosts);

            PetscCrsView local, remote;
            views_host(matrix, local, remote);
            for (SizeType r = 0; r < local.rows(); ++r) {
                const Scalar xi = x_d.get(r);
                auto row = local.row(r);
                for (SizeType k = 0; k < row.length; ++k) {
                    row.value(k) *= factor * (xi - x_d.get(row.colidx(k)));
                }

                if (!empty(remote)) {
                    auto ghost_row = remote.row(r);
                    for (SizeType k = 0; k < ghost_row.length; ++k) {
                        ghost_row.value(k) *= factor * (xi - x_o.get(ghost_row.colidx(k)));
                    }
                }
            }
        }

        // Eq (79)
        static void pre_limiting_step(const Vector &x, const Vector &u_ghosts, Matrix &F) {
            auto x_d = local_view_host(x);
            auto x_o = local_view_host(u_ghosts);

            const Scalar tol = -1e-15;

            PetscCrsView F_d, F_o;
            views_host(F, F_d, F_o);

            SizeType rows = F_d.rows();
            for (SizeType r = 0; r < rows; r++) {
                Scalar xi = x_d.get(r);

                {
                    auto F_row = F_d.row(r);
                    for (SizeType k = 0; k < F_row.length; k++) {
                        SizeType c = F_row.colidx(k);
                        Scalar Fij = F_row.value(k);
                        Scalar xj = x_d.get(c);

                        if (Fij * (xj - xi) > tol) {
                            F_row.value(k) = 0;
                        }
                    }
                }

                if (!empty(F_o)) {
                    auto F_row = F_o.row(r);
                    for (SizeType k = 0; k < F_row.length; k++) {
                        SizeType c = F_row.colidx(k);
                        Scalar Fij = F_row.value(k);
                        Scalar xj = x_o.get(c);

                        if (Fij * (xj - xi) > tol) {
                            F_row.value(k) = 0;
                        }
                    }
                }
            }
        }

        // Book_Kuzmin.pdf page 163 eq (80)
        static void sum_antidiffusive_fluxes(Matrix &F, Vector &P_plus, Vector &P_minus) {
            auto P_plus_d = local_view_host(P_plus);
            auto P_minus_d = local_view_host(P_minus);

            PetscCrsView F_d, F_o;
            views_host(F, F_d, F_o);

            SizeType rows = F_d.rows();
            for (SizeType r = 0; r < rows; r++) {
                Scalar P_plus_i = 0;
                Scalar P_minus_i = 0;

                {
                    auto row = F_d.row(r);
                    for (SizeType k = 0; k < row.length; k++) {
                        Scalar Fij = row.value(k);
                        // Kuzmin: P_i^+ = Σ max{0,f_ij}, P_i^- = Σ min{0,f_ij}
                        P_plus_i += std::max(0., Fij);
                        P_minus_i += std::min(0., Fij);
                    }
                }

                if (!empty(F_o)) {
                    auto row = F_o.row(r);
                    for (SizeType k = 0; k < row.length; k++) {
                        Scalar Fij = row.value(k);
                        P_plus_i += std::max(0., Fij);
                        P_minus_i += std::min(0., Fij);
                    }
                }

                P_plus_d.set(r, P_plus_i);
                P_minus_d.set(r, P_minus_i);
            }
        }

        // Limit incoming and outgoing rates using the neighborhood of the flux matrix.
        void min_max_bound(const Scalar dt,
                           Matrix &F,
                           const Vector &u,
                           const Vector &u_ghosts,
                           Vector &Q_plus,
                           Vector &Q_minus) const {
            auto u_d = local_view_host(u);
            auto u_o = local_view_host(u_ghosts);
            auto mass = local_view_host(lumped_mass_);
            auto Q_plus_d = local_view_host(Q_plus);
            auto Q_minus_d = local_view_host(Q_minus);

            PetscCrsView F_d, F_o;
            views_host(F, F_d, F_o);

            for (SizeType r = 0; r < F_d.rows(); ++r) {
                const Scalar ui = u_d.get(r);
                Scalar u_max_i = ui;
                Scalar u_min_i = ui;

                auto row = F_d.row(r);
                for (SizeType k = 0; k < row.length; ++k) {
                    const Scalar uj = u_d.get(row.colidx(k));
                    u_max_i = std::max(u_max_i, uj);
                    u_min_i = std::min(u_min_i, uj);
                }

                if (!empty(F_o)) {
                    auto ghost_row = F_o.row(r);
                    for (SizeType k = 0; k < ghost_row.length; ++k) {
                        const Scalar uj = u_o.get(ghost_row.colidx(k));
                        u_max_i = std::max(u_max_i, uj);
                        u_min_i = std::min(u_min_i, uj);
                    }
                }

                const Scalar scale = mass.get(r) / dt;
                Q_plus_d.set(r, scale * (u_max_i - ui));
                Q_minus_d.set(r, scale * (u_min_i - ui));
            }
        }

        static void limiting_factors(const Vector &P, const Vector &Q, Vector &R) {
            auto p = local_view_host(P);
            auto q = local_view_host(Q);
            auto r = local_view_host(R);
            for (SizeType i = 0; i < P.local_size(); ++i) {
                const Scalar pi = p.get(i);
                const Scalar ri = pi == 0 ? Scalar(1) : std::clamp(q.get(i) / pi, Scalar(0), Scalar(1));
                r.set(i, ri);
            }
        }

        void create_update(Matrix &F,
                           const Vector &R_minus,
                           const Vector &R_minus_ghosts,
                           const Vector &R_plus,
                           const Vector &R_plus_ghosts,
                           Vector &f_bar) const {
            auto R_plus_d = local_view_host(R_plus);
            auto R_minus_d = local_view_host(R_minus);

            auto R_plus_o = local_view_host(R_plus_ghosts);
            auto R_minus_o = local_view_host(R_minus_ghosts);

            auto f_bar_o = local_view_host(f_bar);

            PetscCrsView F_d, F_o;
            views_host(F, F_d, F_o);

            Matrix alpha = F;
            alpha *= 0.;

            PetscCrsView alpha_d, alpha_o;
            views_host(alpha, alpha_d, alpha_o);

            SizeType rows = F_d.rows();
            for (SizeType r = 0; r < rows; r++) {
                Scalar fi = 0;

                {
                    auto row = F_d.row(r);
                    auto alpha_row = alpha_d.row(r);
                    for (SizeType k = 0; k < row.length; k++) {
                        const SizeType c = row.colidx(k);
                        if (c == r) continue;

                        Scalar Fij = row.value(k);
                        Scalar alpha_ij = 0;

                        // A positive flux enters row node r and leaves column node c.
                        if (Fij > 0) {
                            alpha_ij = std::min(R_plus_d.get(r), R_minus_d.get(c));
                        } else if (Fij < 0) {
                            alpha_ij = std::min(R_minus_d.get(r), R_plus_d.get(c));
                        }

                        fi += alpha_ij * Fij;

                        alpha_row.value(k) = alpha_ij;
                    }
                }

                if (!empty(F_o)) {
                    auto row = F_o.row(r);
                    auto alpha_row = alpha_o.row(r);
                    for (SizeType k = 0; k < row.length; k++) {
                        const SizeType c = row.colidx(k);

                        Scalar Fij = row.value(k);

                        Scalar alpha_ij = 0;

                        if (Fij > 0) {
                            alpha_ij = std::min(R_plus_d.get(r), R_minus_o.get(c));
                        } else if (Fij < 0) {
                            alpha_ij = std::min(R_minus_d.get(r), R_plus_o.get(c));
                        }

                        fi += alpha_ij * Fij;
                        alpha_row.value(k) = alpha_ij;
                    }
                }

                f_bar_o.set(r, fi);
            }

            if (debug_) {
                rename("alpha", alpha);
                write("load_alpha.m", alpha);
            }
        }

        void correct(const Scalar dt, const Vector &u_dot, Vector &u) const {
            UTOPIA_TRACE_SCOPE("StabilizeTransport::correct");

            if (!A_diff_ || !M_diff_) {
                Utopia::Abort("AFC requires an assembled transport operator and mass matrix.");
            }

            // A_diff = A_L - A and M_diff = M_C - M_L, both with zero row sums.
            // The low-order residual receives A_diff*u - M_diff*u_dot.
            // F_ij is the flux entering node i from node j.
            Matrix F = *A_diff_;
            form_flux(F, u, -1);
            Matrix mass_flux = *M_diff_;
            form_flux(mass_flux, u_dot, 1);
            F += mass_flux;

            IndexArray ghosts;
            F.ghosts(ghosts);
            Vector u_ghosts;
            u.select(ghosts, u_ghosts);
            pre_limiting_step(u, u_ghosts, F);

            if (debug_) {
                Matrix zeros = F + transpose(F);
                Scalar norm_zeros = norm2(zeros);

                if (!u.comm().rank()) {
                    utopia::out() << "norm_zeros: " << norm_zeros << "\n";
                }
            }

            if (debug_) {
                rename("F", F);
                write("load_F.m", F);
            }

            Vector P_plus(layout(u), 0), P_minus(layout(u), 0);
            sum_antidiffusive_fluxes(F, P_plus, P_minus);

            if (debug_) {
                space_->write("P_plus.e", P_plus);
                space_->write("P_minus.e", P_minus);
            }

            Vector Q_plus(layout(u), 0), Q_minus(layout(u), 0);
            min_max_bound(dt, F, u, u_ghosts, Q_plus, Q_minus);

            if (debug_) {
                space_->write("Q_plus.e", Q_plus);
                space_->write("Q_minus.e", Q_minus);
            }

            // Book_Kuzmin.pdf page 163 eq (82)
            Vector R_plus(layout(u), 0), R_minus(layout(u), 0);
            limiting_factors(P_plus, Q_plus, R_plus);
            limiting_factors(P_minus, Q_minus, R_minus);

            // Dirichlet nodes should not change
            space_->apply_value_constraints(1, R_plus);
            space_->apply_value_constraints(1, R_minus);

            if (debug_) {
                space_->write("R_plus.e", R_plus);
                space_->write("R_minus.e", R_minus);
            }

            Vector R_plus_ghosts, R_minus_ghosts;
            R_plus.select(ghosts, R_plus_ghosts);
            R_minus.select(ghosts, R_minus_ghosts);

            Vector u_correction(layout(u), 0);
            create_update(F, R_minus, R_minus_ghosts, R_plus, R_plus_ghosts, u_correction);

            // Convert the limited flux rate to a concentration increment.
            u_correction.e_div(lumped_mass_);
            u_correction *= dt;

            space_->apply_zero_constraints(u_correction);

            const Scalar norm_u_correction = norm2(u_correction);
            if (!std::isfinite(norm_u_correction)) {
                Utopia::Abort("AFC produced a non-finite concentration correction.");
            }

            if (!u.comm().rank()) {
                utopia::out() << "norm_u_correction: " << norm_u_correction << "\n";
            }

            u += u_correction;

            if (debug_) {
                space_->write("u_correction.e", u_correction);
                Utopia::Abort("Exiting for dbg purposes!");
            }
        }

    private:
        std::shared_ptr<FunctionSpace> space_;
        std::shared_ptr<Matrix> A_diff_;
        std::shared_ptr<Matrix> M_diff_;
        Vector lumped_mass_;
        // bool debug_{true};
        bool debug_{false};
    };

    template <class FunctionSpace>
    class FracNetTransportIntegrator final : public ImplicitEulerIntegrator<FunctionSpace> {
    public:
        using Super = ImplicitEulerIntegrator<FunctionSpace>;
        using Vector = typename Super::Vector_t;
        using Scalar = typename Super::Scalar_t;

        FracNetTransportIntegrator(const std::shared_ptr<FEFunctionInterface<FunctionSpace>> &problem,
                                   const std::shared_ptr<StabilizeTransport<FunctionSpace>> &stabilizer)
            : Super(problem), stabilizer_(stabilizer) {}

        bool setup_IVP(Vector &u) override {
            if (!Super::setup_IVP(u)) return false;

            stabilizer_->prepare_mass(*this->mass_matrix());
            return true;
        }

        void post_solve(Vector &u) override {
            const Scalar dt = this->delta_time();
            if (!(dt > 0) || !std::isfinite(dt)) {
                Utopia::Abort("AFC requires a positive, finite time step.");
            }

            // The previous state is still available until update_IVP.
            Vector u_dot;
            this->time_derivative(u, u_dot);
            stabilizer_->correct(dt, u_dot, u);
            Super::post_solve(u);
        }

    private:
        std::shared_ptr<StabilizeTransport<FunctionSpace>> stabilizer_;
    };

    template <class FunctionSpace>
    class FracNetFlow : public NLSolve<FunctionSpace> {
    public:
        using Matrix_t = typename Traits<FunctionSpace>::Matrix;

        using Super = utopia::NLSolve<FunctionSpace>;
        using FEFunctionInterface_t = utopia::FEFunctionInterface<FunctionSpace>;
        using FEModelFunction_t = utopia::FEModelFunction<FunctionSpace>;
        using ImplicitEulerIntegrator_t = utopia::ImplicitEulerIntegrator<FunctionSpace>;
        using NewmarkIntegrator_t = utopia::NewmarkIntegrator<FunctionSpace>;
        using TimeDependentFunction_t = utopia::TimeDependentFunction<FunctionSpace>;
        using CoupledFEFunction_t = utopia::CoupledFEFunction<FunctionSpace>;
        using QuadraticFEFunction_t = utopia::QuadraticFEFunction<FunctionSpace>;

        std::shared_ptr<FEFunctionInterface_t> create_problem(
            Input &in,
            const std::string &problem_type,
            const std::shared_ptr<FunctionSpace> &porous_matrix,
            const std::vector<std::shared_ptr<FunctionSpace>> &fracture_networks) {
            auto problem = std::make_shared<CoupledFEFunction_t>();

            std::shared_ptr<FEFunctionInterface_t> matrix_problem;

            if (fracture_networks.empty()) {
                this->warning("fracture_networks is undefined");
            }

            in.get("porous_matrix", [&](Input &node) {
                this->status("Reading material for " + porous_matrix->name());

                auto flow = std::make_shared<FEModelFunction_t>(porous_matrix);
                flow->set_environment(this->environment());

                node.require(problem_type, *flow);
                matrix_problem = flow;
                problem->add_master_function(porous_matrix->name(), matrix_problem);
            });

            in.get("fracture_networks", [&](Input &array_node) {
                int idx = 0;
                array_node.get_all([&](Input &node) {
                    auto space = fracture_networks[idx++];

                    this->status("Reading material for " + space->name());

                    auto flow = std::make_shared<FEModelFunction_t>(space);
                    flow->set_environment(this->environment());
                    node.require(problem_type, *flow);
                    problem->add_function(space->name(), flow);
                    auto &c = problem->add_coupling(porous_matrix->name(), space->name());
                    node.get("coupling", c);
                });
            });

            this->status("Initializing coupled problem");
            problem->initialize();

            std::string integrator;
            in.get("integrator", integrator);

            std::shared_ptr<StabilizeTransport<FunctionSpace>> flux_corrector;
            if (problem_type == "transport") {
                auto stabilizer = std::make_shared<StabilizeTransport<FunctionSpace>>(porous_matrix);
                problem->add_matrix_transformer(stabilizer);

                bool use_flux_post_processor = false;
                in.get("use_flux_post_processor", use_flux_post_processor);
                if (use_flux_post_processor) {
                    flux_corrector = stabilizer;
                }
            }

            if (problem_type == "transport" || integrator == "ImplicitEuler") {
                std::shared_ptr<FEFunctionInterface_t> spatial_problem = problem;
                if (simplify_problem_ && problem->is_linear()) {
                    spatial_problem = std::make_shared<QuadraticFEFunction_t>(problem);
                }

                if (flux_corrector) {
                    return std::make_shared<FracNetTransportIntegrator<FunctionSpace>>(spatial_problem, flux_corrector);
                }

                return std::make_shared<ImplicitEulerIntegrator_t>(spatial_problem);
            }

            return problem;
        }

        std::string name() const override { return "FracNetFlow"; }

        void read(Input &in) override {
            Super::read(in);

            in.get("simplify_problem", simplify_problem_);

            std::shared_ptr<FunctionSpace> porous_matrix;
            std::vector<std::shared_ptr<FunctionSpace>> fracture_networks;

            in.get("porous_matrix", [this, &porous_matrix](Input &node) {
                // Read the function-space of the porous-matrix

                node.get("space", [this, &porous_matrix](Input &space_node) {
                    // auto s = std::make_shared<FunctionSpace>(this->comm());
                    auto s = std::make_shared<NCFunctionSpace<FunctionSpace>>(this->comm());
                    // Use this so everyhting is added to the env automatically when calling read
                    // s->set_environment(this->environment());

                    bool read_state = false;
                    space_node.get("read_state", read_state);
                    if (read_state) {
                        auto field = std::make_shared<Field<FunctionSpace>>();
                        s->read_with_state(space_node, *field);
                        this->environment()->add_field(field);
                    } else {
                        s->read(space_node);
                    }

                    if (s->name().empty()) {
                        utopia::err() << "Value for key \"name\" must be defined for space node\n";
                        Utopia::Abort();
                    }

                    this->environment()->add_space(s);
                    porous_matrix = s;
                });
            });

            if (!porous_matrix) {
                Utopia::Abort("Definition of \"space\" undefined for node porous_matrix!");
            }

            in.get("fracture_networks", [this, &fracture_networks](Input &array_node) {
                array_node.get_all([this, &fracture_networks](Input &node) {
                    // Read the function-space of the fracture-network

                    node.get("space", [this, &fracture_networks](Input &space_node) {
                        // auto s = std::make_shared<FunctionSpace>(this->comm());
                        auto s = std::make_shared<NCFunctionSpace<FunctionSpace>>(this->comm());
                        // Use this so everyhting is added to the env automatically when calling read
                        // s->set_environment(this->environment());

                        bool read_state = false;
                        space_node.get("read_state", read_state);
                        if (read_state) {
                            auto field = std::make_shared<Field<FunctionSpace>>();
                            s->read_with_state(space_node, *field);
                            this->environment()->add_field(field);
                        } else {
                            s->read(space_node);
                        }

                        if (s->name().empty()) {
                            utopia::err() << "Value for key \"name\" must be defined for space node\n";
                            Utopia::Abort();
                        }

                        this->environment()->add_space(s);
                        fracture_networks.push_back(s);
                    });
                });
            });

            std::string problem_type = "flow";
            in.get("problem_type", problem_type);

            auto problem = create_problem(in, problem_type, porous_matrix, fracture_networks);

            problem->read(in);

            this->init(problem);
        }

        bool simplify_problem_{false};
    };

}  // namespace utopia

#endif  // UTOPIA_FRAC_NET_FLOW_HPP
