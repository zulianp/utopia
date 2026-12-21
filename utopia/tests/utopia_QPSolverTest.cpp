#include <sstream>
#include "utopia_Testing.hpp"

#include "utopia.hpp"

#include "utopia_ProjectedConjugateGradient.hpp"
#include "utopia_ProjectedGradient.hpp"

#include "test_problems/utopia_QPSolverTestProblem.hpp"
#include "test_problems/utopia_assemble_laplacian_1D.hpp"

#include "utopia_polymorphic_QPSolver.hpp"

#include "utopia_MonotoneAlgebraicMultigrid.hpp"
#include "utopia_MonotoneMultigrid.hpp"
#include "utopia_MultigridQR.hpp"

#include "utopia_MultilevelTestProblem1D.hpp"
#include "utopia_Poisson1D.hpp"

#include "utopia_Agglomerate.hpp"
#include "utopia_LogBarrierFunction.hpp"
#include "utopia_LogBarrierQPSolver.hpp"

#include "utopia_ElementWisePseudoInverse.hpp"
#include "utopia_PrimalInteriorPointSolver_impl.hpp"
#include "utopia_ShiftedPenalty.hpp"
#include "utopia_ShiftedPenaltyQPSolver_impl.hpp"

#ifdef UTOPIA_ENABLE_PETSC
#include "utopia_DenseBlockInverse.hpp"
#include "utopia_petsc_BDDLinearSolver.hpp"
#include "utopia_petsc_BDDOperator.hpp"
#include "utopia_petsc_BDDQPSolver.hpp"
#include "utopia_petsc_SchurComplement.hpp"
#include "utopia_petsc_BlockInverseSolver.hpp"
#include "utopia_petsc_CholmodSolver.hpp"
#include "utopia_petsc_Matrix_impl.hpp"
#include "utopia_petsc_MultigridMPRGP.hpp"
#include "utopia_petsc_SkeletonCoarseSpace.hpp"
#include "utopia_petsc_Vector_impl.hpp"
#endif  // UTOPIA_ENABLE_PETSC

namespace utopia {

    template <class Matrix, class Vector>
    class QPSolverTest {
    public:
        using Traits = utopia::Traits<Matrix>;
        using Scalar = typename Traits::Scalar;
        using SizeType = typename Traits::SizeType;
        using Comm = typename Traits::Communicator;
        using IndexArray = typename Traits::IndexArray;
        using IndexSet = typename Traits::IndexSet;

        static void print_backend_info() {
            if (Utopia::instance().verbose() && mpi_world_rank() == 0) {
                utopia::out() << "\nBackend: " << backend_info(Vector()).get_name() << std::endl;
            }
        }

        template <class QPSolver>
        void run_qp_solver(QPSolver &qp_solver) const {
            QPSolverTestProblem<Matrix, Vector>::run(n, verbose, qp_solver);
        }

        void pg_test() const {
            ProjectedGradient<Matrix, Vector> pg;
            run_qp_solver(pg);
        }

        void pcg_test() const {
            ProjectedConjugateGradient<Matrix, Vector> pcg;
            run_qp_solver(pcg);
        }

        void ngs_test() const {
            ProjectedGaussSeidel<Matrix, Vector> pgs;
            run_qp_solver(pgs);
        }

        void nblockgs_test() const {
            InputParameters params;
            params.set("block_size", 2);

            ProjectedGaussSeidel<Matrix, Vector> pgs;
            pgs.read(params);

            run_qp_solver(pgs);
        }

        static void create_symm_lapl_test_data(Comm &comm,
                                               Matrix &A,
                                               Vector &b,
                                               BoxConstraints<Vector> &box,
                                               SizeType n = 100,
                                               const bool boundary_conds = true) {
            A.sparse(layout(comm, Traits::decide(), Traits::decide(), n, n), 3, 2);
            assemble_symmetric_laplacian_1D(A, boundary_conds);

            auto h = 1. / (n - 1.);
            A = 1. / h * A;

            {
                Range r = row_range(A);
                const SizeType r_begin = r.begin();
                const SizeType r_end = r.end();

                Write<Matrix> w(A);
                if (r_begin == SizeType(0)) {
                    A.set(0, 0, 1.);
                }

                if (r_end == n) {
                    A.set(n - 1, n - 1, 1.);
                }
            }

            b.values(row_layout(A), 50.0);

            {
                Range row_range = range(b);
                const SizeType r_begin = row_range.begin();
                const SizeType r_end = row_range.end();

                Write<Vector> w(b);

                for (SizeType r = r_begin; r != r_end; ++r) {
                    if (r >= n / 2.) {
                        b.set(r, -50.0);
                    }
                    if (r == 0) {
                        b.set(r, 0);
                    }

                    if (r == (n - 1)) {
                        b.set(r, 0);
                    }
                }
            }

            b = h * b;

            auto lb = std::make_shared<Vector>(row_layout(A), -0.5);
            auto ub = std::make_shared<Vector>(row_layout(A), 0.5);

            box = make_box_constaints(lb, ub);
        }

        void log_barrier_test() {
            auto &&comm = Comm::get_default();

            Matrix A;
            Vector b;
            BoxConstraints<Vector> box;
            create_symm_lapl_test_data(comm, A, b, box);

            // b *= 0.5;
            // box.lower_bound() = nullptr;
            // box.upper_bound() = nullptr;
            QuadraticFunction<Matrix, Vector> fun(make_ref(A), make_ref(b));

            InputParameters params;
            // params.set("verbose", true);
            params.set("barrier_parameter", 1e-5);
            params.set("barrier_parameter_shrinking_factor", 0.7);

            LogBarrierFunction<Matrix, Vector> barrier(make_ref(fun),
                                                       std::make_shared<LogBarrier<Matrix, Vector>>(make_ref(box)));
            barrier.read(params);

            ConjugateGradient<Matrix, Vector, HOMEMADE> cg;
            cg.set_preconditioner(std::make_shared<InvDiagPreconditioner<Matrix, Vector>>());
            // cg.verbose(true);
            cg.max_it(20);

            Newton<Matrix, Vector> newton(make_ref(cg));
            // newton.verbose(true);

            Vector x(layout(b));

            // Linear solve first to get closer to solution
            cg.solve(A, b, x);
            barrier.project_onto_feasibile_region(x);
            newton.solve(barrier, x);
        }

        void log_barrier_qp_solver_test(const std::string &barrier_function_type, const bool verbose) {
            auto &&comm = Comm::get_default();

            Matrix A;
            Vector b;
            BoxConstraints<Vector> box;
            SizeType n = 100;
            create_symm_lapl_test_data(comm, A, b, box, n);
            box.lower_bound() = nullptr;
            // box.upper_bound() = nullptr;

            InputParameters params;
            // params.set("verbose", true);
            params.set("barrier_parameter", 1e-2);
            params.set("barrier_thickness", 0.01);
            params.set("barrier_parameter_shrinking_factor", 0.1);
            params.set("min_barrier_parameter", 1e-5);
            params.set("verbose", verbose);
            params.set("function_type", barrier_function_type);
            params.set("max_it", 200);
            params.set("enable_line_search", true);

            LogBarrierQPSolver<Matrix, Vector> solver;

            ConjugateGradient<Matrix, Vector, HOMEMADE> linear_solver;
            linear_solver.set_preconditioner(std::make_shared<InvDiagPreconditioner<Matrix, Vector>>());
            linear_solver.max_it(100);
            solver.set_linear_solver(make_ref(linear_solver));

            solver.set_box_constraints(box);
            solver.read(params);

            Vector x(layout(b), 0.);
            utopia_test_assert(solver.solve(A, b, x));

            if (Traits::Backend == PETSC) {
                rename("x", x);
                write("X.m", x);

                if (box.has_lower_bound()) {
                    rename("lb", *box.lower_bound());
                    write("LB.m", *box.lower_bound());
                }

                if (box.has_upper_bound()) {
                    rename("ub", *box.upper_bound());
                    write("UB.m", *box.upper_bound());
                }

                rename("a", A);
                write("A.m", A);

                rename("b", b);
                write("B.m", b);
            }
        }

        void log_barrier_qp_solver_test() {
            // The names of PenaltyFactory (unknown names silently fall back to LogBarrier)
            log_barrier_qp_solver_test("LogBarrier", false);
            log_barrier_qp_solver_test("BoundedLogBarrier", false);

            // Utopia::Abort("BYE");
        }

        void interior_point_qp_solver_test() {
            auto &&comm = Comm::get_default();

            SizeType n = 400;
            if (Traits::Backend == BLAS) {
                n = 30;
            }

            Matrix A;
            Vector b;
            BoxConstraints<Vector> box;
            create_symm_lapl_test_data(comm, A, b, box, n);
            box.lower_bound() = nullptr;

            Vector selector(layout(b), 1.);

            if (true)  // Enable partial selection
            {
                Scalar start = 0.2;
                Scalar end = 0.25;
                auto selector_view = view_device(selector);
                parallel_for(
                    range_device(selector), UTOPIA_LAMBDA(const SizeType i) {
                        Scalar x = i * 1. / (n - 1);
                        bool val = x >= start && x <= end;
                        selector_view.set(i, val);
                    });
            }

            // bool verbose = Traits::Backend == PETSC;
            bool verbose = false;

            PrimalInteriorPointSolver<Matrix, Vector> solver;

            InputParameters params;
            params.set("min_val", 1e-18);
            params.set("debug", verbose);
            solver.read(params);

            ConjugateGradient<Matrix, Vector, HOMEMADE> linear_solver;
            linear_solver.set_preconditioner(std::make_shared<InvDiagPreconditioner<Matrix, Vector>>());
            linear_solver.max_it(10000);
            solver.set_linear_solver(make_ref(linear_solver));

            solver.set_box_constraints(box);
            solver.set_selection(make_ref(selector));
            solver.verbose(verbose);

            Vector x(layout(b), 0.);
            solver.solve(A, b, x);

            if (verbose) {
                rename("x", x);
                write("IP_X.m", x);
            }
        }

        void MPRGP_test() const {
            MPRGP<Matrix, Vector> qp_solver;
            run_qp_solver(qp_solver);

            auto &&comm = Comm::get_default();

            Matrix A;
            Vector b;
            BoxConstraints<Vector> box;
            create_symm_lapl_test_data(comm, A, b, box);

            Vector x = 0 * b;

            qp_solver.set_box_constraints(box);
            qp_solver.verbose(false);
            qp_solver.max_it(n * 2);
            qp_solver.set_eig_comp_tol(1e-1);
            qp_solver.solve(A, b, x);
        }

        void MG_QR_test() {
            bool verbose = false;

            Vector rhs, x;
            Vector upper_bound, lower_bound;
            Matrix A, R, Q, Ih_fine, Rot;
            Matrix Ih1, Ih0;

            const std::string data_path = Utopia::instance().get("data_path");

            read(data_path + "/forQR/b", rhs);
            read(data_path + "/forQR/x", x);
            read(data_path + "/forQR/A", A);
            read(data_path + "/forQR/Q", Q);
            read(data_path + "/forQR/R", R);
            read(data_path + "/forQR/Rot", Rot);
            read(data_path + "/forQR/ub", upper_bound);
            read(data_path + "/forQR/lb", lower_bound);

            read(data_path + "/forQR/Ih", Ih_fine);
            read(data_path + "/forQR/I2h", Ih1);
            read(data_path + "/forQR/I3h", Ih0);

            x.set(1);

            auto num_levels = 3;

            // chop_abs(Q, 1e-7);

            // std::cout<<"A: "<< local_size(A).get(0) << "  \n";
            // std::cout<<"Q: "<< local_size(Q).get(0) << "  \n";
            // std::cout<<"R: "<< local_size(R).get(0) << ","<<local_size(R).get(1) <<
            // "  \n"; std::cout<<"I: "<< local_size(Ih_fine).get(0) << "  \n";
            // std::cout<<"rhs: "<< local_size(rhs).get(0) << "  \n";

            R = transpose(R);

            // version 1
            Matrix QtAQ = transpose(Q) * Rot * A * Rot * Q;
            Matrix QtIh = transpose(Q) * Rot * Ih_fine;
            Vector Qtrhs = transpose(Q) * Rot * rhs;
            Vector Qtx = transpose(Q) * Rot * x;

            // Matrix QtAQ  = Rot*A*Rot;
            // Matrix QtIh  = Rot* Ih_fine;
            // Vector Qtrhs = Rot *rhs;
            // Vector Qtx   = Rot *x;

            auto fine_smoother = std::make_shared<ProjectedGaussSeidelQR<Matrix, Vector>>();
            fine_smoother->set_R(R);  // Monotone

            auto coarse_smoother = std::make_shared<GaussSeidel<Matrix, Vector>>();
            auto direct_solver = std::make_shared<Factorization<Matrix, Vector>>("mumps", "lu");
            // MultigridQR<Matrix, Vector> multigrid(fine_smoother, coarse_smoother, direct_solver, num_levels);  // QR
            MonotoneMultigrid<Matrix, Vector> multigrid(fine_smoother, coarse_smoother, direct_solver);  // Monotone

            std::vector<std::shared_ptr<Transfer<Matrix, Vector>>> interpolation_operators;
            interpolation_operators.resize(num_levels - 1);
            interpolation_operators[1] =
                std::make_shared<IPTruncatedTransfer<Matrix, Vector>>(std::make_shared<Matrix>(QtIh));
            interpolation_operators[0] = std::make_shared<IPTransfer<Matrix, Vector>>(std::make_shared<Matrix>(Ih1));

            multigrid.set_transfer_operators(interpolation_operators);
            multigrid.max_it(40);
            multigrid.pre_smoothing_steps(3);
            multigrid.post_smoothing_steps(3);
            multigrid.verbose(verbose);
            // multigrid.verbose(true);

            // multigrid.mg_type(2);

            // This should be somewhere else...
            // multigrid.set_QR(Q, R);  // QR
            multigrid.set_box_constraints(make_box_constaints(make_ref(lower_bound), make_ref(upper_bound)));

            multigrid.solve(QtAQ, Qtrhs, Qtx);
            x = Rot * Q * Qtx;
            // x = Rot*Qtx;

            // write("x.m", x);
            // write("IX.m", Qtx);
            // disp(x);
        }

        void shifted_penalty_test() {
            ShiftedPenaltyQPSolver<Matrix> qp_solver;
            auto params =                                   //
                param_list(                                 //
                    param("penalty_param", 1e2),            //
                    param("verbose", true),                 //
                    param("linear_solver",                  //
                          param_list(                       //
                              param("ksp_type", "bcgs"),    //
                              param("pc_type", "bjacobi"),  //
                              param("verbose", true)        //
                              )                             //
                          )                                 //
                );

            qp_solver.read(params);
            run_qp_solver(qp_solver);
        }

        void run() {
            print_backend_info();
            UTOPIA_RUN_TEST(interior_point_qp_solver_test);
            UTOPIA_RUN_TEST(log_barrier_test);
            UTOPIA_RUN_TEST(log_barrier_qp_solver_test);
            UTOPIA_RUN_TEST(pg_test);
            UTOPIA_RUN_TEST(pcg_test);
            UTOPIA_RUN_TEST(ngs_test);
            UTOPIA_RUN_TEST(MPRGP_test);
            UTOPIA_RUN_TEST(nblockgs_test);
            UTOPIA_RUN_TEST(shifted_penalty_test);
        }

        void run_GS_QR() {
            if (mpi_world_size() > 1) return;

            print_backend_info();
            // UTOPIA_RUN_TEST(MG_QR_test);
        }

        QPSolverTest() : n(20) {}

        SizeType n = 20;
        bool verbose = false;
    };

#ifdef UTOPIA_ENABLE_PETSC
    // FIXME merge with the other once it is poperly implemented
    template <class Matrix, class Vector>
    class PQPSolverTest {
    public:
        using Traits = utopia::Traits<Matrix>;
        using Scalar = typename Traits::Scalar;
        using SizeType = typename Traits::SizeType;
        using Comm = typename Traits::Communicator;
        using IndexArray = typename Traits::IndexArray;
        using IndexSet = typename Traits::IndexSet;

        void run() {
            UTOPIA_RUN_TEST(MPRGP_DD);
            UTOPIA_RUN_TEST(MPRGP_diagonal_scaling);
            UTOPIA_RUN_TEST(MPRGP_curvature);
            UTOPIA_RUN_TEST(MPRGP_boundary_values);
            UTOPIA_RUN_TEST(MPRGP_inaccurate_eigenvalue);
            UTOPIA_RUN_TEST(MPRGP_kernels);
            UTOPIA_RUN_TEST(MPRGP_single_reduction);
            UTOPIA_RUN_TEST(MPRGP_multigrid);
            UTOPIA_RUN_TEST(BDD_multigrid_options);
            UTOPIA_RUN_TEST(BDD_local_solver_options);
            UTOPIA_RUN_TEST(BDD_skeleton);
            UTOPIA_RUN_TEST(BDD_optimality);
            UTOPIA_RUN_TEST(Schur_galerkin);
            UTOPIA_RUN_TEST(BDD_coarse_space);
            UTOPIA_RUN_TEST(BDD_coarse_space_nested);
            UTOPIA_RUN_TEST(BDD_coarse_space_reuse);
            UTOPIA_RUN_TEST(BDD_schur_profile);
            UTOPIA_RUN_TEST(poly_qp);
        }

        /**
         * Diffusion on a n x n grid with jumps in the coefficient. The boundary conditions are imposed by changing only
         * the rows, hence the matrix is not symmetric. The upper bound is imposed on one half of the domain.
         */
        static void create_diffusion_2D(const SizeType n,
                                        const Scalar boundary_value,
                                        Matrix &A,
                                        Vector &b,
                                        Vector &upper_bound) {
            auto &&comm = Comm::get_default();
            const SizeType n_dofs = n * n;

            A.sparse(layout(comm, Traits::decide(), Traits::decide(), n_dofs, n_dofs), 5, 4);
            b.zeros(row_layout(A));
            upper_bound.values(row_layout(A), 1000.);

            auto coeff = [n](const SizeType i, const SizeType j) -> Scalar {
                return ((8 * i) / n + (8 * j) / n) % 2 ? 100. : 1.;
            };

            auto r = row_range(A);
            Write<Matrix> w_A(A);
            Write<Vector> w_b(b), w_ub(upper_bound);

            for (SizeType dof = r.begin(); dof < r.end(); ++dof) {
                const SizeType i = dof / n;
                const SizeType j = dof % n;

                if (i == 0 || j == 0 || i == n - 1 || j == n - 1) {
                    A.set(dof, dof, 1.);
                    b.set(dof, boundary_value);
                    continue;
                }

                const SizeType neighbors[4][2] = {{i - 1, j}, {i + 1, j}, {i, j - 1}, {i, j + 1}};

                Scalar sum = 0;
                for (auto &nbr : neighbors) {
                    const Scalar k = 0.5 * (coeff(i, j) + coeff(nbr[0], nbr[1]));
                    A.set(dof, nbr[0] * n + nbr[1], -k);
                    sum += k;
                }

                A.set(dof, dof, sum);
                b.set(dof, 50. / (n * n));

                if (i > n / 2) {
                    upper_bound.set(dof, boundary_value + 0.01);
                }
            }
        }

        static void check_optimality(const Matrix &A,
                                     const Vector &b,
                                     const Vector &upper_bound,
                                     const Vector &x,
                                     const Scalar tol) {
            Vector r = A * x - b;

            SizeType n_active = 0, n_violations = 0;

            {
                auto r_view = const_local_view_device(r);
                auto x_view = const_local_view_device(x);
                auto ub_view = const_local_view_device(upper_bound);

                for (SizeType i = 0; i < x.local_size(); ++i) {
                    const Scalar gap = ub_view.get(i) - x_view.get(i);
                    const bool active = gap < 1e-12;

                    n_active += active;
                    n_violations += gap < -1e-12;
                    n_violations += active ? (r_view.get(i) > tol) : (std::abs(r_view.get(i)) > tol);
                }
            }

            // The problem is meaningful only if a part of the bounds is active
            utopia_test_assert(x.comm().sum(n_active) > 0);
            utopia_test_assert(x.comm().sum(n_violations) == 0);
        }

        void MPRGP_diagonal_scaling() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 0., A, b, upper_bound);

            SizeType iterations[2];

            for (int scaling = 0; scaling < 2; ++scaling) {
                MPRGP<Matrix, Vector> solver;
                auto params = param_list(param("use_diagonal_scaling", scaling == 1),
                                         param("atol", 1e-11),
                                         param("rtol", 1e-30),
                                         param("stol", 1e-30),
                                         param("max_it", 10000));
                solver.read(params);

                solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                Vector x(layout(b), 0.);
                utopia_test_assert(solver.solve(A, b, x));
                check_optimality(A, b, upper_bound, x, 1e-10);
                iterations[scaling] = solver.solution_status().iterates;
            }

            utopia_test_assert(iterations[1] < iterations[0]);
        }

        /// The matrix is not symmetric because the boundary conditions are imposed only on the rows
        void MPRGP_boundary_values() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            for (bool scaling : {false, true}) {
                auto params = param_list(param("use_diagonal_scaling", scaling),
                                         param("atol", 1e-11),
                                         param("rtol", 1e-30),
                                         param("stol", 1e-30),
                                         param("max_it", 10000));

                MPRGP<Matrix, Vector> solver;
                solver.read(params);
                solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                Vector x(layout(b), 0.);
                utopia_test_assert(solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().iterates < 10000);
                check_optimality(A, b, upper_bound, x, 1e-10);
            }
        }

        void MPRGP_curvature() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(8, 0., A, b, upper_bound);
            Vector x(layout(b), 0.);
            MPRGP<Matrix, Vector> solver;
            solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

            for (bool single : {true, false}) {
                auto options = param_list(param("single_reduction", single));
                solver.read(options);
                x.set(0.);
                solver.max_it(1);
                utopia_test_assert(!solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().reason == ConvergenceReason::DIVERGED_MAX_IT);
                solver.max_it(10000);
                x.set(0.);

                // A free direction, then a chopped gradient pointing into the box.
                A *= -1.;
                utopia_test_assert(!solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().reason == solver.negative_curvature);
                upper_bound.set(0.);
                solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));
                b *= -1.;
                x.set(0.);
                utopia_test_assert(!solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().reason == solver.negative_curvature);

                // Zero curvature with a nonzero projected gradient is not stationarity.
                A *= 0.;
                x.set(0.);
                utopia_test_assert(!solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().reason == solver.zero_curvature);
                b.set(0.);
                utopia_test_assert(solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().reason == ConvergenceReason::CONVERGED_FNORM_ABS);
                if (single) {
                    create_diffusion_2D(8, 0., A, b, upper_bound);
                    solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));
                }
            }

            // A nominal upper gap of 1e5 means no contact constraint in Moonolith.
            auto params = param_list(param("curvature_infinity", 1e5));
            solver.read(params);
            upper_bound.set(1e5);
            solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));
            b.set(1.);
            x.set(0.);
            utopia_test_assert(!solver.solve(A, b, x));
            utopia_test_assert(solver.solution_status().reason == solver.zero_curvature);
            utopia_test_assert(norm2(x) == 0.);
            upper_bound.set(0.);
            Vector lower_bound(layout(b), -1.);
            solver.set_box_constraints(BoxConstraints<Vector>(make_ref(lower_bound), make_ref(upper_bound)));
            for (const Scalar sign : {-1., 1.}) {
                b.set(sign);
                // Flat free direction and flat chopped gradient, both with a finite blocking bound.
                for (const Scalar start : {-0.5, sign < 0 ? 0. : -1.}) {
                    x.set(start);
                    utopia_test_assert(solver.solve(A, b, x));
                    utopia_test_assert(norm2(x - (sign < 0 ? lower_bound : upper_bound)) < 1e-12);
                }
            }

            // A first direction with a tiny negative eigenvalue is flat at the operator scale.
            Vector diagonal(layout(b), 1.);
            b.set(0.);
            {
                Write<Vector> wd(diagonal), wb(b);
                if (range(b).inside(0)) {
                    diagonal.set(0, -std::numeric_limits<Scalar>::epsilon());
                    b.set(0, -0.25);
                }
            }
            A = diag(diagonal);
            x.set(0.);
            utopia_test_assert(solver.solve(A, b, x));
            utopia_test_assert(solver.solution_status().iterates > 1);
            utopia_test_assert(std::abs(sum(x) + 1.) < 1e-12);
        }

        // The solver has to converge also if the largest eigenvalue is underestimated
        void MPRGP_inaccurate_eigenvalue() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 0., A, b, upper_bound);

            for (bool scaling : {false, true}) {
                MPRGP<Matrix, Vector> solver;
                auto params = param_list(param("use_diagonal_scaling", scaling),
                                         param("eig_comp_tol", 1e30),
                                         param("power_method_max_it", 0),
                                         param("atol", 1e-11),
                                         param("rtol", 1e-30),
                                         param("stol", 1e-30),
                                         param("max_it", 10000));
                solver.read(params);
                solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                Vector x(layout(b), 0.);
                utopia_test_assert(solver.solve(A, b, x));
                utopia_test_assert(solver.solution_status().iterates < 10000);
                check_optimality(A, b, upper_bound, x, 1e-10);
            }
        }

        /// The fused passes compute the same as the single operations
        void MPRGP_kernels() {
            using Kernels = utopia::MPRGPKernels<Vector>;
            static_assert(Kernels::enabled, "The PETSc backend has the fused passes");

            auto &&comm = Comm::get_default();

            // With more than one process the last one has no entries
            const bool is_empty = comm.size() > 1 && comm.rank() == comm.size() - 1;
            auto vl = layout(comm, is_empty ? 0 : 57, Traits::determine());

            auto fill = [&](Vector &v, const int seed) {
                v.zeros(vl);
                auto v_view = view_device(v);
                parallel_for(
                    range_device(v),
                    UTOPIA_LAMBDA(const SizeType i) { v_view.set(i, ((i * 7919 + seed * 104729) % 101 - 50.) / 10.); });
            };

            Vector x, g, p, Ap, lb(vl, -3.), ub(vl, 2.), ref_fi(vl, 0.), ref_beta(vl, 0.), fi(vl, 0.), beta(vl, 0.);
            Vector h1(vl, 0.), h2(vl, 0.), d, diff;
            fill(x, 1);
            fill(g, 2);
            fill(p, 3);
            fill(Ap, 4);

            MPRGP<Matrix, Vector> solver;
            solver.project(lb, ub, x);

            auto same = [&](const Vector &a, const Vector &b) {
                diff = a - b;
                return norm2(diff) <= 1e-13 * (1 + norm2(b));
            };

            // For all the entries, and where nothing limits the step
            for (const Scalar scale : {1., 0.}) {
                Vector q = scale * p;
                Scalar q_Ap, g_q, q_q, alpha;
                Kernels::curvature(x, g, q, Ap, lb, ub, q_Ap, g_q, q_q, alpha);
                utopia_test_assert(approxeq(q_q, Scalar(dot(q, q)), 1e-10));
                utopia_test_assert(approxeq(q_Ap, Scalar(dot(q, Ap)), 1e-10));
                utopia_test_assert(approxeq(g_q, Scalar(dot(g, q)), 1e-10));
                utopia_test_assert(alpha == solver.get_alpha_f(x, q, lb, ub, h1, h2));
            }

            // Some entries are at the bounds before the step, and some are not
            Scalar sums[3], ref[2];
            const Scalar alpha = 1e-2;
            Vector ref_x = x, ref_g = g;

            for (bool with_step : {false, true}) {
                if (with_step) {
                    ref_x -= alpha * p;
                    ref_g -= alpha * Ap;
                    Kernels::step(alpha, p, Ap, lb, ub, x, g, fi, beta, sums[0], sums[1]);
                } else {
                    Kernels::split(lb, ub, x, g, fi, beta, sums[0], sums[1]);
                }

                solver.get_fi(ref_x, ref_g, lb, ub, ref_fi);
                solver.get_beta(ref_x, ref_g, lb, ub, ref_beta);
                utopia_test_assert(same(x, ref_x));
                utopia_test_assert(same(g, ref_g));
                utopia_test_assert(same(fi, ref_fi));
                utopia_test_assert(same(beta, ref_beta));
                utopia_test_assert(norm2(ref_fi) > 0);

                d = g;
                sums[2] = Kernels::mask_and_dot(true, x, lb, ub, Ap, d);
                utopia_test_assert(same(d, ref_fi));

                Kernels::sum(x, 3, sums);
                ref[0] = norm2(ref_fi);
                ref[1] = norm2(ref_beta);
                utopia_test_assert(approxeq(sums[0], ref[0] * ref[0], 1e-9));
                utopia_test_assert(approxeq(sums[1], ref[1] * ref[1], 1e-9));
                utopia_test_assert(approxeq(sums[2], Scalar(dot(ref_fi, Ap)), 1e-9));

                if (!with_step) utopia_test_assert(ref[1] > 0);
            }

            Vector ref_p = fi - Scalar(0.3) * p;
            Kernels::direction(fi, 0.3, p);
            utopia_test_assert(same(p, ref_p));
        }

        /// One reduction for each step: the same solution, and about the same number of iterations
        void MPRGP_single_reduction() {
            for (const double boundary_value : {0., 1.}) {
                Matrix A;
                Vector b, upper_bound;
                create_diffusion_2D(40, boundary_value, A, b, upper_bound);

                for (const bool scaling : {false, true}) {
                    // Without recomputing, with the default, and computing A p for each step
                    Vector reference;
                    SizeType reference_iterations = 0;

                    for (const int recompute_every : {0, 1000000, 50, 1}) {
                        MPRGP<Matrix, Vector> solver;
                        auto params = param_list(param("use_diagonal_scaling", scaling),
                                                 param("single_reduction", recompute_every > 0),
                                                 param("recompute_every", recompute_every),
                                                 param("atol", 1e-11),
                                                 param("rtol", 1e-30),
                                                 param("stol", 1e-30),
                                                 param("max_it", 10000));
                        solver.read(params);
                        solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                        Vector x(layout(b), 0.);
                        utopia_test_assert(solver.solve(A, b, x));
                        check_optimality(A, b, upper_bound, x, 1e-10);

                        const SizeType iterations = solver.solution_status().iterates;

                        std::stringstream ss;
                        ss << "MPRGP, boundary value " << boundary_value << ", scaling " << scaling << ", "
                           << (recompute_every ? "single reduction, A p every " + std::to_string(recompute_every)
                                               : std::string("two reductions"))
                           << ": " << iterations << " iterations\n";
                        x.comm().root_print(ss.str(), utopia::out().stream());

                        if (recompute_every == 0) {
                            reference = x;
                            reference_iterations = iterations;
                        } else {
                            x -= reference;
                            utopia_test_assert(Scalar(norm_infty(x)) < 1e-9);
                            // The loop with two reductions also varies by about 10 % with the number of processes, because the
                            // expansion steps depend on the rounding errors
                            utopia_test_assert(iterations <= reference_iterations + reference_iterations / 4);
                        }
                    }
                }
            }
        }

        void MPRGP_multigrid() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            auto params = param_list(param("infinity", 100.),
                                     param("atol", 1e-11),
                                     param("rtol", 1e-30),
                                     param("stol", 1e-30),
                                     param("max_it", 10000));

            auto solve = [&](MPRGP<Matrix, Vector> &solver) -> SizeType {
                solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                Vector x(layout(b), 0.);
                utopia_test_assert(solver.solve(A, b, x));
                check_optimality(A, b, upper_bound, x, 1e-10);
                return solver.solution_status().iterates;
            };

            MPRGP<Matrix, Vector> plain;
            plain.read(params);

            MultigridMPRGP multigrid;
            multigrid.read(params);

            // The settings have to be copied
            std::unique_ptr<MultigridMPRGP> cloned(multigrid.clone());

            const SizeType iterations = solve(multigrid);
            const SizeType plain_iterations = solve(plain);
            utopia_test_assert(iterations < plain_iterations);
            utopia_test_assert(iterations == solve(*cloned));

            // With a near null space. The second mode depends on the first one, and has to be dropped.
            auto ones = std::make_shared<Vector>(layout(b), 1.);
            auto twos = std::make_shared<Vector>(layout(b), 2.);
            auto linear = std::make_shared<Vector>(layout(b), 0.);
            {
                auto view = view_device(*linear);
                parallel_for(
                    range_device(*linear), UTOPIA_LAMBDA(const SizeType i) { view.set(i, (i % 40) / 39.); });
            }

            for (const auto &modes : std::vector<std::vector<std::shared_ptr<Vector>>>{{ones, twos}, {ones, linear}}) {
                MultigridMPRGP with_modes;
                with_modes.read(params);
                with_modes.set_near_null_space(modes);
                const SizeType iterations_with_modes = solve(with_modes);
                utopia_test_assert(iterations_with_modes < plain_iterations);

                if (verbose && A.comm().rank() == 0) {
                    utopia::out() << "MPRGP multigrid with modes: " << iterations_with_modes << " iterations, without "
                                  << iterations << ", diagonal " << plain_iterations << "\n";
                }
            }
        }

        void BDD_skeleton() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            SizeType size[2];

            for (int one_sided = 0; one_sided < 2; ++one_sided) {
                BDDOperator<Matrix, Vector> op;
                auto params = param_list(param("one_sided_interface", one_sided == 1));
                op.read(params);

                utopia_test_assert(op.initialize(make_ref(A)));
                utopia_test_assert(op.initialize(make_ref(b)));
                size[one_sided] = op.size().get(0);

                // The operator is symmetric even if the matrix is not
                Vector v(op.vector_layout(), 0.), w, S_v, S_w;
                {
                    auto v_view = view_device(v);
                    parallel_for(
                        range_device(v), UTOPIA_LAMBDA(const SizeType i) { v_view.set(i, (i * 7919) % 101 - 50.); });
                }

                w = op.righthand_side();
                op.apply(v, S_v);
                op.apply(w, S_w);

                const Scalar w_S_v = dot(w, S_v);
                const Scalar v_S_w = dot(v, S_w);
                const Scalar scale = norm2(v) * norm2(S_w);
                utopia_test_assert(std::abs(w_S_v - v_S_w) < 1e-12 * scale);
            }

            if (A.comm().size() == 1) {
                utopia_test_assert(size[0] == size[1]);
            } else {
                utopia_test_assert(size[1] < size[0]);
            }
        }

        void BDD_optimality() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            for (bool one_sided : {false, true}) {
                SizeType iterations_without = 0;

                for (std::string preconditioner : {"none", "inv_diag", "multigrid"}) {
                    auto inner_solver = std::make_shared<MPRGP<Matrix, Vector>>();
                    BDDQPSolver<Matrix, Vector> solver(inner_solver);
                    auto params = param_list(param("infinity", 100.),
                                             param("one_sided_interface", one_sided),
                                             param("use_preconditioner", preconditioner != "none"),
                                             param("preconditioner_type", preconditioner),
                                             param("inner_solver",
                                                   param_list(param("atol", 1e-11),
                                                              param("rtol", 1e-30),
                                                              param("stol", 1e-30),
                                                              param("max_it", 10000))));
                    solver.read(params);

                    solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                    Vector x(layout(b), 0.);
                    utopia_test_assert(solver.solve(A, b, x));
                    check_optimality(A, b, upper_bound, x, 1e-9);

                    const SizeType iterations = inner_solver->solution_status().iterates;

                    if (preconditioner == "none") {
                        iterations_without = iterations;
                    } else if (preconditioner == "multigrid") {
                        // With the diagonal this is not guaranteed, since the expansion steps dominate here
                        utopia_test_assert(iterations < iterations_without);
                    }

                    if (verbose && A.comm().rank() == 0) {
                        utopia::out() << "BDD one_sided: " << one_sided << ", " << preconditioner << ": " << iterations
                                      << " iterations\n";
                    }
                }
            }
        }

        // The multigrid hierarchy and the local blocks are reused for the second matrix
        void BDD_multigrid_options() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            Matrix A_2 = 2. * A;
            Vector b_2 = 2. * b;

            std::vector<int> blocks{0};
#ifdef UTOPIA_ENABLE_METIS
            blocks.push_back(3);
#endif  // UTOPIA_ENABLE_METIS

            for (int num_blocks : blocks) {
                for (bool one_sided : {false, true}) {
                    for (std::string finest_level : {"full", "skeleton"}) {
                        BDDQPSolver<Matrix, Vector> solver(std::make_shared<MPRGP<Matrix, Vector>>());
                        auto params = param_list(param("infinity", 100.),
                                                 param("num_blocks", num_blocks),
                                                 param("one_sided_interface", one_sided),
                                                 param("use_preconditioner", true),
                                                 param("preconditioner_type", "multigrid"),
                                                 param("multigrid", param_list(param("finest_level", finest_level))),
                                                 param("inner_solver",
                                                       param_list(param("atol", 1e-11),
                                                                  param("rtol", 1e-30),
                                                                  param("stol", 1e-30),
                                                                  param("max_it", 10000))));
                        solver.read(params);
                        solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                        Vector x(layout(b), 0.);
                        utopia_test_assert(solver.solve(A, b, x));
                        check_optimality(A, b, upper_bound, x, 1e-9);

                        x.set(0.);
                        utopia_test_assert(solver.solve(A_2, b_2, x));
                        check_optimality(A_2, b_2, upper_bound, x, 1e-9);
                    }
                }
            }
        }

        // The Galerkin product of the Schur complement against Z^T (S z_j) for each column z_j of Z
        void Schur_galerkin() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(20, 1., A, b, upper_bound);

            // Eliminate the dofs that are not coupled with other processes, so that A_II is local. The dofs with
            // boundary conditions (rows with the diagonal only) stay in the skeleton, and Z is zero there, as in
            // BDDOperator.
            auto rr = A.row_range();
            std::vector<bool> coupled(A.local_rows(), false), constrained(A.local_rows(), true);
            A.read([&](const SizeType i, const SizeType j, const Scalar value) {
                if (!rr.inside(j)) coupled[i - rr.begin()] = true;
                if (i != j && value != 0.) constrained[i - rr.begin()] = false;
            });

            IndexArray eliminated;
            std::vector<bool> zero_row;
            for (SizeType i = 0; i < SizeType(coupled.size()); ++i) {
                // Leave some interior dofs in the skeleton as well
                if (!coupled[i] && !constrained[i] && (i % 7) != 0) {
                    eliminated.push_back(i + rr.begin());
                } else {
                    zero_row.push_back(constrained[i]);
                }
            }

            SchurComplement<PetscMatrix> schur;
            utopia_test_assert(schur.initialize_from_selection(A, eliminated));

            auto S_layout = row_layout(*schur.reduced_matrix());
            const SizeType n_skeleton = S_layout.local_size();
            const int columns_per_process = 3;

            Mat z = nullptr;
            MatCreateAIJ(A.comm().get(),
                         n_skeleton,
                         columns_per_process,
                         PETSC_DETERMINE,
                         PETSC_DETERMINE,
                         columns_per_process,
                         nullptr,
                         columns_per_process,
                         nullptr,
                         &z);

            PetscInt row_begin = 0, column_begin = 0, n_columns = 0;
            MatGetOwnershipRange(z, &row_begin, nullptr);
            MatGetOwnershipRangeColumn(z, &column_begin, nullptr);
            utopia_test_assert(SizeType(zero_row.size()) == n_skeleton);
            for (SizeType i = 0; i < n_skeleton; ++i) {
                if (zero_row[i]) continue;

                for (int m = 0; m < columns_per_process; ++m) {
                    const PetscInt row = row_begin + i, col = column_begin + m;
                    const PetscScalar value = std::sin(0.1 * (row + 1) * (m + 1)) + (m == 0 ? 1. : 0.);
                    MatSetValue(z, row, col, value, ADD_VALUES);
                }

                // One column of the next process, to check the coupling between processes
                const PetscInt row = row_begin + i;
                MatGetSize(z, nullptr, &n_columns);
                const PetscInt col = (column_begin + columns_per_process) % n_columns;
                MatSetValue(z, row, col, 0.5, ADD_VALUES);
            }
            MatAssemblyBegin(z, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(z, MAT_FINAL_ASSEMBLY);

            Matrix Z(A.comm()), coarse(A.comm());
            Z.own(z);
            utopia_test_assert(schur.galerkin(Z, coarse));

            // S Z alone, column by column against the operator
            Matrix S_Z(A.comm());
            utopia_test_assert(schur.multiply(Z, S_Z));

            Vector z_j(S_layout, 0.), S_z_j(S_layout, 0.), S_Z_j(S_layout, 0.);
            Vec expected = nullptr, computed = nullptr;
            MatCreateVecs(coarse.raw_type(), &computed, &expected);

            Scalar max_error = 0., max_value = 0., max_s_z_error = 0., max_s_z = 0.;
            for (PetscInt j = 0; j < n_columns; ++j) {
                MatGetColumnVector(Z.raw_type(), z_j.raw_type(), j);
                schur.apply(z_j, S_z_j);
                MatMultTranspose(Z.raw_type(), S_z_j.raw_type(), expected);
                MatGetColumnVector(coarse.raw_type(), computed, j);

                MatGetColumnVector(S_Z.raw_type(), S_Z_j.raw_type(), j);
                PetscReal norm_s_z = 0., norm_s_z_error = 0.;
                VecNorm(S_z_j.raw_type(), NORM_INFINITY, &norm_s_z);
                VecAXPY(S_Z_j.raw_type(), -1., S_z_j.raw_type());
                VecNorm(S_Z_j.raw_type(), NORM_INFINITY, &norm_s_z_error);
                max_s_z_error = std::max(max_s_z_error, Scalar(norm_s_z_error));
                max_s_z = std::max(max_s_z, Scalar(norm_s_z));

                PetscReal norm_expected = 0., norm_error = 0.;
                VecNorm(expected, NORM_INFINITY, &norm_expected);
                VecAXPY(computed, -1., expected);
                VecNorm(computed, NORM_INFINITY, &norm_error);
                max_error = std::max(max_error, Scalar(norm_error));
                max_value = std::max(max_value, Scalar(norm_expected));
            }

            VecDestroy(&computed);
            VecDestroy(&expected);

            if (verbose && A.comm().rank() == 0) {
                utopia::out() << "Schur galerkin: max error " << max_error << ", max value " << max_value
                              << "; S Z: max error " << max_s_z_error << ", max value " << max_s_z << "\n";
            }

            utopia_test_assert(max_error <= 1e-10 * max_value);
            utopia_test_assert(max_s_z_error <= 1e-10 * max_s_z);
        }

        // Diagonal scaling plus coarse spaces built from the constant vector, the near null space of the diffusion
        void BDD_coarse_space() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            auto ones = std::make_shared<Vector>(layout(b), 1.);
            std::vector<std::shared_ptr<Vector>> modes{ones};

            std::vector<int> blocks{0};
#ifdef UTOPIA_ENABLE_METIS
            blocks.push_back(4);
#endif  // UTOPIA_ENABLE_METIS

            for (int num_blocks : blocks) {
                for (std::string groups : {"", "1", "1,2", "socket", "1,socket,node"}) {
                    // The exchanges of the additive combination give the same preconditioner, up to rounding
                    for (std::string variant : {"additive auto", "additive allgather", "additive allreduce",
                                                "multiplicative allreduce"}) {
                        const std::string combination = variant.substr(0, variant.find(' '));
                        const std::string exchange = variant.substr(variant.find(' ') + 1);
                        const bool block_modes = groups != "1";
                        auto inner_solver = std::make_shared<MPRGP<Matrix, Vector>>();
                        BDDQPSolver<Matrix, Vector> solver(inner_solver);
                        auto params = param_list(param("infinity", 100.),
                                                 param("num_blocks", num_blocks),
                                                 param("one_sided_interface", true),
                                                 param("use_preconditioner", true),
                                                 param("preconditioner_type", "coarse"),
                                                 param("coarse_space",
                                                       param_list(param("groups", groups),
                                                                  param("block_modes", block_modes),
                                                                  param("combination", combination),
                                                                  param("exchange", exchange),
                                                                  param("verbose", verbose))),
                                                 param("inner_solver",
                                                       param_list(param("atol", 1e-11),
                                                                  param("rtol", 1e-30),
                                                                  param("stol", 1e-30),
                                                                  param("max_it", 10000))));
                        solver.read(params);
                        solver.set_near_null_space(modes);
                        solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                        Vector x(layout(b), 0.);
                        utopia_test_assert(solver.solve(A, b, x));
                        check_optimality(A, b, upper_bound, x, 1e-9);

                        if (verbose && A.comm().rank() == 0) {
                            utopia::out() << "BDD coarse, blocks " << num_blocks << ", groups \"" << groups
                                          << "\", block modes " << block_modes << ", " << variant << ": "
                                          << inner_solver->solution_status().iterates << " iterations\n";
                        }
                    }
                }
            }
        }

        // One exchange for all levels gives the same preconditioner as one exchange for each level
        void BDD_coarse_space_nested() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            // Several functions per block and group: the constant and the linear functions
            std::vector<std::shared_ptr<Vector>> modes;
            for (int p = 0; p < 3; ++p) {
                auto mode = std::make_shared<Vector>(layout(b), 1.);
                auto r = range(*mode);
                Write<Vector> write(*mode);
                for (SizeType dof = r.begin(); dof < r.end(); ++dof) {
                    if (p == 1) mode->set(dof, (dof % 40) / 40.);
                    if (p == 2) mode->set(dof, (dof / 40) / 40.);
                }
                modes.push_back(mode);
            }

            std::vector<int> blocks{0};
#ifdef UTOPIA_ENABLE_METIS
            blocks.push_back(4);
#endif  // UTOPIA_ENABLE_METIS

            for (int num_blocks : blocks) {
                for (std::string groups : {"", "1", "2", "1,2", "2,4", "1,2,4", "socket", "1,socket,node"}) {
                    for (bool block_modes : {true, false}) {
                        if (groups.empty() && !block_modes) continue;

                        std::vector<std::shared_ptr<SkeletonCoarseSpace>> coarse;
                        std::vector<std::shared_ptr<MPRGP<Matrix, Vector>>> inner;
                        std::vector<SizeType> iterations;
                        std::vector<std::pair<std::string, std::string>> variants{
                            {"allreduce", "none"}, {"nested", "none"}, {"nested", "double"}, {"nested", "single"}};
                        if (DenseBlockInverse::is_half_available()) variants.push_back({"nested", "half"});
                        for (auto &variant : variants) {
                            auto inner_solver = std::make_shared<MPRGP<Matrix, Vector>>();
                            BDDQPSolver<Matrix, Vector> solver(inner_solver);
                            auto params = param_list(param("infinity", 100.),
                                                     param("num_blocks", num_blocks),
                                                     param("one_sided_interface", true),
                                                     param("use_preconditioner", true),
                                                     param("preconditioner_type", "coarse"),
                                                     param("coarse_space",
                                                           param_list(param("groups", groups),
                                                                      param("block_modes", block_modes),
                                                                      param("exchange", variant.first),
                                                                      param("block_inverse", variant.second),
                                                                      param("factor_processes", int(coarse.size())),
                                                                      param("verbose", verbose))),
                                                     param("inner_solver",
                                                           param_list(param("atol", 1e-11),
                                                                      param("rtol", 1e-30),
                                                                      param("stol", 1e-30),
                                                                      param("max_it", 10000))));
                            solver.read(params);
                            solver.set_near_null_space(modes);
                            solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                            Vector x(layout(b), 0.);
                            utopia_test_assert(solver.solve(A, b, x));
                            check_optimality(A, b, upper_bound, x, 1e-9);

                            coarse.push_back(
                                std::dynamic_pointer_cast<SkeletonCoarseSpace>(inner_solver->face_preconditioner()));
                            utopia_test_assert(coarse.back() != nullptr);
                            inner.push_back(inner_solver);
                            iterations.push_back(inner_solver->solution_status().iterates);
                        }

                        // More than two applications, because two buffers alternate
                        for (std::size_t v = 1; v < variants.size(); ++v) {
                            Scalar error = 0.;
                            for (int k = 1; k <= 5; ++k) {
                                Vector r(layout(*coarse[0]->inverse_diagonal()), 0.), z_reference, z;
                                {
                                    auto rr = range(r);
                                    Write<Vector> write(r);
                                    for (SizeType i = rr.begin(); i < rr.end(); ++i) {
                                        r.set(i, std::sin(Scalar(k * i + k)));
                                    }
                                }
                                utopia_test_assert(coarse[0]->apply(r, z_reference));
                                utopia_test_assert(coarse[v]->apply(r, z));
                                const Scalar size = norm_infty(z_reference);
                                z -= z_reference;
                                error = std::max(error, Scalar(norm_infty(z)) / size);
                            }

                            const std::string precision = variants[v].second;
                            if (verbose && A.comm().rank() == 0) {
                                utopia::out() << "BDD nested, blocks " << num_blocks << ", groups \"" << groups
                                              << "\", block modes " << block_modes << ", inverse " << precision
                                              << ": difference " << error << ", " << iterations[v]
                                              << " iterations, reference " << iterations[0] << "\n";
                            }
                            utopia_test_assert(error < (precision == "half" ? 1e-1 : precision == "single" ? 1e-4 : 1e-10));
                        }
                    }
                }
            }
        }

        // The timed products of the Schur complement give the same result, also if the matrix changes
        void BDD_schur_profile() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);
            Matrix A_scaled = 3. * A;
            Vector b_scaled = 3. * b;

            Vector reference;
            // The first run has separate exchanges for A_IG and A_GG
            for (int variant = 0; variant < 4; ++variant) {
                const bool profile = variant % 2;
                const bool shared_exchange = variant / 2;
                auto inner_solver = std::make_shared<MPRGP<Matrix, Vector>>();
                BDDQPSolver<Matrix, Vector> solver(inner_solver);
                auto params = param_list(param("infinity", 100.),
                                         param("one_sided_interface", true),
                                         param("use_preconditioner", true),
                                         param("schur_complement",
                                               param_list(param("profile", profile),
                                                          param("shared_exchange", shared_exchange))),
                                         param("inner_solver",
                                               param_list(param("atol", 1e-11),
                                                          param("rtol", 1e-30),
                                                          param("stol", 1e-30),
                                                          param("max_it", 10000))));
                solver.read(params);
                solver.set_box_constraints(make_upper_bound_constraints(make_ref(upper_bound)));

                Vector x(layout(b), 0.);
                utopia_test_assert(solver.solve(A, b, x));
                check_optimality(A, b, upper_bound, x, 1e-9);

                if (variant == 0) {
                    reference = x;
                } else {
                    Vector difference = reference - x;
                    utopia_test_assert(Scalar(norm_infty(difference)) < 1e-9);
                }

                x.set(0.);
                utopia_test_assert(solver.solve(A_scaled, b_scaled, x));
                check_optimality(A_scaled, b_scaled, upper_bound, x, 1e-9);
            }
        }

        // The coarse space is kept if only the values of the matrix change, and computed again if the skeleton changes
        void BDD_coarse_space_reuse() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            // Same solution, but the kept coarse matrices are wrong by a factor
            Matrix A_scaled = 3. * A;
            Vector b_scaled = 3. * b;

            // Fewer dofs with bounds, hence another skeleton
            Vector other_bound(layout(b), 1000.);
            {
                auto r = range(other_bound);
                Read<Vector> read(upper_bound);
                Write<Vector> write(other_bound);
                for (SizeType dof = r.begin(); dof < r.end(); ++dof) {
                    if (dof / 40 > 28) other_bound.set(dof, upper_bound.get(dof));
                }
            }

            std::vector<std::shared_ptr<Vector>> modes{std::make_shared<Vector>(layout(b), 1.)};

            for (bool reuse : {false, true}) {
                for (std::string combination : {"additive", "multiplicative"}) {
                    auto inner_solver = std::make_shared<MPRGP<Matrix, Vector>>();
                    BDDQPSolver<Matrix, Vector> solver(inner_solver);
                    auto params = param_list(param("infinity", 100.),
                                             param("determine_boolean_selector", true),
                                             param("one_sided_interface", true),
                                             param("use_preconditioner", true),
                                             param("preconditioner_type", "coarse"),
                                             param("coarse_space",
                                                   param_list(param("groups", "1,2"),
                                                              param("combination", combination),
                                                              param("reuse", reuse),
                                                              param("verbose", verbose))),
                                             param("inner_solver",
                                                   param_list(param("atol", 1e-11),
                                                              param("rtol", 1e-30),
                                                              param("stol", 1e-30),
                                                              param("max_it", 10000))));
                    solver.read(params);
                    solver.set_near_null_space(modes);

                    auto solve = [&](const Matrix &mat, const Vector &rhs, const Vector &bound, const int num_setups) {
                        solver.set_box_constraints(make_upper_bound_constraints(std::make_shared<Vector>(bound)));
                        Vector x(layout(rhs), 0.);
                        utopia_test_assert(solver.solve(mat, rhs, x));
                        utopia_test_assert(inner_solver->solution_status().iterates < 10000);
                        check_optimality(mat, rhs, bound, x, 1e-9);

                        auto coarse = std::dynamic_pointer_cast<SkeletonCoarseSpace>(inner_solver->face_preconditioner());
                        utopia_test_assert(coarse != nullptr);
                        utopia_test_assert(coarse->num_setups() == num_setups);

                        if (verbose && mat.comm().rank() == 0) {
                            utopia::out() << "BDD coarse " << combination << ", reuse " << reuse << ": "
                                          << inner_solver->solution_status().iterates << " iterations, "
                                          << coarse->num_setups() << " setups\n";
                        }
                    };

                    solve(A, b, upper_bound, 1);
                    solve(A_scaled, b_scaled, upper_bound, reuse ? 1 : 2);
                    solve(A, b, other_bound, reuse ? 2 : 3);
                    solve(A_scaled, b_scaled, other_bound, reuse ? 2 : 4);
                }
            }
        }

        // The local solves in single or half precision perturb the matrix of the QP. As in the Newton method, the
        // residual is computed in double precision, hence the sequence of QPs converges to the solution of the original
        // problem.
        void BDD_local_solver_options() {
            Matrix A;
            Vector b, upper_bound;
            create_diffusion_2D(40, 1., A, b, upper_bound);

            std::vector<int> block_sizes{0};
#ifdef UTOPIA_ENABLE_METIS
            block_sizes.push_back(50);
#endif  // UTOPIA_ENABLE_METIS

            std::vector<std::string> factorizations{"auto"};
            std::vector<std::string> precisions{"double"};

            if (CholmodSolver::is_available()) {
                factorizations = {"auto", "simplicial", "supernodal"};
            }

            if (CholmodSolver::is_single_precision_available()) {
                precisions.push_back("single");
            }

            // The local solvers: the factorization (cholmod if available) in its precisions and factorizations, and
            // the explicit block inverses in all precisions
            struct LocalSolver {
                std::string package, factorization, precision;
            };

            std::vector<LocalSolver> local_solvers;
            for (auto &factorization : factorizations) {
                for (auto &precision : precisions) {
                    local_solvers.push_back({CholmodSolver::is_available() ? "cholmod" : "", factorization, precision});
                }
            }

            std::vector<std::string> inverse_precisions{"double", "single"};
            if (BlockInverseSolver::is_half_precision_available()) {
                inverse_precisions.push_back("half");
            }

            for (auto &precision : inverse_precisions) {
                local_solvers.push_back({"block_inverse", "", precision});
            }

            for (int block_size : block_sizes) {
                for (auto &local : local_solvers) {
                    const std::string &precision = local.precision;
                    auto schur_complement = param_list(param("precision", precision));

                    if (local.package == "cholmod") {
                        schur_complement.set("solver_package", "cholmod");
                        schur_complement.set("type", "cholesky");
                        schur_complement.set("factorization", local.factorization);
                    } else if (local.package == "block_inverse") {
                        schur_complement.set("solver_package", "block_inverse");
                    }

                    BDDQPSolver<Matrix, Vector> solver(std::make_shared<MPRGP<Matrix, Vector>>());
                    auto params = param_list(param("infinity", 100.),
                                             param("target_block_size", block_size),
                                             param("one_sided_interface", true),
                                             param("use_preconditioner", true),
                                             param("preconditioner_type", "inv_diag"),
                                             param("schur_complement", std::move(schur_complement)),
                                             param("inner_solver",
                                                   param_list(param("atol", 1e-11),
                                                              param("rtol", 1e-30),
                                                              param("stol", 1e-30),
                                                              param("max_it", 10000))));
                    solver.read(params);

                    Vector x(layout(b), 0.);
                    // The reduced precision perturbs the operator: the outer iteration corrects it
                    const int n_steps = precision == "double" ? 1 : (precision == "single" ? 4 : 8);

                    for (int k = 0; k < n_steps; ++k) {
                        Vector r = b - A * x;
                        Vector gap = upper_bound - x;
                        Vector correction(layout(b), 0.);

                        solver.set_box_constraints(make_upper_bound_constraints(make_ref(gap)));
                        utopia_test_assert(solver.solve(A, r, correction));
                        x += correction;
                    }

                    check_optimality(A, b, upper_bound, x, 1e-9);
                }
            }
        }

        bool verbose{Utopia::instance().verbose()};

        void MPRGP_DD() {
            auto &&comm = Comm::get_default();

            static const bool verbose = false;
            // static const bool verbose = Traits::Backend == PETSC;

            Matrix A;
            Vector b;
            BoxConstraints<Vector> box;

            Vector oracle;
            std::stringstream c_ss;
            Chrono c;

            if (true) {
                c.start();

                SizeType n = 100;
                QPSolverTest<Matrix, Vector>::create_symm_lapl_test_data(comm, A, b, box, n, true);

                c.stop();
                c_ss << "Problem initialization\n" << c << "\n";

                // if (n <= 1e5) {
                //     c.start();
                //     Factorization<Matrix, Vector> solver;
                //     solver.solve(A, b, oracle);
                //     c.stop();
                //     c_ss << "Direct solver\n" << c << "\n";
                // }

            } else {
                c.start();

                // Path dir = "../data/test/CG_DD/mats_tests_2d_tri3";
                // Path dir = "../data/test/CG_DD/diffusion3d_P1_531k";
                Path dir = "../data/test/CG_DD/diffusion3d_P1_69k";
                // Path dir = "../data/test/CG_DD/diffusion2d_P2_103k";
                read(dir / "A", A);
                read(dir / "b", b);
                read(dir / "x", oracle);

                c.stop();
                c_ss << "Read problem from disk\n" << c << "\n";
            }

            ///////////////////////////////////////////////////////////////

            c.start();

            Vector x(layout(b), 0.);

            auto params = param_list(param("inner_solver",
                                           param_list(param("verbose", verbose),
                                                      param("atol", 1e-10),
                                                      param("rtol", 1e-10),
                                                      param("stol", 1e-10),
                                                      param("max_it", 2000))));

            // Test MFKSP
            if (false) {
                params.set("type", "ksp");
                params.set("pc_type", "none");
                params.set("ksp_type", "gmres");

                // params.set("type", "bcgs");
            }

            // params.set("use_preconditioner", true);
            // params.set("preconditioner_type", "amg");
            params.set("verbose", verbose);
            params.set("num_blocks", 3);

            // params.set("preconditioner_type", "inv");
            // params.set("use_preconditioner", false);

            ///////////////////////////////////////////////////////////////

#ifdef UTOPIA_ENABLE_PETSC

            BDDLinearSolver<Matrix, Vector> solver;
            solver.read(params);
            solver.update(make_ref(A));

            c.stop();
            c_ss << "BDDLinearSolver::update\n" << c << "\n";

            ///////////////////////////////////////////////////////////////

            c.start();

            solver.apply(b, x);

            c.stop();
            c_ss << "BDDLinearSolver::solve\n" << c << "\n";

            ///////////////////////////////////////////////////////////////

            if (box.has_bound()) {
                BDDQPSolver<Matrix, Vector> qp_solver;

                /// Changing the input data
                box.lower_bound() = nullptr;
                auto &&u = *box.upper_bound();

                auto u_view = view_device(u);
                SizeType n_half = u.size() / 2;

                // Allow for unconstrained nodes
                parallel_for(
                    range_device(u), UTOPIA_LAMBDA(const SizeType i) {
                        if (i > n_half) {
                            u_view.set(i, 0.6);
                        }
                    });

                c.start();

                auto qp_params = param_list(param("infinity", 0.55),
                                            param("use_preconditioner", false),
                                            param("debug", verbose),
                                            param("inner_solver",
                                                  param_list(param("verbose", verbose),
                                                             param("atol", 1e-14),
                                                             param("rtol", 1e-14),
                                                             param("stol", 1e-14),
                                                             param("max_it", 2000))));

                qp_params.set("verbose", verbose);

                qp_solver.read(qp_params);

                qp_solver.set_box_constraints(box);
                qp_solver.update(make_ref(A));

                c.stop();
                c_ss << "BDDQPSolver::update\n" << c << "\n";

                ///////////////////////////////////////////////////////////////

                c.start();

                Vector x_qp(layout(b));
                qp_solver.apply(b, x_qp);

                c.stop();
                c_ss << "BDDLinearSolver::solve\n" << c << "\n";

                rename("x", x_qp);
                write("load_XQP.m", x_qp);
            }

            ///////////////////////////////////////////////////////////////

            if (verbose) {
                x.comm().root_print(c_ss.str());
            }

            ///////////////////////////////////////////////////////////////

            if (!empty(oracle)) {
                Scalar diff = norm2(x - oracle);

                if (diff > 1e-6 && verbose) {
                    comm.root_print(diff);

                    rename("o", oracle);
                    write("O.m", oracle);

                    rename("x", x);
                    write("X.m", x);
                }

                utopia_test_assert(diff < 1e-6);
            }
#endif  // UTOPIA_ENABLE_PETSC
        }

        void poly_qp() {
            QPSolverTest<Matrix, Vector> s;

            OmniQPSolver<Matrix, Vector> solver;
            InputParameters in;

            in.set("backend", "any");
            in.set("type", "pg");
            // in.set("verbose", true);
            in.set("max_it", 2000);

            solver.read(in);

            s.run_qp_solver(solver);
        }
    };

#endif
    template <class Matrix, class Vector>
    class MonotoneMGTest {
    public:
        using Traits = utopia::Traits<Matrix>;
        using Scalar = typename Traits::Scalar;
        using SizeType = typename Traits::SizeType;
        using Comm = typename Traits::Communicator;

        static void print_backend_info() {
            if (Utopia::instance().verbose() && mpi_world_rank() == 0) {
                utopia::out() << "\nBackend: " << backend_info(Vector()).get_name() << std::endl;
            }
        }

        void monotone_amg_test() {
            // Does not work
            const static bool verbose = false;
            const static bool use_masks = false;
            int n_levels = 4;
            int n_coarse = 50;

            auto qp_smoother = std::make_shared<ProjectedGaussSeidel<Matrix, Vector>>();
            auto fine_smoother = std::make_shared<ProjectedGaussSeidel<Matrix, Vector>>();
            auto direct_solver = std::make_shared<Factorization<Matrix, Vector>>();
            auto agglomerator = std::make_shared<Agglomerate<Matrix>>();

            MonotoneAlgebraicMultigrid<Matrix, Vector> amg(qp_smoother, fine_smoother, direct_solver, agglomerator);
            amg.set_n_levels(n_levels);

            using ProblemType = utopia::Poisson1D<Matrix, Vector>;
            MultiLevelTestProblem1D<Matrix, Vector, ProblemType> ml_problem(n_levels, n_coarse, !use_masks);
            auto funs = ml_problem.get_functions();

            Vector x, g;
            Matrix H;

            funs.back()->get_eq_constrains_values(x);
            funs.back()->gradient(x, g);
            funs.back()->hessian(x, H);

            Vector lower_bound(layout(g), -0.8), upper_bound(layout(g), 200.);

            amg.verbose(verbose);
            amg.set_box_constraints(make_box_constaints(make_ref(lower_bound), make_ref(upper_bound)));

            utopia_test_assert(amg.solve(H, g, x));

            // rename("x", x);
            // write("X.m", x);
        }

        void monotone_mg_test() {
            const std::string data_path = Utopia::instance().get("data_path");

            const static bool verbose = false;
            const static bool use_masks = false;

            int n_levels = 6;
            int n_coarse = 50;

            using ProblemType = utopia::Poisson1D<Matrix, Vector>;
            MultiLevelTestProblem1D<Matrix, Vector, ProblemType> ml_problem(n_levels, n_coarse, !use_masks);
            auto funs = ml_problem.get_functions();

            Vector x, g;
            Matrix H;

            funs.back()->get_eq_constrains_values(x);
            funs.back()->gradient(x, g);
            funs.back()->hessian(x, H);

            auto fine_smoother = std::make_shared<ProjectedGaussSeidel<Matrix, Vector>>();

            auto coarse_smoother = std::make_shared<ProjectedGaussSeidel<Matrix, Vector>>();
            // auto coarse_smoother = std::make_shared<GaussSeidel<Matrix, Vector>>();
            // auto coarse_smoother = std::make_shared<KSPSolver<Matrix, Vector>>();
            // coarse_smoother->pc_type(PCBJACOBI);
            // coarse_smoother->ksp_type(KSPCG);

            auto direct_solver = std::make_shared<Factorization<Matrix, Vector>>();
            // auto direct_solver = std::make_shared<ProjectedGaussSeidel<Matrix, Vector>>();

            MonotoneMultigrid<Matrix, Vector> multigrid(fine_smoother, coarse_smoother, direct_solver);

            std::vector<std::shared_ptr<Transfer<Matrix, Vector>>> interpolation_operators;
            interpolation_operators.resize(n_levels - 1);

            auto &transfers = ml_problem.get_transfer();
            for (SizeType i = 0; i < n_levels - 2; ++i) {
                interpolation_operators[i] = transfers[i];
            }

            auto t = std::static_pointer_cast<MatrixTransfer<Matrix, Vector>>(transfers[n_levels - 2]);
            interpolation_operators[n_levels - 2] = multigrid.new_fine_level_transfer(std::make_shared<Matrix>(t->I()));

            // std::make_shared<IPRTruncatedTransfer<Matrix, Vector>>(std::make_shared<Matrix>(t->I()));

            Vector lower_bound(layout(g), -0.8), upper_bound(layout(g), 200.);

            multigrid.set_transfer_operators(interpolation_operators);
            multigrid.max_it(40);
            multigrid.pre_smoothing_steps(5);
            multigrid.post_smoothing_steps(5);
            multigrid.verbose(verbose);
            multigrid.set_box_constraints(make_box_constaints(make_ref(lower_bound), make_ref(upper_bound)));
            multigrid.update(make_ref(H));

            // avoids flip-floping of active nodes (and Galerkin assembly when nothing changes)
            multigrid.active_set().tol(1e-15);
            multigrid.apply(g, x);

            // disp(x);
        }

        void run() {
            print_backend_info();
            UTOPIA_RUN_TEST(monotone_mg_test);

            // FIXME
            // UTOPIA_RUN_TEST(monotone_amg_test);
        }
    };

    static void qp_solver() {
#ifdef UTOPIA_ENABLE_PETSC
        QPSolverTest<PetscMatrix, PetscVector>().run();
        QPSolverTest<PetscMatrix, PetscVector>().run_GS_QR();

        MonotoneMGTest<PetscMatrix, PetscVector>().run();
        // ProjectedGaussSeidelNewTest<PetscMatrix, PetscVector>().run();

#endif  // UTOPIA_ENABLE_PETSC

#ifdef UTOPIA_ENABLE_TRILINOS
        QPSolverTest<TpetraMatrixd, TpetraVectord>().run();
#endif  // UTOPIA_ENABLE_TRILINOS

#ifdef UTOPIA_ENABLE_BLAS
        QPSolverTest<BlasMatrixd, BlasVectord>().run();  // TODO(zulianp): : because blas is missing min operation ....
#endif                                                   // UTOPIA_ENABLE_BLAS
    }

    UTOPIA_REGISTER_TEST_FUNCTION(qp_solver);

#ifdef UTOPIA_ENABLE_PETSC
    static void qp_solver_petsc() { PQPSolverTest<PetscMatrix, PetscVector>().run(); }

    UTOPIA_REGISTER_TEST_FUNCTION(qp_solver_petsc);
#endif  // UTOPIA_ENABLE_PETSC
}  // namespace utopia
