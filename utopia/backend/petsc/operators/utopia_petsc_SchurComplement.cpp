#include "utopia_petsc_SchurComplement.hpp"

#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Vector.hpp"

#include "utopia_DeviceView.hpp"

#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_petsc_BlockInverseSolver.hpp"
#include "utopia_petsc_CholmodSolver.hpp"
#include "utopia_petsc_Factorization.hpp"

#include "utopia_SolverType.hpp"

#include <algorithm>
#include <sstream>

namespace utopia {

    class SchurComplement<PetscMatrix>::Impl {
    public:
        using Factorization_t = utopia::Factorization<PetscMatrix, PetscVector>;

        IS is_eliminated{nullptr};
        IS is_dof{nullptr};

        PetscMatrix A_II, A_IG, A_GI, A_GG;
        PetscVector x_I, x_G, temp_I;
        PetscVector x_I_local, temp_I_local;

        Mat *submat{nullptr};

        std::shared_ptr<LinearSolver<PetscMatrix, PetscVector>> A_II_inv;

        Communicator comm;

        std::string solver_package;
        std::string type;

        // For CHOLMOD (double, single) and block_inverse (double, single, half)
        std::string precision{"double"};
        // Only for CHOLMOD
        std::string factorization{"auto"};
        // Only for block_inverse
        PetscInt max_block_size{2000};

        bool verbose{false};
        bool profile{false};

        /// Use one exchange of the ghost values of x for the products with A_IG and A_GG
        bool shared_exchange{true};
        bool use_shared_exchange{false};

        /// The product with a block of the matrix, split in the steps of MatMult for MATMPIAIJ. With timing, each step
        /// has its own region and the processes are synchronized before the exchange
        class SplitProduct {
        public:
            std::string waiting, exchange, local;
            bool timing{false};
            const PetscInt *columns{nullptr};      // global indices of the ghost values, not owned
            Mat diag{nullptr}, off_diag{nullptr};  // not owned
            VecScatter scatter{nullptr};
            Vec ghosts{nullptr}, x_local{nullptr}, y_local{nullptr};

            void init(const std::string &name, Mat A, const bool with_timing) {
                destroy();
                waiting = "SchurComplement::apply::" + name + "(waiting)";
                exchange = "SchurComplement::apply::" + name + "(exchange)";
                local = "SchurComplement::apply::" + name + "(local product)";
                timing = with_timing;

                diag = A;
                PetscInt n_rows = 0, n_cols = 0;
                MatGetLocalSize(A, &n_rows, &n_cols);
                VecCreateSeq(PETSC_COMM_SELF, n_cols, &x_local);
                VecCreateSeq(PETSC_COMM_SELF, n_rows, &y_local);

                PetscBool is_mpiaij = PETSC_FALSE;
                PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(A), MATMPIAIJ, &is_mpiaij);
                if (!is_mpiaij) return;

                PetscInt n_ghosts = 0;
                MatMPIAIJGetSeqAIJ(A, &diag, &off_diag, &columns);
                MatGetSize(off_diag, nullptr, &n_ghosts);

                Vec x = nullptr;
                IS is_ghosts = nullptr;
                MatCreateVecs(A, &x, nullptr);
                VecCreateSeq(PETSC_COMM_SELF, n_ghosts, &ghosts);
                ISCreateGeneral(PETSC_COMM_SELF, n_ghosts, columns, PETSC_COPY_VALUES, &is_ghosts);
                VecScatterCreate(x, is_ghosts, ghosts, nullptr, &scatter);
                ISDestroy(&is_ghosts);
                VecDestroy(&x);
            }

            SizeType n_ghosts() const {
                PetscInt n = 0;
                if (off_diag) MatGetSize(off_diag, nullptr, &n);
                return n;
            }

            /// On this process
            bool same_ghosts(const SplitProduct &other) const {
                return bool(scatter) == bool(other.scatter) && n_ghosts() == other.n_ghosts() &&
                       std::equal(columns, columns + n_ghosts(), other.columns);
            }

            void wait(MPI_Comm comm) const {
                if (!timing) return;
                UTOPIA_TRACE_REGION_BEGIN(waiting);
                MPI_Barrier(comm);
                UTOPIA_TRACE_REGION_END(waiting);
            }

            void begin_exchange(const PetscVector &x) {
                if (!scatter) return;
                if (timing) UTOPIA_TRACE_REGION_BEGIN(exchange);
                VecScatterBegin(scatter, x.raw_type(), ghosts, INSERT_VALUES, SCATTER_FORWARD);
                if (timing) UTOPIA_TRACE_REGION_END(exchange);
            }

            void end_exchange(const PetscVector &x) {
                if (!scatter) return;
                if (timing) UTOPIA_TRACE_REGION_BEGIN(exchange);
                VecScatterEnd(scatter, x.raw_type(), ghosts, INSERT_VALUES, SCATTER_FORWARD);
                if (timing) UTOPIA_TRACE_REGION_END(exchange);
            }

            /// y = A_diag * x, needs no ghost values
            void multiply_own(const PetscVector &x, PetscVector &y) {
                if (timing) UTOPIA_TRACE_REGION_BEGIN(local);
                VecGetLocalVectorRead(x.raw_type(), x_local);
                VecGetLocalVector(y.raw_type(), y_local);
                MatMult(diag, x_local, y_local);
                VecRestoreLocalVectorRead(x.raw_type(), x_local);
                VecRestoreLocalVector(y.raw_type(), y_local);
                if (timing) UTOPIA_TRACE_REGION_END(local);
            }

            /// y += A_off_diag * values
            void add_ghosts(Vec values, PetscVector &y) {
                if (!off_diag) return;
                if (timing) UTOPIA_TRACE_REGION_BEGIN(local);
                VecGetLocalVector(y.raw_type(), y_local);
                MatMultAdd(off_diag, values, y_local, y_local);
                VecRestoreLocalVector(y.raw_type(), y_local);
                if (timing) UTOPIA_TRACE_REGION_END(local);
            }

            void apply(MPI_Comm comm, const PetscVector &x, PetscVector &y) {
                wait(comm);
                begin_exchange(x);
                multiply_own(x, y);
                end_exchange(x);
                add_ghosts(ghosts, y);
            }

            /// Entries of the local rows, and ghost values received
            void count(Scalar &nnz, Scalar &n_ghost_values) const {
                nnz = 0;
                n_ghost_values = n_ghosts();
                for (Mat m : {diag, off_diag}) {
                    if (!m) continue;
                    MatInfo info;
                    MatGetInfo(m, MAT_LOCAL, &info);
                    nnz += info.nz_used;
                }
            }

            void destroy() {
                if (scatter) VecScatterDestroy(&scatter);
                if (ghosts) VecDestroy(&ghosts);
                if (x_local) VecDestroy(&x_local);
                if (y_local) VecDestroy(&y_local);
                diag = off_diag = nullptr;
                columns = nullptr;
            }

            SplitProduct() = default;
            SplitProduct(const SplitProduct &) = delete;
            SplitProduct &operator=(const SplitProduct &) = delete;
            ~SplitProduct() { destroy(); }
        };

        SplitProduct product_IG, product_GG, product_GI;

        /// A_IG and A_GG have the same columns. Hence, they need the same ghost values if PETSc keeps the columns
        /// without entries, which is checked here
        void init_products() {
            use_shared_exchange = false;
            if (!shared_exchange && !profile) return;

            product_IG.init("A_IG", A_IG.raw_type(), profile);
            product_GG.init("A_GG", A_GG.raw_type(), profile);
            product_GI.init("A_GI", A_GI.raw_type(), profile);

            use_shared_exchange = shared_exchange && comm.conjunction(product_IG.same_ghosts(product_GG));
            if (verbose) {
                comm.root_print(
                    std::string("SchurComplement shared exchange: ") + (use_shared_exchange ? "yes" : "no") + "\n",
                    utopia::out().stream());
            }

            if (profile) describe_products();
        }

        void describe_products() {
            auto print = [this](const std::string &name, const Scalar rows, const Scalar nnz, const Scalar n_ghosts) {
                std::stringstream ss;
                ss << "SchurComplement " << name << ", per process: rows mean " << comm.sum(rows) / comm.size()
                   << ", max " << comm.max(rows) << "; entries mean " << comm.sum(nnz) / comm.size() << ", max "
                   << comm.max(nnz) << "; ghost values mean " << comm.sum(n_ghosts) / comm.size() << ", max "
                   << comm.max(n_ghosts) << "\n";
                comm.root_print(ss.str(), utopia::out().stream());
            };

            Scalar nnz = 0, n_ghosts = 0;
            product_IG.count(nnz, n_ghosts);
            print("A_IG", A_IG.local_rows(), nnz, n_ghosts);
            product_GG.count(nnz, n_ghosts);
            print("A_GG", A_GG.local_rows(), nnz, n_ghosts);
            product_GI.count(nnz, n_ghosts);
            print("A_GI", A_GI.local_rows(), nnz, n_ghosts);
        }

        /// Once for each matrix, so that apply does not have to compare layouts, which requires a global reduction
        void init_work_vectors() {
            temp_I.zeros(row_layout(A_IG));
            x_I.zeros(row_layout(A_IG));
            x_G.zeros(row_layout(A_GI));
        }

        Impl() : solver_package(Factorization_t::default_package()), type("cholesky") {}

        static void copy_values(const PetscVector &x_from, PetscVector &x_to) {
            {
                // FIXME (copying stuff just because of abstractions!)
                auto x_from_view = local_view_device(x_from);
                auto x_to_view = local_view_device(x_to);
                parallel_for(
                    local_range_device(x_to),
                    UTOPIA_LAMBDA(const SizeType i) { x_to_view.set(i, x_from_view.get(i)); });
            }
        }

        static void parallel_to_serial(const PetscVector &x_from, PetscVector &x_to) {
            if (empty(x_to)) {
                x_to.zeros(serial_layout(x_from.local_size()));
            }

            copy_values(x_from, x_to);
        }

        static void serial_to_parallel(const PetscVector &x_from, PetscVector &x_to) { copy_values(x_from, x_to); }

        void destroy() {
            if (is_eliminated) ISDestroy(&is_eliminated);
            if (is_dof) ISDestroy(&is_dof);
            A_II_inv = nullptr;

            product_IG.destroy();
            product_GG.destroy();
            product_GI.destroy();

            destroy_matrices();
        }

        void destroy_matrices() {
            if (submat) {
                MatDestroySubMatrices(4, &submat);
            }
        }

        bool create_A_II_inverse() {
            UTOPIA_TRACE_REGION_BEGIN("SchurComplement::initialize::decomposition");
            const bool use_block_inverse = solver_package == "block_inverse";
            const bool use_cholmod =
                solver_package == MATSOLVERCHOLMOD && type == PCCHOLESKY && CholmodSolver::is_available();

            if (!use_cholmod && !use_block_inverse && precision != "double") {
                Utopia::Abort("SchurComplement: precision " + precision +
                              " requires cholesky with cholmod or block_inverse!");
            }

            std::shared_ptr<CholmodSolver> cholmod;
            std::shared_ptr<BlockInverseSolver> block_inverse;

            if (!A_II_inv) {
                if (use_block_inverse) {
                    block_inverse = std::make_shared<BlockInverseSolver>();
                    block_inverse->set_precision(precision);
                    block_inverse->set_max_block_size(max_block_size);
                    A_II_inv = block_inverse;
                } else if (use_cholmod) {
                    cholmod = std::make_shared<CholmodSolver>();
                    cholmod->set_precision(precision);
                    cholmod->set_factorization(factorization);
                    A_II_inv = cholmod;
                } else {
                    A_II_inv = std::make_shared<Factorization_t>(solver_package, type);
                }
            }

            assert(A_II.comm().size() == 1);

            if (type == PCCHOLESKY || use_block_inverse) {
                // A_II is a principal block of a symmetric positive definite matrix
                MatSetOption(A_II.raw_type(), MAT_SPD, PETSC_TRUE);
            }

            A_II_inv->update(make_ref(A_II));

            if (verbose) {
                describe_local_problems(cholmod.get(), block_inverse.get());
            }

            UTOPIA_TRACE_REGION_END("SchurComplement::initialize::decomposition");
            return true;
        }

        /// The slowest process determines the time of the local solves, hence the maximum matters
        void describe_local_problems(const CholmodSolver *cholmod, const BlockInverseSolver *block_inverse) const {
            const Scalar n = A_II.rows();
            std::stringstream ss;
            ss << "Eliminated dofs per process: mean " << comm.sum(n) / comm.size() << ", max " << comm.max(n) << "\n";

            if (cholmod) {
                const Scalar nnz = cholmod->factor_nnz();
                ss << "Factor entries per process (" << precision << "): mean " << comm.sum(nnz) / comm.size()
                   << ", max " << comm.max(nnz) << ", supernodal on " << comm.sum(SizeType(cholmod->is_supernodal()))
                   << " of " << comm.size() << " processes\n";
            }

            if (block_inverse) {
                const Scalar n_blocks = block_inverse->n_blocks();
                const Scalar max_block = block_inverse->max_block();
                const Scalar mb = block_inverse->stored_bytes() / (1024. * 1024.);
                ss << "Block inverses per process (" << precision << "): blocks mean "
                   << comm.sum(n_blocks) / comm.size() << ", largest block " << comm.max(max_block)
                   << " rows, memory mean " << comm.sum(mb) / comm.size() << " MB, max " << comm.max(mb) << " MB\n";
            }

            comm.root_print(ss.str(), utopia::out().stream());
        }

        bool create_index_sets(const PetscMatrix &matrix, const IndexArray &eliminated_dofs) {
            this->destroy();

            PetscErrorCode err = ISCreateGeneral(matrix.comm().raw_comm(),
                                                 eliminated_dofs.size(),
                                                 eliminated_dofs.data(),
                                                 PETSC_USE_POINTER,
                                                 &this->is_eliminated);
            if (err != 0) {
                return false;
            }

            std::vector<bool> selected(matrix.local_rows(), false);
            auto rr = matrix.row_range();

            for (auto e : eliminated_dofs) {
                selected[e - rr.begin()] = true;
            }

            size_t n_free = rr.extent() - eliminated_dofs.size();

            PetscInt *free_dofs = nullptr;
            PetscMalloc1(n_free, &free_dofs);

            PetscInt n = matrix.local_rows();
            PetscInt offset = 0;

            if (n_free) {
                for (PetscInt i = 0; i < n; ++i) {
                    if (!selected[i]) {
                        free_dofs[offset++] = i + rr.begin();
                    }
                }
            }

            assert(size_t(offset) == n_free);

            err = ISCreateGeneral(matrix.comm().raw_comm(), n_free, free_dofs, PETSC_OWN_POINTER, &this->is_dof);

            return true;
        }

        bool create_matrix_blocks(const PetscMatrix &matrix, MatReuse scall = MAT_INITIAL_MATRIX) {
            IS irow[4] = {is_eliminated, is_eliminated, is_dof, is_dof};
            IS icol[4] = {is_eliminated, is_dof, is_eliminated, is_dof};

            PetscErrorCode err = 0;

            this->comm = matrix.comm();

            if (matrix.comm().size() == 1) {
                // if (false) {
                if (scall == MAT_INITIAL_MATRIX) {
                    err = MatCreateSubMatrices(matrix.raw_type(), 4, irow, icol, scall, &submat);
                } else {
                    assert(false && "IMPLEMENT ME");
                    Utopia::Abort("Not implemented!");
                }

                A_II.wrap(submat[0]);
                A_IG.wrap(submat[1]);
                A_GI.wrap(submat[2]);
                A_GG.wrap(submat[3]);
            } else {
                if (scall == MAT_INITIAL_MATRIX) {
                    A_IG.destroy();
                    MatCreateSubMatrix(matrix.raw_type(), is_eliminated, is_dof, scall, &A_IG.raw_type());

                    A_GI.destroy();
                    MatCreateSubMatrix(matrix.raw_type(), is_dof, is_eliminated, scall, &A_GI.raw_type());

                    A_GG.destroy();
                    MatCreateSubMatrix(matrix.raw_type(), is_dof, is_dof, scall, &A_GG.raw_type());

                    // Serial matrix!
                    Mat *temp{nullptr};
                    MatCreateSubMatrices(matrix.raw_type(), 1, &is_eliminated, &is_eliminated, scall, &temp);

                    A_II.own(temp[0]);
                    PetscFree(temp);
                } else {
                    assert(false && "IMPLEMENT ME");
                    Utopia::Abort("Not implemented!");
                }
            }

            return err == 0;
        }

        bool create_parallel_vector_block(const PetscVector &vector, IS is, PetscVector &subv) {
            PetscInt size_is;
            ISGetLocalSize(is, &size_is);

            if (empty(subv) || vector.comm().disjunction(subv.local_size() != size_is)) {
                subv.zeros(layout(vector.comm(), size_is, Traits<PetscMatrix>::determine()));
            }

            auto v_view = const_local_view_device(vector);
            auto subv_view = local_view_device(subv);

            const PetscInt *idx = nullptr;
            ISGetIndices(is, &idx);

            PetscInt offset = range(vector).begin();
            parallel_for(
                local_range_device(subv),
                UTOPIA_LAMBDA(const SizeType i) { subv_view.set(i, v_view.get(idx[i] - offset)); });

            ISRestoreIndices(is, &idx);
            return true;
        }

        bool create_vector_blocks(const PetscVector &vector, PetscVector &v_I, PetscVector &v_G) {
            return create_parallel_vector_block(vector, is_eliminated, v_I) &&
                   create_parallel_vector_block(vector, is_dof, v_G);
        }

        bool restore_vector_blocks(PetscVector &vector, const PetscVector &v_I, const PetscVector &v_G) {
            assert(!empty(vector));
            assert(vector.local_size() == v_I.local_size() + v_G.local_size());

            auto v_view = local_view_device(vector);
            auto v_I_view = const_local_view_device(v_I);
            auto v_G_view = const_local_view_device(v_G);

            const PetscInt *idx_dof = nullptr;
            ISGetIndices(is_dof, &idx_dof);

            const PetscInt *idx_eliminated = nullptr;
            ISGetIndices(is_eliminated, &idx_eliminated);

            PetscInt offset = range(vector).begin();

            parallel_for(
                local_range_device(v_I),
                UTOPIA_LAMBDA(const SizeType i) { v_view.set(idx_eliminated[i] - offset, v_I_view.get(i)); });

            parallel_for(
                local_range_device(v_G),
                UTOPIA_LAMBDA(const SizeType i) { v_view.set(idx_dof[i] - offset, v_G_view.get(i)); });

            ISRestoreIndices(is_eliminated, &idx_eliminated);
            ISRestoreIndices(is_dof, &idx_dof);
            return true;
        }
    };

    void SchurComplement<PetscMatrix>::read(Input &in) {
        in.get("solver_package", impl_->solver_package);
        in.get("type", impl_->type);
        in.get("precision", impl_->precision);
        in.get("factorization", impl_->factorization);
        in.get("max_block_size", impl_->max_block_size);
        in.get("verbose", impl_->verbose);
        in.get("profile", impl_->profile);
        in.get("shared_exchange", impl_->shared_exchange);
    }

    SchurComplement<PetscMatrix>::SchurComplement() : impl_(utopia::make_unique<Impl>()) {}
    SchurComplement<PetscMatrix>::~SchurComplement() = default;

    bool SchurComplement<PetscMatrix>::apply_righthand_side(const PetscVector &rhs,
                                                            PetscVector &out_eliminated,
                                                            PetscVector &out_restricted) {
        UTOPIA_TRACE_REGION_BEGIN("SchurComplement::apply_righthand_side");

        impl_->temp_I.set(0.0);

        impl_->create_vector_blocks(rhs, out_eliminated, impl_->x_G);

        impl_->temp_I.create_local_vector(impl_->temp_I_local);
        out_eliminated.create_local_vector(impl_->x_I_local);

        assert(impl_->x_I_local.comm().size() == 1);
        assert(impl_->temp_I_local.comm().size() == 1);

        if (!impl_->A_II_inv->apply(impl_->x_I_local, impl_->temp_I_local)) {
            // return false;
        }

        impl_->temp_I.restore_local_vector(impl_->temp_I_local);
        out_eliminated.restore_local_vector(impl_->x_I_local);

        if (out_restricted.is_alias(rhs)) {
            rhs.comm().root_print("Alias!", utopia::out().stream());
        }

        if (empty(out_restricted) || !layout(out_restricted).same(row_layout(impl_->A_GI))) {
            out_restricted.zeros(row_layout(impl_->A_GI));
        }

        out_restricted = impl_->A_GI * impl_->temp_I;
        out_restricted = impl_->x_G - out_restricted;

        UTOPIA_TRACE_REGION_END("SchurComplement::apply_righthand_side");
        return true;
    }

    bool SchurComplement<PetscMatrix>::initialize_from_selection(const PetscMatrix &matrix,
                                                                 const IndexArray &eliminated_dofs) {
        if (!impl_->create_index_sets(matrix, eliminated_dofs)) {
            return false;
        }

        if (!impl_->create_matrix_blocks(matrix) || !impl_->create_A_II_inverse()) return false;
        impl_->init_work_vectors();
        impl_->init_products();
        return true;
    }

    void SchurComplement<PetscMatrix>::set_solver(
        const std::shared_ptr<LinearSolver<PetscMatrix, PetscVector>> &solver) {
        impl_->A_II_inv = solver;
    }

    bool SchurComplement<PetscMatrix>::galerkin(const PetscMatrix &Z, PetscMatrix &coarse, PetscMatrix *S_Z) const {
        UTOPIA_TRACE_SCOPE("SchurComplement::galerkin");
        return products(Z, &coarse, S_Z);
    }

    bool SchurComplement<PetscMatrix>::multiply(const PetscMatrix &Z, PetscMatrix &S_Z) const {
        UTOPIA_TRACE_SCOPE("SchurComplement::multiply");
        return products(Z, nullptr, &S_Z);
    }

    bool SchurComplement<PetscMatrix>::products(const PetscMatrix &Z, PetscMatrix *coarse, PetscMatrix *S_Z) const {

        Mat z = Z.raw_type();
        MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(z));

        // W = A_IG Z
        Mat w = nullptr;
        if (MatMatMult(impl_->A_IG.raw_type(), z, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &w) != PETSC_SUCCESS) {
            return false;
        }

        PetscInt n_interior = 0, n_columns_local = 0, n_columns = 0, row_begin = 0, column_begin = 0,
                 column_end = 0;
        MatGetLocalSize(w, &n_interior, &n_columns_local);
        MatGetSize(w, nullptr, &n_columns);
        MatGetOwnershipRange(w, &row_begin, nullptr);
        MatGetOwnershipRangeColumn(z, &column_begin, &column_end);

        // X = inv(A_II) W, one solve for each column of W that is nonzero on the interior of this process.
        // A_II is block diagonal, hence the solution is zero outside the blocks touched by the column.
        std::vector<std::vector<std::pair<PetscInt, PetscScalar>>> x_rows(n_interior);

        if (n_interior > 0) {
            // Local rows with global column indices
            Mat w_local = nullptr, w_columns = nullptr;
            PetscBool is_mpiaij = PETSC_FALSE;
            PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(w), MATMPIAIJ, &is_mpiaij);
            if (is_mpiaij) {
                MatMPIAIJGetLocalMat(w, MAT_INITIAL_MATRIX, &w_local);
            } else {
                PetscObjectReference(reinterpret_cast<PetscObject>(w));
                w_local = w;
            }

            MatTranspose(w_local, MAT_INITIAL_MATRIX, &w_columns);

            PetscInt n = 0;
            const PetscInt *ia = nullptr, *ja = nullptr;
            PetscBool done = PETSC_FALSE;
            const PetscScalar *values = nullptr;
            MatGetRowIJ(w_columns, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
            MatSeqAIJGetArrayRead(w_columns, &values);

            PetscVector rhs, sol;
            rhs.zeros(serial_layout(n_interior));
            sol.zeros(serial_layout(n_interior));

            for (PetscInt c = 0; c < n && done; ++c) {
                if (ia[c + 1] == ia[c]) continue;

                PetscScalar *rhs_array = nullptr;
                VecGetArray(rhs.raw_type(), &rhs_array);
                for (PetscInt k = ia[c]; k < ia[c + 1]; ++k) rhs_array[ja[k]] = values[k];
                VecRestoreArray(rhs.raw_type(), &rhs_array);

                sol.set(0.);
                impl_->A_II_inv->apply(rhs, sol);

                const PetscScalar *sol_array = nullptr;
                VecGetArrayRead(sol.raw_type(), &sol_array);
                for (PetscInt i = 0; i < n_interior; ++i) {
                    if (sol_array[i] != 0.) x_rows[i].emplace_back(c, sol_array[i]);
                }
                VecRestoreArrayRead(sol.raw_type(), &sol_array);

                VecGetArray(rhs.raw_type(), &rhs_array);
                for (PetscInt k = ia[c]; k < ia[c + 1]; ++k) rhs_array[ja[k]] = 0.;
                VecRestoreArray(rhs.raw_type(), &rhs_array);
            }

            MatSeqAIJRestoreArrayRead(w_columns, &values);
            MatRestoreRowIJ(w_columns, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
            MatDestroy(&w_columns);
            MatDestroy(&w_local);
        }

        std::vector<PetscInt> d_nnz(n_interior, 0), o_nnz(n_interior, 0);
        for (PetscInt i = 0; i < n_interior; ++i) {
            for (auto &e : x_rows[i]) {
                if (e.first >= column_begin && e.first < column_end) {
                    ++d_nnz[i];
                } else {
                    ++o_nnz[i];
                }
            }
        }

        Mat x = nullptr;
        MatCreate(comm, &x);
        MatSetSizes(x, n_interior, n_columns_local, PETSC_DETERMINE, n_columns);
        MatSetType(x, MATAIJ);
        MatSeqAIJSetPreallocation(x, 0, d_nnz.data());
        MatMPIAIJSetPreallocation(x, 0, d_nnz.data(), 0, o_nnz.data());

        std::vector<PetscInt> cols;
        std::vector<PetscScalar> vals;
        for (PetscInt i = 0; i < n_interior; ++i) {
            cols.clear();
            vals.clear();
            for (auto &e : x_rows[i]) {
                cols.push_back(e.first);
                vals.push_back(e.second);
            }

            const PetscInt row = row_begin + i;
            MatSetValues(x, 1, &row, PetscInt(cols.size()), cols.data(), vals.data(), INSERT_VALUES);
        }

        MatAssemblyBegin(x, MAT_FINAL_ASSEMBLY);
        MatAssemblyEnd(x, MAT_FINAL_ASSEMBLY);

        bool ok = true;
        Mat product = nullptr, correction = nullptr;

        if (S_Z) {
            // S Z = A_GG Z - A_GI X, then Z^T (S Z)
            Mat s_z = nullptr;
            ok = MatMatMult(impl_->A_GG.raw_type(), z, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &s_z) == PETSC_SUCCESS &&
                 MatMatMult(impl_->A_GI.raw_type(), x, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &correction) ==
                     PETSC_SUCCESS;

            if (ok) {
                MatAXPY(s_z, -1., correction, DIFFERENT_NONZERO_PATTERN);
                if (coarse) {
                    ok = MatTransposeMatMult(z, s_z, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &product) == PETSC_SUCCESS;
                }
            }

            if (ok) {
                S_Z->destroy();
                S_Z->own(s_z);
            } else {
                MatDestroy(&s_z);
            }
        } else {
            // Z^T A_GG Z - W^T X, since A_GI = A_IG^T on the dofs without boundary conditions
            ok = MatPtAP(impl_->A_GG.raw_type(), z, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &product) == PETSC_SUCCESS &&
                 MatTransposeMatMult(w, x, MAT_INITIAL_MATRIX, PETSC_DEFAULT, &correction) == PETSC_SUCCESS;
            if (ok) MatAXPY(product, -1., correction, DIFFERENT_NONZERO_PATTERN);
        }

        if (ok && coarse) {
            coarse->destroy();
            coarse->own(product);
        } else if (product) {
            MatDestroy(&product);
        }

        MatDestroy(&correction);
        MatDestroy(&x);
        MatDestroy(&w);
        return ok;
    }

    bool SchurComplement<PetscMatrix>::apply(const PetscVector &x, PetscVector &y) const {
        const bool profile = impl_->profile;
        const bool shared = impl_->use_shared_exchange;
        MPI_Comm raw_comm = impl_->comm.raw_comm();
        auto &IG = impl_->product_IG;
        auto &GG = impl_->product_GG;
        auto &GI = impl_->product_GI;

        if ((shared || profile) && (empty(y) || y.size() != impl_->A_GG.rows())) {
            y.zeros(row_layout(impl_->A_GG));
        }

        if (shared) {
            // The products with the own values hide the exchange
            IG.wait(raw_comm);
            IG.begin_exchange(x);
            IG.multiply_own(x, impl_->temp_I);
            GG.multiply_own(x, y);
            IG.end_exchange(x);
            IG.add_ghosts(IG.ghosts, impl_->temp_I);
        } else if (profile) {
            IG.apply(raw_comm, x, impl_->temp_I);
        } else {
            impl_->temp_I = impl_->A_IG * x;
        }

        impl_->x_I.set(0.0);

        impl_->temp_I.create_local_vector(impl_->temp_I_local);
        impl_->x_I.create_local_vector(impl_->x_I_local);

        assert(impl_->temp_I_local.comm().size() == 1);
        assert(impl_->x_I_local.comm().size() == 1);

        if (impl_->A_II_inv->apply(impl_->temp_I_local, impl_->x_I_local)) {
            // return false;
        }

        impl_->temp_I.restore_local_vector(impl_->temp_I_local);
        impl_->x_I.restore_local_vector(impl_->x_I_local);

        if (shared) {
            GI.wait(raw_comm);
            GI.begin_exchange(impl_->x_I);
            GG.add_ghosts(IG.ghosts, y);
            GI.multiply_own(impl_->x_I, impl_->x_G);
            GI.end_exchange(impl_->x_I);
            GI.add_ghosts(GI.ghosts, impl_->x_G);
        } else if (profile) {
            GG.apply(raw_comm, x, y);
            GI.apply(raw_comm, impl_->x_I, impl_->x_G);
        } else {
            y = impl_->A_GG * x;
            impl_->x_G = impl_->A_GI * impl_->x_I;
        }

        y -= impl_->x_G;
        return true;
    }

    bool SchurComplement<PetscMatrix>::finalize_from_eliminated_rhs(PetscVector &eliminated_rhs,
                                                                    const PetscVector &x_restricted,
                                                                    PetscVector &x) {
        UTOPIA_TRACE_REGION_BEGIN("SchurComplement::finalize");

        if (empty(x)) {
            UTOPIA_TRACE_REGION_END("SchurComplement::finalize");
            Utopia::Abort("SchurComplement<PetscMatrix>::finalize: x has to be initialized outside!");
        }

        impl_->x_I = impl_->A_IG * x_restricted;
        eliminated_rhs -= impl_->x_I;

        if (empty(impl_->x_I)) {
            impl_->x_I.zeros(layout(impl_->temp_I));
        } else {
            impl_->x_I.set(0);
        }

        eliminated_rhs.create_local_vector(impl_->temp_I_local);
        impl_->x_I.create_local_vector(impl_->x_I_local);

        assert(impl_->temp_I_local.comm().size() == 1);
        assert(impl_->x_I_local.comm().size() == 1);

        impl_->A_II_inv->apply(impl_->temp_I_local, impl_->x_I_local);

        eliminated_rhs.restore_local_vector(impl_->temp_I_local);
        impl_->x_I.restore_local_vector(impl_->x_I_local);

        impl_->restore_vector_blocks(x, impl_->x_I, x_restricted);

        UTOPIA_TRACE_REGION_END("SchurComplement::finalize");
        return true;
    }

    bool SchurComplement<PetscMatrix>::finalize(const PetscVector &rhs,
                                                const PetscVector &x_restricted,
                                                PetscVector &x) {
        UTOPIA_TRACE_REGION_BEGIN("SchurComplement::finalize");

        if (empty(x)) {
            UTOPIA_TRACE_REGION_END("SchurComplement::finalize");
            Utopia::Abort("SchurComplement<PetscMatrix>::finalize: x has to be initialized outside!");
        }

        bool ok = impl_->create_parallel_vector_block(rhs, impl_->is_eliminated, impl_->temp_I);

        finalize_from_eliminated_rhs(impl_->temp_I, x_restricted, x);

        UTOPIA_TRACE_REGION_END("SchurComplement::finalize");
        return ok;
    }

    Size SchurComplement<PetscMatrix>::size() const { return impl_->A_GG.size(); }

    Size SchurComplement<PetscMatrix>::local_size() const { return impl_->A_GG.local_size(); }

    SchurComplement<PetscMatrix>::Communicator &SchurComplement<PetscMatrix>::comm() { return impl_->A_GG.comm(); }

    const SchurComplement<PetscMatrix>::Communicator &SchurComplement<PetscMatrix>::comm() const {
        return impl_->A_GG.comm();
    }

    std::shared_ptr<PetscMatrix> SchurComplement<PetscMatrix>::reduced_matrix() const { return make_ref(impl_->A_GG); }

    void SchurComplement<PetscMatrix>::select(const PetscVector &x, PetscVector &x_free) const {
        impl_->create_parallel_vector_block(x, impl_->is_dof, x_free);
    }

}  // namespace utopia
