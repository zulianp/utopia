#include "utopia_petsc_BDDOperator.hpp"

// Concrete includes
#include "utopia_DeviceView.hpp"
#include "utopia_TrivialPreconditioners.hpp"
#include "utopia_make_unique.hpp"

#include "utopia_petsc_CrsView.hpp"
#include "utopia_petsc_Factorization.hpp"
#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_Matrix_impl.hpp"
#include "utopia_petsc_Vector.hpp"

#include "utopia_petsc_Utils.hpp"

#include "utopia_petsc_Decompose.hpp"
#include "utopia_petsc_SchurComplement.hpp"
#include "utopia_petsc_SkeletonCoarseSpace.hpp"
#include "utopia_petsc_SkeletonMultigrid.hpp"

#include <algorithm>
#include <sstream>

namespace utopia {

    template <class Matrix, class Vector>
    class BDDOperator<Matrix, Vector>::Impl {
    public:
        void init_skeleton_selection(const Matrix &mat) {
            SizeType local_rows = mat.local_rows();
            is_skeleton.resize(local_rows);

            if (!selector.empty()) {
                assert(SizeType(selector.size()) == local_rows);
                // Copy user selector as initial state
                is_skeleton = selector;
            } else {
                // Empty skeleton
                std::fill(std::begin(is_skeleton), std::end(is_skeleton), false);
            }
        }

        void extend_skeleton_with_process_interface(const Matrix &mat) {
            if (mat.comm().size() == 1) return;

            UTOPIA_TRACE_SCOPE("BDDOperator::extend_skeleton_with_process_interface");

            if (one_sided_interface && extend_skeleton_one_sided(mat)) return;

            // All the dofs connected to other processes are in the skeleton
            auto rr = mat.row_range();

            mat.read([&](const SizeType i, const SizeType j, const Scalar) {
                if (!rr.inside(j)) {
                    is_skeleton[i - rr.begin()] = true;
                }
            });
        }

        /**
         * To decouple the interior of the subdomains it is enough that, for each pair of connected dofs owned by two
         * different processes, one of the two dofs is in the skeleton. For each pair of processes only one of the two
         * contributes, which almost halves the size of the skeleton with respect to taking both sides.
         *
         * @return false if the matrix format is not supported
         */
        bool extend_skeleton_one_sided(const Matrix &mat) {
            PetscBool is_mpiaij = PETSC_FALSE;
            PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(mat.raw_type()), MATMPIAIJ, &is_mpiaij);
            if (!is_mpiaij) return false;

            Mat diag_block, off_diag_block;
            const PetscInt *ghosts = nullptr;
            MatMPIAIJGetSeqAIJ(mat.raw_type(), &diag_block, &off_diag_block, &ghosts);

            PetscInt n_ghosts = 0;
            MatGetSize(off_diag_block, nullptr, &n_ghosts);

            const int rank = mat.comm().rank();
            const int size = mat.comm().size();

            const PetscInt *ranges = nullptr;
            MatGetOwnershipRanges(mat.raw_type(), &ranges);

            // The checkerboard rule distributes the skeleton dofs among the processes
            std::vector<bool> is_mine(n_ghosts);
            for (PetscInt k = 0; k < n_ghosts; ++k) {
                const int owner = std::upper_bound(ranges, ranges + size + 1, ghosts[k]) - ranges - 1;
                is_mine[k] = (rank < owner) == ((rank + owner) % 2 == 0);
            }

            Vec flags, ghost_flags;
            VecScatter scatter;
            IS is_ghosts;

            MatCreateVecs(mat.raw_type(), nullptr, &flags);
            VecCreateSeq(PETSC_COMM_SELF, n_ghosts, &ghost_flags);
            ISCreateGeneral(PETSC_COMM_SELF, n_ghosts, ghosts, PETSC_COPY_VALUES, &is_ghosts);
            VecScatterCreate(flags, is_ghosts, ghost_flags, nullptr, &scatter);

            PetscInt n_rows = 0;
            const PetscInt *rowptr = nullptr, *colidx = nullptr;
            const PetscScalar *values = nullptr;
            PetscBool done = PETSC_FALSE;

            MatGetRowIJ(off_diag_block, 0, PETSC_FALSE, PETSC_FALSE, &n_rows, &rowptr, &colidx, &done);
            MatSeqAIJGetArrayRead(off_diag_block, &values);

            // First pass:  add the dofs that are assigned to this process
            // Second pass: add what is left. This happens only if the sparsity pattern is not symmetric.
            for (int pass = 0; pass < 2 && done; ++pass) {
                PetscScalar *array = nullptr;
                VecGetArray(flags, &array);
                std::copy(is_skeleton.begin(), is_skeleton.end(), array);
                VecRestoreArray(flags, &array);

                VecScatterBegin(scatter, flags, ghost_flags, INSERT_VALUES, SCATTER_FORWARD);
                VecScatterEnd(scatter, flags, ghost_flags, INSERT_VALUES, SCATTER_FORWARD);

                const PetscScalar *ghost_array = nullptr;
                VecGetArrayRead(ghost_flags, &ghost_array);

                for (PetscInt i = 0; i < n_rows; ++i) {
                    if (is_skeleton[i]) continue;

                    for (PetscInt k = rowptr[i]; k < rowptr[i + 1]; ++k) {
                        const PetscInt ghost = colidx[k];
                        const bool connects_interiors = values[k] != 0. && ghost_array[ghost] == 0.;

                        if (connects_interiors && (pass == 1 || is_mine[ghost])) {
                            is_skeleton[i] = true;
                            break;
                        }
                    }
                }

                VecRestoreArrayRead(ghost_flags, &ghost_array);
            }

            MatSeqAIJRestoreArrayRead(off_diag_block, &values);
            MatRestoreRowIJ(off_diag_block, 0, PETSC_FALSE, PETSC_FALSE, &n_rows, &rowptr, &colidx, &done);

            VecScatterDestroy(&scatter);
            ISDestroy(&is_ghosts);
            VecDestroy(&ghost_flags);
            VecDestroy(&flags);
            return true;
        }

#ifdef UTOPIA_ENABLE_METIS
        /// The same number of blocks for each process
        bool decompose_all(const Matrix &local_block) {
            n_blocks = num_blocks;
            partitions.resize(local_block.rows());
            return decompose(local_block, n_blocks, &partitions[0]);
        }

        /**
         * Blocks of similar size for all processes. The number of dofs that are left in the interior can be very
         * different for each process, since for each pair of processes only one contributes to the skeleton. Therefore,
         * only the interior is decomposed, and the number of blocks is chosen according to its size.
         */
        bool decompose_interior(const Matrix &local_block) {
            const SizeType n_rows = local_block.rows();

            std::vector<PetscInt> interior;
            for (SizeType i = 0; i < n_rows; ++i) {
                if (!is_skeleton[i]) interior.push_back(i);
            }

            const SizeType n_interior = interior.size();
            n_blocks = std::max(SizeType(1), (n_interior + target_block_size / 2) / target_block_size);

            partitions.assign(n_rows, 0);
            if (n_blocks == 1) return true;

            IS is_interior;
            ISCreateGeneral(PETSC_COMM_SELF, n_interior, interior.data(), PETSC_USE_POINTER, &is_interior);

            Mat raw_interior_block = nullptr;
            MatCreateSubMatrix(
                local_block.raw_type(), is_interior, is_interior, MAT_INITIAL_MATRIX, &raw_interior_block);
            ISDestroy(&is_interior);

            // Not all processes get here, hence nothing can be created on the communicator of the matrix
            Matrix interior_block(Communicator::self());
            interior_block.own(raw_interior_block);

            std::vector<int> interior_partitions(n_interior);
            if (!decompose(interior_block, n_blocks, &interior_partitions[0])) return false;

            std::fill(partitions.begin(), partitions.end(), -1);
            for (SizeType i = 0; i < n_interior; ++i) {
                partitions[interior[i]] = interior_partitions[i];
            }

            // The other dofs can be part of the interior for the next matrix, e.g., when the contact is lost. They are
            // added to the block of one of their neighbors.
            auto mat_view = crs_view(local_block);
            for (SizeType i = 0; i < n_rows; ++i) {
                if (partitions[i] >= 0) continue;

                auto row = mat_view.row(i);
                for (int k = 0; k < int(row.length) && partitions[i] < 0; ++k) {
                    partitions[i] = partitions[row.colidx(k)];
                }

                partitions[i] = std::max(partitions[i], 0);
            }

            return true;
        }
#endif  // UTOPIA_ENABLE_METIS

        void extend_skeleton_selection_with_local_decomposition(const Matrix &mat) {
            if (num_blocks == 0 && target_block_size == 0) return;

#ifdef UTOPIA_ENABLE_METIS
            UTOPIA_TRACE_REGION_BEGIN("BDDOperator::extend_skeleton_with_local_blocks");

            Matrix local_block;
            local_block_view(mat, local_block);

            // Any partition is valid, hence it is computed only once, even if the matrix changes
            if (SizeType(partitions.size()) != local_block.rows()) {
                const bool ok = target_block_size > 0 ? decompose_interior(local_block) : decompose_all(local_block);

                if (!ok) {
                    UTOPIA_TRACE_REGION_END("BDDOperator::extend_skeleton_with_local_blocks");
                    Utopia::Abort("Failed to decompose into blocks");
                }
            }

            auto mat_view = crs_view(local_block);

            int n_rows = mat_view.rows();
            int n_interface = 0;

            // Same rules as for the process interface (see extend_skeleton_one_sided)
            for (int pass = one_sided_interface ? 0 : 1; pass < 2; ++pass) {
                for (int r = 0; r < n_rows; ++r) {
                    if (one_sided_interface && is_skeleton[r]) continue;

                    auto row = mat_view.row(r);
                    const int p_r = partitions[r];

                    for (int k = 0; k < int(row.length); ++k) {
                        const auto c = row.colidx(k);
                        const int p_c = partitions[c];
                        if (p_r == p_c) continue;

                        if (one_sided_interface) {
                            const bool is_mine = (p_r < p_c) == ((p_r + p_c) % 2 == 0);
                            if (is_skeleton[c] || (pass == 0 && !is_mine)) continue;
                        }

                        ++n_interface;
                        is_skeleton[r] = true;
                        break;
                    }
                }
            }

            if (verbose) {
                // One line for all processes: printing one after the other is slow with many processes
                const SizeType n_interface_global = mat.comm().sum(SizeType(n_interface));
                const SizeType n_blocks_global = mat.comm().sum(SizeType(n_blocks));
                const SizeType n_blocks_max = mat.comm().max(SizeType(n_blocks));

                std::stringstream ss;
                ss << n_blocks_global << " blocks, at most " << n_blocks_max << " per process (" << n_interface_global
                   << "/" << mat.rows() << ")\n";
                mat.comm().root_print(ss.str(), utopia::out().stream());
            }

            UTOPIA_TRACE_REGION_END("BDDOperator::extend_skeleton_with_local_blocks");
#else
            UTOPIA_UNUSED(mat);
#endif  // UTOPIA_ENABLE_METIS
        }

        void initialize_dof_indices(const Matrix &mat) {
            const SizeType local_rows = mat.local_rows();

            SizeType n_skeleton = 0;
            for (SizeType i = 0; i < local_rows; ++i) {
                n_skeleton += is_skeleton[i];
            }

            const SizeType n_eliminated = local_rows - n_skeleton;

            skeleton_dofs.clear();
            eliminated_dofs.clear();

            skeleton_dofs.reserve(n_skeleton);
            eliminated_dofs.reserve(n_eliminated);

            auto rr = mat.row_range();
            for (SizeType i = 0; i < local_rows; ++i) {
                if (is_skeleton[i]) {
                    skeleton_dofs.push_back(i + rr.begin());
                }
            }

            for (SizeType i = 0; i < local_rows; ++i) {
                if (!is_skeleton[i]) {
                    eliminated_dofs.push_back(i + rr.begin());
                }
            }
        }

        void extend_skeleton_with_constrained_dofs(const Matrix &mat) {
            const Scalar off_diag_tol = std::numeric_limits<Scalar>::epsilon();

            Vector mask(row_layout(mat), 0);

            is_constrained.resize(mat.local_rows());
            std::fill(std::begin(is_constrained), std::end(is_constrained), false);

            {
                auto mask_view = view_device(mask);

                mat.read(UTOPIA_LAMBDA(const SizeType &i, const SizeType &j, const Scalar &value) {
                    if (i == j) return;

                    if (device::abs(value) > off_diag_tol) {
                        mask_view.atomic_add(i, 1);
                    }
                });
            }

            {
                auto mask_view = local_view_device(mask);

                // FIXME ref capture
                parallel_for(local_range_device(mask), [&](const SizeType i) {
                    if (mask_view.get(i) == 0) {
                        is_skeleton[i] = true;
                        is_constrained[i] = true;
                    }
                });

                if (verbose) {
                    parallel_for(
                        local_range_device(mask), UTOPIA_LAMBDA(const SizeType i) {
                            if (mask_view.get(i) == 0) {
                                mask_view.set(i, 1);
                            } else {
                                mask_view.set(i, 0);
                            }
                        });
                }
            }

            if (verbose) {
                SizeType n_linear_constraints = sum(mask);
                std::stringstream ss;
                ss << "n_linear_constraints: " << n_linear_constraints << "\n";
                mat.comm().root_print(ss.str(), utopia::out().stream());
            }
        }

        void fix_skeleton_wrt_block_size(const Matrix &mat) {
            if (block_size <= 1) return;

            const SizeType n = is_skeleton.size();

            SizeType n_selected_before = 0;
            SizeType n_selected_after = 0;

            for (SizeType i = 0; i < n; i += block_size) {
                bool is_selected = false;

                for (int d = 0; d < block_size; ++d) {
                    bool is_selected_i = is_skeleton[i + d];
                    is_selected = is_selected || is_selected_i;

                    n_selected_before += is_selected_i;
                }

                if (is_selected) {
                    for (int d = 0; d < block_size; ++d) {
                        is_skeleton[i + d] = true;
                    }

                    n_selected_after += block_size;
                }
            }

            if (verbose) {
                auto &&comm = mat.comm();

                n_selected_before = comm.sum(n_selected_before);
                n_selected_after = comm.sum(n_selected_after);

                std::stringstream ss;
                ss << "Skeleton (before -> after): " << n_selected_before << " -> " << n_selected_after << " / "
                   << mat.rows() << " dofs\n";

                comm.root_print(ss.str());
            }
        }

        void initialize_constraints() {
            const Scalar *diag_array = nullptr;
            Vector diag_skeleton;
            schur_complement.reduced_matrix()->build_diag(diag_skeleton);

            constrained.clear();
            constrained_diag.clear();

            VecGetArrayRead(diag_skeleton.raw_type(), &diag_array);

            const SizeType offset = matrix->row_range().begin();
            const SizeType n = skeleton_dofs.size();
            for (SizeType i = 0; i < n; ++i) {
                if (is_constrained[skeleton_dofs[i] - offset]) {
                    constrained.push_back(i);
                    constrained_diag.push_back(diag_array[i]);
                }
            }

            VecRestoreArrayRead(diag_skeleton.raw_type(), &diag_array);
        }

        bool initialize_operator(const std::shared_ptr<const Matrix> &matrix_ptr) {
            const Matrix &mat = *matrix_ptr;
            matrix = matrix_ptr;

            init_skeleton_selection(mat);
            extend_skeleton_with_constrained_dofs(mat);
            extend_skeleton_with_process_interface(mat);
            extend_skeleton_selection_with_local_decomposition(mat);
            fix_skeleton_wrt_block_size(mat);
            initialize_dof_indices(mat);

            if (!schur_complement.initialize_from_selection(mat, eliminated_dofs)) return false;

            initialize_constraints();
            return true;
        }

        bool initialize_righthand_side(const Vector &rhs) {
            if (!schur_complement.apply_righthand_side(rhs, rhs_eliminated, rhs_skeleton)) return false;

            // The columns of the constrained dofs are moved to the right-hand side
            x_free.zeros(layout(rhs_skeleton));

            Scalar max_abs_value = 0;

            {
                auto rhs_view = const_local_view_device(rhs_skeleton);
                auto x_view = local_view_device(x_free);

                for (std::size_t k = 0; k < constrained.size(); ++k) {
                    const Scalar value = rhs_view.get(constrained[k]) / constrained_diag[k];
                    x_view.set(constrained[k], value);
                    max_abs_value = std::max(max_abs_value, device::abs(value));
                }
            }

            if (rhs.comm().max(max_abs_value) == 0) return true;

            Vector lift;
            if (!schur_complement.apply(x_free, lift)) return false;

            {
                auto lift_view = local_view_device(lift);

                for (auto i : constrained) {
                    lift_view.set(i, 0.);
                }
            }

            rhs_skeleton -= lift;
            return true;
        }

        /**
         * The boundary conditions are typically imposed by changing only the rows of the matrix, which is then not
         * symmetric. Here the operator is applied as if both rows and columns of the constrained dofs were eliminated,
         * otherwise the methods based on conjugate directions might stagnate.
         */
        bool apply(const Vector &x_skeleton, Vector &y_skeleton) const {
            x_free = x_skeleton;

            {
                auto x_view = local_view_device(x_free);

                for (auto i : constrained) {
                    x_view.set(i, 0.);
                }
            }

            if (!schur_complement.apply(x_free, y_skeleton)) return false;

            {
                auto x_view = const_local_view_device(x_skeleton);
                auto y_view = local_view_device(y_skeleton);

                for (std::size_t k = 0; k < constrained.size(); ++k) {
                    y_view.set(constrained[k], constrained_diag[k] * x_view.get(constrained[k]));
                }
            }

            return true;
        }

        bool finalize(const Vector &x_skeleton, Vector &x) {
            return schur_complement.finalize_from_eliminated_rhs(rhs_eliminated, x_skeleton, x);
        }

        Vector rhs_eliminated;
        Vector rhs_skeleton;

        IndexSet skeleton_dofs;
        IndexSet eliminated_dofs;

        // User selector
        Selector selector;

        // Internal selector
        Selector is_skeleton;

        // Dofs with linear constraints (rows with only the diagonal entry)
        Selector is_constrained;

        // Local indices with respect to the skeleton and corresponding diagonal entries
        std::vector<SizeType> constrained;
        std::vector<Scalar> constrained_diag;

        // Buffer for skeleton vectors where the constrained dofs are zero
        mutable Vector x_free;

        std::shared_ptr<const Matrix> matrix;

        bool verbose{false};
        // bool debug{false};
        // bool handle_linear_constraints{true};

        int block_size{1};
        int num_blocks{0};
        int target_block_size{0};  // Dofs per block. If positive, it replaces num_blocks
        int n_blocks{0};           // Number of blocks of this process
        std::vector<int> partitions;
        bool one_sided_interface{true};

        std::string preconditioner_type{"inv_diag"};
        std::shared_ptr<SkeletonMultigrid> multigrid{std::make_shared<SkeletonMultigrid>()};
        std::shared_ptr<SkeletonCoarseSpace> coarse_space{std::make_shared<SkeletonCoarseSpace>()};
        std::vector<std::shared_ptr<Vector>> near_null_space;

        SchurComplement<Matrix> schur_complement;
    };

    template <class Matrix, class Vector>
    void BDDOperator<Matrix, Vector>::read(Input &in) {
        in.get("preconditioner_type", impl_->preconditioner_type);
        in.get("verbose", impl_->verbose);
        // in.get("debug", impl_->debug);
        in.get("block_size", impl_->block_size);
        // in.get("handle_linear_constraints", impl_->handle_linear_constraints);
        const int num_blocks = impl_->num_blocks;
        in.get("num_blocks", impl_->num_blocks);
        const int target_block_size = impl_->target_block_size;
        in.get("target_block_size", impl_->target_block_size);

        if (num_blocks != impl_->num_blocks || target_block_size != impl_->target_block_size) {
            impl_->partitions.clear();
        }

        in.get("one_sided_interface", impl_->one_sided_interface);
        in.get("schur_complement", impl_->schur_complement);
        in.get("multigrid", *impl_->multigrid);
        in.get("coarse_space", *impl_->coarse_space);
    }

    template <class Matrix, class Vector>
    BDDOperator<Matrix, Vector>::BDDOperator() : impl_(utopia::make_unique<Impl>()) {}

    template <class Matrix, class Vector>
    BDDOperator<Matrix, Vector>::~BDDOperator() = default;

    template <class Matrix, class Vector>
    bool BDDOperator<Matrix, Vector>::initialize(const std::shared_ptr<const Vector> &rhs) {
        UTOPIA_TRACE_REGION_BEGIN("BDDOperator::initialize(vector)");
        assert(rhs);
        bool ok = impl_->initialize_righthand_side(*rhs);
        UTOPIA_TRACE_REGION_END("BDDOperator::initialize(vector)");
        return ok;
    }

    template <class Matrix, class Vector>
    typename BDDOperator<Matrix, Vector>::Selector &BDDOperator<Matrix, Vector>::selector() {
        return impl_->selector;
    }

    template <class Matrix, class Vector>
    bool BDDOperator<Matrix, Vector>::initialize(const std::shared_ptr<const Matrix> &matrix) {
        UTOPIA_TRACE_REGION_BEGIN("BDDOperator::initialize(matrix)");
        bool ok = impl_->initialize_operator(matrix);
        UTOPIA_TRACE_REGION_END("BDDOperator::initialize(matrix)");
        return ok;
    }

    template <class Matrix, class Vector>
    const Vector &BDDOperator<Matrix, Vector>::righthand_side() const {
        return impl_->rhs_skeleton;
    }

    template <class Matrix, class Vector>
    std::shared_ptr<Matrix> BDDOperator<Matrix, Vector>::reduced_matrix() const {
        return impl_->schur_complement.reduced_matrix();
    }

    template <class Matrix, class Vector>
    const typename BDDOperator<Matrix, Vector>::IndexSet &BDDOperator<Matrix, Vector>::skeleton_dofs() const {
        return impl_->skeleton_dofs;
    }

    template <class Matrix, class Vector>
    bool BDDOperator<Matrix, Vector>::apply(const Vector &x_skeleton, Vector &rhs_skeleton) const {
        UTOPIA_TRACE_REGION_BEGIN("BDDOperator::apply");

        bool ok = impl_->apply(x_skeleton, rhs_skeleton);

        UTOPIA_TRACE_REGION_END("BDDOperator::apply");
        return ok;
    }

    template <class Matrix, class Vector>
    bool BDDOperator<Matrix, Vector>::finalize(const Vector &x_skeleton, Vector &x) {
        UTOPIA_TRACE_REGION_BEGIN("BDDOperator::finalize");

        bool ok = impl_->finalize(x_skeleton, x);

        UTOPIA_TRACE_REGION_END("BDDOperator::finalize");
        return ok;
    }

    template <class Matrix, class Vector>
    void BDDOperator<Matrix, Vector>::set_near_null_space(const std::vector<std::shared_ptr<Vector>> &modes) {
        impl_->near_null_space = modes;
    }

    template <class Matrix, class Vector>
    std::shared_ptr<Preconditioner<Vector>> BDDOperator<Matrix, Vector>::create_preconditioner() const {
        if (impl_->preconditioner_type == "inv") {
            if (impl_->verbose) comm().root_print("Using inv(A_GG) preconditioner");

            auto solver = std::make_shared<Factorization<Matrix, Vector>>();
            solver->update(reduced_matrix());
            return solver;
        } else if (impl_->preconditioner_type == "amg") {
            if (impl_->verbose) comm().root_print("Using amg(A_GG) preconditioner");

            auto solver = std::make_shared<KSPSolver<Matrix, Vector>>();
            solver->ksp_type(KSPPREONLY);
            solver->pc_type(PCHYPRE);
            solver->update(reduced_matrix());
            solver->max_it(1);
            return solver;
        } else if (impl_->preconditioner_type == "multigrid") {
            if (impl_->verbose) comm().root_print("Using multigrid(A) preconditioner");

            // Constrained dofs and user selected dofs (e.g., with bounds) are not handled by the multigrid
            Selector decoupled = impl_->is_constrained;
            for (std::size_t i = 0; i < impl_->selector.size(); ++i) {
                if (impl_->selector[i]) decoupled[i] = true;
            }

            impl_->multigrid->init(
                *impl_->matrix, *reduced_matrix(), impl_->skeleton_dofs, decoupled, impl_->block_size);
            return impl_->multigrid;
        } else if (impl_->preconditioner_type == "coarse") {
            if (impl_->verbose) comm().root_print("Using inv(diag(A_GG)) with coarse spaces");

            if (impl_->near_null_space.empty()) {
                Utopia::Abort(
                    "BDDOperator: preconditioner_type coarse needs the near null space (e.g., rigid_body_modes: true "
                    "in the nonlinear solver)");
            }

            auto d = std::make_shared<Vector>();
            this->diag(*d);
            *d = 1. / (*d);

            // As for the multigrid, the dofs with bounds get no coarse functions. MPRGP applies the preconditioner to
            // the free dofs only, which would cut the coarse functions on the active ones.
            Selector decoupled = impl_->is_constrained;
            for (std::size_t i = 0; i < impl_->selector.size(); ++i) {
                if (impl_->selector[i]) decoupled[i] = true;
            }

            if (impl_->coarse_space->init(*impl_->matrix,
                                          impl_->schur_complement,
                                          impl_->skeleton_dofs,
                                          impl_->is_skeleton,
                                          decoupled,
                                          impl_->partitions,
                                          impl_->near_null_space,
                                          d)) {
                return impl_->coarse_space;
            }

            comm().root_print("BDDOperator: the coarse space failed, using inv(diag(A_GG)) only");
            return std::make_shared<VectorPreconditioner<Vector>>(d);
        } else {
            if (impl_->verbose) comm().root_print("Using inv(diag(diag(A_GG)) preconditioner");

            auto d = std::make_shared<Vector>();
            this->diag(*d);
            *d = 1. / (*d);
            auto prec = std::make_shared<VectorPreconditioner<Vector>>(d);
            return prec;
        }
    }

    template <class Matrix, class Vector>
    typename BDDOperator<Matrix, Vector>::Layout BDDOperator<Matrix, Vector>::vector_layout() const {
        return row_layout(*impl_->schur_complement.reduced_matrix());
    }

    template <class Matrix, class Vector>
    void BDDOperator<Matrix, Vector>::create_vector(Vector &x_skeleton) {
        x_skeleton.zeros(this->vector_layout());
    }

    template <class Matrix, class Vector>
    void BDDOperator<Matrix, Vector>::select(const Vector &x, Vector &x_skeleton) const {
        impl_->schur_complement.select(x, x_skeleton);
    }

    template <class Matrix, class Vector>
    void BDDOperator<Matrix, Vector>::diag(Vector &d) const {
        impl_->schur_complement.reduced_matrix()->build_diag(d);
    }

    template <class Matrix, class Vector>
    Size BDDOperator<Matrix, Vector>::size() const {
        return impl_->schur_complement.size();
    }

    template <class Matrix, class Vector>
    Size BDDOperator<Matrix, Vector>::local_size() const {
        return impl_->schur_complement.local_size();
    }

    template <class Matrix, class Vector>
    typename Traits<Vector>::Communicator &BDDOperator<Matrix, Vector>::comm() {
        return impl_->schur_complement.comm();
    }

    template <class Matrix, class Vector>
    const typename Traits<Vector>::Communicator &BDDOperator<Matrix, Vector>::comm() const {
        return impl_->schur_complement.comm();
    }

    template class BDDOperator<PetscMatrix, PetscVector>;

}  // namespace utopia
