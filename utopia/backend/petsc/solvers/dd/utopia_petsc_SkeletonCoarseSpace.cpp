#include "utopia_petsc_SkeletonCoarseSpace.hpp"

#include "utopia_DenseBlockInverse.hpp"
#include "utopia_Instance.hpp"
#include "utopia_Tracer.hpp"
#include "utopia_make_unique.hpp"
#include "utopia_petsc_Matrix.hpp"
#include "utopia_petsc_SharedCholesky.hpp"
#include "utopia_petsc_Vector.hpp"

#include <petscblaslapack.h>

#include <algorithm>
#include <functional>

#include <sched.h>
#ifdef __linux__
#include <unistd.h>
#endif
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <sstream>

namespace utopia {

    namespace {

        /// Eigenvalues and eigenvectors of a small symmetric matrix (column major) with the cyclic Jacobi method
        void symmetric_eigen(const int n, std::vector<double> A, std::vector<double> &lambda, std::vector<double> &V) {
            V.assign(n * n, 0.);
            for (int i = 0; i < n; ++i) V[i + i * n] = 1.;

            for (int sweep = 0; sweep < 100; ++sweep) {
                double off = 0., all = 0.;
                for (int q = 0; q < n; ++q) {
                    for (int p = 0; p < n; ++p) {
                        all += A[p + q * n] * A[p + q * n];
                        if (p != q) off += A[p + q * n] * A[p + q * n];
                    }
                }

                if (off <= 1e-30 * all) break;

                for (int p = 0; p < n - 1; ++p) {
                    for (int q = p + 1; q < n; ++q) {
                        const double apq = A[p + q * n];
                        if (apq == 0.) continue;

                        const double theta = (A[q + q * n] - A[p + p * n]) / (2. * apq);
                        const double t = (theta >= 0 ? 1. : -1.) / (std::abs(theta) + std::sqrt(theta * theta + 1.));
                        const double c = 1. / std::sqrt(t * t + 1.), s = t * c;

                        for (int k = 0; k < n; ++k) {
                            const double akp = A[k + p * n], akq = A[k + q * n];
                            A[k + p * n] = c * akp - s * akq;
                            A[k + q * n] = s * akp + c * akq;
                        }

                        for (int k = 0; k < n; ++k) {
                            const double apk = A[p + k * n], aqk = A[q + k * n];
                            A[p + k * n] = c * apk - s * aqk;
                            A[q + k * n] = s * apk + c * aqk;
                        }

                        for (int k = 0; k < n; ++k) {
                            const double vkp = V[k + p * n], vkq = V[k + q * n];
                            V[k + p * n] = c * vkp - s * vkq;
                            V[k + q * n] = s * vkp + c * vkq;
                        }
                    }
                }
            }

            lambda.resize(n);
            for (int i = 0; i < n; ++i) lambda[i] = A[i + i * n];
        }

        /**
         * Orthonormalization of m functions from their Gram matrix G (m x m): the columns of T (m x k) give k
         * orthonormal functions. Directions with a small eigenvalue are dropped (e.g., rotations on a line of nodes).
         */
        int orthonormalize(const int m, const std::vector<double> &G, std::vector<double> &T) {
            std::vector<double> lambda, V;
            symmetric_eigen(m, G, lambda, V);

            double lambda_max = 0.;
            for (auto l : lambda) lambda_max = std::max(lambda_max, l);

            T.clear();
            int k = 0;
            if (lambda_max <= 0.) return 0;

            for (int i = 0; i < m; ++i) {
                if (lambda[i] <= 1e-10 * lambda_max) continue;

                const double scale = 1. / std::sqrt(lambda[i]);
                for (int p = 0; p < m; ++p) T.push_back(V[p + i * m] * scale);
                ++k;
            }

            return k;
        }

        void symmetrize(const int n, std::vector<double> &A) {
            for (int c = 0; c < n; ++c) {
                for (int r = 0; r < c; ++r) {
                    const double v = 0.5 * (A[r + std::size_t(c) * n] + A[c + std::size_t(r) * n]);
                    A[r + std::size_t(c) * n] = A[c + std::size_t(r) * n] = v;
                }
            }
        }

        /// Cholesky factorization (lower, column major). A small shift is added if the matrix is not definite.
        bool cholesky(const int n, std::vector<double> &A) {
            if (n == 0) return true;

            const std::vector<double> copy = A;
            double max_diag = 0.;
            for (int i = 0; i < n; ++i) max_diag = std::max(max_diag, std::abs(copy[i + i * n]));

            for (double shift : {0., 1e-12, 1e-8}) {
                A = copy;
                for (int i = 0; i < n; ++i) A[i + i * n] += shift * max_diag;

                PetscBLASInt bn = n, info = 0;
                LAPACKpotrf_("L", &bn, A.data(), &bn, &info);
                if (info == 0) return true;
            }

            return false;
        }

        /**
         * Functions of different blocks can be linearly dependent, e.g., if the blocks share all their nodes. Then the
         * matrix is singular: a solve with the factor still gives the right correction, because the right-hand side is
         * consistent, but the explicit inverse is useless. The eigenvectors v of the matrix scaled by its diagonal with
         * (almost) zero eigenvalue are the combinations that give the zero function, and lambda_max v v^T is added for
         * each of them. This makes the matrix regular and does not change the correction.
         * @return the number of such combinations, or -1 if the eigenvalues cannot be computed
         */
        int regularize_dependent(const int n, const double tol, std::vector<double> &A, double &condition) {
            condition = 1.;
            if (n == 0) return 0;

            std::vector<double> scale(n), V(A.size()), lambda(n);
            for (int i = 0; i < n; ++i) {
                const double a = A[i + std::size_t(i) * n];
                scale[i] = a > 0. ? std::sqrt(a) : 1.;
            }

            for (int j = 0; j < n; ++j) {
                for (int i = 0; i < n; ++i) {
                    V[i + std::size_t(j) * n] = A[i + std::size_t(j) * n] / (scale[i] * scale[j]);
                }
            }

            PetscBLASInt bn = n, lwork = 34 * n, info = 0;
            std::vector<double> work(lwork);
            LAPACKsyev_("V", "L", &bn, V.data(), &bn, lambda.data(), work.data(), &lwork, &info);
            if (info != 0 || lambda[n - 1] <= 0.) return -1;

            int k = 0;
            for (; k < n && lambda[k] <= tol * lambda[n - 1]; ++k) {
                const double *v = &V[std::size_t(k) * n];
                for (int j = 0; j < n; ++j) {
                    const double f = lambda[n - 1] * v[j] * scale[j];
                    for (int i = 0; i < n; ++i) A[i + std::size_t(j) * n] += f * v[i] * scale[i];
                }
            }

            condition = k < n ? lambda[n - 1] / lambda[k] : 1.;
            return k;
        }

        void cholesky_solve(const int n, const std::vector<double> &L, double *b) {
            if (n == 0) return;
            PetscBLASInt bn = n, one = 1, info = 0;
            LAPACKpotrs_("L", &bn, &one, const_cast<double *>(L.data()), &bn, b, &bn, &info);
        }

        /**
         * Connected components of the graph of the matrix (e.g., the bodies of a contact problem), labeled with the
         * smallest global index of their dofs. A local union-find, then the labels are exchanged with the neighboring
         * processes (in both directions) until they do not change.
         */
        std::vector<PetscInt> component_labels(const PetscMatrix &matrix) {
            Mat A = matrix.raw_type(), A_diag = A, A_off = nullptr;
            const PetscInt *garray = nullptr;
            PetscBool is_mpiaij = PETSC_FALSE;
            PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(A), MATMPIAIJ, &is_mpiaij);
            if (is_mpiaij) MatMPIAIJGetSeqAIJ(A, &A_diag, &A_off, &garray);

            PetscInt begin = 0, end = 0;
            MatGetOwnershipRange(A, &begin, &end);
            const PetscInt n = end - begin;

            std::vector<PetscInt> parent(n);
            for (PetscInt i = 0; i < n; ++i) parent[i] = i;
            auto find = [&](PetscInt i) {
                while (parent[i] != i) {
                    parent[i] = parent[parent[i]];
                    i = parent[i];
                }
                return i;
            };

            {
                PetscInt nr = 0;
                const PetscInt *ia = nullptr, *ja = nullptr;
                PetscBool done = PETSC_FALSE;
                MatGetRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);
                for (PetscInt i = 0; i < nr && done; ++i) {
                    for (PetscInt k = ia[i]; k < ia[i + 1]; ++k) {
                        const PetscInt a = find(i), b = find(ja[k]);
                        if (a != b) parent[std::max(a, b)] = std::min(a, b);
                    }
                }
                MatRestoreRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);
            }

            std::vector<PetscInt> root_label(n, std::numeric_limits<PetscInt>::max());
            for (PetscInt i = 0; i < n; ++i) {
                const PetscInt r = find(i);
                root_label[r] = std::min(root_label[r], begin + i);
            }

            if (A_off) {
                MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(A));
                PetscInt n_ghosts = 0;
                MatGetSize(A_off, nullptr, &n_ghosts);

                Vec labels, ghost_labels;
                VecScatter scatter;
                IS is_ghosts;
                MatCreateVecs(A, nullptr, &labels);
                VecCreateSeq(PETSC_COMM_SELF, n_ghosts, &ghost_labels);
                ISCreateGeneral(PETSC_COMM_SELF, n_ghosts, garray, PETSC_COPY_VALUES, &is_ghosts);
                VecScatterCreate(labels, is_ghosts, ghost_labels, nullptr, &scatter);

                PetscInt nr = 0;
                const PetscInt *ia = nullptr, *ja = nullptr;
                PetscBool done = PETSC_FALSE;
                MatGetRowIJ(A_off, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);

                for (int iter = 0; iter < 10000; ++iter) {
                    PetscScalar *array = nullptr;
                    VecGetArray(labels, &array);
                    for (PetscInt i = 0; i < n; ++i) array[i] = root_label[find(i)];
                    VecRestoreArray(labels, &array);

                    VecScatterBegin(scatter, labels, ghost_labels, INSERT_VALUES, SCATTER_FORWARD);
                    VecScatterEnd(scatter, labels, ghost_labels, INSERT_VALUES, SCATTER_FORWARD);

                    // Both directions: the smallest label of the two sides of each coupling
                    int changed = 0;
                    PetscScalar *ghost_array = nullptr;
                    VecGetArray(ghost_labels, &ghost_array);
                    for (PetscInt i = 0; i < nr && done; ++i) {
                        const PetscInt r = find(i);
                        for (PetscInt k = ia[i]; k < ia[i + 1]; ++k) {
                            const PetscInt g = PetscInt(ghost_array[ja[k]]);
                            if (g < root_label[r]) {
                                root_label[r] = g;
                                changed = 1;
                            } else if (root_label[r] < g) {
                                ghost_array[ja[k]] = root_label[r];
                            }
                        }
                    }
                    VecRestoreArray(ghost_labels, &ghost_array);

                    VecScatterBegin(scatter, ghost_labels, labels, MIN_VALUES, SCATTER_REVERSE);
                    VecScatterEnd(scatter, ghost_labels, labels, MIN_VALUES, SCATTER_REVERSE);

                    const PetscScalar *result = nullptr;
                    VecGetArrayRead(labels, &result);
                    for (PetscInt i = 0; i < n; ++i) {
                        const PetscInt r = find(i);
                        if (PetscInt(result[i]) < root_label[r]) {
                            root_label[r] = PetscInt(result[i]);
                            changed = 1;
                        }
                    }
                    VecRestoreArrayRead(labels, &result);

                    MPI_Allreduce(MPI_IN_PLACE, &changed, 1, MPI_INT, MPI_MAX, comm);
                    if (!changed) break;
                }

                MatRestoreRowIJ(A_off, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done);
                VecScatterDestroy(&scatter);
                ISDestroy(&is_ghosts);
                VecDestroy(&ghost_labels);
                VecDestroy(&labels);
            }

            std::vector<PetscInt> labels(n);
            for (PetscInt i = 0; i < n; ++i) labels[i] = root_label[find(i)];
            return labels;
        }

        /// A level of groups: consecutive processes (size > 0), or the processes of a socket or of a node (size 0)
        struct GroupSpec {
            std::string kind;  // ranks, socket or node
            int size{0};
        };

        std::vector<GroupSpec> parse_groups(const std::string &str) {
            std::vector<GroupSpec> specs;
            std::stringstream ss(str);
            std::string item;
            while (std::getline(ss, item, ',')) {
                const auto first = item.find_first_not_of(" \t");
                if (first == std::string::npos) continue;
                item = item.substr(first, item.find_last_not_of(" \t") - first + 1);
                if (item == "socket" || item == "node") {
                    specs.push_back({item, 0});
                } else {
                    specs.push_back({"ranks", std::stoi(item)});
                }
            }
            return specs;
        }

        /// NUMA node of the core this process runs on, -1 if unknown. On Alps each Grace socket is one NUMA node.
        /// Meaningful only if the processes are bound to cores (e.g., srun --cpu-bind=cores).
        int numa_node_of_this_process() {
#ifdef __linux__
            const int cpu = sched_getcpu();
            if (cpu < 0) return -1;
            for (int node = 0; node < 1024; ++node) {
                const std::string path =
                    "/sys/devices/system/cpu/cpu" + std::to_string(cpu) + "/node" + std::to_string(node);
                if (access(path.c_str(), F_OK) == 0) return node;
            }
#endif
            return -1;
        }

        /// Color of this process in the groups of a level: consecutive ranks, or its socket or node
        int group_color(const GroupSpec &spec, MPI_Comm comm) {
            int rank = 0;
            MPI_Comm_rank(comm, &rank);
            if (spec.kind == "ranks") return rank / spec.size;

            MPI_Comm node = MPI_COMM_NULL;
            MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node);
            int node_color = rank;
            MPI_Allreduce(&rank, &node_color, 1, MPI_INT, MPI_MIN, node);
            MPI_Comm_free(&node);
            if (spec.kind == "node") return node_color;

            const int numa = numa_node_of_this_process();
            int unknown = numa < 0, any_unknown = 0;
            MPI_Allreduce(&unknown, &any_unknown, 1, MPI_INT, MPI_MAX, comm);
            if (any_unknown) {
                if (rank == 0) {
                    utopia::err() << "SkeletonCoarseSpace: the socket of some processes is unknown (not bound to cores, "
                                     "or not Linux), sockets are treated as nodes\n";
                }
                return node_color;
            }
            return node_color * 1024 + numa;
        }

    }  // namespace

    /**
     * Application of the additive combination with one exchange for all levels.
     *
     * The functions of all levels come from the same modes: a function of a group is the combination T of the modes on
     * the skeleton of the group, and the weights of the blocks of a process add up to one. Hence the restriction to
     * any level follows from the sums of (mode times residual) over the blocks, which are added up over the blocks of
     * a process, the processes of a group, the groups of the next level, and so on. Each process writes its sums once.
     * The corrections of the group levels return as coefficients of the modes, and are added in the one prolongation of
     * the block level.
     *
     * There is one stage for each level with groups. One process of each group, its root, adds up the sums of the group
     * and passes them to the groups that are coupled with it, computes the coefficients of the group for this level and
     * passes them to the processes of the group. The roots of different levels are different processes, so that the
     * levels are computed at the same time, and they do this before their part of the first level, for which every
     * process computes its own coefficients. Within a node the values go through shared memory, where the counter next
     * to them tells that they have arrived. Between the nodes only the roots communicate, and they compute their part
     * of the first level during this exchange. Between writing its sums and reading values of the others, a process does
     * the work of the diagonal and of the block level.
     */
    class NestedExchange {
    public:
        /// The functions of the group of this process in one level
        struct Group {
            std::vector<PetscInt> labels;        // the bodies of the group
            std::vector<int> k;                  // number of functions for each body
            std::vector<std::vector<double>> T;  // the functions as combinations of the modes (n_modes x k)
            bool is_leader{false};
        };

        struct Stage {
            std::string name;
            bool shared{true};  // all coupled groups lie within one node
            bool is_root{false};
            bool has_level{true};  // false: only adds up

            // The sums of this group, at the root
            std::vector<double> sums;

            // Slots in shared memory for the sums of each coupled group, after the counter of the application
            double *slots{nullptr};
            int stride{0};  // size of one of the two buffers, which alternate between applications
            int own_slot{0};
            std::vector<int> slot;   // of each group
            std::vector<int> begin;  // of the sums of each group in the columns of K
            std::vector<int> ids;    // position of each sum in those of the group of the next stage

            // Between nodes
            MPI_Comm roots{MPI_COMM_NULL};
            MPI_Request request{MPI_REQUEST_NULL};
            std::vector<int> counts, displs;
            std::vector<double> gathered;

            int root{0};  // rank in the group

            // From the sums of all coupled groups to the coefficients of this group, at the root: column-major
            int n_rows{0};
            std::vector<int> all_k;     // functions of each body of all coupled groups
            std::vector<double> all_T;  // and their combinations of the modes
            std::vector<double> K;
            std::vector<double> result;

            // One slot for the coefficients, if the group has several processes
            double *result_slots{nullptr};
            int result_stride{0};
            std::vector<int> result_ids;  // the coefficients of this process in those of the group
        };

        /// What a stage needs from MPI. It depends only on the groups and not on the functions, and is used again by the
        /// next exchange with the same groups.
        struct Resources {
            bool initialized{false};
            bool shared{false};
            MPI_Comm roots{MPI_COMM_NULL};
            SharedMemory slots, result_slots;

            Resources() = default;
            Resources(const Resources &) = delete;
            Resources &operator=(const Resources &) = delete;
            ~Resources() {
                if (roots != MPI_COMM_NULL) MPI_Comm_free(&roots);
            }
        };

        /// One for each stage. They have to outlive the exchange.
        explicit NestedExchange(std::vector<std::unique_ptr<Resources>> &resources) : resources_(resources) {}

        static bool within_node(MPI_Comm comm) {
            int size = 1, node_size = 1, rank = 0;
            MPI_Comm_size(comm, &size);
            MPI_Comm_rank(comm, &rank);
            MPI_Comm node = MPI_COMM_NULL;
            MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node);
            MPI_Comm_size(node, &node_size);
            MPI_Comm_free(&node);
            int ret = node_size == size;
            MPI_Allreduce(MPI_IN_PLACE, &ret, 1, MPI_INT, MPI_MIN, comm);
            return ret;
        }

        /**
         * @param coupling       the processes of all groups that are coupled with the group of this process
         * @param group_comm     the processes of this group
         * @param parent_labels  the bodies of all coupled groups together, nullptr for the last stage
         * @param has_level      false if this stage only adds up. Otherwise the rows of the inverse have to follow with
         *                       set_rows_of_inverse
         */
        void add_stage(const std::string &name,
                       MPI_Comm coupling,
                       MPI_Comm group_comm,
                       const Group &group,
                       const std::vector<PetscInt> *parent_labels,
                       const bool has_level) {
            Stage s;
            s.name = name;
            s.has_level = has_level;

            if (resources_.size() == stages.size()) resources_.push_back(utopia::make_unique<Resources>());
            auto &resources = *resources_[stages.size()];
            const bool first = !resources.initialized;
            if (first) resources.shared = within_node(coupling);
            resources.initialized = true;
            s.shared = resources.shared;

            // Another process for each stage, if the group is large enough
            int group_rank = 0, group_size = 1;
            MPI_Comm_rank(group_comm, &group_rank);
            MPI_Comm_size(group_comm, &group_size);
            s.root = stages.empty() ? 0 : std::min(int(stages.size()) - 1, group_size - 1);
            s.is_root = group_rank == s.root;

            int rank = 0, size = 1;
            MPI_Comm_rank(coupling, &rank);
            MPI_Comm_size(coupling, &size);

            // The groups in the order of their leaders, which is the order of their functions in the coarse problem
            const int mm = n_modes * n_modes;
            const int n_own = group.is_leader ? int(group.labels.size()) : 0;
            std::vector<int> n_labels(size), label_displs(size + 1, 0), is_leader(size);
            const int leads = group.is_leader;
            MPI_Allgather(&n_own, 1, MPI_INT, n_labels.data(), 1, MPI_INT, coupling);
            MPI_Allgather(&leads, 1, MPI_INT, is_leader.data(), 1, MPI_INT, coupling);
            for (int r = 0; r < size; ++r) label_displs[r + 1] = label_displs[r] + n_labels[r];
            const int n_all = label_displs[size];

            std::vector<PetscInt> labels(n_all);
            std::vector<int> k(n_all);
            MPI_Allgatherv(group.labels.data(), n_own, MPIU_INT, labels.data(), n_labels.data(), label_displs.data(),
                           MPIU_INT, coupling);
            MPI_Allgatherv(group.k.data(), n_own, MPI_INT, k.data(), n_labels.data(), label_displs.data(), MPI_INT,
                           coupling);

            std::vector<double> T(std::size_t(n_all) * mm), own_T(std::size_t(n_own) * mm, 0.);
            for (int l = 0; l < n_own; ++l) std::copy(group.T[l].begin(), group.T[l].end(), own_T.begin() + l * mm);
            std::vector<int> T_counts(size), T_displs(size);
            for (int r = 0; r < size; ++r) {
                T_counts[r] = n_labels[r] * mm;
                T_displs[r] = label_displs[r] * mm;
            }
            MPI_Allgatherv(own_T.data(), n_own * mm, MPI_DOUBLE, T.data(), T_counts.data(), T_displs.data(), MPI_DOUBLE,
                           coupling);

            const int cache_line = 64 / sizeof(double);
            auto slot_size = [&](const int values) { return (values + 1 + cache_line - 1) / cache_line * cache_line; };

            int index = 0;  // of the own group
            s.begin.push_back(0);
            for (int r = 0; r < size; ++r) {
                if (!is_leader[r]) continue;
                if (r == rank) index = s.slot.size();
                s.slot.push_back(s.stride);
                s.stride += slot_size(n_labels[r] * n_modes);
                s.begin.push_back(s.begin.back() + n_labels[r] * n_modes);
            }

            MPI_Bcast(&index, 1, MPI_INT, 0, group_comm);
            s.own_slot = s.slot[index];

            if (parent_labels) {
                for (int l = 0; l < n_all; ++l) {
                    const int body = position(*parent_labels, labels[l]);
                    for (int p = 0; p < n_modes; ++p) s.ids.push_back(body * n_modes + p);
                }
            }

            s.n_rows = group.labels.size() * n_modes;
            s.sums.resize(s.n_rows);
            s.result.resize(s.n_rows);
            for (auto label : local_labels) {
                const int body = position(group.labels, label);
                for (int p = 0; p < n_modes; ++p) s.result_ids.push_back(body * n_modes + p);
            }

            s.all_k = std::move(k);
            s.all_T = std::move(T);

            if (s.shared) {
                s.slots = allocate(resources.slots, coupling, 2 * s.stride);
            } else {
                if (first) MPI_Comm_split(coupling, s.is_root ? 0 : MPI_UNDEFINED, index, &resources.roots);
                s.roots = resources.roots;
                for (std::size_t g = 0; g + 1 < s.begin.size(); ++g) {
                    s.counts.push_back(s.begin[g + 1] - s.begin[g]);
                    s.displs.push_back(s.begin[g]);
                }
                s.gathered.resize(s.begin.back());
            }

            if (has_level && group_size > 1) {
                s.result_stride = slot_size(s.n_rows);
                s.result_slots = allocate(resources.result_slots, group_comm, 2 * s.result_stride);
            }

            stages.push_back(std::move(s));
        }

        /**
         * The rows of the inverse of the coarse matrix for the functions of this group, in terms of the modes. Only at
         * the root of the group.
         * @param inverse  the columns of the inverse for the functions of this group (n x number of functions)
         */
        void set_rows_of_inverse(Stage &s, const Group &group, const int n, const std::vector<double> &inverse) {
            const int n_all = s.all_k.size();
            const int mm = n_modes * n_modes, n_cols = n_all * n_modes;
            s.K.assign(std::size_t(s.n_rows) * n_cols, 0.);

            std::vector<double> y(n_cols);
            const double *e = inverse.data();
            for (std::size_t l = 0; l < group.labels.size(); ++l) {
                for (int m = 0; m < group.k[l]; ++m, e += n) {
                    int offset = 0;
                    for (int c = 0; c < n_all; ++c) {
                        for (int p = 0; p < n_modes; ++p) {
                            double v = 0.;
                            for (int q = 0; q < s.all_k[c]; ++q) {
                                v += s.all_T[std::size_t(c) * mm + p + q * n_modes] * e[offset + q];
                            }
                            y[c * n_modes + p] = v;
                        }
                        offset += s.all_k[c];
                    }

                    for (int c = 0; c < n_cols; ++c) {
                        double *col = &s.K[std::size_t(c) * s.n_rows + l * n_modes];
                        for (int p = 0; p < n_modes; ++p) col[p] += group.T[l][p + m * n_modes] * y[c];
                    }
                }
            }
        }

        /// Sums over the blocks of this process, then over the whole process
        void restrict_residual(const PetscScalar *r) {
            n_modes == 6 ? restrict_impl<6>(r) : restrict_impl<0>(r);
        }

        /// Adds all corrections
        void prolong(PetscScalar *s) { n_modes == 6 ? prolong_impl<6>(s) : prolong_impl<0>(s); }

        /// Starts an application: the sums of this process, for the first stage
        void start() {
            ++counter;
            std::fill(coefficients.begin(), coefficients.end(), 0.);
            if (stages.empty()) return;
            stages[0].sums = sums;
            pass_on(stages[0]);
        }

        /// The work for a group: adds up, starts the exchange between nodes, computes the coefficients within the node
        void roles() {
            for (std::size_t j = 1; j < stages.size(); ++j) {
                auto &s = stages[j];
                if (!s.is_root) continue;

                const auto &parts = stages[j - 1];
                std::fill(s.sums.begin(), s.sums.end(), 0.);
                for (std::size_t g = 0; g < parts.slot.size(); ++g) {
                    const double *values = arrived(parts, g);
                    const int begin = parts.begin[g], n = parts.begin[g + 1] - begin;
                    for (int c = 0; c < n; ++c) s.sums[parts.ids[begin + c]] += values[c];
                }
                pass_on(s);
            }

            for (std::size_t j = 1; j < stages.size(); ++j) {
                if (stages[j].is_root && stages[j].shared) solve(stages[j]);
            }
        }

        /// The part of this process in the first stage, then the end of the exchange between nodes
        void own() {
            if (!stages.empty() && stages[0].shared) solve(stages[0]);
            if (!stages.empty() && stages.back().is_root && !stages.back().shared) solve(stages.back());
        }

        /// Adds up the coefficients of all levels
        void finish() {
            for (auto &s : stages) {
                if (!s.has_level) continue;
                const double *result = s.result.data();
                if (s.result_slots) {
                    const double *slot = s.result_slots + (counter & 1) * s.result_stride;
                    wait_for(slot);
                    result = slot + 1;
                }
                for (std::size_t p = 0; p < coefficients.size(); ++p) coefficients[p] += result[s.result_ids[p]];
            }
        }

        int n_modes{0};
        std::vector<PetscInt> local_labels;  // the bodies of this process

        // The modes on the skeleton, the body (-1: no coarse functions) and the blocks of each row
        std::vector<double> z;
        std::vector<int> row_body, row_begin, row_block;

        std::vector<int> block_body;
        std::vector<double> block_sums;          // n_modes for each block
        std::vector<double> block_coefficients;  // the same

        std::vector<double> sums;          // n_modes for each body of this process
        std::vector<double> coefficients;  // the same
        std::vector<Stage> stages;

    private:
        static int position(const std::vector<PetscInt> &sorted, const PetscInt label) {
            return int(std::lower_bound(sorted.begin(), sorted.end(), label) - sorted.begin());
        }

        static double *allocate(SharedMemory &memory, MPI_Comm comm, const int size) {
            const std::size_t bytes = size * sizeof(double);
            return reinterpret_cast<double *>(memory.get(comm, bytes, bytes));
        }

        std::vector<std::unique_ptr<Resources>> &resources_;

        // A buffer is written again two applications later. By then its readers have finished with it, because the
        // values of the application in between depend on those that the readers wrote afterwards.
        void write(double *slot, const std::vector<double> &values) const {
            std::copy(values.begin(), values.end(), slot + 1);
            __atomic_store_n(reinterpret_cast<std::int64_t *>(slot), counter, __ATOMIC_RELEASE);
        }

        void wait_for(const double *slot) const {
            auto *arrived = reinterpret_cast<const std::int64_t *>(slot);
            for (int i = 0; __atomic_load_n(arrived, __ATOMIC_ACQUIRE) != counter; ++i) {
                if (i > 10000) sched_yield();  // more processes than cores
            }
        }

        /// The sums of a coupled group, as soon as they are there
        const double *arrived(const Stage &s, const std::size_t group) const {
            const double *slot = s.slots + (counter & 1) * s.stride + s.slot[group];
            wait_for(slot);
            return slot + 1;
        }

        void pass_on(Stage &s) {
            if (s.shared) {
                write(s.slots + (counter & 1) * s.stride + s.own_slot, s.sums);
            } else {
                MPI_Iallgatherv(s.sums.data(), int(s.sums.size()), MPI_DOUBLE, s.gathered.data(), s.counts.data(),
                                s.displs.data(), MPI_DOUBLE, s.roots, &s.request);
            }
        }

        void solve(Stage &s) {
            if (!s.has_level) return;
            if (!s.shared) MPI_Wait(&s.request, MPI_STATUS_IGNORE);

            std::fill(s.result.begin(), s.result.end(), 0.);
            if (!s.K.empty()) {
                for (std::size_t g = 0; g < s.slot.size(); ++g) {
                    const double *values = s.shared ? arrived(s, g) : &s.gathered[s.begin[g]];
                    for (int c = s.begin[g]; c < s.begin[g + 1]; ++c) {
                        const double v = values[c - s.begin[g]];
                        const double *__restrict col = &s.K[std::size_t(c) * s.n_rows];
                        double *__restrict result = s.result.data();
                        for (int p = 0; p < s.n_rows; ++p) result[p] += col[p] * v;
                    }
                }
            }
            if (s.result_slots) write(s.result_slots + (counter & 1) * s.result_stride, s.result);
        }

        template <int N>
        void restrict_impl(const PetscScalar *r) {
            const int m = N > 0 ? N : n_modes;
            std::fill(block_sums.begin(), block_sums.end(), 0.);
            std::fill(sums.begin(), sums.end(), 0.);

            const int n_rows = row_body.size();
            for (int i = 0; i < n_rows; ++i) {
                if (row_body[i] < 0) continue;
                const double *zi = &z[std::size_t(i) * m];
                const int begin = row_begin[i], end = row_begin[i + 1];

                if (begin == end) {  // not connected to a block of this process
                    double *__restrict sum = &sums[row_body[i] * m];
                    for (int p = 0; p < m; ++p) sum[p] += zi[p] * r[i];
                    continue;
                }

                const double v = r[i] / (end - begin);
                for (int b = begin; b < end; ++b) {
                    double *__restrict sum = &block_sums[row_block[b] * m];
                    for (int p = 0; p < m; ++p) sum[p] += zi[p] * v;
                }
            }

            for (std::size_t b = 0; b < block_body.size(); ++b) {
                for (int p = 0; p < m; ++p) sums[block_body[b] * m + p] += block_sums[b * m + p];
            }
        }

        template <int N>
        void prolong_impl(PetscScalar *s) {
            const int m = N > 0 ? N : n_modes;
            for (std::size_t b = 0; b < block_body.size(); ++b) {
                for (int p = 0; p < m; ++p) block_coefficients[b * m + p] += coefficients[block_body[b] * m + p];
            }

            const int n_rows = row_body.size();
            for (int i = 0; i < n_rows; ++i) {
                if (row_body[i] < 0) continue;
                const double *zi = &z[std::size_t(i) * m];
                const int begin = row_begin[i], end = row_begin[i + 1];

                double v = 0.;
                if (begin == end) {
                    const double *c = &coefficients[row_body[i] * m];
                    for (int p = 0; p < m; ++p) v += zi[p] * c[p];
                } else {
                    for (int b = begin; b < end; ++b) {
                        const double *c = &block_coefficients[row_block[b] * m];
                        for (int p = 0; p < m; ++p) v += zi[p] * c[p];
                    }
                    v /= end - begin;
                }
                s[i] += v;
            }
        }

        std::int64_t counter{0};
    };

    class SkeletonCoarseSpace::Impl {
    public:
        /// One coarse problem per group of processes. The local rows of Z refer to the unknowns of the coarse problem.
        class Level {
        public:
            std::string name;
            MPI_Comm comm{MPI_COMM_SELF};
            int n{0};
            std::vector<double> factor;
            std::vector<int> rowptr;
            std::vector<int> colidx;
            std::vector<double> values;
            std::vector<double> buffer;

            // For the multiplicative combination: position of the functions of this process (or of its group) in the
            // coarse problem, and in the columns of Z owned by this process (-1 if it owns none)
            int own_offset{0};
            int own_count{0};
            int column_offset{-1};

            // Exchange of a level with groups (additive combination). allreduce: the whole right-hand side is summed
            // and every process solves the whole coarse problem. allgather and shared: each process passes only the
            // entries of the coarse functions with support on its rows (own_ids), and computes only their
            // coefficients, with the rows of the inverse of the coarse matrix. shared: through a window in shared
            // memory, with one barrier per application, if the group lies within one node.
            enum class Exchange { allreduce, allgather, shared };
            Exchange exchange{Exchange::allreduce};
            std::vector<int> own_ids;        // coarse unknowns with support on the rows of this process
            std::vector<int> compact;        // colidx as positions in own_ids
            std::vector<double> inv_cols;    // inv(A_l)(own_ids, :), column-major: inv_cols[j * own + a]
            std::vector<int> all_ids;        // own_ids of all processes of the group, concatenated
            std::vector<int> counts, displs;
            int total{0};
            std::vector<double> w, c, gathered;
            MPI_Win win{MPI_WIN_NULL};
            double *slots{nullptr};          // two buffers of total entries, alternating between applications
            int parity{0};

            // Replaces the factor, for a level that is coupled only within the process
            std::shared_ptr<DenseBlockInverse> inverse;
            std::vector<double> rhs;
            int n_dependent{0};
            double condition{1.};

            /// Stores the inverse of the matrix in factor (before the factorization). false: not positive definite
            bool init_inverse(const std::string &precision) {
                std::vector<double> A(factor.size());
                for (int r = 0; r < n; ++r) {
                    for (int c = 0; c < n; ++c) {
                        A[r + std::size_t(c) * n] =
                            0.5 * (factor[r + std::size_t(c) * n] + factor[c + std::size_t(r) * n]);
                    }
                }

                n_dependent = regularize_dependent(n, precision == "double" ? 1e-10 : 1e-6, A, condition);
                if (n_dependent < 0) return false;

                std::vector<int> row_ptr(1, 0), cols;
                std::vector<double> vals;
                for (int r = 0; r < n; ++r) {
                    for (int c = r; c < n; ++c) {
                        const double v = A[r + std::size_t(c) * n];
                        if (v == 0. && r != c) continue;
                        cols.push_back(c);
                        vals.push_back(v);
                    }
                    row_ptr.push_back(int(cols.size()));
                }

                inverse = std::make_shared<DenseBlockInverse>();
                inverse->set_precision(DenseBlockInverse::precision_from_string(precision));
                inverse->set_max_block_size(std::max(n, 1));
                if (!inverse->initialize(n, row_ptr.data(), cols.data(), vals.data())) inverse = nullptr;
                rhs.resize(n);
                return inverse != nullptr;
            }

            /// Solves with the entries of buffer and overwrites them
            void solve() {
                if (inverse) {
                    std::swap(rhs, buffer);
                    inverse->apply(rhs.data(), buffer.data());
                } else {
                    cholesky_solve(n, factor, buffer.data());
                }
            }

            void release() {
                if (win != MPI_WIN_NULL) {
                    MPI_Win_unlock_all(win);
                    MPI_Win_free(&win);
                    slots = nullptr;
                }
                comm = MPI_COMM_SELF;
            }
        };

        /**
         * Compact exchange for a level with groups: the coarse unknowns of this process, the rows of the inverse of
         * the coarse matrix for them, and the window in shared memory if allowed and the group lies within one node.
         * Falls back to the allreduce if the compact entries of all processes outnumber the coarse problem.
         */
        static void setup_exchange(Level &l, const bool allow_shared) {
            int cc_rank = 0, cc_size = 1;
            MPI_Comm_rank(l.comm, &cc_rank);
            MPI_Comm_size(l.comm, &cc_size);

            l.own_ids = l.colidx;
            std::sort(l.own_ids.begin(), l.own_ids.end());
            l.own_ids.erase(std::unique(l.own_ids.begin(), l.own_ids.end()), l.own_ids.end());
            const int own = int(l.own_ids.size());

            l.counts.assign(cc_size, 0);
            MPI_Allgather(&own, 1, MPI_INT, l.counts.data(), 1, MPI_INT, l.comm);
            l.displs.assign(cc_size + 1, 0);
            for (int r = 0; r < cc_size; ++r) l.displs[r + 1] = l.displs[r] + l.counts[r];
            l.total = l.displs[cc_size];

            int shared = 0;
            if (allow_shared) {
                MPI_Comm node = MPI_COMM_NULL;
                MPI_Comm_split_type(l.comm, MPI_COMM_TYPE_SHARED, cc_rank, MPI_INFO_NULL, &node);
                int node_size = 0;
                MPI_Comm_size(node, &node_size);
                MPI_Comm_free(&node);
                shared = node_size == cc_size;
                MPI_Allreduce(MPI_IN_PLACE, &shared, 1, MPI_INT, MPI_MIN, l.comm);
            }

            // Not worth it if the processes share most of their unknowns (e.g., one group spread over many processes)
            if (!shared && l.total > 2 * l.n) {
                l.exchange = Level::Exchange::allreduce;
                return;
            }

            l.all_ids.resize(l.total);
            MPI_Allgatherv(l.own_ids.data(), own, MPI_INT, l.all_ids.data(), l.counts.data(), l.displs.data(), MPI_INT,
                           l.comm);

            l.compact.resize(l.colidx.size());
            for (std::size_t k = 0; k < l.colidx.size(); ++k) {
                l.compact[k] = int(std::lower_bound(l.own_ids.begin(), l.own_ids.end(), l.colidx[k]) - l.own_ids.begin());
            }

            // Rows of the inverse (symmetric), from the factor
            l.inv_cols.assign(std::size_t(l.n) * own, 0.);
            std::vector<double> e(l.n);
            for (int a = 0; a < own; ++a) {
                std::fill(e.begin(), e.end(), 0.);
                e[l.own_ids[a]] = 1.;
                cholesky_solve(l.n, l.factor, e.data());
                for (int j = 0; j < l.n; ++j) l.inv_cols[std::size_t(j) * own + a] = e[j];
            }

            l.w.resize(own);
            l.c.resize(own);

            if (shared) {
                double *base = nullptr;
                const MPI_Aint bytes = cc_rank == 0 ? MPI_Aint(2) * l.total * sizeof(double) : 0;
                MPI_Win_allocate_shared(bytes, sizeof(double), MPI_INFO_NULL, l.comm, &base, &l.win);
                MPI_Aint size = 0;
                int unit = 0;
                MPI_Win_shared_query(l.win, 0, &size, &unit, &l.slots);
                MPI_Win_lock_all(MPI_MODE_NOCHECK, l.win);
                l.exchange = Level::Exchange::shared;
            } else {
                l.gathered.resize(l.total);
                l.exchange = Level::Exchange::allgather;
            }

            // The factor is not needed anymore
            l.factor.clear();
            l.factor.shrink_to_fit();
        }

        ~Impl() { clear(); }

        /**
         * The groups of processes of all levels, with what depends only on them. They are kept between the set-ups,
         * since the creation of communicators and of shared memory takes longer than the factorizations.
         */
        struct Topology {
            MPI_Comm comm{MPI_COMM_NULL};  // a duplicate, to recognize the processes
            std::string groups;
            std::vector<GroupSpec> specs;
            std::vector<MPI_Comm> group_comms, coupling_comms;
            bool groups_within_nodes{true};
            int largest_first_group{1};

            std::vector<std::unique_ptr<NestedExchange::Resources>> stages;
            std::vector<SharedMemory> factors;

            Topology(MPI_Comm comm_in, const std::string &groups_in) : groups(groups_in) {
                MPI_Comm_dup(comm_in, &comm);
                int rank = 0;
                MPI_Comm_rank(comm, &rank);

                specs = parse_groups(groups);
                for (auto &spec : specs) {
                    if (spec.kind == "ranks" && spec.size <= 0) {
                        Utopia::Abort("SkeletonCoarseSpace: groups must be positive sizes, socket or node: " + groups);
                    }
                }

                // Colors of the groups of each level, then of all processes for the coupling of the last level
                std::vector<int> colors;
                for (auto &spec : specs) colors.push_back(group_color(spec, comm));
                colors.push_back(0);

                const int n_levels = specs.size();
                group_comms.assign(n_levels, MPI_COMM_NULL);
                coupling_comms.assign(n_levels, MPI_COMM_NULL);
                factors.resize(n_levels);

                int within = 1;
                for (int j = 0; j < n_levels; ++j) {
                    MPI_Comm_split(comm, colors[j], rank, &group_comms[j]);
                    MPI_Comm_split(comm, colors[j + 1], rank, &coupling_comms[j]);

                    // Each group has to lie within one group of the next level
                    int range[2] = {-colors[j + 1], colors[j + 1]};
                    MPI_Allreduce(MPI_IN_PLACE, range, 2, MPI_INT, MPI_MAX, group_comms[j]);
                    if (-range[0] != range[1]) {
                        Utopia::Abort(
                            "SkeletonCoarseSpace: the groups of a level are not nested in those of the next one: " +
                            groups);
                    }
                    within = NestedExchange::within_node(group_comms[j]) && within;
                }
                MPI_Allreduce(MPI_IN_PLACE, &within, 1, MPI_INT, MPI_MIN, comm);
                groups_within_nodes = within;

                if (n_levels > 0) {
                    MPI_Comm_size(group_comms[0], &largest_first_group);
                    MPI_Allreduce(MPI_IN_PLACE, &largest_first_group, 1, MPI_INT, MPI_MAX, comm);
                }
            }

            ~Topology() {
                stages.clear();
                factors.clear();
                for (auto &c : group_comms) MPI_Comm_free(&c);
                for (auto &c : coupling_comms) MPI_Comm_free(&c);
                MPI_Comm_free(&comm);
            }

            bool is_for(MPI_Comm other, const std::string &other_groups) const {
                int result = MPI_UNEQUAL;
                MPI_Comm_compare(comm, other, &result);
                return result == MPI_CONGRUENT && groups == other_groups;
            }
        };

        std::unique_ptr<Topology> topology;

        void clear() {
            is_set_up = false;
            nested = nullptr;
            block_T.clear();
            block_k.clear();
            for (auto &l : levels) l.release();
            levels.clear();
            S_Z = nullptr;
            if (coefficients) VecDestroy(&coefficients);
            if (residual_coefficients) VecDestroy(&residual_coefficients);
            if (correction) VecDestroy(&correction);
        }

        bool block_modes{true};
        std::string groups;
        std::string combination{"additive"};
        bool verbose{false};
        bool profile{false};
        std::string exchange{"auto"};
        bool reuse{false};

        // What the last complete setup depends on, to decide if it can be reused
        bool is_set_up{false};
        IndexSet last_skeleton_dofs;
        std::vector<bool> last_is_constrained;  // for the skeleton dofs
        std::size_t last_n_modes{0};
        int num_setups{0};

        // Multiplicative combination
        std::shared_ptr<PetscMatrix> S_Z;
        Vec coefficients{nullptr}, residual_coefficients{nullptr}, correction{nullptr};
        std::vector<double> work;

        std::shared_ptr<PetscVector> inv_diag;
        std::vector<Level> levels;

        std::unique_ptr<NestedExchange> nested;  // exchange: nested, the levels have only their sizes then

        // The functions of each block as combinations of its modes (n_modes x block_k), one after the other
        std::vector<double> block_T;
        std::vector<int> block_k;

        std::string block_inverse{"none"};
        int factor_processes{0};

        /// The coarse matrix of a level with groups, for exchange: nested
        struct CoarseMatrix {
            NestedExchange::Group group;
            std::vector<double> columns;  // contribution of this process to the columns of its group (n x own_count)
            int n{0}, own_offset{0}, own_count{0};
        };

        /**
         * The rows of the inverse of each coarse matrix for the functions of each group, at the root of the group.
         *
         * A matrix that is coupled within a node exists once in the memory of the node, and some processes of one
         * socket factorize it together. A matrix that is coupled between nodes is small. The root of each group, i.e.,
         * one process of each node, gathers and factorizes it at the same time, and is not in the teams of the others.
         */
        bool invert_nested(std::vector<CoarseMatrix> &matrices) {
            const auto &group_comms = topology->group_comms, &coupling_comms = topology->coupling_comms;
            auto region = [](const char *name) {
                UTOPIA_TRACE_REGION_BEGIN(std::string("SkeletonCoarseSpace::setup(") + name + ")");
            };
            auto end = []() { UTOPIA_TRACE_REGION_END(""); };

            const int n_levels = matrices.size();
            auto *stages = nested->stages.data() + (nested->stages.size() - n_levels);
            bool ok = true;

            region("memory");
            bool available = true;
            for (int j = 0; j < n_levels; ++j) available = available && (stages[j].shared || !stages[j].is_root);

            const int socket = numa_node_of_this_process();
            std::vector<std::unique_ptr<SharedCholesky>> factors(n_levels);
            for (int j = 0; j < n_levels; ++j) {
                if (!stages[j].shared) continue;
                factors[j] = utopia::make_unique<SharedCholesky>(
                    topology->factors[j], coupling_comms[j], matrices[j].n, socket, available, factor_processes);
                available = available && !factors[j]->in_team();
            }
            end();

            // The sum over the processes of a group
            region("sum");
            for (int j = 0; j < n_levels; ++j) {
                auto &m = matrices[j];
                int group_size = 1;
                MPI_Comm_size(group_comms[j], &group_size);
                if (group_size > 1) {
                    const bool is_root = stages[j].is_root;
                    MPI_Reduce(is_root ? MPI_IN_PLACE : m.columns.data(), is_root ? m.columns.data() : nullptr,
                               int(m.columns.size()), MPI_DOUBLE, MPI_SUM, stages[j].root, group_comms[j]);
                }
                if (stages[j].shared) {
                    factors[j]->contribute(m.own_offset, stages[j].is_root ? m.own_count : 0, m.columns.data());
                }
            }
            end();

            auto unit_vectors = [](const CoarseMatrix &m) {
                std::vector<double> e(std::size_t(m.n) * m.own_count, 0.);
                for (int c = 0; c < m.own_count; ++c) e[std::size_t(c) * m.n + m.own_offset + c] = 1.;
                return e;
            };

            // Between nodes: each root has the whole matrix
            region("between_nodes");
            for (int j = 0; j < n_levels; ++j) {
                if (stages[j].shared || !stages[j].is_root) continue;
                auto &m = matrices[j];
                int size = 1;
                MPI_Comm_size(stages[j].roots, &size);
                const int count = int(m.columns.size());
                std::vector<int> counts(size), displs(size, 0);
                MPI_Allgather(&count, 1, MPI_INT, counts.data(), 1, MPI_INT, stages[j].roots);
                for (int r = 1; r < size; ++r) displs[r] = displs[r - 1] + counts[r - 1];

                std::vector<double> A(std::size_t(m.n) * m.n);
                MPI_Allgatherv(m.columns.data(), count, MPI_DOUBLE, A.data(), counts.data(), displs.data(), MPI_DOUBLE,
                               stages[j].roots);
                symmetrize(m.n, A);
                if (cholesky(m.n, A)) {
                    auto e = unit_vectors(m);
                    for (int c = 0; c < m.own_count; ++c) cholesky_solve(m.n, A, &e[std::size_t(c) * m.n]);
                    nested->set_rows_of_inverse(stages[j], m.group, m.n, e);
                } else {
                    ok = false;
                }
            }
            end();

            region("factor");
            for (auto &factor : factors) {
                if (factor) factor->factorize();
            }
            end();

            region("wait_and_copy");
            std::vector<bool> definite(n_levels, true);
            for (int j = 0; j < n_levels; ++j) {
                if (factors[j]) definite[j] = factors[j]->share();
                ok = ok && definite[j];
            }
            end();

            region("solve");
            for (int j = 0; j < n_levels; ++j) {
                if (!factors[j] || !stages[j].is_root || !definite[j]) continue;
                auto e = unit_vectors(matrices[j]);
                factors[j]->solve(matrices[j].own_count, e.data());
                nested->set_rows_of_inverse(stages[j], matrices[j].group, matrices[j].n, e);
            }
            end();

            return ok;
        }

        /// The block level for exchange: nested, from the sums of each block to its coefficients
        template <int N>
        void solve_blocks() {
            auto &ne = *nested;
            auto &l = levels[0];
            const int m = N > 0 ? N : ne.n_modes;
            const int n_blocks = int(block_k.size());

            const double *T = block_T.data();
            double *f = l.buffer.data();
            for (int b = 0; b < n_blocks; ++b) {
                const double *sums = &ne.block_sums[std::size_t(b) * m];
                for (int c = 0; c < block_k[b]; ++c, T += m) {
                    double v = 0.;
                    for (int p = 0; p < m; ++p) v += T[p] * sums[p];
                    *f++ = v;
                }
            }

            l.solve();

            T = block_T.data();
            const double *x = l.buffer.data();
            for (int b = 0; b < n_blocks; ++b) {
                double *coefficients = &ne.block_coefficients[std::size_t(b) * m];
                for (int c = 0; c < block_k[b]; ++c, T += m, ++x) {
                    for (int p = 0; p < m; ++p) coefficients[p] += T[p] * *x;
                }
            }
        }
    };

    SkeletonCoarseSpace::SkeletonCoarseSpace() : impl_(utopia::make_unique<Impl>()) {}

    SkeletonCoarseSpace::~SkeletonCoarseSpace() = default;

    void SkeletonCoarseSpace::read(Input &in) {
        in.get("block_modes", impl_->block_modes);
        in.get("groups", impl_->groups);
        in.get("combination", impl_->combination);
        in.get("verbose", impl_->verbose);
        in.get("profile", impl_->profile);
        in.get("exchange", impl_->exchange);
        in.get("reuse", impl_->reuse);
        in.get("block_inverse", impl_->block_inverse);
        in.get("factor_processes", impl_->factor_processes);
        impl_->is_set_up = false;  // the settings may have changed

        if (impl_->exchange != "auto" && impl_->exchange != "allgather" && impl_->exchange != "allreduce" &&
            impl_->exchange != "nested") {
            Utopia::Abort("SkeletonCoarseSpace: exchange must be auto, nested, allgather or allreduce");
        }

        if (impl_->block_inverse != "none" && impl_->block_inverse != "double" && impl_->block_inverse != "single" &&
            impl_->block_inverse != "half") {
            Utopia::Abort("SkeletonCoarseSpace: block_inverse must be none, double, single or half");
        }

        if (impl_->block_inverse == "half" && !DenseBlockInverse::is_half_available()) {
            Utopia::Abort("SkeletonCoarseSpace: the compiler does not support half precision (_Float16)");
        }

        if (impl_->combination != "additive" && impl_->combination != "multiplicative") {
            Utopia::Abort("SkeletonCoarseSpace: combination must be additive or multiplicative");
        }
    }

    SkeletonCoarseSpace *SkeletonCoarseSpace::clone() const {
        auto ptr = new SkeletonCoarseSpace();
        ptr->impl_->block_modes = impl_->block_modes;
        ptr->impl_->groups = impl_->groups;
        ptr->impl_->combination = impl_->combination;
        ptr->impl_->verbose = impl_->verbose;
        ptr->impl_->profile = impl_->profile;
        ptr->impl_->exchange = impl_->exchange;
        ptr->impl_->reuse = impl_->reuse;
        ptr->impl_->block_inverse = impl_->block_inverse;
        ptr->impl_->factor_processes = impl_->factor_processes;
        return ptr;
    }

    int SkeletonCoarseSpace::num_setups() const { return impl_->num_setups; }

    std::shared_ptr<const PetscVector> SkeletonCoarseSpace::inverse_diagonal() const { return impl_->inv_diag; }

    bool SkeletonCoarseSpace::init(const PetscMatrix &matrix,
                                   const SchurComplement<PetscMatrix> &schur,
                                   const IndexSet &skeleton_dofs,
                                   const std::vector<bool> &is_skeleton,
                                   const std::vector<bool> &is_constrained,
                                   const std::vector<int> &partitions,
                                   const std::vector<std::shared_ptr<PetscVector>> &modes,
                                   const std::shared_ptr<PetscVector> &inv_diag) {
        UTOPIA_TRACE_SCOPE("SkeletonCoarseSpace::init");
        const auto start = std::chrono::steady_clock::now();
        MPI_Comm comm = PetscObjectComm(reinterpret_cast<PetscObject>(inv_diag->raw_type()));

        std::vector<bool> is_skeleton_constrained;
        if (impl_->reuse) {
            const SizeType begin = matrix.row_range().begin();
            is_skeleton_constrained.reserve(skeleton_dofs.size());
            for (auto dof : skeleton_dofs) is_skeleton_constrained.push_back(is_constrained[dof - begin]);

            // All processes have to take the same decision
            int same = impl_->is_set_up && impl_->last_n_modes == modes.size() &&
                       impl_->last_skeleton_dofs == skeleton_dofs &&
                       impl_->last_is_constrained == is_skeleton_constrained;
            MPI_Allreduce(MPI_IN_PLACE, &same, 1, MPI_INT, MPI_MIN, comm);

            if (same) {
                impl_->inv_diag = inv_diag;
                if (impl_->verbose) {
                    PetscCommunicator(comm).root_print("Coarse space: reusing the last setup\n",
                                                       utopia::out().stream());
                }
                return true;
            }
        }

        auto region = [](const char *name) {
            UTOPIA_TRACE_REGION_BEGIN(std::string("SkeletonCoarseSpace::setup(") + name + ")");
        };
        auto end = []() { UTOPIA_TRACE_REGION_END(""); };

        impl_->clear();
        impl_->inv_diag = inv_diag;
        ++impl_->num_setups;

        int rank = 0, size = 1;
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &size);

        const int n_modes = modes.size();
        const int n_skeleton = skeleton_dofs.size();
        const SizeType full_begin = matrix.row_range().begin();

        region("groups");
        if (!impl_->topology || !impl_->topology->is_for(comm, impl_->groups)) {
            impl_->topology = nullptr;
            impl_->topology = utopia::make_unique<Impl::Topology>(comm, impl_->groups);
        }
        const auto &specs = impl_->topology->specs;
        const auto &group_comms = impl_->topology->group_comms, &coupling_comms = impl_->topology->coupling_comms;
        end();

        region("bodies");
        // The modes on the skeleton, zero on the dofs with boundary conditions
        std::vector<std::vector<double>> z(n_modes, std::vector<double>(n_skeleton, 0.));
        for (int p = 0; p < n_modes; ++p) {
            const PetscScalar *array = nullptr;
            VecGetArrayRead(modes[p]->raw_type(), &array);
            for (int i = 0; i < n_skeleton; ++i) {
                const SizeType local = skeleton_dofs[i] - full_begin;
                if (!is_constrained[local]) z[p][i] = array[local];
            }
            VecRestoreArrayRead(modes[p]->raw_type(), &array);
        }

        // Each body (connected component of the matrix) gets its own coarse functions
        std::vector<PetscInt> row_label(n_skeleton, -1);
        SizeType n_bodies = 0;
        {
            const auto labels = component_labels(matrix);
            for (std::size_t i = 0; i < labels.size(); ++i) n_bodies += labels[i] == PetscInt(full_begin + i);

            for (int i = 0; i < n_skeleton; ++i) {
                const SizeType local = skeleton_dofs[i] - full_begin;
                if (!is_constrained[local]) row_label[i] = labels[local];
            }
        }

        end();

        region("functions");

        // Blocks connected to each skeleton dof (through the local part of the matrix), one support per block and body
        std::vector<std::vector<int>> row_blocks(n_skeleton);
        std::map<std::pair<int, PetscInt>, int> block_ids;
        int n_blocks = 0;
        if (impl_->block_modes) {
            Mat A = matrix.raw_type(), A_diag = A;
            PetscBool is_mpiaij = PETSC_FALSE;
            PetscObjectBaseTypeCompare(reinterpret_cast<PetscObject>(A), MATMPIAIJ, &is_mpiaij);
            if (is_mpiaij) MatMPIAIJGetSeqAIJ(A, &A_diag, nullptr, nullptr);

            PetscInt n = 0;
            const PetscInt *ia = nullptr, *ja = nullptr;
            PetscBool done = PETSC_FALSE;
            MatGetRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);

            for (int i = 0; i < n_skeleton && done; ++i) {
                const SizeType local = skeleton_dofs[i] - full_begin;
                if (is_constrained[local]) continue;

                auto &blocks = row_blocks[i];
                for (PetscInt k = ia[local]; k < ia[local + 1]; ++k) {
                    const PetscInt j = ja[k];
                    if (is_skeleton[j]) continue;

                    const int partition = partitions.empty() ? 0 : partitions[j];
                    if (partition < 0) continue;

                    auto it = block_ids.emplace(std::make_pair(partition, row_label[i]), n_blocks).first;
                    if (it->second == n_blocks) ++n_blocks;

                    const int b = it->second;
                    if (std::find(blocks.begin(), blocks.end(), b) == blocks.end()) blocks.push_back(b);
                }
            }

            MatRestoreRowIJ(A_diag, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done);
        }

        // Block level: orthonormal modes for each block, weighted with a partition of unity
        std::vector<std::vector<double>> block_T(n_blocks);
        std::vector<int> block_k(n_blocks, 0), block_offset(n_blocks + 1, 0);
        {
            std::vector<std::vector<double>> gram(n_blocks, std::vector<double>(n_modes * n_modes, 0.));
            for (int i = 0; i < n_skeleton; ++i) {
                if (row_blocks[i].empty()) continue;
                const double w2 = 1. / (row_blocks[i].size() * row_blocks[i].size());
                for (int b : row_blocks[i]) {
                    for (int q = 0; q < n_modes; ++q) {
                        for (int p = 0; p < n_modes; ++p) {
                            gram[b][p + q * n_modes] += w2 * z[p][i] * z[q][i];
                        }
                    }
                }
            }

            for (int b = 0; b < n_blocks; ++b) {
                block_k[b] = orthonormalize(n_modes, gram[b], block_T[b]);
                block_offset[b + 1] = block_offset[b] + block_k[b];
            }
        }

        const int n_block_functions = block_offset[n_blocks];

        // Group levels: orthonormal modes for each group of processes and each body in it
        const int n_group_levels = specs.size();
        std::vector<std::vector<PetscInt>> group_labels(n_group_levels);
        std::vector<std::vector<std::vector<double>>> group_T(n_group_levels);
        std::vector<std::vector<int>> group_label_k(n_group_levels), group_label_offset(n_group_levels);
        std::vector<int> group_k(n_group_levels, 0);
        std::vector<bool> is_leader(n_group_levels, false);

        std::vector<PetscInt> local_labels;
        for (int i = 0; i < n_skeleton; ++i) {
            if (row_label[i] >= 0) local_labels.push_back(row_label[i]);
        }
        std::sort(local_labels.begin(), local_labels.end());
        local_labels.erase(std::unique(local_labels.begin(), local_labels.end()), local_labels.end());

        for (int j = 0; j < n_group_levels; ++j) {
            int group_rank = 0, group_size = 1;
            MPI_Comm_rank(group_comms[j], &group_rank);
            MPI_Comm_size(group_comms[j], &group_size);
            is_leader[j] = group_rank == 0;

            // The bodies of the group
            int n_local_labels = local_labels.size();
            std::vector<int> label_counts(group_size), label_displs(group_size + 1, 0);
            MPI_Allgather(&n_local_labels, 1, MPI_INT, label_counts.data(), 1, MPI_INT, group_comms[j]);
            for (int r = 0; r < group_size; ++r) label_displs[r + 1] = label_displs[r] + label_counts[r];

            auto &labels = group_labels[j];
            labels.resize(label_displs[group_size]);
            MPI_Allgatherv(local_labels.data(),
                           n_local_labels,
                           MPIU_INT,
                           labels.data(),
                           label_counts.data(),
                           label_displs.data(),
                           MPIU_INT,
                           group_comms[j]);
            std::sort(labels.begin(), labels.end());
            labels.erase(std::unique(labels.begin(), labels.end()), labels.end());

            const int n_labels = labels.size();
            const int mm = n_modes * n_modes;
            std::vector<double> gram(n_labels * mm, 0.), gram_sum(n_labels * mm, 0.);
            for (int i = 0; i < n_skeleton; ++i) {
                if (row_label[i] < 0) continue;
                const int l = std::lower_bound(labels.begin(), labels.end(), row_label[i]) - labels.begin();
                for (int q = 0; q < n_modes; ++q) {
                    for (int p = 0; p < n_modes; ++p) {
                        gram[l * mm + p + q * n_modes] += z[p][i] * z[q][i];
                    }
                }
            }

            MPI_Reduce(gram.data(), gram_sum.data(), n_labels * mm, MPI_DOUBLE, MPI_SUM, 0, group_comms[j]);

            // Computed by the leader only, so that all processes of the group use the same functions
            std::vector<double> T(n_labels * mm, 0.);
            std::vector<int> k(n_labels, 0);
            if (is_leader[j]) {
                for (int l = 0; l < n_labels; ++l) {
                    std::vector<double> G(gram_sum.begin() + l * mm, gram_sum.begin() + (l + 1) * mm), T_l;
                    k[l] = orthonormalize(n_modes, G, T_l);
                    std::copy(T_l.begin(), T_l.end(), T.begin() + l * mm);
                }
            }

            MPI_Bcast(k.data(), n_labels, MPI_INT, 0, group_comms[j]);
            MPI_Bcast(T.data(), n_labels * mm, MPI_DOUBLE, 0, group_comms[j]);

            group_T[j].resize(n_labels);
            group_label_k[j] = k;
            group_label_offset[j].assign(n_labels + 1, 0);
            for (int l = 0; l < n_labels; ++l) {
                group_T[j][l].assign(T.begin() + l * mm, T.begin() + l * mm + n_modes * k[l]);
                group_label_offset[j][l + 1] = group_label_offset[j][l] + k[l];
            }

            group_k[j] = group_label_offset[j][n_labels];
        }

        // Body of a skeleton dof in the list of a group level (-1 for the dofs with boundary conditions)
        auto group_label = [&](const int j, const int i) {
            if (row_label[i] < 0) return -1;
            const auto &labels = group_labels[j];
            return int(std::lower_bound(labels.begin(), labels.end(), row_label[i]) - labels.begin());
        };

        // Columns of Z: the block functions of each process, then the functions of the groups it leads
        int n_local_columns = n_block_functions;
        for (int j = 0; j < n_group_levels; ++j) {
            if (is_leader[j]) n_local_columns += group_k[j];
        }

        int column_start = 0;
        MPI_Exscan(&n_local_columns, &column_start, 1, MPI_INT, MPI_SUM, comm);
        if (rank == 0) column_start = 0;

        std::vector<int> group_start(n_group_levels, 0);
        {
            int offset = column_start + n_block_functions;
            for (int j = 0; j < n_group_levels; ++j) {
                group_start[j] = offset;
                if (is_leader[j]) offset += group_k[j];
                MPI_Bcast(&group_start[j], 1, MPI_INT, 0, group_comms[j]);
            }
        }

        // Value of function m of a block or group at a skeleton dof
        auto value = [&](const std::vector<double> &T, const int m, const int i) {
            double v = 0.;
            for (int p = 0; p < n_modes; ++p) v += z[p][i] * T[p + m * n_modes];
            return v;
        };

        end();

        // Assemble Z
        region("Z");
        Mat Z = nullptr;
        {
            std::vector<PetscInt> d_nnz(n_skeleton, 0), o_nnz(n_skeleton, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                for (int b : row_blocks[i]) d_nnz[i] += block_k[b];
                for (int j = 0; j < n_group_levels; ++j) {
                    const int l = group_label(j, i);
                    if (l < 0) continue;
                    if (is_leader[j]) {
                        d_nnz[i] += group_label_k[j][l];
                    } else {
                        o_nnz[i] += group_label_k[j][l];
                    }
                }
            }

            MatCreate(comm, &Z);
            MatSetSizes(Z, n_skeleton, n_local_columns, PETSC_DETERMINE, PETSC_DETERMINE);
            MatSetType(Z, MATAIJ);
            MatSeqAIJSetPreallocation(Z, 0, d_nnz.data());
            MatMPIAIJSetPreallocation(Z, 0, d_nnz.data(), 0, o_nnz.data());

            PetscInt row_begin = 0;
            MatGetOwnershipRange(Z, &row_begin, nullptr);

            std::vector<PetscInt> cols;
            std::vector<PetscScalar> vals;
            for (int i = 0; i < n_skeleton; ++i) {
                cols.clear();
                vals.clear();

                const double w = row_blocks[i].empty() ? 0. : 1. / row_blocks[i].size();
                for (int b : row_blocks[i]) {
                    for (int m = 0; m < block_k[b]; ++m) {
                        cols.push_back(column_start + block_offset[b] + m);
                        vals.push_back(w * value(block_T[b], m, i));
                    }
                }

                for (int j = 0; j < n_group_levels; ++j) {
                    const int l = group_label(j, i);
                    if (l < 0) continue;
                    for (int m = 0; m < group_label_k[j][l]; ++m) {
                        cols.push_back(group_start[j] + group_label_offset[j][l] + m);
                        vals.push_back(value(group_T[j][l], m, i));
                    }
                }

                const PetscInt row = row_begin + i;
                MatSetValues(Z, 1, &row, PetscInt(cols.size()), cols.data(), vals.data(), INSERT_VALUES);
            }

            MatAssemblyBegin(Z, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(Z, MAT_FINAL_ASSEMBLY);
        }

        PetscMatrix Z_wrapper{PetscCommunicator(comm)};
        Z_wrapper.own(Z);
        end();

        // S Z, from which each level forms its own block of Z^T S Z. The couplings between levels, which the
        // combinations do not use, are never formed: for functions spread over many processes they would have to be
        // gathered on their owners.
        const bool multiplicative = impl_->combination == "multiplicative";
        auto S_Z = std::make_shared<PetscMatrix>(PetscCommunicator(comm));

        UTOPIA_TRACE_REGION_BEGIN("SkeletonCoarseSpace::setup(product)");
        const bool multiplied = schur.multiply(Z_wrapper, *S_Z);
        UTOPIA_TRACE_REGION_END("");
        if (!multiplied) return false;

        Mat sz = S_Z->raw_type();
        PetscInt sz_row_begin = 0;
        MatGetOwnershipRange(sz, &sz_row_begin, nullptr);
        bool ok = true;

        // (Z_l^T (S Z_l))^T from the rows of this process. Only its columns for the functions of this process or group
        // are not zero (n x own_count). to_level maps a column of Z to the level, or returns -1.
        auto local_block = [&](const Impl::Level &level, const std::function<int(PetscInt)> &to_level) {
            std::vector<double> dense(std::size_t(level.n) * level.own_count, 0.);
            std::vector<std::pair<int, double>> row;
            for (int i = 0; i < n_skeleton; ++i) {
                if (level.rowptr[i] == level.rowptr[i + 1]) continue;

                PetscInt ncols = 0;
                const PetscInt *cols = nullptr;
                const PetscScalar *vals = nullptr;
                const PetscInt r = sz_row_begin + i;
                MatGetRow(sz, r, &ncols, &cols, &vals);
                row.clear();
                for (PetscInt k = 0; k < ncols; ++k) {
                    const int c = to_level(cols[k]);
                    if (c >= 0) row.emplace_back(c, vals[k]);
                }
                MatRestoreRow(sz, r, &ncols, &cols, &vals);

                for (int k = level.rowptr[i]; k < level.rowptr[i + 1]; ++k) {
                    double *column = &dense[std::size_t(level.colidx[k] - level.own_offset) * level.n];
                    const double z_a = level.values[k];
                    for (auto &e : row) column[e.first] += z_a * e.second;
                }
            }
            return dense;
        };

        // Symmetric part, then Cholesky
        auto factorize = [&](Impl::Level &level) {
            symmetrize(level.n, level.factor);
            return cholesky(level.n, level.factor);
        };

        // One exchange for all levels: the groups have to lie within a node
        region("exchange");
        bool nested = !multiplicative && impl_->exchange == "nested";
        if (nested) {
            nested = impl_->topology->groups_within_nodes;
            if (!nested) {
                PetscCommunicator(comm).root_print(
                    "SkeletonCoarseSpace: groups larger than a node, exchange auto instead of nested\n");
            }
        }

        if (nested) {
            impl_->nested = utopia::make_unique<NestedExchange>(impl_->topology->stages);
            auto &ne = *impl_->nested;
            ne.n_modes = n_modes;
            ne.local_labels = local_labels;
            auto body = [&](const PetscInt label) {
                return int(std::lower_bound(local_labels.begin(), local_labels.end(), label) - local_labels.begin());
            };

            ne.z.resize(std::size_t(n_skeleton) * n_modes);
            ne.row_begin.assign(1, 0);
            ne.block_body.assign(n_blocks, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                for (int p = 0; p < n_modes; ++p) ne.z[std::size_t(i) * n_modes + p] = z[p][i];
                ne.row_body.push_back(row_label[i] < 0 ? -1 : body(row_label[i]));
                for (int b : row_blocks[i]) ne.row_block.push_back(b);
                ne.row_begin.push_back(ne.row_block.size());
            }
            for (auto &b : block_ids) ne.block_body[b.second] = body(b.first.second);

            ne.block_sums.resize(n_blocks * n_modes);
            ne.block_coefficients.resize(n_blocks * n_modes);
            ne.sums.resize(local_labels.size() * n_modes);
            ne.coefficients.resize(local_labels.size() * n_modes);

            // Larger groups in the first level: a stage that only adds up the processes of each group
            if (impl_->topology->largest_first_group > 1) {
                NestedExchange::Group self;
                self.labels = local_labels;
                self.k.assign(local_labels.size(), 0);
                self.T.resize(local_labels.size());
                self.is_leader = true;
                ne.add_stage("processes", group_comms[0], MPI_COMM_SELF, self, &group_labels[0], false);
            }
        }
        end();

        // Block level: the block functions of this process, coupled within the process
        UTOPIA_TRACE_REGION_BEGIN("SkeletonCoarseSpace::setup(blocks)");
        if (n_block_functions > 0 || impl_->block_modes) {
            Impl::Level level;
            level.name = "blocks";
            level.n = n_block_functions;
            level.own_offset = 0;
            level.own_count = n_block_functions;
            level.column_offset = 0;

            level.rowptr.assign(1, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                const double w = row_blocks[i].empty() ? 0. : 1. / row_blocks[i].size();
                for (int b : row_blocks[i]) {
                    for (int m = 0; m < block_k[b]; ++m) {
                        level.colidx.push_back(block_offset[b] + m);
                        level.values.push_back(w * value(block_T[b], m, i));
                    }
                }
                level.rowptr.push_back(level.colidx.size());
            }

            level.factor = local_block(level, [&](const PetscInt c) {
                const PetscInt local = c - column_start;
                return local >= 0 && local < n_block_functions ? int(local) : -1;
            });

            if (impl_->block_inverse != "none" && level.n > 0 && level.init_inverse(impl_->block_inverse)) {
                std::vector<double>().swap(level.factor);
            } else {
                ok = factorize(level) && ok;
            }

            level.buffer.resize(level.n);
            impl_->levels.push_back(std::move(level));
        }

        UTOPIA_TRACE_REGION_END("");

        // Group levels: the coarse problem of the groups within each coupling group, the same on all its processes
        region("coarse_matrices");
        std::vector<Impl::CoarseMatrix> coarse_matrices;  // exchange: nested
        for (int j = 0; j < n_group_levels; ++j) {
            MPI_Comm cc = coupling_comms[j];
            int cc_size = 1;
            MPI_Comm_size(cc, &cc_size);

            int mine[2] = {is_leader[j] ? group_start[j] : -1, is_leader[j] ? group_k[j] : 0};
            std::vector<int> all(2 * cc_size);
            MPI_Allgather(mine, 2, MPI_INT, all.data(), 2, MPI_INT, cc);

            std::vector<int> starts, counts, offsets;
            int n = 0, own_offset = -1;
            for (int r = 0; r < cc_size; ++r) {
                if (all[2 * r] < 0 || all[2 * r + 1] == 0) continue;
                starts.push_back(all[2 * r]);
                counts.push_back(all[2 * r + 1]);
                offsets.push_back(n);
                if (group_k[j] > 0 && all[2 * r] == group_start[j]) own_offset = n;
                n += all[2 * r + 1];
            }

            // A group without functions (e.g., without skeleton) does not contribute
            const int own_k = own_offset < 0 ? 0 : group_k[j];

            Impl::Level level;
            level.name = specs[j].kind == "ranks" ? "groups of " + std::to_string(specs[j].size) : specs[j].kind + "s";
            level.comm = cc;
            level.n = n;
            level.own_offset = std::max(own_offset, 0);
            level.own_count = own_k;
            if (is_leader[j] && own_k > 0) {
                level.column_offset = n_block_functions;
                for (int jj = 0; jj < j; ++jj) {
                    if (is_leader[jj]) level.column_offset += group_k[jj];
                }
            }

            level.rowptr.assign(1, 0);
            for (int i = 0; i < n_skeleton; ++i) {
                const int l = group_label(j, i);
                if (l >= 0 && own_k > 0) {
                    for (int m = 0; m < group_label_k[j][l]; ++m) {
                        level.colidx.push_back(own_offset + group_label_offset[j][l] + m);
                        level.values.push_back(value(group_T[j][l], m, i));
                    }
                }
                level.rowptr.push_back(level.colidx.size());
            }

            auto columns = local_block(level, [&](const PetscInt c) {
                const auto it = std::upper_bound(starts.begin(), starts.end(), int(c));
                if (it == starts.begin()) return -1;
                const int a = int(it - starts.begin()) - 1;
                const int local = int(c) - starts[a];
                return local < counts[a] ? offsets[a] + local : -1;
            });

            if (nested) {
                NestedExchange::Group group;
                group.labels = group_labels[j];
                group.k = group_label_k[j];
                group.T = group_T[j];
                group.is_leader = is_leader[j];
                impl_->nested->add_stage(level.name, cc, group_comms[j], group,
                                         j + 1 < n_group_levels ? &group_labels[j + 1] : nullptr, true);
                coarse_matrices.push_back({std::move(group), std::move(columns), n, level.own_offset, own_k});
            } else {
                // Every process computes the whole factor
                std::vector<double> dense(std::size_t(n) * n, 0.);
                std::copy(columns.begin(), columns.end(), dense.begin() + std::size_t(level.own_offset) * n);
                level.factor.resize(dense.size());
                MPI_Allreduce(dense.data(), level.factor.data(), n * n, MPI_DOUBLE, MPI_SUM, cc);
                ok = factorize(level) && ok;
                if (!multiplicative && impl_->exchange != "allreduce") {
                    Impl::setup_exchange(level, impl_->exchange != "allgather");
                }
            }

            level.buffer.resize(n);
            impl_->levels.push_back(std::move(level));
        }

        end();

        if (nested) ok = impl_->invert_nested(coarse_matrices) && ok;

        if (multiplicative) impl_->S_Z = S_Z;

        if (nested) {
            for (auto &T : block_T) impl_->block_T.insert(impl_->block_T.end(), T.begin(), T.end());
            impl_->block_k = block_k;
            for (auto &l : impl_->levels) {  // only the factor of the block level is needed
                std::vector<int>().swap(l.rowptr);
                std::vector<int>().swap(l.colidx);
                std::vector<double>().swap(l.values);
                if (l.comm != MPI_COMM_SELF) std::vector<double>().swap(l.factor);
            }
        }

        ok = PetscCommunicator(comm).min(int(ok));

        if (multiplicative) {
            MatCreateVecs(impl_->S_Z->raw_type(), &impl_->coefficients, &impl_->correction);
            VecDuplicate(impl_->coefficients, &impl_->residual_coefficients);
        }

        if (impl_->verbose) {
            const double seconds =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
            PetscCommunicator pc(comm);

            std::stringstream ss;
            ss << "Coarse space (setup " << pc.max(seconds) << " s, " << pc.sum(n_bodies) << " connected components):";
            for (auto &l : impl_->levels) {
                if (l.comm == MPI_COMM_SELF) {
                    ss << " " << l.name << ": " << pc.sum(SizeType(l.n)) << " functions, at most "
                       << pc.max(SizeType(l.n)) << " per process";
                    if (impl_->block_inverse != "none") {
                        ss << " (inverse in " << impl_->block_inverse << " precision, at most "
                           << pc.max(l.inverse ? l.inverse->stored_bytes() : 0.) / 1024. << " KB, "
                           << pc.sum(SizeType(std::max(l.n_dependent, 0))) << " dependent functions, condition number "
                           << pc.max(l.condition) << ", " << pc.sum(SizeType(l.n > 0 && !l.inverse))
                           << " processes with the factor)";
                    }
                    ss << ";";
                } else {
                    const char *how = impl_->nested                                  ? "nested"
                                      : l.exchange == Impl::Level::Exchange::shared      ? "shared memory"
                                      : l.exchange == Impl::Level::Exchange::allgather ? "allgather"
                                                                                       : "allreduce";
                    ss << " " << l.name << ": coarse problems of up to " << pc.max(SizeType(l.n)) << " unknowns ("
                       << how << ");";
                }
            }
            ss << "\n";
            pc.root_print(ss.str(), utopia::out().stream());
        }

        if (!ok) {
            PetscCommunicator(comm).root_print("SkeletonCoarseSpace: a coarse matrix is not positive definite\n");
        }

        if (ok && impl_->reuse) {
            impl_->last_skeleton_dofs = skeleton_dofs;
            impl_->last_is_constrained = std::move(is_skeleton_constrained);
            impl_->last_n_modes = modes.size();
            impl_->is_set_up = true;
        }

        return ok;
    }

    /**
     * Additive:       P r = D^{-1} r + Q r, with Q = sum_l Z_l inv(A_l) Z_l^T.
     * Multiplicative: P r = Q r + (I - Q S) D^{-1} (I - S Q) r (balancing form). The products with S are the ones
     *                 with S Z from the setup, hence no additional local solves are needed. P is symmetric positive
     *                 definite for any coarse matrices.
     */
    bool SkeletonCoarseSpace::apply(const PetscVector &rhs, PetscVector &sol) {
        UTOPIA_TRACE_SCOPE("SkeletonCoarseSpace::apply");

        auto &impl = *impl_;
        const bool multiplicative = impl.combination == "multiplicative";
        const int n_rows = rhs.local_size();

        // Coarse correction: s += sign * Q r, the coefficients are kept in each level's buffer
        // With profile, each phase of each level is timed, and a barrier before the sum separates the waiting for
        // the other processes of the group from the communication itself
        const bool profile = impl.profile;
        auto begin = [&](const char *phase, const Impl::Level &l) {
            if (profile) UTOPIA_TRACE_REGION_BEGIN(std::string("SkeletonCoarseSpace::") + phase + "(" + l.name + ")");
        };
        auto end = [&]() {
            if (profile) UTOPIA_TRACE_REGION_END("");
        };

        if (impl.nested) {
            auto &ne = *impl.nested;
            const int n_modes = ne.n_modes;
            auto region = [&](const std::string &name) {
                if (profile) UTOPIA_TRACE_REGION_BEGIN("SkeletonCoarseSpace::" + name);
            };

            const PetscScalar *r = nullptr;
            VecGetArrayRead(rhs.raw_type(), &r);
            region("restrict(nested)");
            ne.restrict_residual(r);
            end();
            VecRestoreArrayRead(rhs.raw_type(), &r);

            region("start(nested)");
            ne.start();
            end();

            // While the sums of the other processes arrive
            region("diagonal(nested)");
            sol = e_mul(*impl.inv_diag, rhs);
            end();

            region("solve(blocks)");
            std::fill(ne.block_coefficients.begin(), ne.block_coefficients.end(), 0.);
            if (!impl.block_k.empty()) n_modes == 6 ? impl.solve_blocks<6>() : impl.solve_blocks<0>();
            end();

            region("roles(nested)");
            ne.roles();
            end();

            region("own(nested)");
            ne.own();
            end();

            region("finish(nested)");
            ne.finish();
            end();

            PetscScalar *s = nullptr;
            VecGetArray(sol.raw_type(), &s);
            region("prolong(nested)");
            ne.prolong(s);
            end();
            VecRestoreArray(sol.raw_type(), &s);
            return true;
        }

        // Compact exchange: only the entries and coefficients of the coarse functions of this process
        auto compact_correction = [&](Impl::Level &l, const PetscScalar *r, PetscScalar *s, const double sign) {
            const int own = int(l.own_ids.size());

            begin("restrict", l);
            std::fill(l.w.begin(), l.w.end(), 0.);
            for (int i = 0; i < n_rows; ++i) {
                for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) l.w[l.compact[k]] += l.values[k] * r[i];
            }
            end();

            if (profile) {
                begin("wait", l);
                MPI_Barrier(l.comm);
                end();
            }

            const double *entries = nullptr;
            if (l.exchange == Impl::Level::Exchange::shared) {
                begin("shared", l);
                int cc_rank = 0;
                MPI_Comm_rank(l.comm, &cc_rank);
                double *slot = l.slots + std::size_t(l.parity) * l.total;
                std::copy(l.w.begin(), l.w.end(), slot + l.displs[cc_rank]);
                MPI_Win_sync(l.win);
                MPI_Barrier(l.comm);
                MPI_Win_sync(l.win);
                entries = slot;
                l.parity ^= 1;
                end();
            } else {
                begin("allgather", l);
                MPI_Allgatherv(l.w.data(), own, MPI_DOUBLE, l.gathered.data(), l.counts.data(), l.displs.data(),
                               MPI_DOUBLE, l.comm);
                entries = l.gathered.data();
                end();
            }

            begin("solve", l);
            std::fill(l.c.begin(), l.c.end(), 0.);
            for (int k = 0; k < l.total; ++k) {
                const double v = entries[k];
                if (v == 0.) continue;
                const double *col = &l.inv_cols[std::size_t(l.all_ids[k]) * own];
                for (int a = 0; a < own; ++a) l.c[a] += col[a] * v;
            }
            end();

            begin("prolong", l);
            for (int i = 0; i < n_rows; ++i) {
                for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) s[i] += sign * l.values[k] * l.c[l.compact[k]];
            }
            end();
        };

        auto coarse_correction = [&](const PetscScalar *r, PetscScalar *s, const double sign) {
            for (auto &l : impl.levels) {
                if (l.n == 0) continue;

                if (l.exchange != Impl::Level::Exchange::allreduce) {
                    compact_correction(l, r, s, sign);
                    continue;
                }

                begin("restrict", l);
                std::fill(l.buffer.begin(), l.buffer.end(), 0.);
                for (int i = 0; i < n_rows; ++i) {
                    for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) {
                        l.buffer[l.colidx[k]] += l.values[k] * r[i];
                    }
                }
                end();

                if (l.comm != MPI_COMM_SELF) {
                    if (profile) {
                        begin("wait", l);
                        MPI_Barrier(l.comm);
                        end();
                    }

                    begin("allreduce", l);
                    MPI_Allreduce(MPI_IN_PLACE, l.buffer.data(), l.n, MPI_DOUBLE, MPI_SUM, l.comm);
                    end();
                }

                begin("solve", l);
                l.solve();
                end();

                begin("prolong", l);
                for (int i = 0; i < n_rows; ++i) {
                    for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) {
                        s[i] += sign * l.values[k] * l.buffer[l.colidx[k]];
                    }
                }
                end();
            }
        };

        if (!multiplicative) {
            sol = e_mul(*impl.inv_diag, rhs);

            const PetscScalar *r = nullptr;
            PetscScalar *s = nullptr;
            VecGetArrayRead(rhs.raw_type(), &r);
            VecGetArray(sol.raw_type(), &s);
            coarse_correction(r, s, 1.);
            VecRestoreArray(sol.raw_type(), &s);
            VecRestoreArrayRead(rhs.raw_type(), &r);
            return true;
        }

        if (empty(sol) || sol.local_size() != rhs.local_size()) sol.zeros(layout(rhs));
        sol.set(0.);

        // x0 = Q r
        {
            const PetscScalar *r = nullptr;
            PetscScalar *s = nullptr;
            VecGetArrayRead(rhs.raw_type(), &r);
            VecGetArray(sol.raw_type(), &s);
            coarse_correction(r, s, 1.);
            VecRestoreArray(sol.raw_type(), &s);
            VecRestoreArrayRead(rhs.raw_type(), &r);
        }

        // The coefficients owned by this process, then S Q r = (S Z) y
        {
            PetscScalar *y = nullptr;
            VecGetArray(impl.coefficients, &y);
            for (auto &l : impl.levels) {
                if (l.column_offset < 0) continue;
                for (int m = 0; m < l.own_count; ++m) y[l.column_offset + m] = l.buffer[l.own_offset + m];
            }
            VecRestoreArray(impl.coefficients, &y);
        }

        MatMult(impl.S_Z->raw_type(), impl.coefficients, impl.correction);

        // v = D^{-1} (r - S Q r)
        PetscVector v = rhs;
        VecAXPY(v.raw_type(), -1., impl.correction);
        VecPointwiseMult(v.raw_type(), v.raw_type(), impl.inv_diag->raw_type());

        // (S Z)^T v = Z^T S v, the restriction of S v to each level
        MatMultTranspose(impl.S_Z->raw_type(), v.raw_type(), impl.residual_coefficients);

        const PetscScalar *w = nullptr;
        PetscScalar *s = nullptr;
        VecGetArrayRead(impl.residual_coefficients, &w);
        VecGetArray(sol.raw_type(), &s);

        {
            const PetscScalar *v_array = nullptr;
            VecGetArrayRead(v.raw_type(), &v_array);
            for (int i = 0; i < n_rows; ++i) s[i] += v_array[i];
            VecRestoreArrayRead(v.raw_type(), &v_array);
        }

        // x = x0 + v - Q S v
        for (auto &l : impl.levels) {
            if (l.n == 0) continue;

            std::fill(l.buffer.begin(), l.buffer.end(), 0.);
            if (l.column_offset >= 0) {
                for (int m = 0; m < l.own_count; ++m) l.buffer[l.own_offset + m] = w[l.column_offset + m];
            }

            if (l.comm != MPI_COMM_SELF) {
                MPI_Allreduce(MPI_IN_PLACE, l.buffer.data(), l.n, MPI_DOUBLE, MPI_SUM, l.comm);
            }

            l.solve();

            for (int i = 0; i < n_rows; ++i) {
                for (int k = l.rowptr[i]; k < l.rowptr[i + 1]; ++k) {
                    s[i] -= l.values[k] * l.buffer[l.colidx[k]];
                }
            }
        }

        VecRestoreArray(sol.raw_type(), &s);
        VecRestoreArrayRead(impl.residual_coefficients, &w);
        return true;
    }

}  // namespace utopia
