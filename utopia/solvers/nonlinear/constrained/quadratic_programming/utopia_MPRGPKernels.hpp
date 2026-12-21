#ifndef UTOPIA_MPRGP_KERNELS_HPP
#define UTOPIA_MPRGP_KERNELS_HPP

#include <cmath>

#include "utopia_Base.hpp"
#include "utopia_Communicator.hpp"
#include "utopia_DeviceView.hpp"
#include "utopia_Traits.hpp"

namespace utopia {

    /**
     * @brief The vector operations of one MPRGP iteration in three passes with two global reductions.
     *
     * Written expression by expression, an iteration needs about ten loops, and one reduction for each group of scalar
     * products plus those of the minimum. Available where the local entries are arrays of the host (enabled == true).
     */
    template <class Vector, int Backend = Traits<Vector>::Backend>
    class MPRGPKernels {
    public:
        static constexpr bool enabled = false;
    };

#ifdef UTOPIA_ENABLE_MPI
    template <class Vector>
    class MPRGPKernels<Vector, PETSC> {
    public:
        static constexpr bool enabled = true;

        using Scalar = typename Traits<Vector>::Scalar;
        using SizeType = typename Traits<Vector>::SizeType;

        /// p^T A p, g^T p, p^T p, and the longest step for which x - alpha p is feasible. One global reduction.
        static void curvature(const Vector &x,
                              const Vector &g,
                              const Vector &p,
                              const Vector &Ap,
                              const Vector &lb,
                              const Vector &ub,
                              Scalar &pAp,
                              Scalar &g_p,
                              Scalar &p_p,
                              Scalar &alpha_f) {
            auto v_x = const_local_view_device(x), v_g = const_local_view_device(g), v_p = const_local_view_device(p),
                 v_Ap = const_local_view_device(Ap), v_lb = const_local_view_device(lb),
                 v_ub = const_local_view_device(ub);

            const SizeType n = x.local_size();
            const Scalar *xx = data(v_x, n), *gg = data(v_g, n), *pp = data(v_p, n), *AA = data(v_Ap, n),
                         *ll = data(v_lb, n), *uu = data(v_ub, n);

            Scalar s_pAp = 0, s_gp = 0, s_pp = 0, a = 1e15;

            for (SizeType i = 0; i < n; ++i) {
                const Scalar pi = pp[i];
                s_pAp += pi * AA[i];
                s_gp += gg[i] * pi;
                s_pp += pi * pi;

                // Distance to the bound in the direction of the step. The division is needed only for a shorter step, and
                // an entry with pi == 0 is not limited by the bounds.
                const Scalar distance = pi > 0 ? xx[i] - ll[i] : uu[i] - xx[i];
                const Scalar length = std::abs(pi);
                if (length > 0 && distance < a * length) a = distance / length;
            }

            Scalar values[4] = {s_pAp, s_gp, s_pp, a};
            sum_and_min(x.comm().raw_comm(), values);
            pAp = values[0];
            g_p = values[1];
            p_p = values[2];
            alpha_f = values[3];
        }

        /// x -= alpha p, g -= alpha Ap, and the free and chopped gradients with their squared norms (only local sums)
        static void step(const Scalar alpha,
                         const Vector &p,
                         const Vector &Ap,
                         const Vector &lb,
                         const Vector &ub,
                         Vector &x,
                         Vector &g,
                         Vector &fi,
                         Vector &beta,
                         Scalar &fi_fi,
                         Scalar &beta_beta) {
            auto v_p = const_local_view_device(p), v_Ap = const_local_view_device(Ap);
            const SizeType n = x.local_size();
            const Scalar *pp = data(v_p, n), *AA = data(v_Ap, n);

            split(
                lb,
                ub,
                x,
                g,
                fi,
                beta,
                fi_fi,
                beta_beta,
                [=](const SizeType i, Scalar &xi, Scalar &gi) {
                    xi -= alpha * pp[i];
                    gi -= alpha * AA[i];
                });
        }

        /// The free and chopped gradients with their squared norms (only local sums)
        static void split(const Vector &lb,
                          const Vector &ub,
                          Vector &x,
                          Vector &g,
                          Vector &fi,
                          Vector &beta,
                          Scalar &fi_fi,
                          Scalar &beta_beta) {
            split(lb, ub, x, g, fi, beta, fi_fi, beta_beta, [](const SizeType, Scalar &, Scalar &) {});
        }

        /// Sets d to zero at the bounds (if mask == true) and returns d^T Ap (only the local sum)
        static Scalar mask_and_dot(const bool mask,
                                   const Vector &x,
                                   const Vector &lb,
                                   const Vector &ub,
                                   const Vector &Ap,
                                   Vector &d) {
            auto v_x = const_local_view_device(x), v_lb = const_local_view_device(lb),
                 v_ub = const_local_view_device(ub), v_Ap = const_local_view_device(Ap);
            auto v_d = local_view_device(d);

            const SizeType n = x.local_size();
            const Scalar *xx = data(v_x, n), *ll = data(v_lb, n), *uu = data(v_ub, n), *AA = data(v_Ap, n);
            Scalar *dd = data(v_d, n);

            Scalar ret = 0;

            if (mask) {
                for (SizeType i = 0; i < n; ++i) {
                    const bool is_free = ll[i] < xx[i] && xx[i] < uu[i];
                    const Scalar di = is_free ? dd[i] : Scalar(0);
                    dd[i] = di;
                    ret += di * AA[i];
                }
            } else {
                for (SizeType i = 0; i < n; ++i) ret += dd[i] * AA[i];
            }

            return ret;
        }

        /// The longest step for which x - alpha p is feasible (only for the local entries)
        static Scalar max_step(const Vector &x, const Vector &p, const Vector &lb, const Vector &ub) {
            auto v_x = const_local_view_device(x), v_p = const_local_view_device(p), v_lb = const_local_view_device(lb),
                 v_ub = const_local_view_device(ub);

            const SizeType n = x.local_size();
            const Scalar *xx = data(v_x, n), *pp = data(v_p, n), *ll = data(v_lb, n), *uu = data(v_ub, n);

            Scalar a = 1e15;
            for (SizeType i = 0; i < n; ++i) {
                const Scalar distance = pp[i] > 0 ? xx[i] - ll[i] : uu[i] - xx[i];
                const Scalar length = std::abs(pp[i]);
                if (length > 0 && distance < a * length) a = distance / length;
            }

            return a;
        }

        /// d^T Ap, d^T Ad, g^T d, g^T p (only local sums)
        static void products(const Vector &d,
                             const Vector &Ad,
                             const Vector &p,
                             const Vector &Ap,
                             const Vector &g,
                             Scalar *values) {
            auto v_d = const_local_view_device(d), v_Ad = const_local_view_device(Ad), v_p = const_local_view_device(p),
                 v_Ap = const_local_view_device(Ap), v_g = const_local_view_device(g);

            const SizeType n = d.local_size();
            const Scalar *dd = data(v_d, n), *Dd = data(v_Ad, n), *pp = data(v_p, n), *Pp = data(v_Ap, n),
                         *gg = data(v_g, n);

            Scalar d_Ap = 0, d_Ad = 0, g_d = 0, g_p = 0;
            for (SizeType i = 0; i < n; ++i) {
                d_Ap += dd[i] * Pp[i];
                d_Ad += dd[i] * Dd[i];
                g_d += gg[i] * dd[i];
                g_p += gg[i] * pp[i];
            }

            values[0] = d_Ap;
            values[1] = d_Ad;
            values[2] = g_d;
            values[3] = g_p;
        }

        static Scalar min(const Vector &x, Scalar value) {
            MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPIType<Scalar>::value(), MPI_MIN, x.comm().raw_comm());
            return value;
        }

        /// p = d - c p
        static void direction(const Vector &d, const Scalar c, Vector &p) {
            auto v_d = const_local_view_device(d);
            auto v_p = local_view_device(p);

            const SizeType n = p.local_size();
            const Scalar *dd = data(v_d, n);
            Scalar *pp = data(v_p, n);

            for (SizeType i = 0; i < n; ++i) pp[i] = dd[i] - c * pp[i];
        }

        static void sum(const Vector &x, const int n, Scalar *values) {
            MPI_Allreduce(MPI_IN_PLACE, values, n, MPIType<Scalar>::value(), MPI_SUM, x.comm().raw_comm());
        }

    private:
        template <class View>
        static auto data(const View &view, const SizeType n) -> decltype(&view.array()[0]) {
            // A process might have no entries
            return n ? &view.array()[0] : nullptr;
        }

        template <class Update>
        static void split(const Vector &lb,
                          const Vector &ub,
                          Vector &x,
                          Vector &g,
                          Vector &fi,
                          Vector &beta,
                          Scalar &fi_fi,
                          Scalar &beta_beta,
                          Update update) {
            auto v_lb = const_local_view_device(lb), v_ub = const_local_view_device(ub);
            auto v_x = local_view_device(x), v_g = local_view_device(g), v_fi = local_view_device(fi),
                 v_beta = local_view_device(beta);

            const SizeType n = x.local_size();
            const Scalar *ll = data(v_lb, n), *uu = data(v_ub, n);
            Scalar *xx = data(v_x, n), *gg = data(v_g, n), *ff = data(v_fi, n), *bb = data(v_beta, n);

            Scalar s_fi = 0, s_beta = 0;

            for (SizeType i = 0; i < n; ++i) {
                Scalar xi = xx[i], gi = gg[i];
                update(i, xi, gi);
                xx[i] = xi;
                gg[i] = gi;

                const Scalar li = ll[i], ui = uu[i];
                const Scalar f = (li < xi && xi < ui) ? gi : Scalar(0);
                const Scalar at_upper = std::abs(ui - xi) < 1e-14 ? (gi > 0 ? gi : Scalar(0)) : Scalar(0);
                const Scalar b = std::abs(li - xi) < 1e-14 ? (gi < 0 ? gi : Scalar(0)) : at_upper;

                ff[i] = f;
                bb[i] = b;
                s_fi += f * f;
                s_beta += b * b;
            }

            fi_fi = s_fi;
            beta_beta = s_beta;
        }

        static void sum_and_min_op(void *in, void *inout, int *len, MPI_Datatype *) {
            const Scalar *a = static_cast<const Scalar *>(in);
            Scalar *b = static_cast<Scalar *>(inout);

            // The length counts groups of four scalars
            for (int k = 0; k < *len; ++k, a += 4, b += 4) {
                b[0] += a[0];
                b[1] += a[1];
                b[2] += a[2];
                if (a[3] < b[3]) b[3] = a[3];
            }
        }

        /// Sums of the first three values and minimum of the fourth one
        static void sum_and_min(MPI_Comm comm, Scalar (&values)[4]) {
            struct Reduction {
                Reduction() {
                    MPI_Type_contiguous(4, MPIType<Scalar>::value(), &type);
                    MPI_Type_commit(&type);
                    MPI_Op_create(&sum_and_min_op, 1, &op);
                }

                MPI_Datatype type;
                MPI_Op op;
            };

            // Used until MPI_Finalize, hence it is not freed
            static Reduction reduction;
            MPI_Allreduce(MPI_IN_PLACE, values, 1, reduction.type, reduction.op, comm);
        }
    };
#endif  // UTOPIA_ENABLE_MPI

}  // namespace utopia

#endif  // UTOPIA_MPRGP_KERNELS_HPP
