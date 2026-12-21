#include "utopia_petsc_SharedCholesky.hpp"

#include <petscblaslapack.h>

#include <algorithm>
#include <cmath>

#include <sched.h>

namespace utopia {

    namespace {

        std::int64_t get(const std::int64_t &flag) { return __atomic_load_n(&flag, __ATOMIC_ACQUIRE); }
        void set(std::int64_t &flag, const std::int64_t value) { __atomic_store_n(&flag, value, __ATOMIC_RELEASE); }
        std::int64_t add(std::int64_t &flag) { return __atomic_fetch_add(&flag, 1, __ATOMIC_ACQ_REL); }

        template <class Condition>
        void wait_until(const Condition &condition) {
            for (int i = 0; !condition(); ++i) {
                if (i > 10000) sched_yield();  // more processes than cores
            }
        }

    }  // namespace

    SharedCholesky::SharedCholesky(SharedMemory &memory,
                                   MPI_Comm comm,
                                   const int n,
                                   const int socket,
                                   const bool available,
                                   const int n_processes,
                                   const int tile)
        : n_(n), ld_((n + 7) / 8 * 8), nb_(tile), n_tiles_((n + tile - 1) / tile) {
        int rank = 0;
        MPI_Comm_rank(comm, &rank);
        MPI_Comm_size(comm, &n_processes_);

        const int mine[2] = {socket, available};
        std::vector<int> all(2 * n_processes_);
        MPI_Allgather(mine, 2, MPI_INT, all.data(), 2, MPI_INT, comm);

        bool any_available = false;
        for (int r = 0; r < n_processes_; ++r) any_available = any_available || all[2 * r + 1];
        auto candidate = [&](const int r) { return !any_available || all[2 * r + 1]; };

        // The socket with the most candidates first, then the other ones
        std::vector<int> sockets;
        for (int r = 0; r < n_processes_; ++r) {
            if (std::find(sockets.begin(), sockets.end(), all[2 * r]) == sockets.end()) sockets.push_back(all[2 * r]);
        }
        auto candidates = [&](const int s) {
            int count = 0;
            for (int r = 0; r < n_processes_; ++r) count += all[2 * r] == s && candidate(r);
            return count;
        };
        std::stable_sort(
            sockets.begin(), sockets.end(), [&](const int a, const int b) { return candidates(a) > candidates(b); });

        // By default the team stays on one socket: with a second one the factorization is slower (measured on Alps)
        const int wanted = n_processes > 0 ? n_processes : std::max(1, std::min(n_ / 32, candidates(sockets[0])));
        for (int s : sockets) {
            for (int r = 0; r < n_processes_ && team_size_ < wanted; ++r) {
                if (all[2 * r] != s || !candidate(r)) continue;
                ++team_size_;
                if (r == rank) in_team_ = true;
            }
        }

        const int own = int(std::find(sockets.begin(), sockets.end(), socket) - sockets.begin());
        const std::size_t n_flags_before = 2 + 3 * n_attempts + std::size_t(n_attempts) * n_tiles_ * n_tiles_;
        const std::size_t n_flags = n_flags_before + 2 * sockets.size();
        auto pages = [](const std::size_t bytes) {
            return (bytes + SharedMemory::page - 1) / SharedMemory::page * SharedMemory::page;
        };
        const std::size_t matrix_bytes = pages(std::size_t(ld_) * n_ * sizeof(double));
        const std::size_t bytes = pages(n_flags * sizeof(Flag)) + (1 + sockets.size()) * matrix_bytes;

        // Only the flags are set to zero here: the matrix and the factors are written first by the processes that use
        // them, which places them in the memory of their socket
        char *base = memory.get(comm, bytes, n_flags * sizeof(Flag));
        auto *flags = reinterpret_cast<Flag *>(base);
        arrived_ = flags;
        status_ = flags + 1;
        next_ = flags + 2;
        finished_ = next_ + n_attempts;
        failed_ = finished_ + n_attempts;
        done_ = failed_ + n_attempts;
        copy_next_ = flags + n_flags_before + 2 * own;
        copy_finished_ = copy_next_ + 1;

        matrix_ = reinterpret_cast<double *>(base + pages(n_flags * sizeof(Flag)));
        team_factor_ = matrix_ + matrix_bytes / sizeof(double);
        factor_ = team_factor_ + own * (matrix_bytes / sizeof(double));
    }

    int SharedCholesky::size_of(const int tile) const { return std::min(nb_, n_ - tile * nb_); }

    void SharedCholesky::contribute(const int begin, const int k, const double *columns) {
        for (int c = 0; c < k; ++c) {
            std::copy(columns + std::size_t(c) * n_,
                      columns + std::size_t(c + 1) * n_,
                      matrix_ + std::size_t(begin + c) * ld_);
        }
        add(arrived_->value);
    }

    void SharedCholesky::compute_tile(const int attempt, const int row, const int col, const double shift) {
        Flag *done = done_ + std::size_t(attempt) * n_tiles_ * n_tiles_;
        auto is_done = [&](const int r, const int c) { return get(done[r + std::size_t(c) * n_tiles_].value) != 0; };
        auto at = [&](const int r, const int c) {
            return team_factor_ + r * nb_ + std::size_t(c) * nb_ * ld_;
        };

        const PetscBLASInt m = size_of(row), n = size_of(col), ld = ld_;
        double *A = at(row, col);

        // Symmetric part
        const int r0 = row * nb_, c0 = col * nb_;
        for (int c = 0; c < n; ++c) {
            const double *lower = matrix_ + r0 + std::size_t(c0 + c) * ld_;
            const double *upper = matrix_ + c0 + c + std::size_t(r0) * ld_;
            double *target = A + std::size_t(c) * ld_;
            for (int r = 0; r < m; ++r) target[r] = 0.5 * (lower[r] + upper[std::size_t(r) * ld_]);
        }

        const double one = 1., minus_one = -1.;
        for (int i = 0; i < col;) {
            wait_until([&] { return is_done(row, i) && is_done(col, i); });
            int end = i + 1;
            while (end < col && is_done(row, end) && is_done(col, end)) ++end;

            const PetscBLASInt k = (end - i) * nb_;
            BLASgemm_("N", "T", &m, &n, &k, &minus_one, at(row, i), &ld, at(col, i), &ld, &one, A, &ld);
            i = end;
        }

        if (row == col) {
            for (int c = 0; c < n; ++c) A[c + std::size_t(c) * ld_] += shift;
            PetscBLASInt info = 0;
            LAPACKpotrf_("L", &n, A, &ld, &info);
            if (info != 0) set(failed_[attempt].value, 1);
        } else {
            wait_until([&] { return is_done(col, col); });
            if (!get(failed_[attempt].value)) BLAStrsm_("R", "L", "T", "N", &m, &n, &one, at(col, col), &ld, A, &ld);
        }

        set(done[row + std::size_t(col) * n_tiles_].value, 1);
    }

    void SharedCholesky::factorize() {
        if (!in_team_) return;
        wait_until([&] { return get(arrived_->value) == n_processes_; });

        // By columns
        std::vector<std::pair<int, int>> tiles;
        for (int c = 0; c < n_tiles_; ++c) {
            for (int r = c; r < n_tiles_; ++r) tiles.emplace_back(r, c);
        }

        // A small shift is added if the matrix is not definite
        const double shifts[n_attempts] = {0., 1e-12, 1e-8};
        int status = 2;
        for (int attempt = 0; attempt < n_attempts && status == 2; ++attempt) {
            double shift = 0.;
            if (attempt > 0) {
                for (int i = 0; i < n_; ++i) shift = std::max(shift, std::abs(matrix_[i + std::size_t(i) * ld_]));
                shift *= shifts[attempt];
            }

            for (;;) {
                const std::int64_t t = add(next_[attempt].value);
                if (t >= std::int64_t(tiles.size())) break;
                compute_tile(attempt, tiles[t].first, tiles[t].second, shift);
                add(finished_[attempt].value);
            }

            // The next attempt overwrites the tiles
            wait_until([&] { return get(finished_[attempt].value) == std::int64_t(tiles.size()); });
            if (!get(failed_[attempt].value)) status = 1;
        }

        set(status_->value, status);  // the same on the whole team
    }

    bool SharedCholesky::share() {
        wait_until([&] { return get(status_->value) != 0; });
        if (get(status_->value) != 1) return false;
        if (factor_ == team_factor_) return true;

        for (;;) {
            const std::int64_t t = add(copy_next_->value);
            if (t >= n_tiles_) break;
            const int begin = int(t) * nb_;
            for (int c = begin; c < begin + size_of(int(t)); ++c) {
                const std::size_t offset = std::size_t(c) * ld_;
                std::copy(team_factor_ + offset + begin, team_factor_ + offset + n_, factor_ + offset + begin);
            }
            add(copy_finished_->value);
        }

        wait_until([&] { return get(copy_finished_->value) == n_tiles_; });
        return true;
    }

    void SharedCholesky::solve(const int k, double *b) const {
        if (n_ == 0 || k == 0) return;
        PetscBLASInt n = n_, ld = ld_, rhs = k, info = 0;
        LAPACKpotrs_("L", &n, &rhs, factor_, &ld, b, &n, &info);
    }

}  // namespace utopia
