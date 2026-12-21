#ifndef UTOPIA_PETSC_SHARED_CHOLESKY_HPP
#define UTOPIA_PETSC_SHARED_CHOLESKY_HPP

#include "utopia_petsc_SharedMemory.hpp"

#include <mpi.h>

#include <cstdint>
#include <vector>

namespace utopia {

    /**
     * @brief Cholesky factorization of one dense matrix in the memory that the processes of a compute node share.
     *
     * Each process writes its columns of the matrix once. A team of processes computes the factor (lower) by tiles: a
     * process takes the next tile from a counter, waits for the tiles it depends on, and computes it completely. The
     * tiles are taken by columns, hence a tile depends only on tiles that were taken before, and there is neither a
     * barrier nor a fixed distribution.
     *
     * Memory and cache of the sockets: the team is on one socket as long as it has enough processes, so that the factor
     * stays in the memory and the cache of this socket. Afterwards, the processes of each other socket copy the factor
     * to their own memory, and each process solves with the copy of its socket.
     *
     * Order of the calls on each process: contribute, factorize, share, then factor and solve. Only share waits for the
     * other processes, except for the team. The memory may be used again by the next object.
     */
    class SharedCholesky {
    public:
        /**
         * @param memory      must outlive this object and not be used by another one at the same time
         * @param comm        processes that share memory. Collective.
         * @param n           size of the matrix, the same on all processes
         * @param socket      the socket of this process, any number (the same for all if they are unknown)
         * @param available   false if this process has other work to do during the factorization
         * @param n_processes size of the team, 0: depends on n, at most the processes of one socket
         * @param tile        size of the tiles, a multiple of 8
         */
        SharedCholesky(SharedMemory &memory,
                       MPI_Comm comm,
                       int n,
                       int socket,
                       bool available,
                       int n_processes = 0,
                       int tile = 64);

        SharedCholesky(const SharedCholesky &) = delete;
        SharedCholesky &operator=(const SharedCholesky &) = delete;

        /**
         * Columns [begin, begin + k) of the matrix, column-major (n x k). Every process calls it once, also with k = 0,
         * and all processes together give each column once. The factor is the one of the symmetric part.
         */
        void contribute(int begin, int k, const double *columns);

        /// The work of the team, the other processes return immediately
        void factorize();

        /// Waits for the factor and copies it to the socket of this process. false: the matrix is not definite.
        bool share();

        bool in_team() const { return in_team_; }
        int team_size() const { return team_size_; }

        /// Solves for k right-hand sides of size n, after share
        void solve(int k, double *b) const;

    private:
        // A counter or flag with a cache line of its own
        struct alignas(64) Flag {
            std::int64_t value;
        };

        static constexpr int n_attempts = 3;

        void compute_tile(int attempt, int row, int col, double shift);
        int size_of(int tile) const;

        int n_{0}, ld_{0}, nb_{64}, n_tiles_{0}, n_processes_{1};
        int team_size_{0};
        bool in_team_{false};

        Flag *arrived_{nullptr};
        Flag *status_{nullptr};                  // 0: not ready, 1: factor, 2: not definite
        Flag *next_{nullptr}, *finished_{nullptr}, *failed_{nullptr};  // of each attempt
        Flag *done_{nullptr};                    // of each tile in each attempt
        Flag *copy_next_{nullptr}, *copy_finished_{nullptr};           // of the socket of this process
        double *matrix_{nullptr};
        double *team_factor_{nullptr};
        double *factor_{nullptr};                // of the socket of this process
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_SHARED_CHOLESKY_HPP
