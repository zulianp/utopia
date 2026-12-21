#ifndef UTOPIA_PETSC_SHARED_MEMORY_HPP
#define UTOPIA_PETSC_SHARED_MEMORY_HPP

#include <mpi.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <utility>

namespace utopia {

    /**
     * @brief Memory that the processes of a compute node share. It is kept and used again as long as it is large enough,
     * because its creation is expensive compared with the set-up of a small dense problem.
     */
    class SharedMemory {
    public:
        static constexpr std::size_t page = 65536;

        SharedMemory() = default;
        ~SharedMemory() { free(); }

        SharedMemory(SharedMemory &&other) noexcept { *this = std::move(other); }
        SharedMemory &operator=(SharedMemory &&other) noexcept {
            std::swap(win_, other.win_);
            std::swap(base_, other.base_);
            std::swap(capacity_, other.capacity_);
            return *this;
        }

        /**
         * The same memory on all processes, at the begin of a page. Collective, and all processes have to be finished
         * with what they got in the last call. The first n_zeros bytes are zero. The others are not touched, hence the
         * first process that writes them places them in the memory of its socket.
         * @param comm     processes that share memory, the same ones in each call
         * @param n_bytes  the same on all processes, as n_zeros
         */
        char *get(MPI_Comm comm, const std::size_t n_bytes, const std::size_t n_zeros) {
            int rank = 0;
            MPI_Comm_rank(comm, &rank);

            if (win_ == MPI_WIN_NULL || n_bytes > capacity_) {
                free();
                MPI_Win_allocate_shared(
                    rank == 0 ? MPI_Aint(n_bytes + page) : 0, 1, MPI_INFO_NULL, comm, &base_, &win_);
                MPI_Aint size = 0;
                int unit = 0;
                MPI_Win_shared_query(win_, 0, &size, &unit, &base_);

                // The address differs between the processes, hence the shift of one process for all of them
                std::int64_t shift = (page - reinterpret_cast<std::uintptr_t>(base_) % page) % page;
                MPI_Bcast(&shift, 1, MPI_INT64_T, 0, comm);
                base_ += shift;
                capacity_ = n_bytes;
                MPI_Win_lock_all(MPI_MODE_NOCHECK, win_);
            } else {
                MPI_Barrier(comm);  // others may still read the old values
            }

            if (rank == 0) std::memset(base_, 0, n_zeros);
            MPI_Win_sync(win_);
            MPI_Barrier(comm);
            MPI_Win_sync(win_);
            return base_;
        }

        /// Collective
        void free() {
            if (win_ == MPI_WIN_NULL) return;
            MPI_Win_unlock_all(win_);
            MPI_Win_free(&win_);
            win_ = MPI_WIN_NULL;
            base_ = nullptr;
            capacity_ = 0;
        }

    private:
        MPI_Win win_{MPI_WIN_NULL};
        char *base_{nullptr};
        std::size_t capacity_{0};
    };

}  // namespace utopia

#endif  // UTOPIA_PETSC_SHARED_MEMORY_HPP
