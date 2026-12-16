program bench_ab
   use iso_fortran_env, only: int64
   use boundary, only: update_boundaries
   use lib_mpi_enums, only: PERIODIC, DIRICHLET, NEUMANN
   use lib_mpi_precision, only: sp, dp
   use mpi_domain_types, only: mpi_domain_t
   use mpi_f08, only: MPI_Init, MPI_Finalize, MPI_Barrier, MPI_Wtime, MPI_Reduce, &
         MPI_Comm, MPI_DOUBLE_PRECISION, MPI_INTEGER8, MPI_MAX, MPI_SUM
   use mpi_halo, only: update_mpi_halo
#ifdef USE_HALO_HANDLE
   use mpi_halo_types, only: mpi_halo_handle_t
#endif
   implicit none(type, external)

   integer, parameter :: nx = 250, ny = 250, nz = 250
   integer, parameter :: warmup_iters = 5, bench_iters = 1000

   type(mpi_domain_t) :: domain
   type(MPI_Comm) :: comm
#ifdef USE_HALO_HANDLE
   type(mpi_halo_handle_t) :: handle
#endif
   real(kind=sp), allocatable :: a_r(:, :, :)
   integer, allocatable :: a_i(:, :, :)
   integer :: i, j, k, it, rank, ierr
   integer :: boundaries(6), decomp(3), dir_i(6)
   real(kind=sp) :: dir_r(6)
   real(kind=dp) :: t0, t1, local_time, max_time
   real(kind=dp) :: csum_faces_r, csum_full_r, glob_faces_r, glob_full_r
   integer(kind=int64) :: csum_faces_i, csum_full_i, glob_faces_i, glob_full_i

   boundaries = [PERIODIC, PERIODIC, DIRICHLET, NEUMANN, NEUMANN, NEUMANN]
   decomp = 0
   dir_r = [1.0_sp, 2.0_sp, 3.0_sp, 4.0_sp, 5.0_sp, 6.0_sp]
   dir_i = [1, 2, 3, 4, 5, 6]

   call MPI_Init(ierror=ierr)
   call domain%initialize(decomp, boundaries)
   rank = domain%get_rank()
   comm = domain%get_communicator()

   ! Poison entire array, then fill interior with position-dependent values
   allocate(a_r(0:nx + 1, 0:ny + 1, 0:nz + 1), source=-999.0_sp)
   allocate(a_i(0:nx + 1, 0:ny + 1, 0:nz + 1), source=-999)
   do k = 1, nz
      do j = 1, ny
         do i = 1, nx
            a_i(i, j, k) = rank * 1000000 + i + 257 * j + 65537 * k
            a_r(i, j, k) = real(rank, sp) + 1.0e-3_sp * real(mod(i + 3 * j + 7 * k, 997), sp)
         end do
      end do
   end do

#ifdef USE_HALO_HANDLE
   call handle%initialize(domain=domain, grid_shape=shape(a_r))
#endif

   ! Warmup
   do it = 1, warmup_iters
      call step_once()
   end do

   ! Timed loop
   call MPI_Barrier(comm, ierr)
   t0 = MPI_Wtime()
   do it = 1, bench_iters
      call step_once()
   end do
   t1 = MPI_Wtime()
   local_time = t1 - t0
   call MPI_Reduce(local_time, max_time, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, comm, ierr)

   ! Checksums: faces-only (excludes edges/corners) vs full array
   csum_faces_r = face_sum_real(a_r)
   csum_full_r = sum(real(a_r, dp))
   csum_faces_i = face_sum_int(a_i)
   csum_full_i = sum(int(a_i, int64))

   call MPI_Reduce(csum_faces_r, glob_faces_r, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, comm, ierr)
   call MPI_Reduce(csum_full_r, glob_full_r, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, comm, ierr)
   call MPI_Reduce(csum_faces_i, glob_faces_i, 1, MPI_INTEGER8, MPI_SUM, 0, comm, ierr)
   call MPI_Reduce(csum_full_i, glob_full_i, 1, MPI_INTEGER8, MPI_SUM, 0, comm, ierr)

   if (rank == 0) then
      print "(A, F10.4, A)", "MAX_WALL_TIME:  ", max_time, " s"
      print "(A, ES22.15)", "FACES_CSUM_R:   ", glob_faces_r
      print "(A, ES22.15)", "FULL_CSUM_R:    ", glob_full_r
      print "(A, I0)", "FACES_CSUM_I:   ", glob_faces_i
      print "(A, I0)", "FULL_CSUM_I:    ", glob_full_i
   end if

#ifdef USE_HALO_HANDLE
   call handle%finalize()
#endif
   call MPI_Finalize(ierror=ierr)

contains

   subroutine step_once()
#ifdef USE_HALO_HANDLE
      call update_mpi_halo(domain=domain, handle=handle, array=a_r)
      call update_boundaries(domain=domain, array=a_r, bc_types=boundaries, dirichlet_values=dir_r)
      call update_mpi_halo(domain=domain, handle=handle, array=a_i)
      call update_boundaries(domain=domain, array=a_i, bc_types=boundaries, dirichlet_values=dir_i)
#else
      call update_mpi_halo(domain=domain, array=a_r)
      call update_boundaries(domain=domain, array=a_r, bc_types=boundaries, dirichlet_values=dir_r)
      call update_mpi_halo(domain=domain, array=a_i)
      call update_boundaries(domain=domain, array=a_i, bc_types=boundaries, dirichlet_values=dir_i)
#endif
   end subroutine step_once

   pure function face_sum_real(a) result(s)
      real(kind=sp), intent(in) :: a(:, :, :)
      real(kind=dp) :: s
      integer :: mx, my, mz
      mx = size(a, 1)
      my = size(a, 2)
      mz = size(a, 3)
      s = sum(real(a(1, 2:my - 1, 2:mz - 1), dp)) + sum(real(a(mx, 2:my - 1, 2:mz - 1), dp)) &
            + sum(real(a(2:mx - 1, 1, 2:mz - 1), dp)) + sum(real(a(2:mx - 1, my, 2:mz - 1), dp)) &
            + sum(real(a(2:mx - 1, 2:my - 1, 1), dp)) + sum(real(a(2:mx - 1, 2:my - 1, mz), dp))
   end function face_sum_real

   pure function face_sum_int(a) result(s)
      integer, intent(in) :: a(:, :, :)
      integer(kind=int64) :: s
      integer :: mx, my, mz
      mx = size(a, 1)
      my = size(a, 2)
      mz = size(a, 3)
      s = sum(int(a(1, 2:my - 1, 2:mz - 1), int64)) + sum(int(a(mx, 2:my - 1, 2:mz - 1), int64)) &
            + sum(int(a(2:mx - 1, 1, 2:mz - 1), int64)) + sum(int(a(2:mx - 1, my, 2:mz - 1), int64)) &
            + sum(int(a(2:mx - 1, 2:my - 1, 1), int64)) + sum(int(a(2:mx - 1, 2:my - 1, mz), int64))
   end function face_sum_int

end program bench_ab
