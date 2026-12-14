!> Extension of the simple 1D MPI implementation.
!> - It leaves the topology generation to MPI
!> - Can handle periodic boundaries with a boolean flag
!> - Heuristics may reorder the original comm (CPU topology) into a more efficient one
!> - Figures out who the neighbours are of each rank automatically
program test_sendrecv_3D
   use boundary, only: update_boundaries
   use lib_mpi_enums, only: PERIODIC, DIRICHLET, NEUMANN
   use lib_mpi_precision, only: sp, dp
   use mpi_domain_types, only: mpi_domain_t
   use mpi_f08, only: MPI_Init, MPI_Barrier, MPI_Finalize, MPI_WTime, MPI_Comm
   use mpi_halo, only: update_mpi_halo
   use mpi_halo_types, only: mpi_halo_handle_t
   use test_boundary, only: check_boundary_real, check_boundary_integer
   use test_halo, only: check_halo_real, check_halo_integer, poison_halos_real, poison_halos_int
   implicit none(type, external)

   type(mpi_domain_t) :: domain
   type(mpi_halo_handle_t) :: handle_full, handle_smol
   type(MPI_Comm) :: comm_cart
   integer :: ierr
   real(kind=sp), allocatable :: array(:, :, :), array_smol(:, :, :)
   integer, allocatable :: array_i(:, :, :), array_smol_i(:, :, :)
   integer :: i, nx, ny, nz, iterations
   integer :: rank, boundaries(6), core_decomposition(3)
   real(kind=dp) :: start, finish
   real(kind=sp) :: dir_val(6)
   integer :: dir_val_int(6)
   !! Dirichlet values

   nx = 160
   ny = 170
   nz = 180

   iterations = 200

   boundaries = [PERIODIC, PERIODIC, DIRICHLET, NEUMANN, NEUMANN, NEUMANN]
   core_decomposition = 0

   call MPI_Init(ierror=ierr)
   call domain%initialize(core_decomposition, boundaries)
   rank = domain%get_rank()
   comm_cart = domain%get_communicator()

   dir_val = [1.0_sp, 2.0_sp, 3.0_sp, 4.0_sp, 5.0_sp, 6.0_sp]
   dir_val_int = [1, 2, 3, 4, 5, 6]

   ! Create a local array with halo regions
   allocate(array(0:nx + 1, 0:ny + 1, 0:nz + 1), source=real(rank, kind=sp))
   allocate(array_i(0:nx + 1, 0:ny + 1, 0:nz + 1), source=rank)
   ! Create a local array with halo regions of different size
   allocate(array_smol(0:nx / 4 + 1, 0:ny / 4 + 1, 0:nz / 4 + 1), source=real(rank, kind=sp))
   allocate(array_smol_i(0:nx / 4 + 1, 0:ny / 4 + 1, 0:nz / 4 + 1), source=rank)

   ! Initialize one halo handle per grid shape (reused for both real and integer arrays)
   call handle_full%initialize(domain=domain, grid_shape=shape(array))
   call handle_smol%initialize(domain=domain, grid_shape=shape(array_smol))

   start = MPI_WTime()
   do i = 1, iterations
      call poison_halos_real(a=array, val=-999.0_sp)
      call update_mpi_halo(domain=domain, handle=handle_full, array=array)
      call update_boundaries(domain=domain, array=array, bc_types=boundaries, dirichlet_values=dir_val)

      call check_halo_real(domain=domain, array=array)
      call check_boundary_real(domain=domain, array=array, bc_types=boundaries, dirichlet_values=dir_val)

      call poison_halos_real(a=array_smol, val=-999.0_sp)
      call update_mpi_halo(domain=domain, handle=handle_smol, array=array_smol)
      call update_boundaries(domain=domain, array=array_smol, bc_types=boundaries, dirichlet_values=dir_val)

      call check_halo_real(domain=domain, array=array_smol)
      call check_boundary_real(domain=domain, array=array_smol, bc_types=boundaries, dirichlet_values=dir_val)

      call poison_halos_int(a=array_i, val=-999)
      call update_mpi_halo(domain=domain, handle=handle_full, array=array_i)
      call update_boundaries(domain=domain, array=array_i, bc_types=boundaries, dirichlet_values=dir_val_int)

      call check_halo_integer(domain=domain, array=array_i)
      call check_boundary_integer(domain=domain, array=array_i, bc_types=boundaries, dirichlet_values=dir_val_int)

      call poison_halos_int(a=array_smol_i, val=-999)
      call update_mpi_halo(domain=domain, handle=handle_smol, array=array_smol_i)
      call update_boundaries(domain=domain, array=array_smol_i, bc_types=boundaries, dirichlet_values=dir_val_int)

      call check_halo_integer(domain=domain, array=array_smol_i)
      call check_boundary_integer(domain=domain, array=array_smol_i, bc_types=boundaries, dirichlet_values=dir_val_int)
   end do
   finish = MPI_WTime()
   if (rank == 0) then
      print "(A,1X,F8.2,A)", "MPI TIME:", finish - start, "s"
      print *, "Success!"
   end if

   call handle_full%finalize()
   call handle_smol%finalize()

   call MPI_Finalize(ierror=ierr)

end program test_sendrecv_3D
