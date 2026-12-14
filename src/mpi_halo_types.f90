module mpi_halo_types
   use lib_mpi_precision, only: sp
   use mpi_domain_types, only: mpi_domain_t
   implicit none(type, external)
   private

   type, public :: mpi_halo_handle_t
      logical :: initialized = .false.
      integer :: grid_shape(3) = 0
      real(sp), allocatable :: send_x_r(:, :), recv_x_r(:, :)
      real(sp), allocatable :: send_y_r(:, :), recv_y_r(:, :)
      integer, allocatable :: send_x_i(:, :), recv_x_i(:, :)
      integer, allocatable :: send_y_i(:, :), recv_y_i(:, :)
      integer :: x_face_size = 0
      integer :: y_face_size = 0
      integer :: z_face_size = 0
   contains
      procedure, public :: initialize => init_halo_handle
      procedure, public :: finalize => finalize_halo_handle
      procedure, public :: is_initialized => handle_is_initialized
      procedure, public :: get_shape => handle_get_shape
   end type mpi_halo_handle_t

contains

   subroutine init_halo_handle(self, domain, grid_shape)
      class(mpi_halo_handle_t), intent(inout) :: self
      class(mpi_domain_t), intent(in) :: domain
      integer, intent(in) :: grid_shape(3)
      integer :: nx, ny, nz

      if (self%initialized) then
         call domain%abort("ERROR: MPI: mpi_halo_handle_t is already initialized. Call finalize() first.")
      end if

      if (any(grid_shape < 3)) then
         call domain%abort("ERROR: MPI: Halo grid_shape must be >= 3 in all dimensions (1 interior + 2 ghost cells).")
      end if

      nx = grid_shape(1)
      ny = grid_shape(2)
      nz = grid_shape(3)

      self%x_face_size = ny * nz
      self%y_face_size = nx * nz
      self%z_face_size = nx * ny

      self%grid_shape = grid_shape
      allocate (self%send_x_r(ny, nz), self%recv_x_r(ny, nz))
      allocate (self%send_y_r(nx, nz), self%recv_y_r(nx, nz))
      allocate (self%send_x_i(ny, nz), self%recv_x_i(ny, nz))
      allocate (self%send_y_i(nx, nz), self%recv_y_i(nx, nz))
      self%initialized = .true.
   end subroutine init_halo_handle

   subroutine finalize_halo_handle(self)
      class(mpi_halo_handle_t), intent(inout) :: self

      if (.not. self%initialized) return

      if (allocated(self%send_x_r)) deallocate (self%send_x_r)
      if (allocated(self%recv_x_r)) deallocate (self%recv_x_r)
      if (allocated(self%send_y_r)) deallocate (self%send_y_r)
      if (allocated(self%recv_y_r)) deallocate (self%recv_y_r)
      if (allocated(self%send_x_i)) deallocate (self%send_x_i)
      if (allocated(self%recv_x_i)) deallocate (self%recv_x_i)
      if (allocated(self%send_y_i)) deallocate (self%send_y_i)
      if (allocated(self%recv_y_i)) deallocate (self%recv_y_i)

      self%grid_shape = 0
      self%initialized = .false.
   end subroutine finalize_halo_handle

   pure function handle_is_initialized(self) result(flag)
      class(mpi_halo_handle_t), intent(in) :: self
      logical :: flag
      flag = self%initialized
   end function handle_is_initialized

   pure function handle_get_shape(self) result(s)
      class(mpi_halo_handle_t), intent(in) :: self
      integer :: s(3)
      s = self%grid_shape
   end function handle_get_shape

end module mpi_halo_types
