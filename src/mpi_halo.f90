!> Handles halo region exchanges in a 3D MPI grid.
!> - Provides static buffers for efficient transfers.
!> - Supports real and integer array updates.
module mpi_halo
   use lib_mpi_enums, only: D_WEST, D_EAST, D_SOUTH, D_NORTH, D_LOW, D_HIGH
   use lib_mpi_precision, only: sp
   use mpi_domain_types, only: mpi_domain_t
   use mpi_halo_types, only: mpi_halo_handle_t
   use mpi_f08, only: MPI_Sendrecv, MPI_Status, MPI_REAL, MPI_INTEGER, MPI_Comm, MPI_SUCCESS, MPI_PROC_NULL
   implicit none(type, external)
   private
   public :: update_mpi_halo

   integer, parameter :: TAG_X_POS = 1, TAG_X_NEG = 2
   integer, parameter :: TAG_Y_POS = 3, TAG_Y_NEG = 4
   integer, parameter :: TAG_Z_POS = 5, TAG_Z_NEG = 6

   interface update_mpi_halo
      module procedure update_mpi_halo_real
      module procedure update_mpi_halo_integer
   end interface update_mpi_halo

contains

   subroutine update_mpi_halo_real(domain, handle, array)
      class(mpi_domain_t), intent(in) :: domain
      type(mpi_halo_handle_t), intent(inout) :: handle
      real(kind=sp), contiguous, intent(inout) :: array(:, :, :)

      type(MPI_Status) :: status
      type(MPI_Comm) :: comm_cart
      integer :: neighbors(6), ierr

      neighbors = domain%get_neighbors()
      comm_cart = domain%get_communicator()

      associate(nx => handle%grid_shape(1), ny => handle%grid_shape(2), nz => handle%grid_shape(3))
         ! --- X axis (both directions before Y so X-ghosts are fresh for Y-edges) ---
         handle%send_x_r(:, :) = array(nx - 1, :, :)
         call MPI_Sendrecv(handle%send_x_r(1, 1), handle%x_face_size, MPI_REAL, neighbors(D_EAST), TAG_X_POS, &
               handle%recv_x_r(1, 1), handle%x_face_size, MPI_REAL, neighbors(D_WEST), TAG_X_POS, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (X+) failed.")
         if (neighbors(D_WEST) /= MPI_PROC_NULL) array(1, :, :) = handle%recv_x_r

         handle%send_x_r(:, :) = array(2, :, :)
         call MPI_Sendrecv(handle%send_x_r(1, 1), handle%x_face_size, MPI_REAL, neighbors(D_WEST), TAG_X_NEG, &
               handle%recv_x_r(1, 1), handle%x_face_size, MPI_REAL, neighbors(D_EAST), TAG_X_NEG, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (X-) failed.")
         if (neighbors(D_EAST) /= MPI_PROC_NULL) array(nx, :, :) = handle%recv_x_r

         ! --- Y axis (both directions before Z so XY-edges are fresh for Z-corners) ---
         handle%send_y_r(:, :) = array(:, ny - 1, :)
         call MPI_Sendrecv(handle%send_y_r(1, 1), handle%y_face_size, MPI_REAL, neighbors(D_NORTH), TAG_Y_POS, &
               handle%recv_y_r(1, 1), handle%y_face_size, MPI_REAL, neighbors(D_SOUTH), TAG_Y_POS, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Y+) failed.")
         if (neighbors(D_SOUTH) /= MPI_PROC_NULL) array(:, 1, :) = handle%recv_y_r

         handle%send_y_r(:, :) = array(:, 2, :)
         call MPI_Sendrecv(handle%send_y_r(1, 1), handle%y_face_size, MPI_REAL, neighbors(D_SOUTH), TAG_Y_NEG, &
               handle%recv_y_r(1, 1), handle%y_face_size, MPI_REAL, neighbors(D_NORTH), TAG_Y_NEG, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Y-) failed.")
         if (neighbors(D_NORTH) /= MPI_PROC_NULL) array(:, ny, :) = handle%recv_y_r

         ! --- Z axis (contiguous in memory, no pack/unpack buffer needed) ---
         call MPI_Sendrecv(array(1, 1, nz - 1), handle%z_face_size, MPI_REAL, neighbors(D_HIGH), TAG_Z_POS, &
               array(1, 1, 1), handle%z_face_size, MPI_REAL, neighbors(D_LOW), TAG_Z_POS, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Z+) failed.")

         call MPI_Sendrecv(array(1, 1, 2), handle%z_face_size, MPI_REAL, neighbors(D_LOW), TAG_Z_NEG, &
               array(1, 1, nz), handle%z_face_size, MPI_REAL, neighbors(D_HIGH), TAG_Z_NEG, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Z-) failed.")
      end associate
   end subroutine update_mpi_halo_real

   subroutine update_mpi_halo_integer(domain, handle, array)
      class(mpi_domain_t), intent(in) :: domain
      type(mpi_halo_handle_t), intent(inout) :: handle
      integer, contiguous, intent(inout) :: array(:, :, :)

      type(MPI_Status) :: status
      type(MPI_Comm) :: comm_cart
      integer :: neighbors(6), ierr

      neighbors = domain%get_neighbors()
      comm_cart = domain%get_communicator()

      associate(nx => handle%grid_shape(1), ny => handle%grid_shape(2), nz => handle%grid_shape(3))
         ! --- X axis ---
         handle%send_x_i(:, :) = array(nx - 1, :, :)
         call MPI_Sendrecv(handle%send_x_i(1, 1), handle%x_face_size, MPI_INTEGER, neighbors(D_EAST), TAG_X_POS, &
               handle%recv_x_i(1, 1), handle%x_face_size, MPI_INTEGER, neighbors(D_WEST), TAG_X_POS, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (X+) failed.")
         if (neighbors(D_WEST) /= MPI_PROC_NULL) array(1, :, :) = handle%recv_x_i

         handle%send_x_i(:, :) = array(2, :, :)
         call MPI_Sendrecv(handle%send_x_i(1, 1), handle%x_face_size, MPI_INTEGER, neighbors(D_WEST), TAG_X_NEG, &
               handle%recv_x_i(1, 1), handle%x_face_size, MPI_INTEGER, neighbors(D_EAST), TAG_X_NEG, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (X-) failed.")
         if (neighbors(D_EAST) /= MPI_PROC_NULL) array(nx, :, :) = handle%recv_x_i

         ! --- Y axis ---
         handle%send_y_i(:, :) = array(:, ny - 1, :)
         call MPI_Sendrecv(handle%send_y_i(1, 1), handle%y_face_size, MPI_INTEGER, neighbors(D_NORTH), TAG_Y_POS, &
               handle%recv_y_i(1, 1), handle%y_face_size, MPI_INTEGER, neighbors(D_SOUTH), TAG_Y_POS, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Y+) failed.")
         if (neighbors(D_SOUTH) /= MPI_PROC_NULL) array(:, 1, :) = handle%recv_y_i

         handle%send_y_i(:, :) = array(:, 2, :)
         call MPI_Sendrecv(handle%send_y_i(1, 1), handle%y_face_size, MPI_INTEGER, neighbors(D_SOUTH), TAG_Y_NEG, &
               handle%recv_y_i(1, 1), handle%y_face_size, MPI_INTEGER, neighbors(D_NORTH), TAG_Y_NEG, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Y-) failed.")
         if (neighbors(D_NORTH) /= MPI_PROC_NULL) array(:, ny, :) = handle%recv_y_i

         ! --- Z axis ---
         call MPI_Sendrecv(array(1, 1, nz - 1), handle%z_face_size, MPI_INTEGER, neighbors(D_HIGH), TAG_Z_POS, &
               array(1, 1, 1), handle%z_face_size, MPI_INTEGER, neighbors(D_LOW), TAG_Z_POS, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Z+) failed.")

         call MPI_Sendrecv(array(1, 1, 2), handle%z_face_size, MPI_INTEGER, neighbors(D_LOW), TAG_Z_NEG, &
               array(1, 1, nz), handle%z_face_size, MPI_INTEGER, neighbors(D_HIGH), TAG_Z_NEG, &
               comm_cart, status, ierr)
         if (ierr /= MPI_SUCCESS) call domain%abort("ERROR: MPI: MPI_Sendrecv (Z-) failed.")
      end associate
   end subroutine update_mpi_halo_integer

end module mpi_halo
