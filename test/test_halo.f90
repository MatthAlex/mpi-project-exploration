module test_halo
   use lib_mpi_precision, only: sp
   use mpi_domain_types, only: mpi_domain_t
   implicit none(type, external)
   private
   public :: check_halo_real, check_halo_integer, poison_halos_real, poison_halos_int

contains

   !> Verifies all 26 halo regions (6 faces, 12 edges, 8 corners) that do not
   !> cross a non-periodic physical boundary against `coords_to_rank`.
   subroutine check_halo_real(domain, array)
      class(mpi_domain_t), intent(in) :: domain
      real(kind=sp), dimension(:, :, :), intent(in) :: array

      integer :: coords(3), dims(3), nbr_coords(3)
      logical :: periodic(3), is_valid
      integer :: nx, ny, nz, dx, dy, dz
      integer :: i1, i2, j1, j2, k1, k2, expected_rank

      coords = domain%get_coords()
      dims = domain%get_dims()
      periodic = domain%get_periodicity()
      nx = size(array, 1)
      ny = size(array, 2)
      nz = size(array, 3)

      do dz = -1, 1
         do dy = -1, 1
            do dx = -1, 1
               if (dx == 0 .and. dy == 0 .and. dz == 0) cycle

               nbr_coords = coords + [dx, dy, dz]
               call resolve_neighbor_coords(nbr_coords, dims, periodic, is_valid)
               if (.not. is_valid) cycle

               expected_rank = domain%coords_to_rank(nbr_coords)
               call slice_bounds(dx, nx, i1, i2)
               call slice_bounds(dy, ny, j1, j2)
               call slice_bounds(dz, nz, k1, k2)

               if (any(nint(array(i1:i2, j1:j2, k1:k2)) /= expected_rank)) then
                  call domain%abort("TEST HALO REAL: Mismatch in 26-neighbor halo region.")
               end if
            end do
         end do
      end do
   end subroutine check_halo_real

   subroutine check_halo_integer(domain, array)
      class(mpi_domain_t), intent(in) :: domain
      integer, dimension(:, :, :), intent(in) :: array

      integer :: coords(3), dims(3), nbr_coords(3)
      logical :: periodic(3), is_valid
      integer :: nx, ny, nz, dx, dy, dz
      integer :: i1, i2, j1, j2, k1, k2, expected_rank

      coords = domain%get_coords()
      dims = domain%get_dims()
      periodic = domain%get_periodicity()
      nx = size(array, 1)
      ny = size(array, 2)
      nz = size(array, 3)

      do dz = -1, 1
         do dy = -1, 1
            do dx = -1, 1
               if (dx == 0 .and. dy == 0 .and. dz == 0) cycle

               nbr_coords = coords + [dx, dy, dz]
               call resolve_neighbor_coords(nbr_coords, dims, periodic, is_valid)
               if (.not. is_valid) cycle

               expected_rank = domain%coords_to_rank(nbr_coords)
               call slice_bounds(dx, nx, i1, i2)
               call slice_bounds(dy, ny, j1, j2)
               call slice_bounds(dz, nz, k1, k2)

               if (any(array(i1:i2, j1:j2, k1:k2) /= expected_rank)) then
                  call domain%abort("TEST HALO INT: Mismatch in 26-neighbor halo region.")
               end if
            end do
         end do
      end do
   end subroutine check_halo_integer

   pure subroutine resolve_neighbor_coords(nbr_coords, dims, periodic, is_valid)
      !! Wraps periodic axes; sets `is_valid = .false.` if any non-periodic axis goes out of bounds.
      integer, intent(inout) :: nbr_coords(3)
      integer, intent(in) :: dims(3)
      logical, intent(in) :: periodic(3)
      logical, intent(out) :: is_valid
      integer :: d

      is_valid = .true.
      do d = 1, 3
         if (periodic(d)) then
            nbr_coords(d) = modulo(nbr_coords(d), dims(d))
         else if (nbr_coords(d) < 0 .or. nbr_coords(d) >= dims(d)) then
            is_valid = .false.
            return
         end if
      end do
   end subroutine resolve_neighbor_coords

   pure subroutine slice_bounds(offset, n, lo, hi)
      integer, intent(in) :: offset, n
      integer, intent(out) :: lo, hi

      select case (offset)
      case (-1)
         lo = 1
         hi = 1
      case (0)
         lo = 2
         hi = n - 1
      case (1)
         lo = n
         hi = n
      end select
   end subroutine slice_bounds

   subroutine poison_halos_real(a, val)
      real(kind=sp), intent(inout) :: a(:, :, :)
      real(kind=sp), intent(in) :: val
      associate(nx => size(a, 1), ny => size(a, 2), nz => size(a, 3))
         a(1, :, :) = val
         a(nx, :, :) = val
         a(:, 1, :) = val
         a(:, ny, :) = val
         a(:, :, 1) = val
         a(:, :, nz) = val
      end associate
   end subroutine poison_halos_real

   subroutine poison_halos_int(a, val)
      integer, intent(inout) :: a(:, :, :)
      integer, intent(in) :: val
      associate(nx => size(a, 1), ny => size(a, 2), nz => size(a, 3))
         a(1, :, :) = val
         a(nx, :, :) = val
         a(:, 1, :) = val
         a(:, ny, :) = val
         a(:, :, 1) = val
         a(:, :, nz) = val
      end associate
   end subroutine poison_halos_int

end module test_halo
