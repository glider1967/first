program check_misc
   use, intrinsic :: iso_fortran_env, only: error_unit
   use misc, only: dct_kernel
   use stdlib_kinds, only: dp
   use testdrive, only: check, error_type, new_unittest, run_testsuite, unittest_type
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_misc, error_unit, stat)
   if (stat /= 0) error stop 1

contains

   subroutine collect_misc(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [new_unittest("DCT-IV reference values", test_dct_values), &
                   new_unittest("DCT-IV sampled submatrix", test_dct_submatrix), &
                   new_unittest("DCT-IV empty selections", test_dct_empty)]
   end subroutine collect_misc

   subroutine test_dct_values(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: c = sqrt(2.0_dp + sqrt(2.0_dp))/2.0_dp
      real(dp), parameter :: s = sqrt(2.0_dp - sqrt(2.0_dp))/2.0_dp
      real(dp), allocatable :: a(:, :)

      a = dct_kernel([1, 2], [1, 2], 2)
      call check(error, maxval(abs(a - reshape([c, s, s, -c], [2, 2]))) < 8 * epsilon(c), "Incorrect DCT-IV values")
   end subroutine test_dct_values

   subroutine test_dct_submatrix(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: grid(*) = [1, 2, 3, 4, 5, 6, 7, 8]
      integer, parameter :: rows(*) = [4, 1, 4], cols(*) = [5, 2]
      real(dp), allocatable :: a(:, :), full(:, :)

      full = dct_kernel(grid, grid, size(grid))
      a = dct_kernel(rows, cols, size(grid))
      call check(error, all(shape(a) == [size(rows), size(cols)]), "Incorrect submatrix shape")
      if (allocated(error)) return
      call check(error, maxval(abs(a - full(rows, cols))) < 8 * epsilon(1.0_dp), "Incorrect sampled values or order")
   end subroutine test_dct_submatrix

   subroutine test_dct_empty(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp), allocatable :: a(:, :)

      a = dct_kernel([integer ::], [1, 2], 2)
      call check(error, all(shape(a) == [0, 2]), "Incorrect shape for empty rows")
      if (allocated(error)) return
      a = dct_kernel([1, 2], [integer ::], 2)
      call check(error, all(shape(a) == [2, 0]), "Incorrect shape for empty columns")
   end subroutine test_dct_empty
end program check_misc
