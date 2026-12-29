program check_idbf
   use, intrinsic :: iso_fortran_env, only: error_unit
   use idbf, only: idbf_run, idbf_output
   use misc, only: dct_kernel
   use stdlib_kinds, only: dp
   use stdlib_linalg, only: eye
   use stdlib_sparse, only: COO_dp_type
   use testdrive, only: check, error_type, new_unittest, run_testsuite, unittest_type
   implicit none
   integer, parameter :: n = 64
   integer :: stat

   stat = 0
   call run_testsuite(collect_idbf, error_unit, stat)
   if (stat /= 0) error stop 1

contains

   subroutine collect_idbf(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [new_unittest("full-rank DCT-IV reconstruction through three IDBF levels", test_full_rank), &
                   new_unittest("compressed DCT-IV reconstruction", test_compressed), &
                   new_unittest("DCT-IV with no butterfly levels", test_no_levels)]
   end subroutine collect_idbf

   subroutine test_full_rank(error)
      type(error_type), allocatable, intent(out) :: error

      call check_reconstruction(error, leaf_size=1, max_rank=n, levels=3, id_tol=0.0_dp, expected_error=1.0e-12_dp)
   end subroutine test_full_rank

   subroutine test_compressed(error)
      type(error_type), allocatable, intent(out) :: error

      call check_reconstruction(error, leaf_size=4, max_rank=7, levels=2, id_tol=1.0e-8_dp, expected_error=5.0e-2_dp)
   end subroutine test_compressed

   subroutine test_no_levels(error)
      type(error_type), allocatable, intent(out) :: error

      call check_reconstruction(error, leaf_size=n, max_rank=7, levels=0, id_tol=1.0e-8_dp, expected_error=1.0e-12_dp)
   end subroutine test_no_levels

   subroutine check_reconstruction(error, leaf_size, max_rank, levels, id_tol, expected_error)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: leaf_size, max_rank, levels
      real(dp), intent(in) :: id_tol, expected_error
      type(idbf_output) :: factors
      integer :: grid(n), i
      real(dp), allocatable :: approx(:, :), exact(:, :)

      call idbf_run(kernel, n, leaf_size, max_rank, id_tol, factors)
      call check(error, size(factors%U) == levels .and. size(factors%V) == levels, "Unexpected level count")
      if (allocated(error)) return

      approx = eye(n, mold=0.0_dp)
      do i = 1, levels
         approx = multiply(factors%V(i), approx)
      end do
      approx = multiply(factors%S, approx)
      do i = levels, 1, -1
         approx = multiply(factors%U(i), approx)
      end do

      grid = [(i, i=1,n)]
      exact = kernel(grid, grid)
      call check(error, all(shape(approx) == shape(exact)), "Unexpected reconstructed shape")
      if (allocated(error)) return
      call check(error, norm2(approx - exact) / norm2(exact) <= expected_error, "DCT-IV reconstruction error too large")
   end subroutine check_reconstruction

   function multiply(factor, a) result(product)
      type(COO_dp_type), intent(in) :: factor
      real(dp), intent(in) :: a(:, :)
      real(dp), allocatable :: product(:, :)
      integer :: i, row, col

      if (factor%ncols /= size(a, 1)) error stop "IDBF factor shape mismatch"
      allocate(product(factor%nrows, size(a, 2)), source=0.0_dp)
      do i = 1, factor%nnz
         row = factor%index(1, i)
         col = factor%index(2, i)
         product(row, :) = product(row, :) + factor%data(i) * a(col, :)
      end do
   end function multiply

   function kernel(rows, cols) result(a)
      integer, intent(in) :: rows(:), cols(:)
      real(dp), allocatable :: a(:, :)

      a = dct_kernel(rows, cols, n)
   end function kernel
end program check_idbf
