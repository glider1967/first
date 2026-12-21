module test_interpolative_decomp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use interpolative_decomp_mod, only: interpolative_decomp, id_output, row, col
   use stdlib_kinds, only: dp
   use testdrive, only: check, error_type, new_unittest, unittest_type
   implicit none
   private
   public :: collect_interpolative_decomp

   integer, parameter :: x(*) = [1, 2, 3, 4, 5, 6, 7, 8]
   integer, parameter :: k(*) = [2, 4, 6, 8, 10]
   real(dp), parameter :: noise_amplitude = 1.0e-2_dp
   real(dp), parameter :: tol = 1.0e-3_dp
   real(dp), parameter :: reconstruction_tol = 20 * noise_amplitude
   real(dp) :: noise(size(x), size(k))
   integer, allocatable :: sampled_rows(:)
   integer, allocatable :: sampled_columns(:)

contains

   subroutine collect_interpolative_decomp(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)
      integer :: seed_size
      integer, allocatable :: seed(:)

      ! Reuse one seeded noise field for kernel calls on the full grid and its subsets.
      call random_seed(size=seed_size)
      allocate(seed(seed_size), source=2026)
      call random_seed(put=seed)
      call random_number(noise)
      noise = noise_amplitude * (2.0_dp * noise - 1.0_dp)

      testsuite = [new_unittest("adaptive rank and reconstruction", test_adaptive), &
                   new_unittest("sampled rows and reconstruction", test_sampled), &
                   new_unittest("mock-Chebyshev rows for column ID", test_mock_column), &
                   new_unittest("mock-Chebyshev columns for row ID", test_mock_row), &
                   new_unittest("mock-Chebyshev sample count boundaries", test_mock_counts), &
                   new_unittest("no redundant columns", test_no_redundant), &
                   new_unittest("empty row input", test_empty), &
                   new_unittest("empty column input", test_empty_columns), &
                   new_unittest("requested rank zero", test_zero_rank), &
                   new_unittest("reuse output with adaptive rank zero", test_reuse_output), &
                   new_unittest("kernel returns zero rows", test_no_kernel_rows), &
                   new_unittest("row ID adaptive rank and reconstruction", test_row_adaptive), &
                   new_unittest("row ID sampled columns and reconstruction", test_row_sampled), &
                   new_unittest("row ID with no redundant rows", test_row_no_redundant), &
                   new_unittest("row ID with empty input", test_row_empty)]
   end subroutine collect_interpolative_decomp

   subroutine test_adaptive(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      ! The unperturbed kernel has rank two; tol should reject the noise.
      call interpolative_decomp(kernel, x, k, 4, tol, output)
      call check_interpolation(error, k, output)
   end subroutine test_adaptive

   subroutine test_sampled(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output
      integer :: i

      if (allocated(sampled_rows)) deallocate(sampled_rows)
      ! A tolerance of one would reject the first pivot in adaptive mode.
      call interpolative_decomp(sampling_kernel, x, k, 2, 1.0_dp, output, ax=col, over_smpl=1.5_dp, &
                                adaptive_rank=.false.)
      call check(error, allocated(sampled_rows), "The sampled kernel was not called")
      if (allocated(error)) return
      call print_matrix("A_sampled", kernel(sampled_rows, k))
      call check(error, size(sampled_rows) == 3, "Expected three sampled rows")
      if (allocated(error)) return
      call check(error, all([(any(x == sampled_rows(i)), i=1,3)]), "Sampled rows must come from x")
      if (allocated(error)) return
      call check(error, all(sampled_rows(:2) < sampled_rows(2:)), "Sampled rows must be sorted and distinct")
      if (allocated(error)) return
      call check_interpolation(error, k, output)
   end subroutine test_sampled

   subroutine test_mock_column(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      ! Mock-Chebyshev sampling uses rank, regardless of over_smpl.
      call interpolative_decomp(sampling_kernel, x, k, 4, tol, output, ax=col, over_smpl=2.0_dp, mock_chebyshev=.true.)
      call check_mock_grid(error, x([1, 3, 6, 8]), k)
      if (allocated(error)) return
      call check_interpolation(error, k, output)
   end subroutine test_mock_column

   subroutine test_mock_row(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(sampling_kernel, x, k, 4, tol, output, ax=row, mock_chebyshev=.true.)
      call check_mock_grid(error, x, k([1, 2, 4, 5]))
      if (allocated(error)) return
      call check_row_interpolation(error, x, output)
   end subroutine test_mock_row

   subroutine test_mock_counts(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(sampling_kernel, x, k, 1, tol, output, mock_chebyshev=.true.)
      call check_mock_grid(error, x(4:4), k)
      if (allocated(error)) return

      call interpolative_decomp(sampling_kernel, x, k, 2, tol, output, mock_chebyshev=.true.)
      call check_mock_grid(error, x([1, size(x)]), k)
      if (allocated(error)) return

      ! At this density, rounding the Lobatto nodes alone duplicates both endpoints.
      call interpolative_decomp(sampling_kernel, x, k, 7, tol, output, mock_chebyshev=.true.)
      call check(error, size(sampled_rows) == 7, "Expected seven samples despite rounded collisions")
      if (allocated(error)) return
      call check(error, sampled_rows(1) == x(1) .and. sampled_rows(7) == x(size(x)) .and. &
                        all(sampled_rows(:6) < sampled_rows(2:)), "Samples must be distinct and retain both endpoints")
      if (allocated(error)) return
      call print_matrix("A_sampled", kernel(sampled_rows, sampled_columns))

      call interpolative_decomp(sampling_kernel, x, k, size(x) + 1, tol, output, mock_chebyshev=.true.)
      call check_mock_grid(error, x, k)
   end subroutine test_mock_counts

   subroutine check_mock_grid(error, expected_rows, expected_columns)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: expected_rows(:), expected_columns(:)

      call check(error, allocated(sampled_rows) .and. allocated(sampled_columns), "The sampled kernel was not called")
      if (allocated(error)) return
      call check(error, size(sampled_rows) == size(expected_rows) .and. size(sampled_columns) == size(expected_columns), &
                 "Unexpected mock-Chebyshev grid shape")
      if (allocated(error)) return
      call check(error, all(sampled_rows == expected_rows) .and. all(sampled_columns == expected_columns), &
                 "Unexpected mock-Chebyshev grid indices")
      if (allocated(error)) return
      call print_matrix("A_sampled", kernel(sampled_rows, sampled_columns))
   end subroutine check_mock_grid

   subroutine test_no_redundant(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel, x, k(:2), 4, tol, output)
      call check_interpolation(error, k(:2), output)
   end subroutine test_no_redundant

   subroutine test_empty(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel, x(:0), k, 2, tol, output)
      call print_matrix("A", kernel(x(:0), k))
      call check_zero_rank(error, col, size(k), output)
   end subroutine test_empty

   subroutine test_empty_columns(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel, x, k(:0), 2, tol, output)
      call check_zero_rank(error, col, 0, output)
   end subroutine test_empty_columns

   subroutine test_zero_rank(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call print_matrix("A", kernel(x, k))
      call interpolative_decomp(kernel, x, k, 0, tol, output, ax=col)
      call check_zero_rank(error, col, size(k), output)
      if (allocated(error)) return

      call interpolative_decomp(kernel, x, k, 0, tol, output, ax=row)
      call check_zero_rank(error, row, size(x), output)
   end subroutine test_zero_rank

   subroutine test_reuse_output(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel, x, k, 4, tol, output, ax=row)
      call check_row_interpolation(error, x, output)
      if (allocated(error)) return

      ! QR runs for positive requested rank, but a tolerance of one rejects every skeleton.
      call interpolative_decomp(kernel, x, k, 4, 1.0_dp, output, ax=row)
      call check_output_sizes(error, output, nsk=0, nrd=size(x))
      if (allocated(error)) return
      call check(error, all(shape(output%T) == [0, size(x)]), "Unexpected T shape after adaptive rank reduction")
      if (allocated(error)) return
      call check_partition(error, size(x), output%idx, output%rd)
      if (allocated(error)) return

      call interpolative_decomp(kernel, x, k, 0, tol, output, ax=row)
      call check_zero_rank(error, row, size(x), output)
   end subroutine test_reuse_output

   subroutine test_no_kernel_rows(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel_no_rows, x, k, 2, tol, output)
      call print_matrix("A_sampled", kernel_no_rows(x, k))
      call check_zero_rank(error, col, size(k), output)
   end subroutine test_no_kernel_rows

   subroutine test_row_adaptive(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      ! Row indices must refer to the caller's ordering of x.
      call interpolative_decomp(kernel, x(size(x):1:-1), k, 4, tol, output, ax=row)
      call check_row_interpolation(error, x(size(x):1:-1), output)
   end subroutine test_row_adaptive

   subroutine test_row_sampled(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output
      integer :: j

      if (allocated(sampled_rows)) deallocate(sampled_rows)
      if (allocated(sampled_columns)) deallocate(sampled_columns)
      call interpolative_decomp(sampling_kernel, x, k, 2, 1.0_dp, output, ax=row, over_smpl=1.5_dp, &
                                adaptive_rank=.false.)
      call check(error, allocated(sampled_rows) .and. allocated(sampled_columns), "The sampled kernel was not called")
      if (allocated(error)) return
      call check(error, size(sampled_rows) == size(x) .and. size(sampled_columns) == 3, &
                 "Row ID must use all rows and sample three columns")
      if (allocated(error)) return
      call check(error, all(sampled_rows == x), "Row ID must preserve the order of x")
      if (allocated(error)) return
      call check(error, all([(any(k == sampled_columns(j)), j=1,3)]), "Sampled columns must come from k")
      if (allocated(error)) return
      call check(error, all(sampled_columns(:2) < sampled_columns(2:)), "Sampled columns must be sorted and distinct")
      if (allocated(error)) return
      call print_matrix("A_sampled", kernel(sampled_rows, sampled_columns))
      call check_row_interpolation(error, x, output)
   end subroutine test_row_sampled

   subroutine test_row_no_redundant(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel, x(:2), k, 4, tol, output, ax=row)
      call check_row_interpolation(error, x(:2), output)
   end subroutine test_row_no_redundant

   subroutine test_row_empty(error)
      type(error_type), allocatable, intent(out) :: error
      type(id_output) :: output

      call interpolative_decomp(kernel, x, k(:0), 2, tol, output, ax=row)
      call print_matrix("A", kernel(x, k(:0)))
      call check_zero_rank(error, row, size(x), output)
      if (allocated(error)) return

      call interpolative_decomp(kernel, x(:0), k, 2, tol, output, ax=row)
      call print_matrix("A", kernel(x(:0), k))
      call check_zero_rank(error, row, 0, output)
   end subroutine test_row_empty

   subroutine check_output_sizes(error, output, nsk, nrd)
      type(error_type), allocatable, intent(out) :: error
      type(id_output), intent(in) :: output
      integer, intent(in) :: nsk, nrd

      call check(error, allocated(output%T) .and. allocated(output%idx) .and. &
                        allocated(output%sk) .and. allocated(output%rd), "All output components must be allocated")
      if (allocated(error)) return
      call check(error, size(output%idx) == nsk .and. size(output%sk) == nsk .and. size(output%rd) == nrd, &
                 "Unexpected skeleton or redundant array size")
   end subroutine check_output_sizes

   subroutine check_zero_rank(error, ax, n, output)
      type(error_type), allocatable, intent(out) :: error
      integer(kind(row)), intent(in) :: ax
      integer, intent(in) :: n
      type(id_output), intent(in) :: output
      integer :: j, expected_shape(2)

      call check_output_sizes(error, output, nsk=0, nrd=n)
      if (allocated(error)) return
      call print_matrix("T", output%T)
      expected_shape = merge([n, 0], [0, n], ax == row)
      call check(error, all(shape(output%T) == expected_shape), "Unexpected T shape when QR is skipped")
      if (allocated(error)) return
      call check(error, all(output%rd == [(j, j=1,n)]), "Without QR, rd must list all entries in input order")
   end subroutine check_zero_rank

   subroutine check_interpolation(error, columns, output)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: columns(:)
      type(id_output), intent(in) :: output
      integer, parameter :: nsk = 2
      integer :: nrd
      real(dp), allocatable :: a(:,:), reconstructed(:,:), reference(:,:)

      a = kernel(x, columns)
      call print_matrix("A", a)
      nrd = size(columns) - nsk
      call check_output_sizes(error, output, nsk, nrd)
      if (allocated(error)) return
      call print_matrix("T", output%T)
      call check(error, all(shape(output%T) == [nsk, nrd]), "Unexpected interpolation matrix shape")
      if (allocated(error)) return
      call check_partition(error, size(columns), output%idx, output%rd)
      if (allocated(error)) return
      call check(error, all(output%sk == columns(output%idx)), "Skeleton labels must match the pivot indices")
      if (allocated(error)) return

      reconstructed = matmul(a(:,output%idx), output%T)
      reference = a(:,output%rd)
      call print_matrix("A(:,idx) * T", reconstructed)
      call print_matrix("A(:,rd)", reference)
      ! Interpolation can amplify the noise, especially outside the sampled rows.
      call check(error, all(abs(reconstructed - reference) < reconstruction_tol), &
                 "A(:,idx) * T must approximate A(:,rd) within the noise tolerance")
   end subroutine check_interpolation

   subroutine check_row_interpolation(error, points, output)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: points(:)
      type(id_output), intent(in) :: output
      integer, parameter :: nsk = 2
      integer :: nrd
      real(dp), allocatable :: a(:,:), T_row(:,:), reconstructed(:,:), reference(:,:)

      a = kernel(points, k)
      call print_matrix("A", a)
      nrd = size(points) - nsk
      call check_output_sizes(error, output, nsk, nrd)
      if (allocated(error)) return
      call print_matrix("T", output%T)
      call check(error, all(shape(output%T) == [nsk, nrd]), "Expected untransposed row interpolation matrix shape")
      if (allocated(error)) return
      call check_partition(error, size(points), output%idx, output%rd)
      if (allocated(error)) return
      call check(error, all(output%sk == points(output%idx)), "Skeleton labels must match x at the pivot indices")
      if (allocated(error)) return

      ! The routine returns the QR coefficients; the row operator multiplies from the left.
      T_row = transpose(output%T)
      reconstructed = matmul(T_row, a(output%idx,:))
      reference = a(output%rd,:)
      call print_matrix("T_row", T_row)
      call print_matrix("T_row * A(idx,:)", reconstructed)
      call print_matrix("A(rd,:)", reference)
      call check(error, all(abs(reconstructed - reference) < reconstruction_tol), &
                 "T_row * A(idx,:) must approximate A(rd,:) within the noise tolerance")
   end subroutine check_row_interpolation

   subroutine check_partition(error, n, idx, rd)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in) :: n, idx(:), rd(:)
      integer :: j

      do j = 1, n
         call check(error, count(idx == j) + count(rd == j) == 1, "Pivots must partition the selected axis")
         if (allocated(error)) return
      end do
   end subroutine check_partition

   subroutine print_matrix(label, matrix)
      character(len=*), intent(in) :: label
      real(dp), intent(in) :: matrix(:,:)
      integer :: i

      write(error_unit, '(4x,a," (",i0," x ",i0,")")') label, shape(matrix)
      if (size(matrix) == 0) return
      do i = 1, size(matrix, 1)
         write(error_unit, '(6x,*(g13.6,1x))') matrix(i,:)
      end do
   end subroutine print_matrix

   function kernel(xx, kk) result(a)
      integer, intent(in) :: xx(:)
      integer, intent(in) :: kk(:)
      real(dp), allocatable :: a(:,:)
      integer :: i, j, column, rows(size(xx))

      do i = 1, size(xx)
         rows(i) = findloc(x, xx(i), dim=1)
      end do
      if (any(rows == 0)) error stop "test kernel: row outside the fixture grid"
      allocate(a(size(xx), size(kk)))
      do j = 1, size(kk)
         column = findloc(k, kk(j), dim=1)
         if (column == 0) error stop "test kernel: column outside the fixture grid"
         a(:,j) = real(kk(j), dp) * (xx + real(kk(j), dp)) + noise(rows, column)
      end do
   end function kernel

   function kernel_no_rows(xx, kk) result(a)
      integer, intent(in) :: xx(:), kk(:)
      real(dp), allocatable :: a(:,:)

      allocate(a(0, size(kk)))
   end function kernel_no_rows

   function sampling_kernel(xx, kk) result(a)
      integer, intent(in) :: xx(:)
      integer, intent(in) :: kk(:)
      real(dp), allocatable :: a(:,:)

      sampled_rows = xx
      sampled_columns = kk
      a = kernel(xx, kk)
   end function sampling_kernel
end module test_interpolative_decomp

program check_interpolative_decomp
   use, intrinsic :: iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite
   use test_interpolative_decomp, only: collect_interpolative_decomp
   implicit none
   integer :: stat

   stat = 0
   call run_testsuite(collect_interpolative_decomp, error_unit, stat)
   if (stat /= 0) error stop 1
end program check_interpolative_decomp
