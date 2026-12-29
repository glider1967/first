module misc
  implicit none
  private

  public :: sample_fy, dct_kernel
contains
function sample_fy(k, r)
  implicit none
  integer, intent(in)  :: k, r
  integer, allocatable :: pool(:)
  integer :: sample_fy(r)
  integer :: i, j, tmp
  real :: u

  allocate(pool(0:k))
  pool = [(i, i = 0, k)]
  do i = 0, r - 1
     call random_number(u)
     j = i + int(u * (k + 1 - i))      ! i..k から一様に選ぶ
     tmp = pool(i); pool(i) = pool(j); pool(j) = tmp
  end do
  sample_fy = pool(0:r-1)
end function

! Unnormalized DCT-IV submatrix. n is the size of the full transform.
function dct_kernel(j, k, n) result(a)
  use stdlib_kinds, only: dp
  use stdlib_constants, only: pi_dp
  integer, intent(in) :: j(:), k(:), n
  real(dp), allocatable :: a(:, :)
  real(dp) :: row_phase(size(j))
  integer :: col

  if (n <= 0) error stop "dct_kernel: n must be positive"
  if (any(j < 1 .or. j > n) .or. any(k < 1 .or. k > n)) error stop "dct_kernel: indices must be in 1:n"

  allocate(a(size(j), size(k)))
  row_phase = (pi_dp / real(n, dp)) * (real(j, dp) - 0.5_dp)
  do col = 1, size(k)
    a(:, col) = cos(row_phase * (real(k(col), dp) - 0.5_dp))
  end do
end function dct_kernel
end module misc