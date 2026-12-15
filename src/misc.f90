module misc
  implicit none
  private

  public :: sample_fy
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
end module misc