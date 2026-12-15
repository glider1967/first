subroutine id_rand(fun, x, k, rank, tol, ax, over_smpl, opt, T, idx, sk, rd)
    use misc, only: sample_fy
    use stdlib_sorting, only: sort
    implicit none
    interface
        function fun(x, k)
            implicit none
            real(kind=8), intent(in) :: x(:)
            real(kind=8), intent(in) :: k(:)
            real(kind=8), allocatable :: fun(:)
        end function fun
    end interface
    real(kind=8), intent(in) :: x(:)
    real(kind=8), intent(in) :: k(:)
    integer, intent(in) :: rank
    real(kind=8), intent(in) :: tol
    integer, intent(in), optional :: ax
    real(kind=8), intent(in), optional :: over_smpl
    integer, intent(in), optional :: opt
    
    integer, intent(out) :: sk(:), rd(:), idx(:)
    real(kind=8), intent(out) :: T(:)

    integer :: ax_
    real(kind=8) :: over_smpl_
    integer :: opt_
    integer :: xlen, klen, rr
    real(kind=8), allocatable :: px(:)
    integer, allocatable :: aux(:)

    ax_ = 1
    if (present(ax)) ax_ = ax

    over_smpl_ = 5.0d0
    if (present(over_smpl)) over_smpl_ = over_smpl


    opt_ = 1
    if (present(opt)) opt_ = opt

    rr = int(rank * over_smpl_)
    xlen = size(x)
    klen = size(k)

    if (xlen == 0 .or. klen == 0) then
        return
    end if
    
    if (rr < xlen) then
        aux = sample_fy(xlen, rr)
        call sort(aux)
        px = x(aux)
    else
        px = x
    end if

end subroutine id_rand