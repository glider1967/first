module id_rand_mod
    implicit none
    private

    enum, bind(c)
        enumerator :: row = 1, col = 2
    end enum
    public :: id_rand, row, col

contains

subroutine id_rand(fun, x, k, rank, tol, ax, over_smpl, adaptive_rank, T, idx, sk, rd)
    use misc, only: sample_fy
    use stdlib_kinds, only: dp
    use stdlib_sorting, only: sort
    use stdlib_linalg, only: diag, qr
    use stdlib_linalg_constants, only: ilp
    use stdlib_linalg_lapack, only: trtrs
    use stdlib_optval, only: optval
    implicit none
    interface
        function fun(xx, kk)
            import :: dp
            implicit none
            integer, intent(in) :: xx(:)
            integer, intent(in) :: kk(:)
            real(dp), allocatable :: fun(:,:)
        end function fun
    end interface
    integer, intent(in) :: x(:)
    integer, intent(in) :: k(:)
    integer, intent(in) :: rank
    real(dp), intent(in) :: tol
    ! Axis to interpolate: col (default) or row.
    integer(kind(row)), intent(in), optional :: ax
    real(dp), intent(in), optional :: over_smpl
    ! Reduce the requested rank based on tol by default.
    logical, intent(in), optional :: adaptive_rank

    ! idx and rd index the selected axis. sk holds the corresponding x or k labels.
    integer, intent(out) :: sk(:), rd(:), idx(:)
    ! T normally has shape (number of skeletons, number of redundant entries).
    ! For a row ID that returns before evaluating fun, T has shape (size(x), 0).
    ! Column ID: A(:,rd) ~= A(:,idx)*T. Row ID: transpose(A(rd,:)) ~= transpose(A(idx,:))*T.
    real(dp), allocatable, intent(out) :: T(:,:)

    integer :: selected_rank, axis_size
    logical :: by_row
    real(dp), allocatable :: r(:,:)
    integer(ilp), allocatable :: pivots(:)

    select case (optval(ax, col))
    case (row)
        by_row = .true.
        axis_size = size(x)
    case (col)
        by_row = .false.
        axis_size = size(k)
    case default
        error stop "id_rand: ax must be row or col"
    end select

    idx = 0
    sk = 0
    rd = 0

    block
        integer :: m, n, thin_dim, i
        real(dp), allocatable :: a_sub(:,:), q(:,:)

        block
            integer :: sample_limit, nsample

            ! Sample the axis opposite to the one being interpolated.
            sample_limit = merge(size(k), size(x), by_row)
            nsample = min(sample_limit, int(rank * optval(over_smpl, 5.0_dp)))
            if (axis_size == 0 .or. nsample <= 0) then
                if (size(rd) < axis_size) error stop "id_rand: output array too small"
                if (by_row) then
                    allocate(T(axis_size, 0))
                else
                    allocate(T(0, axis_size))
                end if
                rd(:axis_size) = [(i, i=1, axis_size)]
                return
            end if

            if (nsample < sample_limit) then
                block
                    integer, allocatable :: sample_indices(:)

                    ! sample_fy samples from 0 through its first argument.
                    sample_indices = sample_fy(sample_limit - 1, nsample) + 1
                    call sort(sample_indices)
                    if (by_row) then
                        a_sub = transpose(fun(x, k(sample_indices)))
                    else
                        a_sub = fun(x(sample_indices), k)
                    end if
                end block
            else if (by_row) then
                a_sub = transpose(fun(x, [k]))
            else
                a_sub = fun([x], k)
            end if
            m = size(a_sub, 1)
            n = size(a_sub, 2)
            if (by_row .and. (m /= nsample .or. n /= axis_size)) &
                error stop "id_rand: row ID requires fun to return one row per x and one column per sampled k"
            if (n /= axis_size) error stop "id_rand: fun must return one column per entry of k"
        end block

        thin_dim = min(m, n)
        if (thin_dim == 0) then
            ! Only column ID can reach here: fun may return zero rows.
            if (size(rd) < n) error stop "id_rand: output array too small"
            rd(:n) = [(i, i=1, n)]
            allocate(T(0, n))
            return
        end if

        allocate(q(m, thin_dim), r(thin_dim, n), pivots(n))
        call qr(a_sub, q, r, pivots=pivots)
    end block

    block
        integer :: i

        selected_rank = max(0, min(rank, size(r, 1)))
        if (optval(adaptive_rank, .true.)) then
            do i = 1, selected_rank
                if (abs(r(i,i)) <= max(tol, 0.0_dp)*abs(r(1,1))) exit
            end do
            selected_rank = i - 1
        end if
    end block

    block
        integer :: nrhs

        nrhs = size(r, 2) - selected_rank
        if (size(idx) < selected_rank .or. size(sk) < selected_rank .or. size(rd) < nrhs) then
            error stop "id_rand: output array too small"
        end if

        if (selected_rank > 0 .and. nrhs > 0) then
            block
                integer(ilp) :: info, ld

                ! Solve R11 * T = R12 in place in the trailing columns of R.
                ld = size(r, 1, kind=ilp)
                call trtrs('U', 'N', 'N', int(selected_rank, ilp), int(nrhs, ilp), &
                           r(:, :selected_rank), ld, r(:, selected_rank+1:), ld, info)
                if (info /= 0_ilp) error stop "id_rand: triangular solve failed"
            end block
        end if
        idx(:selected_rank) = pivots(:selected_rank)
        rd(:nrhs) = pivots(selected_rank+1:)
        T = r(:selected_rank, selected_rank+1:)
        if (by_row) then
            sk(:selected_rank) = x(idx(:selected_rank))
        else
            sk(:selected_rank) = k(idx(:selected_rank))
        end if
    end block

end subroutine id_rand

end module id_rand_mod