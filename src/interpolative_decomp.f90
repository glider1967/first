module interpolative_decomp_mod
    implicit none
    private

    enum, bind(c)
        enumerator :: row = 1, col = 2
    end enum
    public :: interpolative_decomp, row, col

contains

subroutine interpolative_decomp(fun, x, k, rank, tol, T, idx, sk, rd, ax, over_smpl, adaptive_rank, mock_chebyshev)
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
    ! Oversampling factor for random sampling only.
    real(dp), intent(in), optional :: over_smpl
    ! Reduce the requested rank based on tol by default.
    logical, intent(in), optional :: adaptive_rank
    ! If true, sample the opposite axis near Chebyshev–Lobatto nodes in index space.
    ! The input order defines the grid; x and k values are labels. Default: random sampling.
    logical, intent(in), optional :: mock_chebyshev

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
        error stop "interpolative_decomp: ax must be row or col"
    end select

    idx = 0
    sk = 0
    rd = 0

    block
        integer :: m, n, thin_dim, i
        real(dp), allocatable :: a_sub(:,:), q(:,:)

        block
            integer :: len, nsample
            logical :: use_mock_chebyshev

            ! Sample the axis opposite to the one being interpolated.
            len = merge(size(k), size(x), by_row)
            use_mock_chebyshev = optval(mock_chebyshev, .false.)
            if (use_mock_chebyshev) then
                nsample = min(len, rank)
            else
                nsample = min(len, int(rank * optval(over_smpl, 5.0_dp)))
            end if
            if (axis_size == 0 .or. nsample <= 0) then
                if (size(rd) < axis_size) error stop "interpolative_decomp: output array too small"
                if (by_row) then
                    allocate(T(axis_size, 0))
                else
                    allocate(T(0, axis_size))
                end if
                rd(:axis_size) = [(i, i=1, axis_size)]
                return
            end if

            if (nsample < len) then
                block
                    integer, allocatable :: sample_indices(:)

                    if (use_mock_chebyshev) then
                        sample_indices = mock_chebyshev_indices(len, nsample)
                    else
                        ! sample_fy samples from 0 through its first argument.
                        sample_indices = sample_fy(len - 1, nsample) + 1
                        call sort(sample_indices)
                    end if
                    if (by_row) then
                        a_sub = transpose(fun(x, k(sample_indices)))
                    else
                        a_sub = fun(x(sample_indices), k)
                    end if
                end block
            else if (by_row) then
                a_sub = transpose(fun(x, k))
            else
                a_sub = fun(x, k)
            end if
            m = size(a_sub, 1)
            n = size(a_sub, 2)
            if (by_row .and. (m /= nsample .or. n /= axis_size)) &
                error stop "interpolative_decomp: row ID requires fun to return one row per x and one column per sampled k"
            if (n /= axis_size) error stop "interpolative_decomp: fun must return one column per entry of k"
        end block

        thin_dim = min(m, n)
        if (thin_dim == 0) then
            ! Only column ID can reach here: fun may return zero rows.
            if (size(rd) < n) error stop "interpolative_decomp: output array too small"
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
            error stop "interpolative_decomp: output array too small"
        end if

        if (selected_rank > 0 .and. nrhs > 0) then
            block
                integer(ilp) :: info, ld

                ! Solve R11 * T = R12 in place in the trailing columns of R.
                ld = size(r, 1, kind=ilp)
                call trtrs('U', 'N', 'N', int(selected_rank, ilp), int(nrhs, ilp), &
                           r(:, :selected_rank), ld, r(:, selected_rank+1:), ld, info)
                if (info /= 0_ilp) error stop "interpolative_decomp: triangular solve failed"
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

end subroutine interpolative_decomp

! Select ordered, distinct grid indices near the Chebyshev–Lobatto nodes.
pure function mock_chebyshev_indices(grid_size, nsample) result(indices)
    use stdlib_kinds, only: dp
    integer, intent(in) :: grid_size, nsample ! 1 <= nsample <= grid_size
    integer :: indices(nsample)
    real(dp), parameter :: pi = acos(-1.0_dp)
    real(dp) :: node
    integer :: j, nearest

    if (nsample == 1) then
        indices(1) = 1 + (grid_size - 1) / 2
        return
    end if

    indices(1) = 1
    indices(nsample) = grid_size
    do j = 2, nsample - 1
        node = 0.5_dp * (1.0_dp - cos(pi * real(j - 1, dp) / real(nsample - 1, dp)))
        nearest = 1 + nint(real(grid_size - 1, dp) * node)
        ! Skip used indices and reserve enough points for the remaining nodes.
        indices(j) = max(indices(j - 1) + 1, min(nearest, grid_size - (nsample - j)))
    end do
end function mock_chebyshev_indices

end module interpolative_decomp_mod