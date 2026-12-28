module idbf
    use idbf_sparse_mod, only: merge_s, merge_uv
    use stdlib_kinds, only: dp
    implicit none
    private
    type :: idx_vec
        integer, allocatable :: vals(:)
    end type idx_vec

    type lrcs_data
        real(dp), allocatable :: ri(:), rsk(:), rrd(:), rT(:, :)
        real(dp), allocatable :: ci(:), csk(:), crd(:), cT(:, :)
    end type

    type mscs_data
        type(lrcs_data), allocatable :: lrcs(:, :)
    end type

    type internal_data
        type(mscs_data), allocatable :: data(:)
    end type

    type, public :: idbf_output
        integer :: ll
        real(dp), allocatable :: U(:, :, :), V(:, :, :)
        real(dp), allocatable :: S(:, :)
    end type

    public :: idbf_run
contains

    subroutine idbf_run(fun, tsize, lbsize, rank, tol, output)
        use interpolative_decomp_mod, only: interpolative_decomp, id_output, row, col
        interface
            function fun(xx, kk)
                import :: dp
                implicit none
                integer, intent(in) :: xx(:)
                integer, intent(in) :: kk(:)
                real(dp), allocatable :: fun(:,:)
            end function fun
        end interface
        integer, intent(in) :: tsize, lbsize
        integer, intent(in) :: rank
        real(dp), intent(in) :: tol
        type(idbf_output), intent(out) :: output
        
        integer :: ll, nb, np, b, b2, p, b1, i, l, nbp
        type(idx_vec), allocatable :: ridx(:, :), cidx(:, :)
        integer, allocatable :: ci(:), ri(:)
        type(id_output) :: id_out
        type(internal_data) :: internal

        ll = floor((log(real(tsize)) - log(real(lbsize)))*0.5_dp/log(2.0_dp))
        
        allocate(internal%data(ll))
        
        nb = tsize / lbsize
        np = 1

        allocate(ridx(nb, 1), cidx(nb, 1))
        do b = 1, nb
            ridx(b, 1)%vals = [((b-1)*lbsize + i, i = 1, lbsize)]
            cidx(b, 1)%vals = [((b-1)*lbsize + i, i = 1, lbsize)]
        end do
        
        do l = 1, ll
            call merge_blocks(ridx, nb, np)
            call merge_blocks(cidx, nb, np)
            nb = nb / 2
            np = np * 2
            
            nbp = nb / np
            
            ! row compression by row ID
            do p = 1, np
                do b1 = 1, np
                    ci = [(cidx((p-1)*nbp + i, b1)%vals, i = 1, nbp)]
                    allocate(internal%data(l)%lrcs(nb, np))
                    do b2 = 1, nbp
                        b = (b1-1)*nbp + b2
                        ri = ridx(b, p)%vals
                        call interpolative_decomp(fun, ri, ci, rank, tol, id_out, ax=row)
                        internal%data(l)%lrcs(b, p)%ri = ri
                        internal%data(l)%lrcs(b, p)%rsk = id_out%idx
                        internal%data(l)%lrcs(b, p)%rrd = id_out%rd
                        internal%data(l)%lrcs(b, p)%rT = id_out%T
                        ridx(b, p)%vals = ri(id_out%idx)
                    end do
                end do
            end do
            
            ! column compression by column ID
            do p = 1, np
                do b1 = 1, np
                    ri = [(ridx((p-1)*nbp + i, b1)%vals, i = 1, nbp)]
                    allocate(internal%data(l)%lrcs(nb, np))
                    do b2 = 1, nbp
                        b = (b1-1)*nbp + b2
                        ci = cidx(b, p)%vals
                        call interpolative_decomp(fun, ri, ci, rank, tol, id_out, ax=col)
                        internal%data(l)%lrcs(b, p)%ci = ci
                        internal%data(l)%lrcs(b, p)%csk = id_out%idx
                        internal%data(l)%lrcs(b, p)%crd = id_out%rd
                        internal%data(l)%lrcs(b, p)%cT = id_out%T
                        cidx(b, p)%vals = ci(id_out%idx)
                    end do
                end do
            end do
        end do
    end subroutine

    subroutine merge_blocks(blocks, nb, np)
        integer, intent(in) :: nb, np
        type(idx_vec), intent(inout) :: blocks(nb, np)
        type(idx_vec) :: new_blocks(nb/2, 2*np)
        integer :: b, p

        if (mod(nb, 2) /= 0) error stop "merge_blocks: row count must be even"

        do p = 1, np
            do b = 1, nb/2
                new_blocks(b, 2*p-1)%vals = [blocks(2*b-1, p)%vals, &
                                             blocks(2*b,   p)%vals]
                new_blocks(b, 2*p) = new_blocks(b, 2*p-1)
            end do
        end do
        blocks = new_blocks
    end subroutine merge_blocks
end module idbf