module idbf
    use idbf_block_data, only: mscs_data
    use stdlib_kinds, only: dp
    use stdlib_sparse, only: COO_dp_type
    implicit none
    private
    type :: idx_vec
        integer, allocatable :: vals(:)
    end type idx_vec

    type internal_data
        type(mscs_data), allocatable :: data(:)
    end type

    type, public :: idbf_output
        type(COO_dp_type), allocatable :: U(:), V(:)
        type(COO_dp_type), allocatable :: S
    end type

    abstract interface
        function kernel(xx, kk) result(values)
            import :: dp
            implicit none
            integer, intent(in) :: xx(:), kk(:)
            real(dp), allocatable :: values(:, :)
        end function kernel
    end interface

    public :: idbf_run, mscs_data
contains

    subroutine idbf_run(fun, tsize, lbsize, rank, tol, output)
        use interpolative_decomp_mod, only: interpolative_decomp, id_output, row, col
        use stdlib_sparse, only: dense2coo
        procedure(kernel) :: fun
        integer, intent(in) :: tsize, lbsize
        integer, intent(in) :: rank
        real(dp), intent(in) :: tol
        type(idbf_output), intent(out) :: output

        integer :: ll, nb, np, b, b2, p, b1, i, l, nbp, remaining
        type(idx_vec), allocatable :: ridx(:, :), cidx(:, :)
        integer, allocatable :: ci(:), ri(:)
        type(id_output) :: id_out
        type(internal_data) :: internal

        if (tsize <= 0 .or. lbsize <= 0) error stop "idbf_run: sizes must be positive"
        if (mod(tsize, lbsize) /= 0) error stop "idbf_run: tsize must be a multiple of lbsize"

        nb = tsize / lbsize
        remaining = nb
        ll = 0
        ! Each level needs an exact four-way split of the remaining blocks.
        do while (mod(remaining, 4) == 0)
            remaining = remaining / 4
            ll = ll + 1
        end do
        allocate(internal%data(ll))

        if (ll == 0) then
            allocate(output%U(0), output%V(0), output%S)
            ri = [(i, i = 1, tsize)]
            call dense2coo(fun(ri, ri), output%S)
            return
        end if

        np = 1

        ! initialize row and column indices
        allocate(ridx(nb, 1), cidx(nb, 1))
        do b = 1, nb
            ridx(b, 1)%vals = [((b-1)*lbsize + i, i = 1, lbsize)]
            cidx(b, 1)%vals = [((b-1)*lbsize + i, i = 1, lbsize)]
        end do
        
        ! loop over levels
        do l = 1, ll
            ! next level indices
            call merge_blocks(ridx)
            call merge_blocks(cidx)
            nb = nb / 2
            np = np * 2

            ! number of blocks at current level, divided by 4 at each step
            nbp = nb / np
            allocate(internal%data(l)%lrcs(nb, np))

            ! row compression by row ID
            do p = 1, np
                do b1 = 1, np
                    ! 'complemental' column indices
                    ci = [(cidx((p-1)*nbp + i, b1)%vals, i = 1, nbp)]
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
                    ! 'complemental' row indices
                    ri = [(ridx((p-1)*nbp + i, b1)%vals, i = 1, nbp)]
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

        call reform_uv(internal%data, output%U, output%V)
        call reform_s(fun, internal%data(ll), output%S)
    end subroutine idbf_run

    subroutine reform_uv(levels, U, V)
        use idbf_sparse_mod, only: merge_uv, split_uv
        type(mscs_data), intent(in) :: levels(:)
        type(COO_dp_type), allocatable, intent(out) :: U(:), V(:)
        integer :: l, np, p, q

        allocate(U(size(levels)), V(size(levels)))
        do l = 1, size(levels)
            np = size(levels(l)%lrcs, 2) / 2
            block
                type(COO_dp_type) :: u_blocks(np, np), v_blocks(np, np)

                do p = 1, np
                    do q = 1, np
                        ! split_uv takes the spatial group first; assembly groups by complementary index first.
                        call split_uv(levels(l), p, q, u_blocks(q, p), v_blocks(q, p))
                    end do
                end do

                ! Each pass uses only the leading np-by-np block grid.
                do while (np > 1)
                    np = np / 2
                    do p = 1, np
                        do q = 1, np
                            u_blocks(p, q) = merge_uv(u_blocks(2*p-1, 2*q-1), u_blocks(2*p-1, 2*q), &
                                                      u_blocks(2*p, 2*q-1), u_blocks(2*p, 2*q))
                            v_blocks(p, q) = merge_uv(v_blocks(2*p-1, 2*q-1), v_blocks(2*p-1, 2*q), &
                                                      v_blocks(2*p, 2*q-1), v_blocks(2*p, 2*q))
                        end do
                    end do
                end do
                U(l) = u_blocks(1, 1)
                V(l) = v_blocks(1, 1)
            end block
        end do
    end subroutine reform_uv

    subroutine reform_s(fun, level, S)
        use idbf_sparse_mod, only: merge_s
        use stdlib_sparse, only: dense2coo
        procedure(kernel) :: fun
        type(mscs_data), intent(in) :: level
        type(COO_dp_type), allocatable, intent(out) :: S
        type(COO_dp_type), allocatable :: s_blocks(:, :)
        type(idx_vec), allocatable :: selected_rows(:), selected_cols(:)
        integer, allocatable :: ri(:), ci(:)
        integer :: np, nbp, p, q, b, first_row_block, first_col_block

        np = size(level%lrcs, 2)
        nbp = size(level%lrcs, 1) / np
        allocate(s_blocks(np, np), selected_rows(nbp), selected_cols(nbp))

        do q = 1, np
            first_col_block = (q-1)*nbp + 1
            do p = 1, np
                first_row_block = (p-1)*nbp + 1
                do b = 1, nbp
                    associate (r => level%lrcs(first_row_block + b - 1, q), &
                               c => level%lrcs(first_col_block + b - 1, p))
                        selected_rows(b)%vals = r%ri(r%rsk)
                        selected_cols(b)%vals = c%ci(c%csk)
                    end associate
                end do
                ri = [(selected_rows(b)%vals, b = 1, nbp)]
                ci = [(selected_cols(b)%vals, b = 1, nbp)]
                ! Row skeletons group by q then p; merge_s swaps the middle column groups for V.
                call dense2coo(fun(ri, ci), s_blocks(q, p))
            end do
        end do

        do while (np > 1)
            np = np / 2
            do q = 1, np
                do p = 1, np
                    s_blocks(p, q) = merge_s(s_blocks(2*p-1, 2*q-1), s_blocks(2*p-1, 2*q), &
                                              s_blocks(2*p, 2*q-1), s_blocks(2*p, 2*q))
                end do
            end do
        end do
        S = s_blocks(1, 1)
    end subroutine reform_s

    subroutine merge_blocks(blocks)
        type(idx_vec), allocatable, intent(inout) :: blocks(:, :)
        type(idx_vec), allocatable :: new_blocks(:, :)
        integer :: nb, np, b, p

        nb = size(blocks, 1)
        np = size(blocks, 2)
        if (mod(nb, 2) /= 0) error stop "merge_blocks: row count must be even"
        allocate(new_blocks(nb/2, 2*np))

        do p = 1, np
            do b = 1, nb/2
                new_blocks(b, 2*p-1)%vals = [blocks(2*b-1, p)%vals, &
                                             blocks(2*b,   p)%vals]
                new_blocks(b, 2*p) = new_blocks(b, 2*p-1)
            end do
        end do
        call move_alloc(new_blocks, blocks)
    end subroutine merge_blocks
end module idbf