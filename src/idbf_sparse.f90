module idbf_sparse_mod
    use stdlib_kinds, only: dp
    use stdlib_linalg_constants, only: ilp
    use stdlib_sparse, only: CSR_dp_type
    implicit none
    private
    public :: merge_s, merge_uv

contains

    function merge_s(s11, s12, s21, s22) result(s)
        real(dp), intent(in) :: s11(:, :), s12(:, :), s21(:, :), s22(:, :)
        type(CSR_dp_type) :: s

        call assemble_blocks(s11, s21, s12, s22, swap_middle_columns=.true., s=s)
    end function merge_s

    ! Block diagonal in column-major block order: U(1,1), U(2,1), U(1,2), U(2,2).
    function merge_uv(u11, u12, u21, u22) result(uv)
        real(dp), intent(in) :: u11(:, :), u12(:, :), u21(:, :), u22(:, :)
        type(CSR_dp_type) :: uv

        call assemble_blocks(u11, u21, u12, u22, swap_middle_columns=.false., s=uv)
    end function merge_uv

    ! Block arguments are in output row order.
    subroutine assemble_blocks(b1, b2, b3, b4, swap_middle_columns, s)
        real(dp), intent(in) :: b1(:, :), b2(:, :), b3(:, :), b4(:, :)
        logical, intent(in) :: swap_middle_columns
        type(CSR_dp_type), intent(out) :: s
        integer(ilp) :: nrows, ncols, nnz, row, pos, c1, c2, c3

        c1 = size(b1, 2, kind=ilp)
        c2 = size(b2, 2, kind=ilp)
        c3 = size(b3, 2, kind=ilp)
        nrows = size(b1, 1, kind=ilp) + size(b2, 1, kind=ilp) + size(b3, 1, kind=ilp) + size(b4, 1, kind=ilp)
        ncols = c1 + c2 + c3 + size(b4, 2, kind=ilp)
        nnz = count(b1 /= 0.0_dp, kind=ilp) + count(b2 /= 0.0_dp, kind=ilp) + &
              count(b3 /= 0.0_dp, kind=ilp) + count(b4 /= 0.0_dp, kind=ilp)
        call s%malloc(nrows, ncols, nnz)

        ! Each block occupies a disjoint row group, so fill the CSR arrays in row order.
        row = 1
        pos = 1
        s%rowptr(1) = pos
        call append_rows(b1, 0_ilp)
        if (swap_middle_columns) then
            call append_rows(b2, c1 + c3)
            call append_rows(b3, c1)
        else
            call append_rows(b2, c1)
            call append_rows(b3, c1 + c2)
        end if
        call append_rows(b4, c1 + c2 + c3)

    contains

        subroutine append_rows(block, col_offset)
            real(dp), intent(in) :: block(:, :)
            integer(ilp), intent(in) :: col_offset
            integer(ilp) :: i, j

            do i = 1, size(block, 1, kind=ilp)
                do j = 1, size(block, 2, kind=ilp)
                    if (block(i, j) == 0.0_dp) cycle
                    s%col(pos) = col_offset + j
                    s%data(pos) = block(i, j)
                    pos = pos + 1
                end do
                row = row + 1
                s%rowptr(row) = pos
            end do
        end subroutine append_rows
    end subroutine assemble_blocks
end module idbf_sparse_mod
