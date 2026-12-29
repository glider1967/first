module idbf_sparse_mod
    use stdlib_kinds, only: dp
    use stdlib_linalg_constants, only: ilp
    use stdlib_sparse, only: COO_dp_type, dense2coo, from_ijv, sparse_full
    use idbf_block_data, only: mscs_data
    implicit none
    private
    public :: merge_s, merge_uv, split_uv

contains

    ! returns
    ! [s11 0 0 0]
    ! [0 0 s21 0]
    ! [0 s12 0 0]
    ! [0 0 0 s22]
    function merge_s(s11, s12, s21, s22) result(s)
        type(COO_dp_type), intent(in) :: s11, s12, s21, s22
        type(COO_dp_type) :: s

        call assemble_from_ijv(s11, s12, s21, s22, swap_middle_columns=.true., s=s)
    end function merge_s

    ! returns
    ! [u11 0 0 0]
    ! [0 u12 0 0]
    ! [0 0 u21 0]
    ! [0 0 0 u22]
    function merge_uv(u11, u12, u21, u22) result(uv)
        type(COO_dp_type), intent(in) :: u11, u12, u21, u22
        type(COO_dp_type) :: uv

        call assemble_from_ijv(u11, u12, u21, u22, swap_middle_columns=.false., s=uv)
    end function merge_uv

    subroutine assemble_from_ijv(b1, b2, b3, b4, swap_middle_columns, s)
        type(COO_dp_type), intent(in) :: b1, b2, b3, b4
        logical, intent(in) :: swap_middle_columns
        type(COO_dp_type), intent(out) :: s
        integer(ilp), allocatable :: rows(:), cols(:)
        real(dp), allocatable :: values(:)
        integer(ilp) :: r1, r2, r3, c1, c2, c3, nrows, ncols, nnz, pos, offset2, offset3

        r1 = b1%nrows
        r2 = b2%nrows
        r3 = b3%nrows
        c1 = b1%ncols
        c2 = b2%ncols
        c3 = b3%ncols
        nrows = r1 + r2 + r3 + b4%nrows
        ncols = c1 + c2 + c3 + b4%ncols
        nnz = full_nnz(b1) + full_nnz(b2) + full_nnz(b3) + full_nnz(b4)
        allocate(rows(nnz), cols(nnz), values(nnz))

        offset2 = merge(c1 + c3, c1, swap_middle_columns)
        offset3 = merge(c1, c1 + c2, swap_middle_columns)
        pos = 0
        call append_triplets(b1, 0_ilp, 0_ilp)
        call append_triplets(b2, r1, offset2)
        call append_triplets(b3, r1 + r2, offset3)
        call append_triplets(b4, r1 + r2 + r3, c1 + c2 + c3)
        call from_ijv(s, rows, cols, values, nrows=nrows, ncols=ncols)

    contains

        function full_nnz(block) result(n)
            type(COO_dp_type), intent(in) :: block
            integer(ilp) :: n

            n = block%nnz
            if (n == 0 .or. block%storage == sparse_full) return
            if (block%nrows /= block%ncols) error stop "merge: symmetric COO storage requires a square block"
            n = n + count(block%index(1, :n) /= block%index(2, :n), kind=ilp)
        end function full_nnz

        subroutine append_triplets(block, row_offset, col_offset)
            type(COO_dp_type), intent(in) :: block
            integer(ilp), intent(in) :: row_offset, col_offset
            integer(ilp) :: first, k, i, j

            if (block%nnz == 0) return
            first = pos + 1
            pos = pos + block%nnz
            rows(first:pos) = row_offset + block%index(1, :block%nnz)
            cols(first:pos) = col_offset + block%index(2, :block%nnz)
            values(first:pos) = block%data(:block%nnz)

            ! The merged matrix uses full storage even if a block stores only one triangle.
            if (block%storage == sparse_full) return
            do k = 1, block%nnz
                i = block%index(1, k)
                j = block%index(2, k)
                if (i == j) cycle
                pos = pos + 1
                rows(pos) = row_offset + j
                cols(pos) = col_offset + i
                values(pos) = block%data(k)
            end do
        end subroutine append_triplets
    end subroutine assemble_from_ijv

    subroutine join_coo_diagonals(blocks, horizontal, s)
        type(COO_dp_type), intent(in) :: blocks(:, :)
        logical, intent(in) :: horizontal
        type(COO_dp_type), intent(out) :: s
        integer(ilp), allocatable :: rows(:), cols(:)
        real(dp), allocatable :: values(:)
        integer(ilp) :: group_rows(2), group_cols(2), nrows, ncols, nnz, row_offset, col_offset, first, last
        integer :: group, i

        group_rows = sum(blocks%nrows, dim=1)
        group_cols = sum(blocks%ncols, dim=1)
        if (horizontal) then
            if (group_rows(1) /= group_rows(2)) error stop "split_uv: U diagonal groups must have the same row count"
            nrows = group_rows(1)
            ncols = sum(group_cols)
        else
            if (group_cols(1) /= group_cols(2)) error stop "split_uv: V diagonal groups must have the same column count"
            nrows = sum(group_rows)
            ncols = group_cols(1)
        end if
        nnz = sum(blocks%nnz)
        allocate(rows(nnz), cols(nnz), values(nnz))
        row_offset = 0
        col_offset = 0
        first = 1
        do group = 1, 2
            if (horizontal) then
                row_offset = 0
            else
                col_offset = 0
            end if
            do i = 1, size(blocks, 1)
                associate (b => blocks(i, group))
                    last = first + b%nnz - 1
                    rows(first:last) = b%index(1, :) + row_offset
                    cols(first:last) = b%index(2, :) + col_offset
                    values(first:last) = b%data
                    first = last + 1
                    row_offset = row_offset + b%nrows
                    col_offset = col_offset + b%ncols
                end associate
            end do
        end do
        call from_ijv(s, rows, cols, values, nrows=nrows, ncols=ncols)
    end subroutine join_coo_diagonals

    subroutine split_uv(data, p, q, U, V)
        type(mscs_data), intent(in) :: data
        integer, intent(in) :: p, q
        type(COO_dp_type), intent(out) :: U, V
        integer :: nb, np, nbp, first_b, last_b, first_q

        if (.not. allocated(data%lrcs)) error stop "split_uv: block data is not allocated"
        nb = size(data%lrcs, 1)
        np = size(data%lrcs, 2)
        if (p < 1 .or. q < 1 .or. p > np/2 .or. q > np/2) error stop "split_uv: invalid block group"
        if (mod(np, 2) /= 0 .or. mod(nb, np) /= 0) error stop "split_uv: incompatible block grid"
        nbp = nb / np
        first_b = 2*(p-1)*nbp + 1
        last_b = 2*p*nbp
        first_q = 2*q - 1

        call assemble_factor(by_row=.true., factor=U)
        call assemble_factor(by_row=.false., factor=V)

    contains

        subroutine assemble_factor(by_row, factor)
            logical, intent(in) :: by_row
            type(COO_dp_type), intent(out) :: factor
            type(COO_dp_type), allocatable :: blocks(:, :)
            integer :: group, b

            allocate(blocks(first_b:last_b, 2))
            do group = 1, 2
                do b = first_b, last_b
                    associate (entry => data%lrcs(b, first_q + group - 1), block => blocks(b, group))
                        if (by_row) then
                            call id_block_to_coo(entry%rsk, entry%rrd, entry%rT, by_row, block)
                        else
                            call id_block_to_coo(entry%csk, entry%crd, entry%cT, by_row, block)
                        end if
                    end associate
                end do
            end do
            call join_coo_diagonals(blocks, horizontal=by_row, s=factor)
        end subroutine assemble_factor
    end subroutine split_uv

    subroutine id_block_to_coo(sk, rd, T, by_row, coo)
        use stdlib_linalg, only: eye
        integer, intent(in) :: sk(:), rd(:)
        real(dp), intent(in) :: T(:, :)
        logical, intent(in) :: by_row
        type(COO_dp_type), intent(out) :: coo
        real(dp), allocatable :: X(:, :)
        integer :: n, k

        k = size(sk)
        n = k + size(rd)
        if (by_row) then
            allocate(X(n, k), source=0.0_dp)
            if (k > 0) then
                X(sk, :) = eye(k, mold=0.0_dp)
                X(rd, :) = transpose(T)
            end if
        else
            allocate(X(k, n), source=0.0_dp)
            if (k > 0) then
                X(:, sk) = eye(k, mold=0.0_dp)
                X(:, rd) = T
            end if
        end if
        call dense2coo(X, coo)
    end subroutine id_block_to_coo
end module idbf_sparse_mod
