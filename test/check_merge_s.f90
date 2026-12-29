module test_merge_s
    use, intrinsic :: iso_fortran_env, only: error_unit
    use idbf, only: mscs_data
    use idbf_sparse_mod, only: merge_s, merge_uv, split_uv
    use stdlib_kinds, only: dp
    use stdlib_linalg_constants, only: ilp
    use stdlib_sparse, only: COO_dp_type, from_ijv, sparse_full, sparse_lower, sparse_upper
    use testdrive, only: check, error_type, new_unittest, unittest_type
    implicit none
    private
    public :: collect_merge_s

contains

    subroutine collect_merge_s(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [new_unittest("all-zero blocks", test_all_zero), &
                     new_unittest("zero-sized blocks", test_zero_sized), &
                     new_unittest("merge_s preserves tiny entries and column order", test_s_column_order), &
                     new_unittest("merge_uv block diagonal order 11, 12, 21, 22", test_uv_diagonal), &
                     new_unittest("merge_uv zero-sized blocks", test_uv_zero_sized), &
                     new_unittest("merge_uv expands symmetric COO blocks", test_uv_symmetric), &
                     new_unittest("split_uv joins repeated block diagonals", test_split_uv), &
                     new_unittest("split_uv preserves rank-zero shapes", test_split_uv_rank_zero)]
    end subroutine collect_merge_s

    subroutine test_all_zero(error)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type) :: s, zeros

        zeros = empty_coo(1, 2)
        s = merge_s(zeros, zeros, zeros, zeros)
        call check_coo(error, s, 4, 8, [integer ::], [integer ::], [real(dp) ::])
    end subroutine test_all_zero

    subroutine test_zero_sized(error)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type) :: s, empty

        s = merge_s(empty_coo(0, 2), empty_coo(2, 0), make_coo(1, 1, [1], [1], [-5._dp]), empty)
        call check_coo(error, s, 3, 3, [3], [3], [-5._dp])
        if (allocated(error)) return

        s = merge_s(empty, empty, empty, empty)
        call check_coo(error, s, 0, 0, [integer ::], [integer ::], [real(dp) ::])
    end subroutine test_zero_sized

    subroutine test_s_column_order(error)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type) :: s
        real(dp), parameter :: small = tiny(1.0_dp)

        s = merge_s(make_coo(1, 1, [1], [1], [1._dp]), &
                    make_coo(1, 3, [1, 1], [1, 3], [2._dp, 3._dp]), &
                    make_coo(2, 2, [1, 2], [2, 2], [small, -4._dp]), &
                    make_coo(1, 1, [1], [1], [4._dp]))
        ! s12 belongs at block (2,3), and s21 at block (3,2).
        call check_coo(error, s, 5, 7, [1, 2, 2, 3, 4, 5], [1, 4, 6, 3, 3, 7], &
                       [1._dp, 2._dp, 3._dp, small, -4._dp, 4._dp])
    end subroutine test_s_column_order

    subroutine test_uv_diagonal(error)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type) :: uv
        real(dp), parameter :: small = tiny(1.0_dp)

        uv = merge_uv(make_coo(1, 2, [1], [2], [11._dp]), &
                      make_coo(2, 1, [1], [1], [12._dp]), &
                      make_coo(2, 3, [1, 2, 1], [1, 2, 3], [21._dp, 22._dp, 23._dp]), &
                      make_coo(1, 1, [1], [1], [small]))

        call check_coo(error, uv, 6, 7, [1, 2, 4, 4, 5, 6], [2, 3, 4, 6, 5, 7], &
                       [11._dp, 12._dp, 21._dp, 23._dp, 22._dp, small])
    end subroutine test_uv_diagonal

    subroutine test_uv_zero_sized(error)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type) :: uv, empty

        uv = merge_uv(empty_coo(2, 0), make_coo(1, 1, [1], [1], [-5._dp]), empty_coo(0, 2), empty)
        call check_coo(error, uv, 3, 3, [3], [1], [-5._dp])
        if (allocated(error)) return

        uv = merge_uv(empty, empty, empty, empty)
        call check_coo(error, uv, 0, 0, [integer ::], [integer ::], [real(dp) ::])
    end subroutine test_uv_zero_sized

    subroutine test_uv_symmetric(error)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type) :: lower, upper, empty, uv

        lower = make_coo(2, 2, [1, 2], [1, 1], [1._dp, -2._dp])
        lower%storage = sparse_lower
        upper = make_coo(2, 2, [1, 2], [2, 2], [3._dp, 4._dp])
        upper%storage = sparse_upper

        uv = merge_uv(empty, lower, upper, empty)
        call check(error, uv%storage == sparse_full, "Merged COO should use full storage")
        if (allocated(error)) return
        call check_coo(error, uv, 4, 4, [1, 1, 2, 3, 4, 4], [1, 2, 1, 4, 3, 4], &
                       [1._dp, -2._dp, -2._dp, 3._dp, 3._dp, 4._dp])
    end subroutine test_uv_symmetric

    subroutine test_split_uv(error)
        type(error_type), allocatable, intent(out) :: error
        type(mscs_data) :: data
        type(COO_dp_type) :: U, V

        ! Both factors select blocks (3:4,1:2) for p=2, q=1. Each has nonzero coefficients.
        allocate(data%lrcs(4, 4))

        data%lrcs(3, 1)%rsk = [2, 1]
        data%lrcs(3, 1)%rrd = [3, 4]
        data%lrcs(3, 1)%rT = reshape([3._dp, 7._dp, -2._dp, 4._dp], [2, 2])
        data%lrcs(4, 1)%rsk = [1]
        data%lrcs(4, 1)%rrd = [2]
        data%lrcs(4, 1)%rT = reshape([12._dp], [1, 1])
        data%lrcs(3, 2)%rsk = [1, 3]
        data%lrcs(3, 2)%rrd = [2, 4]
        data%lrcs(3, 2)%rT = reshape([-3._dp, 5._dp, 6._dp, -8._dp], [2, 2])
        data%lrcs(4, 2)%rsk = [2]
        data%lrcs(4, 2)%rrd = [1]
        data%lrcs(4, 2)%rT = reshape([-5._dp], [1, 1])

        data%lrcs(3, 1)%csk = [4, 2]
        data%lrcs(3, 1)%crd = [3, 1, 5]
        data%lrcs(3, 1)%cT = reshape([7._dp, 3._dp, -2._dp, 5._dp, -6._dp, 9._dp], [2, 3])
        data%lrcs(4, 1)%csk = [2]
        data%lrcs(4, 1)%crd = [1]
        data%lrcs(4, 1)%cT = reshape([-11._dp], [1, 1])
        data%lrcs(3, 2)%csk = [2, 4]
        data%lrcs(3, 2)%crd = [1, 3, 5]
        data%lrcs(3, 2)%cT = reshape([-4._dp, 6._dp, 8._dp, -9._dp, 2._dp, -3._dp], [2, 3])
        data%lrcs(4, 2)%csk = [1]
        data%lrcs(4, 2)%crd = [2]
        data%lrcs(4, 2)%cT = reshape([10._dp], [1, 1])

        call split_uv(data, 2, 1, U, V)
        ! U shares rows between the two diagonals, V shares columns.
        call check_coo(error, U, 6, 6, [1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4, 4, 5, 5, 6, 6], &
                       [2, 4, 1, 4, 5, 1, 2, 5, 1, 2, 4, 5, 3, 6, 3, 6], &
                       [1._dp, 1._dp, 1._dp, -3._dp, 5._dp, 3._dp, 7._dp, 1._dp, -2._dp, 4._dp, &
                        6._dp, -8._dp, 1._dp, -5._dp, 12._dp, 1._dp])
        if (allocated(error)) return
        call check_coo(error, V, 6, 7, [1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6], &
                       [1, 3, 4, 5, 1, 2, 3, 5, 6, 7, 1, 2, 3, 5, 1, 3, 4, 5, 6, 7], &
                       [-2._dp, 7._dp, 1._dp, -6._dp, 5._dp, 1._dp, 3._dp, 9._dp, -11._dp, 1._dp, -4._dp, 1._dp, &
                        8._dp, 2._dp, 6._dp, -9._dp, 1._dp, -3._dp, 1._dp, 10._dp])
        if (allocated(error)) return

        call print_dense("U", U)
        call print_dense("V", V)

    contains

        subroutine print_dense(label, matrix)
            character(len=*), intent(in) :: label
            type(COO_dp_type), intent(in) :: matrix
            real(dp), allocatable :: dense(:, :)
            integer :: i

            ! This stdlib version's coo2dense allocates a square result.
            allocate(dense(matrix%nrows, matrix%ncols), source=0.0_dp)
            do i = 1, matrix%nnz
                dense(matrix%index(1, i), matrix%index(2, i)) = matrix%data(i)
            end do

            write(error_unit, '(4x,a," (",i0," x ",i0,")")') label, shape(dense)
            do i = 1, size(dense, 1)
                write(error_unit, '(6x,*(g13.6,1x))') dense(i, :)
            end do
        end subroutine print_dense
    end subroutine test_split_uv

    subroutine test_split_uv_rank_zero(error)
        type(error_type), allocatable, intent(out) :: error
        type(mscs_data) :: data
        type(COO_dp_type) :: U, V
        integer :: b, q

        allocate(data%lrcs(2, 2))
        do q = 1, 2
            do b = 1, 2
                associate (entry => data%lrcs(b, q))
                    allocate(entry%rsk(0), entry%rT(1, 0), entry%csk(0), entry%cT(0, 2))
                    entry%rrd = [1]
                    entry%crd = [1, 2]
                end associate
            end do
        end do

        call split_uv(data, 1, 1, U, V)
        call check_coo(error, U, 2, 0, [integer ::], [integer ::], [real(dp) ::])
        if (allocated(error)) return
        call check_coo(error, V, 0, 4, [integer ::], [integer ::], [real(dp) ::])
    end subroutine test_split_uv_rank_zero

    function empty_coo(nrows, ncols) result(s)
        integer, intent(in) :: nrows, ncols
        type(COO_dp_type) :: s

        s%nrows = nrows
        s%ncols = ncols
    end function empty_coo

    function make_coo(nrows, ncols, rows, cols, values) result(s)
        integer, intent(in) :: nrows, ncols, rows(:), cols(:)
        real(dp), intent(in) :: values(:)
        type(COO_dp_type) :: s

        call from_ijv(s, int(rows, ilp), int(cols, ilp), values, nrows=int(nrows, ilp), ncols=int(ncols, ilp))
    end function make_coo

    subroutine check_coo(error, s, nrows, ncols, row, col, data)
        type(error_type), allocatable, intent(out) :: error
        type(COO_dp_type), intent(in) :: s
        integer, intent(in) :: nrows, ncols, row(:), col(:)
        real(dp), intent(in) :: data(:)

        call check(error, s%nrows == nrows .and. s%ncols == ncols, "Incorrect COO shape")
        if (allocated(error)) return
        call check(error, s%nnz == size(data), "Incorrect COO nonzero count")
        if (allocated(error)) return
        call check(error, s%is_sorted, "COO entries should be sorted")
        if (allocated(error)) return
        call check(error, allocated(s%index) .and. allocated(s%data), "COO arrays must be allocated")
        if (allocated(error)) return
        call check(error, all(shape(s%index) == [2, size(data)]) .and. size(s%data) == size(data), &
                   "Incorrect COO array sizes")
        if (allocated(error)) return
        call check(error, all(s%index(1, :) == row) .and. all(s%index(2, :) == col), "Incorrect COO coordinates")
        if (allocated(error)) return
        call check(error, all(s%data == data), "Incorrect COO values")
    end subroutine check_coo
end module test_merge_s

program check_merge_s
    use, intrinsic :: iso_fortran_env, only: error_unit
    use testdrive, only: run_testsuite
    use test_merge_s, only: collect_merge_s
    implicit none
    integer :: stat

    stat = 0
    call run_testsuite(collect_merge_s, error_unit, stat)
    if (stat /= 0) error stop 1
end program check_merge_s
