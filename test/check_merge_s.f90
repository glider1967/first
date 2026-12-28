module test_merge_s
    use, intrinsic :: iso_fortran_env, only: error_unit
    use idbf_sparse_mod, only: merge_s, merge_uv
    use stdlib_kinds, only: dp
    use stdlib_sparse, only: CSR_dp_type, csr2dense
    use testdrive, only: check, error_type, new_unittest, unittest_type
    implicit none
    private
    public :: collect_merge_s

contains

    subroutine collect_merge_s(testsuite)
        type(unittest_type), allocatable, intent(out) :: testsuite(:)

        testsuite = [new_unittest("rectangular blocks and an empty row", test_rectangular), &
                     new_unittest("all-zero blocks", test_all_zero), &
                     new_unittest("zero-sized blocks", test_zero_sized), &
                     new_unittest("merge_uv block diagonal order", test_uv_diagonal), &
                     new_unittest("merge_uv zero-sized blocks", test_uv_zero_sized)]
    end subroutine collect_merge_s

    subroutine test_rectangular(error)
        type(error_type), allocatable, intent(out) :: error
        type(CSR_dp_type) :: s
        real(dp), allocatable :: dense(:, :)
        integer :: i

        s = merge_s(reshape([11._dp, 0._dp, 12._dp, 0._dp], [2, 2]), &
                    reshape([13._dp], [1, 1]), &
                    reshape([21._dp, 0._dp, 23._dp], [1, 3]), &
                    reshape([31._dp, 32._dp], [2, 1]))

        call check_csr(error, s, 6, 7, [1, 3, 3, 5, 6, 7, 8], [1, 2, 4, 6, 3, 7, 7], &
                       [11._dp, 12._dp, 21._dp, 23._dp, 13._dp, 31._dp, 32._dp])
        if (allocated(error)) return

        call csr2dense(s, dense)
        write(error_unit, '(4x,"s (",i0," x ",i0,")")') shape(dense)
        do i = 1, size(dense, 1)
            write(error_unit, '(6x,*(f6.1))') dense(i, :)
        end do
    end subroutine test_rectangular

    subroutine test_all_zero(error)
        type(error_type), allocatable, intent(out) :: error
        type(CSR_dp_type) :: s
        real(dp) :: zeros(1, 2)

        zeros = 0._dp
        s = merge_s(zeros, zeros, zeros, zeros)
        call check_csr(error, s, 4, 8, [1, 1, 1, 1, 1], [integer ::], [real(dp) ::])
    end subroutine test_all_zero

    subroutine test_zero_sized(error)
        type(error_type), allocatable, intent(out) :: error
        type(CSR_dp_type) :: s
        real(dp) :: no_rows(0, 2), no_cols(2, 0), empty(0, 0)

        s = merge_s(no_rows, no_cols, reshape([-5._dp], [1, 1]), empty)
        call check_csr(error, s, 3, 3, [1, 2, 2, 2], [3], [-5._dp])
        if (allocated(error)) return

        s = merge_s(empty, empty, empty, empty)
        call check_csr(error, s, 0, 0, [1], [integer ::], [real(dp) ::])
    end subroutine test_zero_sized

    subroutine test_uv_diagonal(error)
        type(error_type), allocatable, intent(out) :: error
        type(CSR_dp_type) :: uv

        uv = merge_uv(reshape([0._dp, 11._dp], [1, 2]), &
                      reshape([12._dp, 0._dp], [2, 1]), &
                      reshape([21._dp, 0._dp, 0._dp, 22._dp, 23._dp, 0._dp], [2, 3]), &
                      reshape([31._dp], [1, 1]))

        call check_csr(error, uv, 6, 7, [1, 2, 4, 5, 6, 6, 7], [2, 3, 5, 4, 6, 7], &
                       [11._dp, 21._dp, 23._dp, 22._dp, 12._dp, 31._dp])
    end subroutine test_uv_diagonal

    subroutine test_uv_zero_sized(error)
        type(error_type), allocatable, intent(out) :: error
        type(CSR_dp_type) :: uv
        real(dp) :: no_rows(0, 2), no_cols(2, 0), empty(0, 0)

        uv = merge_uv(no_cols, reshape([-5._dp], [1, 1]), no_rows, empty)
        call check_csr(error, uv, 3, 3, [1, 1, 1, 2], [3], [-5._dp])
    end subroutine test_uv_zero_sized

    subroutine check_csr(error, s, nrows, ncols, rowptr, col, data)
        type(error_type), allocatable, intent(out) :: error
        type(CSR_dp_type), intent(in) :: s
        integer, intent(in) :: nrows, ncols, rowptr(:), col(:)
        real(dp), intent(in) :: data(:)

        call check(error, s%nrows == nrows .and. s%ncols == ncols, "Incorrect CSR shape")
        if (allocated(error)) return
        call check(error, s%nnz == size(data), "Incorrect CSR nonzero count")
        if (allocated(error)) return
        call check(error, allocated(s%rowptr) .and. allocated(s%col) .and. allocated(s%data), &
                   "CSR arrays must be allocated")
        if (allocated(error)) return
        call check(error, size(s%rowptr) == size(rowptr) .and. size(s%col) == size(col) .and. &
                          size(s%data) == size(data), "Incorrect CSR array sizes")
        if (allocated(error)) return
        call check(error, all(s%rowptr == rowptr), "Incorrect CSR row pointers")
        if (allocated(error)) return
        call check(error, all(s%col == col), "Incorrect CSR column indices")
        if (allocated(error)) return
        call check(error, all(s%data == data), "Incorrect CSR values")
    end subroutine check_csr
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
