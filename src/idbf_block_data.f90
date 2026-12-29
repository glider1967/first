module idbf_block_data
    use stdlib_kinds, only: dp
    implicit none
    private

    type :: lrcs_data
        integer, allocatable :: ri(:), rsk(:), rrd(:)
        real(dp), allocatable :: rT(:, :)
        integer, allocatable :: ci(:), csk(:), crd(:)
        real(dp), allocatable :: cT(:, :)
    end type lrcs_data

    type, public :: mscs_data
        type(lrcs_data), allocatable :: lrcs(:, :)
    end type mscs_data
end module idbf_block_data
