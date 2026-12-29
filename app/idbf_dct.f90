program idbf_dct
   use idbf, only: idbf_run, idbf_output
   use misc, only: dct_kernel
   use stdlib_kinds, only: dp
   use stdlib_sparse, only: COO_dp_type, spmv
   implicit none

   integer, parameter :: n = 64, leaf_size = 4, max_rank = 12
   real(dp), parameter :: tol = 1.0e-8_dp
   type(idbf_output) :: factors
   integer :: grid(n), i, level
   real(dp) :: x(n), exact(n)
   real(dp), allocatable :: approx(:)

   call idbf_run(kernel, n, leaf_size, max_rank, tol, factors)

   grid = [(i, i = 1, n)]
   x = real(grid, dp)
   exact = matmul(kernel(grid, grid), x)

   ! Apply U(1) ... U(L) S V(L) ... V(1) from right to left.
   approx = x
   do level = 1, size(factors%V)
      call apply_factor(factors%V(level), approx)
   end do
   call apply_factor(factors%S, approx)
   do level = size(factors%U), 1, -1
      call apply_factor(factors%U(level), approx)
   end do

   print '(a,i0,a,i0,a,i0)', "DCT-IV: N=", n, ", leaf size=", leaf_size, ", max rank=", max_rank
   print '(a,i0)', "IDBF levels: ", size(factors%U)
   print '(a,es12.4)', "matvec error: ", norm2(approx - exact)
   call write_sparsity_svg(factors%S, "idbf_s.svg", "S")
   block
      character :: digit

      do level = 1, min(2, size(factors%U), size(factors%V))
         write(digit, '(i1)') level
         call write_sparsity_svg(factors%U(level), "idbf_u" // digit // ".svg", "U(" // digit // ")")
         call write_sparsity_svg(factors%V(level), "idbf_v" // digit // ".svg", "V(" // digit // ")")
      end do
   end block

contains

   function kernel(rows, cols) result(a)
      integer, intent(in) :: rows(:), cols(:)
      real(dp), allocatable :: a(:, :)

      a = dct_kernel(rows, cols, n)
   end function kernel

   subroutine apply_factor(factor, vec)
      type(COO_dp_type), intent(in) :: factor
      real(dp), allocatable, intent(inout) :: vec(:)
      real(dp), allocatable :: next(:)

      allocate(next(factor%nrows))
      call spmv(factor, vec, next)
      call move_alloc(next, vec)
   end subroutine apply_factor

   subroutine print_coo(matrix, label)
      type(COO_dp_type), intent(in) :: matrix
      character(*), intent(in) :: label
      integer :: entry

      print '(a,i0,a,i0)', label // ": ", matrix%nrows, " x ", matrix%ncols
      print '(a)', "row col value"
      do entry = 1, matrix%nnz
         if (matrix%data(entry) == 0.0_dp) cycle
         print '(i0,1x,i0,1x,es24.16e3)', matrix%index(:, entry), matrix%data(entry)
      end do
   end subroutine print_coo

   subroutine write_sparsity_svg(matrix, filename, label)
      type(COO_dp_type), intent(in) :: matrix
      character(*), intent(in) :: filename, label
      integer :: unit, entry, nonzeros

      nonzeros = count(matrix%data(:matrix%nnz) /= 0.0_dp)
      open(newunit=unit, file=filename, status="replace", action="write")
      write(unit, '(a)') &
         '<svg xmlns="http://www.w3.org/2000/svg" width="640" height="660" viewBox="0 0 640 660" role="img">', &
         '<title>' // label // ' sparsity pattern</title>', &
         '<desc>Blue cells are nonzero. Column 1 is at left; row 1 is at top.</desc>', &
         '<rect width="640" height="660" fill="white"/>', &
         '<g fill="#17263a" font-family="sans-serif">', &
         '<text x="320" y="28" text-anchor="middle" font-size="20">' // label // ' sparsity pattern</text>'
      write(unit, '(a,i0,a,i0,a,i0,a)') '<text x="320" y="49" text-anchor="middle" font-size="14">', &
         matrix%nrows, ' x ', matrix%ncols, ' | ', nonzeros, ' nonzero entries</text>'
      write(unit, '(a)') &
         '<text x="320" y="644" text-anchor="middle" font-size="14">Column &#8594;</text>', &
         '<text x="25" y="338" text-anchor="middle" font-size="14">Row</text>', &
         '<text x="25" y="357" text-anchor="middle" font-size="14">&#8595;</text>', &
         '</g>'
      write(unit, '(a)') '<rect x="50" y="64" width="556" height="556" fill="#f7fafc" stroke="#9ba9b8"/>'
      if (matrix%nrows > 0 .and. matrix%ncols > 0) then
         write(unit, '(a,f0.12,1x,f0.12,a)') '<g transform="translate(50 64) scale(', &
            556.0_dp / real(matrix%ncols, dp), 556.0_dp / real(matrix%nrows, dp), ')" fill="#14629f">'
         do entry = 1, matrix%nnz
            if (matrix%data(entry) == 0.0_dp) cycle
            write(unit, '(a,i0,a,i0,a)') '<rect x="', matrix%index(2, entry) - 1, '" y="', matrix%index(1, entry) - 1, &
               '" width="1" height="1"/>'
         end do
         write(unit, '(a)') '</g>'
      end if
      write(unit, '(a)') '</svg>'
      close(unit)
      print '(a)', label // " sparsity plot: " // filename
   end subroutine write_sparsity_svg
end program idbf_dct
