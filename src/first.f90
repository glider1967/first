module first
  implicit none
  private

  public :: say_hello
contains
  subroutine say_hello
    print *, "Hello, first!"
  end subroutine say_hello
end module first
