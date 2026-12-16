! Minimal assertion helpers shared by the CTest test programs.
module test_support
  use precision_mod, only: dp
  use problem_conditions, only: a, exact_position, grid_step
  implicit none
  private
  public :: assert_true, assert_close, assert_equal_int, finish
  public :: max_error

  integer :: checks_run = 0
  integer :: checks_failed = 0

contains

  subroutine assert_true(condition, message)
    logical, intent(in) :: condition
    character(len=*), intent(in) :: message

    checks_run = checks_run + 1
    if (.not. condition) then
      checks_failed = checks_failed + 1
      write(*, '(a)') 'FAIL: ' // message
    end if
  end subroutine assert_true

  ! Check that actual and expected differ by no more than an absolute
  ! tolerance (all values compared in the tests are of order one or less).
  subroutine assert_close(actual, expected, tolerance, message)
    real(dp), intent(in) :: actual
    real(dp), intent(in) :: expected
    real(dp), intent(in) :: tolerance
    character(len=*), intent(in) :: message

    checks_run = checks_run + 1
    if (abs(actual - expected) > tolerance) then
      checks_failed = checks_failed + 1
      write(*, '(a, es12.4)') 'FAIL: ' // message // ', actual value: ', actual
    end if
  end subroutine assert_close

  subroutine assert_equal_int(actual, expected, message)
    integer, intent(in) :: actual
    integer, intent(in) :: expected
    character(len=*), intent(in) :: message

    call assert_true(actual == expected, message)
  end subroutine assert_equal_int

  ! Max deviation of a solution from the exact one,
  !   max_i max_j |x(i, j) - X_*(t_i)|,
  ! where the rows of x correspond to t_i = a + i*h, i = 0, ..., k, and
  ! k = size(x, 1) - 1 is the number of intervals of the grid.
  function max_error(x) result(e)
    real(dp), intent(in) :: x(:, :)
    real(dp) :: e

    real(dp) :: h
    integer :: i, i0

    i0 = lbound(x, 1)
    h = grid_step(size(x, 1) - 1)
    e = 0.0_dp
    do i = i0, ubound(x, 1)
      e = max(e, maxval(abs(x(i, :) - exact_position(a + real(i - i0, dp) * h))))
    end do
  end function max_error

  subroutine finish()
    if (checks_failed > 0) then
      write(*, '(i0,a,i0,a)') checks_failed, ' of ', checks_run, ' checks failed'
      error stop 1
    end if

    write(*, '(i0,a)') checks_run, ' checks passed'
  end subroutine finish
end module test_support
