! Checks of the shooting method: the accuracy of the solutions from both ends
! of the interval, their coincidence, the fourth order of the Runge-Kutta
! method, and the independence of the method of the dimension of X and of
! the origin of time.
module cubic_problem
  use precision_mod
  implicit none
  private

  public :: rhs_cubic, cubic_position

  ! Coefficients of the exact solution X_*(t) = t^3*(1, 2, 3) of the problem
  ! X'' = 6*t*(1, 2, 3)
  real(dp), parameter :: c(3) = [1.0_dp, 2.0_dp, 3.0_dp]

contains

  ! Right-hand side of the first-order system for Z = (X, X'):
  ! X' = X',  X'' = 6*t*(1, 2, 3)
  pure function rhs_cubic(t, z) result(dz)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: z(:)
    real(dp) :: dz(size(z))

    dz(1:3) = z(4:6)
    dz(4:6) = 6.0_dp * t * c
  end function rhs_cubic

  ! Exact position X_*(t)
  pure function cubic_position(t) result(x)
    real(dp), intent(in) :: t
    real(dp) :: x(3)

    x = t**3 * c
  end function cubic_position
end module cubic_problem

program test_shooting
  use precision_mod
  use problem_conditions
  use shooting
  use cubic_problem
  use test_support
  implicit none

  ! Ends of the interval and the boundary values X_*(1) = (1, 2, 3) and
  ! X_*(2) = (8, 16, 24) of the three-dimensional problem X'' = 6*t*(1, 2, 3)
  real(dp), parameter :: t_1 = 1.0_dp, t_2 = 2.0_dp
  real(dp), parameter :: x_1(3) = [1.0_dp, 2.0_dp, 3.0_dp]
  real(dp), parameter :: x_2(3) = [8.0_dp, 16.0_dp, 24.0_dp]

  real(dp) :: x_left(0:n, 2), x_right(0:n, 2), x_guess(0:n, 2)
  real(dp) :: x_refined(0:2*n, 2)
  real(dp) :: x_cubic(0:n, 3), y_cubic(0:n, 3)
  real(dp) :: e1, e2, ratio

  ! The solutions from both ends of the interval are close to the exact one
  x_left = left_shooting(rhs_forward, a, b, x_a, x_b, n, y_start)
  x_right = right_shooting(rhs_forward, a, b, x_a, x_b, n, y_start)
  call assert_equal_int(size(x_left, 1), n + 1, 'X_left has n + 1 rows')
  call assert_equal_int(size(x_right, 1), n + 1, 'X_right has n + 1 rows')
  call assert_close(max_error(x_left), 0.0_dp, 1.0e-8_dp, 'left shooting solution vs exact')
  call assert_close(max_error(x_right), 0.0_dp, 1.0e-8_dp, 'right shooting solution vs exact')

  ! ... and coincide with each other
  call assert_close(maxval(abs(x_left - x_right)), 0.0_dp, 1.0e-8_dp, &
    'left and right shooting solutions coincide')

  ! The same solution is obtained without the initial guess (the state of
  ! rest by default) and from a nonzero one
  x_guess = left_shooting(rhs_forward, a, b, x_a, x_b, n)
  call assert_close(max_error(x_guess), 0.0_dp, 1.0e-8_dp, &
    'shooting with the default initial guess')
  x_guess = right_shooting(rhs_forward, a, b, x_a, x_b, n, [1.0_dp, 1.0_dp])
  call assert_close(max_error(x_guess), 0.0_dp, 1.0e-8_dp, 'shooting from a nonzero initial guess')

  ! Fourth order of the Runge-Kutta method: halving the step reduces the
  ! error of the solution 16 times
  x_refined = left_shooting(rhs_forward, a, b, x_a, x_b, 2*n, y_start)
  e1 = max_error(x_left)
  e2 = max_error(x_refined)
  ratio = e1 / e2
  call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, 'the shooting error is O(h^4)')

  ! A three-dimensional problem on [1; 2] with the right-hand side depending
  ! on the time,
  !   X'' = 6*t*(1, 2, 3),  X(1) = (1, 2, 3),  X(2) = (8, 16, 24),
  ! with the exact solution X_*(t) = t^3*(1, 2, 3). The Runge-Kutta method is
  ! exact for it, so only round-off errors remain
  x_cubic = left_shooting(rhs_cubic, t_1, t_2, x_1, x_2, n)
  y_cubic = right_shooting(rhs_cubic, t_1, t_2, x_1, x_2, n)
  call assert_close(cubic_error(x_cubic), 0.0_dp, 1.0e-10_dp, &
    'three-dimensional problem, left shooting')
  call assert_close(cubic_error(y_cubic), 0.0_dp, 1.0e-10_dp, &
    'three-dimensional problem, right shooting')
  call assert_close(maxval(abs(x_cubic - y_cubic)), 0.0_dp, 1.0e-10_dp, &
    'three-dimensional problem: both solutions coincide')

  call finish()

contains

  ! Max deviation of a solution of the three-dimensional problem from the
  ! exact one on the grid t_i = 1 + i/n, i = 0, ..., n
  function cubic_error(x) result(e)
    real(dp), intent(in) :: x(:, :)
    real(dp) :: e

    integer :: i, i0

    i0 = lbound(x, 1)
    e = 0.0_dp
    do i = 0, n
      e = max(e, maxval(abs(x(i0 + i, :) - cubic_position(1.0_dp + real(i, dp) / real(n, dp)))))
    end do
  end function cubic_error
end program test_shooting
