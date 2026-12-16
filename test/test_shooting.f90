! Checks of the shooting method: the residuals of the Newton iteration, the
! recovered velocities, the accuracy of both solutions and the fourth order
! of the Runge-Kutta method.
program test_shooting
  use precision_mod
  use problem_conditions
  use shooting
  use test_support
  implicit none

  real(dp) :: y_a(2), y_b(2), y_a_exact(2), y_b_exact(2)
  real(dp), allocatable :: x_left(:, :), x_right(:, :), x_refined(:, :)
  real(dp) :: e1, e2, ratio

  y_a_exact = exact_velocity(a)
  y_b_exact = exact_velocity(b)

  ! The residuals of the exact velocities are of the order of the
  ! Runge-Kutta error O(h^4)
  call assert_close(maxval(abs(residual_left(y_a_exact, n))), 0.0_dp, 1.0e-8_dp, &
    'Phi(Y_a*) is small')
  call assert_close(maxval(abs(residual_right(y_b_exact, n))), 0.0_dp, 1.0e-8_dp, &
    'Psi(Y_b*) is small')

  ! The velocities are recovered starting from the state of rest
  y_a = find_velocity_left(n, max_iter, tol_shooting)
  y_b = find_velocity_right(n, max_iter, tol_shooting)
  call assert_close(maxval(abs(y_a - y_a_exact)), 0.0_dp, 1.0e-8_dp, 'Y_a is recovered')
  call assert_close(maxval(abs(y_b - y_b_exact)), 0.0_dp, 1.0e-8_dp, 'Y_b is recovered')

  x_left = trajectory_left(y_a, n)
  x_right = trajectory_right(y_b, n)
  call assert_equal_int(size(x_left, 1), n + 1, 'X_left has n + 1 rows')
  call assert_equal_int(size(x_right, 1), n + 1, 'X_right has n + 1 rows')
  call assert_close(max_error(x_left), 0.0_dp, 1.0e-8_dp, 'left shooting solution vs exact')
  call assert_close(max_error(x_right), 0.0_dp, 1.0e-8_dp, 'right shooting solution vs exact')

  ! The left and the right shooting give the same solution
  call assert_close(maxval(abs(x_left - x_right)), 0.0_dp, 1.0e-8_dp, &
    'left and right shooting solutions coincide')

  ! Fourth order of the Runge-Kutta method: halving the step reduces the
  ! error of the solution 16 times
  x_refined = trajectory_left(find_velocity_left(2*n, max_iter, tol_shooting), 2*n)
  e1 = max_error(x_left)
  e2 = max_error(x_refined)
  ratio = e1 / e2
  call assert_true(ratio > 8.0_dp .and. ratio < 32.0_dp, 'the shooting error is O(h^4)')

  deallocate(x_left, x_right, x_refined)
  call finish()
end program test_shooting
