! Checks of the grid method: the initial guess, the residual of the algebraic
! system, the accuracy of the solution, its coincidence with the shooting
! solution and the second order of the difference scheme.
program test_grid
  use precision_mod
  use problem_conditions
  use grid_method
  use shooting
  use test_support
  implicit none

  real(dp) :: v(2*(n + 1)), v_exact(2*(n + 1))
  real(dp), allocatable :: x_grid(:, :), x_left(:, :)
  real(dp) :: e1, e2, ratio
  integer :: i

  ! Initial guess: linear interpolation between the boundary points
  v = initial_guess(n)
  call assert_equal_int(size(v), 2*(n + 1), 'the initial guess has 2(n + 1) unknowns')
  call assert_close(maxval(abs(v(1:2) - x_a)), 0.0_dp, 0.0_dp, 'the initial guess starts at X_a')
  call assert_close(maxval(abs(v(2*n + 1:2*n + 2) - x_b)), 0.0_dp, 0.0_dp, 'the initial guess ends at X_b')
  call assert_close(v(n + 1), 0.5_dp, 1.0e-15_dp, 'the initial guess is linear: x_(n/2) = 1/2')

  ! The exact solution satisfies the difference equations up to the
  ! truncation error O(h^2)
  do i = 0, n
    v_exact(2*i + 1:2*i + 2) = exact_position(a + real(i, dp) * grid_step(n))
  end do
  call assert_close(maxval(abs(grid_residual(v_exact, n))), 0.0_dp, 1.0e-4_dp, &
    'F(X_*) is small')

  ! Newton's method: the residual of the resulting vector vanishes (up to
  ! the round-off amplified by the factors 1/h^2) and the solution is close
  ! to the exact one
  v = solve_grid(n, max_iter, tol_grid)
  call assert_close(maxval(abs(grid_residual(v, n))), 0.0_dp, 1.0e-9_dp, 'F(X) = 0 at the solution')
  x_grid = to_trajectory(v, n)
  call assert_close(max_error(x_grid), 0.0_dp, 1.0e-5_dp, 'grid solution vs exact')

  ! The grid solution coincides with the shooting solution up to O(h^2)
  x_left = trajectory_left(find_velocity_left(n, max_iter, tol_shooting), n)
  call assert_close(maxval(abs(x_grid - x_left)), 0.0_dp, 1.0e-5_dp, &
    'grid and shooting solutions coincide')

  ! Second order of the difference scheme: halving the step reduces the
  ! error of the solution 4 times
  e1 = max_error(to_trajectory(solve_grid(n, max_iter, tol_grid), n))
  e2 = max_error(to_trajectory(solve_grid(2*n, max_iter, tol_grid), 2*n))
  ratio = e1 / e2
  call assert_true(ratio > 2.5_dp .and. ratio < 6.5_dp, 'the grid error is O(h^2)')

  deallocate(x_grid, x_left)
  call finish()
end program test_grid
