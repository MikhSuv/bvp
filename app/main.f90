program main
  use precision_mod
  use problem_conditions
  use shooting
  use grid_method
  use writeresult
  implicit none

  ! x(i, :) = X(t_i), t_i = a + i*h, for i = 0..n.
  real(dp) :: x_left(0:n, 2), x_right(0:n, 2), x_grid(0:n, 2)
  real(dp) :: x_exact(0:n, 2)
  ! errors(i, :) = max_k |x_k(t_i) - x*_k(t_i)| for the three methods
  real(dp) :: errors(0:n, 3)
  integer :: i

  ! Left shooting: the velocity Y_a at t = a is chosen so that X~(b) = X_b
  x_left = left_shooting(rhs_forward, a, b, x_a, x_b, n, y_start)
  call write_result("shoot_left.dat", x_left, grid_step(n))

  ! Right shooting: the velocity Y_b at t = b is chosen so that X~(a) = X_a
  x_right = right_shooting(rhs_forward, a, b, x_a, x_b, n, y_start)
  call write_result("shoot_right.dat", x_right, grid_step(n))

  ! Grid method
  x_grid = to_trajectory(solve_grid(n, max_iter, tol_grid), n)
  call write_result("grid.dat", x_grid, grid_step(n))

  ! Deviations of the solutions from the exact one, node by node (they are
  ! used for the plots of the report), and from each other
  do i = 0, n
    x_exact(i, :) = exact_position(a + real(i, dp) * grid_step(n))
  end do

  errors(:, 1) = maxval(abs(x_left - x_exact), dim=2)
  errors(:, 2) = maxval(abs(x_right - x_exact), dim=2)
  errors(:, 3) = maxval(abs(x_grid - x_exact), dim=2)
  call write_result("errors.dat", errors, grid_step(n))

  write(*, '(a, es10.3)') 'max|X_left  - X_*|     = ', maxval(errors(:, 1))
  write(*, '(a, es10.3)') 'max|X_right - X_*|     = ', maxval(errors(:, 2))
  write(*, '(a, es10.3)') 'max|X_grid  - X_*|     = ', maxval(errors(:, 3))
  write(*, '(a, es10.3)') 'max|X_left  - X_right| = ', maxval(abs(x_left - x_right))
  write(*, '(a, es10.3)') 'max|X_left  - X_grid|  = ', maxval(abs(x_left - x_grid))
end program
