program main
  use precision_mod
  use problem_conditions
  use shooting
  use grid_method
  use writeresult
  implicit none

  real(dp) :: y_a(2), y_b(2)
  ! x(i, :) = X(t_i), t_i = a + i*h, for i = 0..n.
  real(dp), allocatable :: x_left(:, :), x_right(:, :), x_grid(:, :)
  real(dp) :: x_exact(0:n, 2)
  integer :: i

  ! Left shooting: the velocity Y_a at t = a is chosen so that X~(b) = X_b
  y_a = find_velocity_left(n, max_iter, tol_shooting)
  x_left = trajectory_left(y_a, n)
  call write_result("shoot_left.dat", x_left, grid_step(n))

  ! Right shooting: the velocity Y_b at t = b is chosen so that X~(a) = X_a
  y_b = find_velocity_right(n, max_iter, tol_shooting)
  x_right = trajectory_right(y_b, n)
  call write_result("shoot_right.dat", x_right, grid_step(n))

  ! Grid method
  x_grid = to_trajectory(solve_grid(n, max_iter, tol_grid), n)
  call write_result("grid.dat", x_grid, grid_step(n))

  ! Deviations of the solutions from the exact one and from each other
  do i = 0, n
    x_exact(i, :) = exact_position(a + real(i, dp) * grid_step(n))
  end do

  write(*, '(a, 2(es12.5, 1x))') 'Y_a = ', y_a
  write(*, '(a, 2(es12.5, 1x))') 'Y_b = ', y_b
  write(*, '(a, es10.3)') 'max|X_left  - X_*|     = ', maxval(abs(x_left - x_exact))
  write(*, '(a, es10.3)') 'max|X_right - X_*|     = ', maxval(abs(x_right - x_exact))
  write(*, '(a, es10.3)') 'max|X_grid  - X_*|     = ', maxval(abs(x_grid - x_exact))
  write(*, '(a, es10.3)') 'max|X_left  - X_right| = ', maxval(abs(x_left - x_right))
  write(*, '(a, es10.3)') 'max|X_left  - X_grid|  = ', maxval(abs(x_left - x_grid))

  deallocate(x_left, x_right, x_grid)
end program
