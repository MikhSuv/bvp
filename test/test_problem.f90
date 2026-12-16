! Checks of the problem statement: the constant step covers [a; b] with
! exactly n Runge-Kutta steps, and the exact solution satisfies the boundary
! conditions and the differential equation.
program test_problem
  use precision_mod
  use problem_conditions
  use step_count, only: number_of_steps
  use test_support
  implicit none

  real(dp) :: z(4), dz_exact(4), error, t
  integer :: i

  ! The step h = (b - a)/k covers [a; b] with exactly k steps
  call assert_equal_int(number_of_steps(b - a, grid_step(n)), n, 'the grid has n steps')
  call assert_equal_int(number_of_steps(b - a, grid_step(2*n)), 2*n, 'the refined grid has 2n steps')

  ! The exact solution satisfies the boundary conditions
  call assert_close(maxval(abs(exact_position(a) - x_a)), 0.0_dp, 1.0e-14_dp, 'X_*(a) = X_a')
  call assert_close(maxval(abs(exact_position(b) - x_b)), 0.0_dp, 1.0e-14_dp, 'X_*(b) = X_b')

  ! ... and the differential equation: for Z_* = (X_*, V_*)
  ! dZ_*/dt = (V_*, -4 X_*) = rhs(t, Z_*)
  error = 0.0_dp
  do i = 0, n
    t = a + real(i, dp) * grid_step(n)
    z = [exact_position(t), exact_velocity(t)]
    dz_exact = [exact_velocity(t), -4.0_dp * exact_position(t)]
    error = max(error, maxval(abs(rhs_forward(t, z) - dz_exact)))
    error = max(error, maxval(abs(rhs_backward(t, z) + dz_exact)))
  end do
  call assert_close(error, 0.0_dp, 1.0e-13_dp, 'the exact solution satisfies the equation')

  call finish()
end program test_problem
