! Grid method for the boundary value problem X'' = f(X, X'),
! X(a) = X_a, X(b) = X_b.
!
! On the grid t_i = a + i*h the derivatives are replaced by the central
! differences
!   X''(t_i) ~ (X_{i+1} - 2 X_i + X_{i-1}) / h^2,
!   X'(t_i)  ~ (X_{i+1} - X_{i-1}) / (2 h),          i = 1, ..., n-1,
! which turns the differential equations into n - 1 algebraic equations
! relating the values in three neighbouring nodes:
!   (x_{i+1} - 2 x_i + x_{i-1}) / h^2
!     = mu*(1 - r_i^2)*(x_{i+1} - x_{i-1})/(2 h) - x_i - beta*r_i^2*x_i,
!   (y_{i+1} - 2 y_i + y_{i-1}) / h^2
!     = mu*(1 - r_i^2)*(y_{i+1} - y_{i-1})/(2 h) - y_i - beta*r_i^2*y_i,
!   r_i^2 = x_i^2 + y_i^2.
! Completed with the boundary conditions they form a nonlinear system of
! 2(n + 1) algebraic equations for the vector of unknowns
!   v = (x_0, y_0, x_1, y_1, ..., x_n, y_n)^T.
! The system F(v) = 0 is solved by Newton's method.
module grid_method
  use precision_mod
  use problem_conditions
  use newton_nd, only: newton_solve
  implicit none
  private

  public :: initial_guess, grid_residual, solve_grid, to_trajectory

  ! Number of intervals of the grid that is currently used by the residual
  ! function residual_vec passed to newton_solve: the interface vector_func
  ! does not allow to pass it as an argument.
  integer :: steps = n

contains

  ! Initial guess for Newton's method: linear interpolation between the
  ! boundary points, x_i = 1 - i/k, y_i = i/k.
  !
  ! Result:
  !   v - vector of 2(k + 1) unknowns (x_0, y_0, ..., x_k, y_k)^T.
  pure function initial_guess(k) result(v)
    integer, intent(in) :: k
    real(dp) :: v(2*(k + 1))

    integer :: i

    do i = 0, k
      v(2*i + 1) = x_a(1) + (x_b(1) - x_a(1)) * real(i, dp) / real(k, dp)
      v(2*i + 2) = x_a(2) + (x_b(2) - x_a(2)) * real(i, dp) / real(k, dp)
    end do
  end function initial_guess

  ! Residual F(v) of the algebraic system: each equation is written as
  ! "left-hand side - right-hand side", the unknowns are ordered as in
  ! initial_guess.
  !
  ! Arguments:
  !   v - vector of 2(k + 1) unknowns;
  !   k - number of intervals of the grid.
  ! Result:
  !   f - vector of 2(k + 1) residuals: f(1:2) are the boundary conditions
  !       at t_0, f(2*i + 1:2*i + 2) are the difference equations at t_i,
  !       f(2*k + 1:2*k + 2) are the boundary conditions at t_k.
  pure function grid_residual(v, k) result(f)
    real(dp), intent(in) :: v(:)
    integer, intent(in) :: k
    real(dp) :: f(2*(k + 1))

    real(dp) :: h, h2, r2, u, w
    real(dp) :: x_im1, x_i, x_ip1, y_im1, y_i, y_ip1
    integer :: i

    h = grid_step(k)
    h2 = h * h

    ! Boundary conditions x_0 = 1, y_0 = 0 and x_k = 0, y_k = 1
    f(1:2) = v(1:2) - x_a
    f(2*k + 1:2*k + 2) = v(2*k + 1:2*k + 2) - x_b

    do i = 1, k - 1
      x_im1 = v(2*i - 1)
      x_i = v(2*i + 1)
      x_ip1 = v(2*i + 3)
      y_im1 = v(2*i)
      y_i = v(2*i + 2)
      y_ip1 = v(2*i + 4)

      r2 = x_i**2 + y_i**2
      u = (x_ip1 - x_im1) / (2.0_dp * h)
      w = (y_ip1 - y_im1) / (2.0_dp * h)

      f(2*i + 1) = (x_ip1 - 2.0_dp * x_i + x_im1) / h2 &
                   - (mu * (1.0_dp - r2) * u - x_i - beta * r2 * x_i)
      f(2*i + 2) = (y_ip1 - 2.0_dp * y_i + y_im1) / h2 &
                   - (mu * (1.0_dp - r2) * w - y_i - beta * r2 * y_i)
    end do
  end function grid_residual

  ! The residual F as a function of the vector of unknowns alone
  ! (the interface vector_func of newton_solve).
  function residual_vec(p) result(f)
    real(dp), intent(in) :: p(:)
    real(dp) :: f(size(p))

    f = grid_residual(p, steps)
  end function residual_vec

  ! Solve the system F(v) = 0 by Newton's method starting from the linear
  ! interpolation initial_guess(k); the iteration stops when the step
  ! ||v - v_old||_inf becomes less than tol or after iter_max iterations.
  !
  ! Result:
  !   v - vector of 2(k + 1) unknowns (x_0, y_0, ..., x_k, y_k)^T.
  function solve_grid(k, iter_max, tol) result(v)
    integer, intent(in) :: k
    integer, intent(in) :: iter_max
    real(dp), intent(in) :: tol
    real(dp) :: v(2*(k + 1))

    steps = k
    v = newton_solve(residual_vec, initial_guess(k), iter_max, tol)
  end function solve_grid

  ! Solution on the grid.
  !
  ! Arguments:
  !   v - vector of unknowns (x_0, y_0, ..., x_k, y_k)^T;
  !   k - number of intervals of the grid.
  ! Result:
  !   x - array of shape (0:k, 2); row i is X(t_i) = (x_i, y_i)^T.
  pure function to_trajectory(v, k) result(x)
    real(dp), intent(in) :: v(:)
    integer, intent(in) :: k
    real(dp) :: x(0:k, 2)

    integer :: i

    do i = 0, k
      x(i, 1) = v(2*i + 1)
      x(i, 2) = v(2*i + 2)
    end do
  end function to_trajectory

end module grid_method
