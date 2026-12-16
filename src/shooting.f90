! Shooting method for the boundary value problem X'' = f(X, X'),
! X(a) = X_a, X(b) = X_b.
!
! Left shooting: the velocity Y_a at the left end of the interval is
! unknown. For a guessed Y_a the Cauchy problem with X(a) = X_a,
! X'(a) = Y_a is integrated up to t = b, which gives X~(b; Y_a); the vector
! Y_a is chosen so that the residual
!   Phi(Y_a) = X~(b; Y_a) - X_b
! vanishes.
!
! Right shooting: the velocity Y_b at the right end of the interval is
! unknown. The Cauchy problem with X(b) = X_b, X'(b) = Y_b is integrated
! towards t = a, which gives X~(a; Y_b), and Y_b is chosen so that
!   Psi(Y_b) = X~(a; Y_b) - X_a
! vanishes. The integration towards decreasing t is performed with the
! reversed time tau = b - t and a positive step h.
!
! The Cauchy problems are solved by the fourth-order Runge-Kutta method with
! the constant step h = (b - a)/n; the nonlinear equations Phi = 0 and
! Psi = 0 are solved by the multi-dimensional Newton method.
module shooting
  use precision_mod
  use problem_conditions
  use rk4, only: solve_rk4
  use newton_nd, only: newton_solve
  implicit none
  private

  public :: residual_left, residual_right
  public :: trajectory_left, trajectory_right
  public :: find_velocity_left, find_velocity_right

  ! Number of components of the first-order state Z = (x, y, v_x, v_y)^T
  integer, parameter :: m = 4

  ! Number of steps of the Cauchy problem that is currently solved by the
  ! residual functions phi_vec and psi_vec passed to newton_solve: the
  ! interface vector_func does not allow to pass it as an argument.
  integer :: steps = n

contains

  ! Cauchy problem of the left shooting: integrate from t = a with
  ! X(a) = X_a, X'(a) = y_a up to t = b.
  !
  ! Arguments:
  !   y_a - velocity at the left end of the interval;
  !   k   - number of steps.
  ! Result:
  !   z - array of k + 1 rows; row i (counted from lbound(z, 1)) is the
  !       state Z(t_i), t_i = a + i*h.
  function integrate_forward(y_a, k) result(z)
    real(dp), intent(in) :: y_a(2)
    integer, intent(in) :: k
    real(dp), allocatable :: z(:, :)

    real(dp) :: z0(m)

    z0 = [x_a, y_a]
    z = solve_rk4(rhs_forward, z0, grid_step(k), b - a)
  end function integrate_forward

  ! Cauchy problem of the right shooting: integrate from t = b with
  ! X(b) = X_b, X'(b) = y_b towards t = a using the reversed time tau = b - t.
  !
  ! Arguments:
  !   y_b - velocity at the right end of the interval;
  !   k   - number of steps.
  ! Result:
  !   z - array of k + 1 rows; row i (counted from lbound(z, 1)) is the
  !       state at tau_i = i*h, i.e. at the time t = b - i*h.
  function integrate_backward(y_b, k) result(z)
    real(dp), intent(in) :: y_b(2)
    integer, intent(in) :: k
    real(dp), allocatable :: z(:, :)

    real(dp) :: z0(m)

    z0 = [x_b, y_b]
    z = solve_rk4(rhs_backward, z0, grid_step(k), b - a)
  end function integrate_backward

  ! Residual Phi(y_a) = X~(b; y_a) - X_b of the left shooting: the
  ! discrepancy at the right end of the interval.
  function residual_left(y_a, k) result(phi)
    real(dp), intent(in) :: y_a(2)
    integer, intent(in) :: k
    real(dp) :: phi(2)

    real(dp), allocatable :: z(:, :)

    z = integrate_forward(y_a, k)
    ! The last row corresponds to t = b
    phi = z(ubound(z, 1), 1:2) - x_b
  end function residual_left

  ! Residual Psi(y_b) = X~(a; y_b) - X_a of the right shooting: the
  ! discrepancy at the left end of the interval (at tau = b - a).
  function residual_right(y_b, k) result(psi)
    real(dp), intent(in) :: y_b(2)
    integer, intent(in) :: k
    real(dp) :: psi(2)

    real(dp), allocatable :: z(:, :)

    z = integrate_backward(y_b, k)
    ! The last row corresponds to tau = b - a, i.e. t = a
    psi = z(ubound(z, 1), 1:2) - x_a
  end function residual_right

  ! The residual Phi as a function of the velocity vector alone
  ! (the interface vector_func of newton_solve).
  function phi_vec(y) result(res)
    real(dp), intent(in) :: y(:)
    real(dp) :: res(size(y))

    res = residual_left(y, steps)
  end function phi_vec

  ! The residual Psi as a function of the velocity vector alone
  ! (the interface vector_func of newton_solve).
  function psi_vec(y) result(res)
    real(dp), intent(in) :: y(:)
    real(dp) :: res(size(y))

    res = residual_right(y, steps)
  end function psi_vec

  ! Velocity Y_a at the left end of the interval for which Phi(Y_a) = 0.
  !
  ! The Newton iteration starts from the state of rest y_start and stops
  ! when the step ||Y_a - Y_a_old||_inf becomes less than tol or after
  ! iter_max iterations.
  function find_velocity_left(k, iter_max, tol) result(y_a)
    integer, intent(in) :: k
    integer, intent(in) :: iter_max
    real(dp), intent(in) :: tol
    real(dp) :: y_a(2)

    steps = k
    y_a = newton_solve(phi_vec, y_start, iter_max, tol)
  end function find_velocity_left

  ! Velocity Y_b at the right end of the interval for which Psi(Y_b) = 0;
  ! the Newton iteration is organised in the same way as in
  ! find_velocity_left.
  function find_velocity_right(k, iter_max, tol) result(y_b)
    integer, intent(in) :: k
    integer, intent(in) :: iter_max
    real(dp), intent(in) :: tol
    real(dp) :: y_b(2)

    steps = k
    y_b = newton_solve(psi_vec, y_start, iter_max, tol)
  end function find_velocity_right

  ! Solution of the left shooting on the grid.
  !
  ! Result:
  !   x - array of shape (0:k, 2); row i is X(t_i), t_i = a + i*h.
  function trajectory_left(y_a, k) result(x)
    real(dp), intent(in) :: y_a(2)
    integer, intent(in) :: k
    real(dp), allocatable :: x(:, :)

    real(dp), allocatable :: z(:, :)
    integer :: i

    z = integrate_forward(y_a, k)
    allocate(x(0:k, 2))
    do i = 0, k
      x(i, :) = z(lbound(z, 1) + i, 1:2)
    end do
  end function trajectory_left

  ! Solution of the right shooting on the grid.
  !
  ! The state at tau_i = i*h (row i of integrate_backward) corresponds to
  ! t = b - i*h = t_(k - i), so the rows are taken in reverse order.
  !
  ! Result:
  !   x - array of shape (0:k, 2); row i is X(t_i), t_i = a + i*h.
  function trajectory_right(y_b, k) result(x)
    real(dp), intent(in) :: y_b(2)
    integer, intent(in) :: k
    real(dp), allocatable :: x(:, :)

    real(dp), allocatable :: z(:, :)
    integer :: i

    z = integrate_backward(y_b, k)
    allocate(x(0:k, 2))
    do i = 0, k
      x(i, :) = z(ubound(z, 1) - i, 1:2)
    end do
  end function trajectory_right

end module shooting
