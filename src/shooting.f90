! Shooting method for the boundary value problem
!   X'' = f(t, X, X'),  X(a) = X_a,  X(b) = X_b,
! with X of any dimension d. As a first-order system for the state
! Z = (X, X') it reads dZ/dt = rhs(t, Z), where the first d components of Z
! are the position X and the last d ones are the velocity X'.
!
! Left shooting: the velocity Y_a = X'(a) is unknown. For a guessed Y_a the
! Cauchy problem with X(a) = X_a, X'(a) = Y_a is integrated up to t = b,
! which gives X~(b; Y_a); the vector Y_a is chosen so that the residual
!   Phi(Y_a) = X~(b; Y_a) - X_b = 0
!
! Right shooting: the velocity Y_b = X'(b) is unknown. The Cauchy problem
! with X(b) = X_b, X'(b) = Y_b is integrated towards t = a, which gives
! X~(a; Y_b), and Y_b is chosen so that
!   Psi(Y_b) = X~(a; Y_b) - X_a = 0
!
! Both cases are the same Cauchy problem started from one end of the
! interval at the time t0. It is integrated in the time s counted from that
! end towards the other one, t = t0 + direction*s, where direction = +1 for
! the left shooting (s = t - a) and direction = -1 for the right one
! (s = b - t), so that the step h is positive in both cases.
!
! The Cauchy problems are solved by the fourth-order Runge-Kutta method with
! the constant step h = (b - a)/n; the equations Phi = 0 and Psi = 0 are
! solved by the multi-dimensional Newton method.
module shooting
  use precision_mod
  use rhs_function_interface, only: ode_rhs
  use rk4, only: solve_rk4
  use newton_nd, only: newton_solve
  implicit none
  private

  public :: left_shooting, right_shooting

  ! Newton iteration for the velocity: maximum number of iterations and
  ! stopping tolerance on the step ||Y - Y_old||_inf
  integer, parameter :: max_iter = 100
  real(dp), parameter :: tol = 1.0e-12_dp

  ! The Cauchy problem that is being solved: from the state Z = (x0, y0) at
  ! the time t0 towards the other end of the interval.
  !
  ! The functions rhs_directed and residual_vec passed to solve_rk4 and
  ! newton_solve have the library interfaces ode_rhs and vector_func, which
  ! do not allow to pass the data of the problem as arguments, so they take
  ! the data of the problem from here.
  type :: cauchy_t
    procedure(ode_rhs), nopass, pointer :: rhs => null()
    ! Time at the end of the interval the shooting starts from
    real(dp) :: t0 = 0.0_dp
    ! +1 if the time increases along the integration, -1 if it decreases
    real(dp) :: direction = 1.0_dp
    ! Length of the interval, b - a
    real(dp) :: length = 0.0_dp
    ! Starting point of the trajectory (X_a or X_b)
    real(dp), allocatable :: x0(:)
    ! Point to be hit at the other end of the interval (X_b or X_a)
    real(dp), allocatable :: target(:)
    ! Number of steps
    integer :: n = 0
  end type cauchy_t

  type(cauchy_t) :: current

contains

  ! Solution of the boundary value problem by shooting from the end t0 of
  ! the interval: the velocity y0 at t = t0 is chosen so that the trajectory
  ! starting at the point x0 hits the point x1 at t = t1.
  !
  ! Arguments:
  !   rhs     - right-hand side of the system dZ/dt = rhs(t, Z);
  !   t0, t1  - ends of the interval, t0 is the one the shooting starts from;
  !   x0, x1  - boundary values at t0 and t1, d = size(x0);
  !   n       - number of steps of the grid;
  !   y_start - initial guess for the velocity at t0.
  ! Result:
  !   x - array of shape (0:n, d); row i is X(t_i), t_i = min(t0, t1) + i*h.
  !
  ! The Newton iteration for the velocity starts from y_start and stops
  ! when the step ||y0 - y0_old||_inf becomes less than tol or after
  ! max_iter iterations.
  function solve_shooting(rhs, t0, t1, x0, x1, n, y_start) result(x)
    procedure(ode_rhs) :: rhs
    real(dp), intent(in) :: t0, t1
    real(dp), intent(in) :: x0(:), x1(:)
    integer, intent(in) :: n
    real(dp), intent(in) :: y_start(:)
    real(dp) :: x(0:n, size(x0))

    real(dp) :: y0(size(x0))

    if (size(x1) /= size(x0)) error stop 'shooting: x0 and x1 must be of the same size'
    if (size(y_start) /= size(x0)) error stop 'shooting: y_start must be of the size of x0'
    if (n < 1) error stop 'shooting: the number of steps must be positive'

    ! The time s is counted from t0 towards t1: t = t0 + direction*s
    current % rhs => rhs
    current % t0 = t0
    current % direction = merge(1.0_dp, -1.0_dp, t1 > t0)
    current % length = abs(t1 - t0)
    current % x0 = x0
    current % target = x1
    current % n = n

    y0 = newton_solve(residual_vec, y_start, max_iter, tol)
    x = trajectory(y0, n)
  end function solve_shooting

  ! Solution on the grid for the velocity y0 at the end the shooting starts
  ! from: the Cauchy problem is integrated once more with the found velocity.
  !
  ! Result:
  !   x - array of shape (0:n, d); row i is X(t_i), t_i = min(t0, t1) + i*h.
  !
  ! The rows of the state array returned by integrate are numbered from the
  ! end the shooting starts from: for the shooting towards decreasing t
  ! row i corresponds to t_(n-i), so they are taken in reverse order.
  function trajectory(y0, n) result(x)
    real(dp), intent(in) :: y0(:)
    integer, intent(in) :: n
    real(dp) :: x(0:n, size(y0))

    real(dp) :: z(0:n, 2*size(y0))
    integer :: i

    z = integrate(y0, n)
    ! Row i of the solution corresponds to row i of z if the time increases
    ! along the integration and to row n - i if it decreases
    do i = 0, n
      x(i, :) = z(merge(i, n - i, current % direction > 0.0_dp), 1:size(y0))
    end do
  end function trajectory

  ! Cauchy problem of the shooting: from the state Z = (x0, y0) at the time
  ! t0 towards the other end of the interval.
  !
  ! Result:
  !   z - array of shape (0:n, 2d); row i is the state Z at the time
  !       t = t0 + direction*i*h, h = length/n.
  function integrate(y0, n) result(z)
    real(dp), intent(in) :: y0(:)
    integer, intent(in) :: n
    real(dp) :: z(0:n, 2*size(y0))

    real(dp) :: z0(2*size(y0))

    z0 = [current % x0, y0]
    z = solve_rk4(rhs_directed, z0, current % length / real(n, dp), current % length)
  end function integrate

  ! Residual R(y0) = X~(t1; y0) - x1 as a function of the velocity vector
  ! alone (the interface vector_func of newton_solve): the discrepancy at
  ! the other end of the interval, Phi for the left shooting and Psi for the
  ! right one.
  function residual_vec(y0) result(r)
    real(dp), intent(in) :: y0(:)
    real(dp) :: r(size(y0))

    real(dp) :: z(0:current % n, 2*size(y0))

    z = integrate(y0, current % n)
    ! The last row corresponds to the other end of the interval
    r = z(current % n, 1:size(y0)) - current % target
  end function residual_vec

  ! Right-hand side of the system in the time s counted from the end t0 the
  ! shooting starts from, t = t0 + direction*s:
  !   dZ/ds = direction * rhs(t0 + direction*s, Z)
  ! (the interface ode_rhs of solve_rk4).
  function rhs_directed(s, z) result(dz)
    real(dp), intent(in) :: s
    real(dp), intent(in) :: z(:)
    real(dp) :: dz(size(z))

    dz = current % direction * current % rhs(current % t0 + current % direction * s, z)
  end function rhs_directed

  ! Solution of the boundary value problem by shooting from the left end of
  ! the interval: the velocity Y_a is chosen so that X~(b) = X_b.
  !
  ! Arguments:
  !   rhs     - right-hand side of the system dZ/dt = rhs(t, Z);
  !   a, b    - ends of the interval;
  !   x_a     - boundary value X(a), d = size(x_a);
  !   x_b     - boundary value X(b);
  !   n       - number of steps of the grid;
  !   y_start - optional initial guess for the velocity Y_a, the state of
  !             rest by default.
  ! Result:
  !   x - array of shape (0:n, d); row i is X(t_i), t_i = a + i*h.
  !
  ! The default value of y_start is substituted here and not passed on as an
  ! optional argument: an absent optional array passed on to another optional
  ! argument is accessed by gfortran as a null descriptor.
  function left_shooting(rhs, a, b, x_a, x_b, n, y_start) result(x)
    procedure(ode_rhs) :: rhs
    real(dp), intent(in) :: a, b
    real(dp), intent(in) :: x_a(:), x_b(:)
    integer, intent(in) :: n
    real(dp), intent(in), optional :: y_start(:)
    real(dp) :: x(0:n, size(x_a))

    real(dp) :: start(size(x_a))

    start = 0.0_dp
    if (present(y_start)) start = y_start

    x = solve_shooting(rhs, a, b, x_a, x_b, n, start)
  end function left_shooting

  ! Solution of the boundary value problem by shooting from the right end of
  ! the interval: the velocity Y_b is chosen so that X~(a) = X_a.
  ! The arguments, the default value of y_start and the result are the same
  ! as in left_shooting, y_start is the initial guess for the velocity Y_b.
  function right_shooting(rhs, a, b, x_a, x_b, n, y_start) result(x)
    procedure(ode_rhs) :: rhs
    real(dp), intent(in) :: a, b
    real(dp), intent(in) :: x_a(:), x_b(:)
    integer, intent(in) :: n
    real(dp), intent(in), optional :: y_start(:)
    real(dp) :: x(0:n, size(x_a))

    real(dp) :: start(size(x_a))

    start = 0.0_dp
    if (present(y_start)) start = y_start

    ! The shooting from b towards a: the trajectory starts at X_b and has
    ! to hit X_a
    x = solve_shooting(rhs, b, a, x_b, x_a, n, start)
  end function right_shooting

end module shooting
