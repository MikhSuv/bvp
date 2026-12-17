! Definition of the boundary value problem to be solved:
!
!   X'' = f(X, X') = mu*(1 - |X|^2)*X' - X - beta*|X|^2*X,
!   X(a) = X_a,  X(b) = X_b,
!
! where X = (x, y) and |X|^2 = x^2 + y^2
! As a first-order system for the state Z = (x, y, v_x, v_y),
! V = (v_x, v_y) = X'
!
!   x'   = v_x
!   y'   = v_y
!   v_x' = mu*(1 - x^2 - y^2)*v_x - x - beta*(x^2 + y^2)*x
!   v_y' = mu*(1 - x^2 - y^2)*v_y - y - beta*(x^2 + y^2)*y
!
! For the parameters and boundary values given below the problem has the
! exact solution X_*(t) = (cos(2t), sin(2t)).
module problem_conditions
  use precision_mod
  implicit none
  private

  ! Ends of the interval [a; b]
  real(dp), parameter :: a = 0.0_dp
  real(dp), parameter :: b = acos(-1.0_dp) / 4.0_dp

  ! Parameters of the oscillator
  real(dp), parameter :: mu = 2.0_dp
  real(dp), parameter :: beta = 3.0_dp

  ! Boundary values X(a) = X_a and X(b) = X_b
  real(dp), parameter :: x_a(2) = [1.0_dp, 0.0_dp]
  real(dp), parameter :: x_b(2) = [0.0_dp, 1.0_dp]

  ! Number of intervals of the grid t_i = a + i*h, i = 0, ..., n;
  integer, parameter :: n = 200

  ! Newton iteration: initial guess for the unknown velocity of the shooting
  ! method (state of rest), stopping tolerance on the Newton step and maximum
  ! number of iterations of the grid method
  real(dp), parameter :: y_start(2) = [0.0_dp, 0.0_dp]
  real(dp), parameter :: tol_grid = 1.0e-10_dp
  integer, parameter :: max_iter = 50

  public :: a, b, mu, beta, x_a, x_b, n
  public :: y_start, tol_grid, max_iter
  public :: grid_step, rhs_forward
  public :: exact_position, exact_velocity

contains

  ! Constant step of the grid with k intervals covering [a; b].
  pure function grid_step(k) result(h)
    integer, intent(in) :: k
    real(dp) :: h

    h = (b - a) / real(k, dp)
  end function grid_step

  ! Right-hand side of the first-order system dZ/dt = rhs_forward(t, Z).
  !
  ! The system is autonomous: the time t is not used.
  !
  ! Arguments:
  !   t - current time;
  !   z - state vector Z = (x, y, v_x, v_y)^T.
  ! Result:
  !   dz - derivative dZ/dt of the same size as z.
  pure function rhs_forward(t, z) result(dz)
    real(dp), intent(in) :: t
    real(dp), intent(in) :: z(:)
    real(dp) :: dz(size(z))

    real(dp) :: r2

    r2 = z(1)**2 + z(2)**2
    dz(1:2) = z(3:4)
    dz(3:4) = mu * (1.0_dp - r2) * z(3:4) - (1.0_dp + beta * r2) * z(1:2)
  end function rhs_forward

  ! Exact position X_*(t) of the boundary value problem.
  pure function exact_position(t) result(x)
    real(dp), intent(in) :: t
    real(dp) :: x(2)

    x = [cos(2.0_dp * t), sin(2.0_dp * t)]
  end function exact_position

  ! Exact velocity V_*(t) = X_*'(t).
  pure function exact_velocity(t) result(v)
    real(dp), intent(in) :: t
    real(dp) :: v(2)

    v = 2.0_dp * [-sin(2.0_dp * t), cos(2.0_dp * t)]
  end function exact_velocity

end module problem_conditions
