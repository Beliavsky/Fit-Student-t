module fit_t_ctypes_mod
   use iso_c_binding, only: c_double, c_int
   use kind_mod, only: dp
   use fit_density_mod, only: fit_density, fit_density_score, fit_density_derivs
   implicit none
   private
   public :: fit_t_c

   integer :: current_nu = -1

contains

   subroutine fit_t_c(n, x_in, nu, method, location, scale, log_likelihood, n_iter, status) bind(C, name="fit_t_c")
      !> C ABI wrapper for fixed-DOF standardized Student-t location/scale fitting.
      integer(c_int), value, intent(in) :: n, nu, method
      real(c_double), intent(in) :: x_in(*)
      real(c_double), intent(out) :: location, scale, log_likelihood
      integer(c_int), intent(out) :: n_iter, status

      real(dp), allocatable :: x(:)
      integer :: i, iter

      location = 0.0_c_double
      scale = 0.0_c_double
      log_likelihood = 0.0_c_double
      n_iter = 0_c_int
      status = 0_c_int

      if (n <= 0_c_int) then
         status = 1_c_int
         return
      end if
      if (nu <= 2_c_int) then
         status = 2_c_int
         return
      end if
      if (method < 0_c_int .or. method > 2_c_int) then
         status = 3_c_int
         return
      end if

      current_nu = int(nu)
      allocate(x(int(n)))
      do i = 1, int(n)
         x(i) = x_in(i)
      end do

      select case (method)
      case (0)
         call fit_density(x, standard_student_t_pdf, location, scale, log_likelihood, iter)
      case (1)
         call fit_density_score(x, standard_student_t_pdf_score, location, scale, log_likelihood, iter)
      case (2)
         call fit_density_derivs(x, standard_student_t_pdf_derivs, location, scale, log_likelihood, iter)
      end select
      n_iter = int(iter, c_int)
   end subroutine fit_t_c

   real(dp) function standard_student_t_pdf(z)
      !> Student-t density standardized to mean zero and variance one.
      real(dp), intent(in) :: z
      real(dp) :: t, s, log_c

      s = sqrt(real(current_nu - 2, dp) / real(current_nu, dp))
      t = z / s
      log_c = log_gamma(0.5_dp * real(current_nu + 1, dp)) - log_gamma(0.5_dp * real(current_nu, dp)) - &
         0.5_dp * log(real(current_nu, dp) * acos(-1.0_dp))
      standard_student_t_pdf = exp(log_c - 0.5_dp * real(current_nu + 1, dp) * &
         log(1.0_dp + t * t / real(current_nu, dp))) / s
   end function standard_student_t_pdf

   function standard_student_t_pdf_score(z) result(out)
      !> Standardized Student-t density and its first derivative.
      real(dp), intent(in) :: z
      real(dp) :: out(2)
      real(dp) :: f, score, s, d

      f = standard_student_t_pdf(z)
      s = sqrt(real(current_nu - 2, dp) / real(current_nu, dp))
      d = real(current_nu, dp) * s * s + z * z
      score = -real(current_nu + 1, dp) * z / d
      out(1) = f
      out(2) = f * score
   end function standard_student_t_pdf_score

   function standard_student_t_pdf_derivs(z) result(out)
      !> Standardized Student-t density and its first two derivatives.
      real(dp), intent(in) :: z
      real(dp) :: out(3)
      real(dp) :: f, score, score_deriv, s, d

      f = standard_student_t_pdf(z)
      s = sqrt(real(current_nu - 2, dp) / real(current_nu, dp))
      d = real(current_nu, dp) * s * s + z * z
      score = -real(current_nu + 1, dp) * z / d
      score_deriv = -real(current_nu + 1, dp) * (real(current_nu, dp) * s * s - z * z) / (d * d)
      out(1) = f
      out(2) = f * score
      out(3) = f * (score_deriv + score * score)
   end function standard_student_t_pdf_derivs

end module fit_t_ctypes_mod
