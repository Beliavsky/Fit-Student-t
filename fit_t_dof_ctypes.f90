module fit_t_dof_ctypes_mod
   use iso_c_binding, only: c_double, c_int
   use kind_mod, only: dp
   implicit none
   private
   public :: fit_t_dof_c

   integer, parameter :: npar = 3

contains

   subroutine fit_t_dof_c(n, x_in, method, initial_dof, location, scale, dof, log_likelihood, n_iter, status) &
      bind(C, name="fit_t_dof_c")
      !> C ABI wrapper for standardized Student-t location/scale/DOF fitting.
      integer(c_int), value, intent(in) :: n, method
      real(c_double), intent(in) :: x_in(*)
      real(c_double), value, intent(in) :: initial_dof
      real(c_double), intent(out) :: location, scale, dof, log_likelihood
      integer(c_int), intent(out) :: n_iter, status

      real(dp), allocatable :: x(:)
      real(dp) :: theta(npar), nll
      integer :: i, iter

      location = 0.0_c_double
      scale = 0.0_c_double
      dof = 0.0_c_double
      log_likelihood = 0.0_c_double
      n_iter = 0_c_int
      status = 0_c_int

      if (n <= 0_c_int) then
         status = 1_c_int
         return
      end if
      if (initial_dof <= 2.0_c_double) then
         status = 2_c_int
         return
      end if
      if (method < 0_c_int .or. method > 2_c_int) then
         status = 3_c_int
         return
      end if

      allocate(x(int(n)))
      do i = 1, int(n)
         x(i) = x_in(i)
      end do

      theta = initial_theta(x, real(initial_dof, dp))
      select case (method)
      case (0)
         call fit_nelder_mead(x, theta, nll, iter)
      case (1)
         call fit_bfgs(x, theta, nll, iter)
      case (2)
         call fit_newton(x, theta, nll, iter)
      end select

      location = theta(1)
      scale = exp(theta(2))
      dof = 2.0_dp + exp(theta(3))
      log_likelihood = -nll
      n_iter = int(iter, c_int)
   end subroutine fit_t_dof_c

   function initial_theta(x, initial_dof) result(theta)
      real(dp), intent(in) :: x(:), initial_dof
      real(dp) :: theta(npar), mean_x, sd_x

      mean_x = sum(x) / real(size(x), dp)
      sd_x = sqrt(max(sum((x - mean_x)**2) / max(1.0_dp, real(size(x) - 1, dp)), 1.0e-12_dp))
      theta = [mean_x, log(sd_x), log(initial_dof - 2.0_dp)]
   end function initial_theta

   subroutine fit_nelder_mead(x, theta, nll, n_iter)
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: theta(npar)
      real(dp), intent(out) :: nll
      integer, intent(out) :: n_iter

      integer, parameter :: max_iter = 800
      real(dp), parameter :: alpha = 1.0_dp, gamma = 2.0_dp, rho = 0.5_dp, sigma = 0.5_dp
      real(dp), parameter :: tol = 1.0e-8_dp
      real(dp) :: simplex(npar, npar + 1), values(npar + 1), centroid(npar)
      real(dp) :: xr(npar), xe(npar), xc(npar), fr, fe, fc
      integer :: i, iter, ilo(npar + 1)

      simplex(:, 1) = theta
      do i = 1, npar
         simplex(:, i + 1) = theta
         simplex(i, i + 1) = simplex(i, i + 1) + 0.05_dp * max(1.0_dp, abs(theta(i)))
      end do
      do i = 1, npar + 1
         values(i) = neg_loglik_value(x, simplex(:, i))
      end do

      do iter = 1, max_iter
         ilo = sort_indices(values)
         simplex = simplex(:, ilo)
         values = values(ilo)
         if (maxval(abs(values - values(1))) < tol * (1.0_dp + abs(values(1)))) exit

         centroid = sum(simplex(:, 1:npar), dim=2) / real(npar, dp)
         xr = centroid + alpha * (centroid - simplex(:, npar + 1))
         fr = neg_loglik_value(x, xr)
         if (fr < values(1)) then
            xe = centroid + gamma * (xr - centroid)
            fe = neg_loglik_value(x, xe)
            if (fe < fr) then
               simplex(:, npar + 1) = xe
               values(npar + 1) = fe
            else
               simplex(:, npar + 1) = xr
               values(npar + 1) = fr
            end if
         else if (fr < values(npar)) then
            simplex(:, npar + 1) = xr
            values(npar + 1) = fr
         else
            if (fr < values(npar + 1)) then
               xc = centroid + rho * (xr - centroid)
            else
               xc = centroid + rho * (simplex(:, npar + 1) - centroid)
            end if
            fc = neg_loglik_value(x, xc)
            if (fc < min(fr, values(npar + 1))) then
               simplex(:, npar + 1) = xc
               values(npar + 1) = fc
            else
               do i = 2, npar + 1
                  simplex(:, i) = simplex(:, 1) + sigma * (simplex(:, i) - simplex(:, 1))
                  values(i) = neg_loglik_value(x, simplex(:, i))
               end do
            end if
         end if
      end do

      ilo = sort_indices(values)
      theta = simplex(:, ilo(1))
      nll = values(ilo(1))
      n_iter = iter - 1
   end subroutine fit_nelder_mead

   subroutine fit_bfgs(x, theta, nll, n_iter)
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: theta(npar)
      real(dp), intent(out) :: nll
      integer, intent(out) :: n_iter

      integer, parameter :: max_iter = 200
      real(dp), parameter :: grad_tol = 1.0e-7_dp, step_tol = 1.0e-9_dp
      real(dp) :: grad(npar), grad_new(npar), h_inv(npar, npar), direction(npar), trial(npar)
      real(dp) :: svec(npar), yvec(npar), hy(npar), trial_nll, step_scale, sy, yhy, rho_bfgs
      integer :: iter

      h_inv = identity_matrix()
      call neg_loglik_grad(x, theta, nll, grad)
      do iter = 1, max_iter
         if (sqrt(sum(grad * grad)) < grad_tol * (1.0_dp + abs(nll))) exit
         direction = -matmul(h_inv, grad)
         if (sum(direction * grad) >= 0.0_dp) direction = -grad / max(1.0_dp, sqrt(sum(grad * grad)))

         step_scale = 1.0_dp
         do
            trial = theta + step_scale * direction
            trial_nll = neg_loglik_value(x, trial)
            if (trial_nll <= nll + 1.0e-4_dp * step_scale * sum(grad * direction) .or. step_scale < 1.0e-8_dp) exit
            step_scale = 0.5_dp * step_scale
         end do
         if (maxval(abs(step_scale * direction)) < step_tol * (1.0_dp + maxval(abs(theta)))) exit

         call neg_loglik_grad(x, trial, trial_nll, grad_new)
         svec = trial - theta
         yvec = grad_new - grad
         sy = sum(svec * yvec)
         if (sy > 1.0e-12_dp) then
            hy = matmul(h_inv, yvec)
            yhy = sum(yvec * hy)
            rho_bfgs = 1.0_dp / sy
            h_inv = h_inv + ((sy + yhy) * rho_bfgs * rho_bfgs) * outer_product(svec, svec) - &
               rho_bfgs * (outer_product(hy, svec) + outer_product(svec, hy))
         else
            h_inv = identity_matrix()
         end if
         theta = trial
         nll = trial_nll
         grad = grad_new
      end do
      n_iter = iter - 1
   end subroutine fit_bfgs

   subroutine fit_newton(x, theta, nll, n_iter)
      real(dp), intent(in) :: x(:)
      real(dp), intent(inout) :: theta(npar)
      real(dp), intent(out) :: nll
      integer, intent(out) :: n_iter

      integer, parameter :: max_iter = 100
      real(dp), parameter :: grad_tol = 1.0e-7_dp, step_tol = 1.0e-9_dp
      real(dp) :: grad(npar), hess(npar, npar), step(npar), trial(npar), trial_nll, step_scale
      integer :: iter

      call neg_loglik_grad_hess(x, theta, nll, grad, hess)
      do iter = 1, max_iter
         if (sqrt(sum(grad * grad)) < grad_tol * (1.0_dp + abs(nll))) exit
         if (.not. solve_spd3(hess, -grad, step)) step = -grad / max(1.0_dp, sqrt(sum(grad * grad)))
         step_scale = 1.0_dp
         do
            trial = theta + step_scale * step
            trial_nll = neg_loglik_value(x, trial)
            if (trial_nll < nll .or. step_scale < 1.0e-8_dp) exit
            step_scale = 0.5_dp * step_scale
         end do
         if (maxval(abs(step_scale * step)) < step_tol * (1.0_dp + maxval(abs(theta)))) exit
         theta = trial
         call neg_loglik_grad_hess(x, theta, nll, grad, hess)
      end do
      n_iter = iter - 1
   end subroutine fit_newton

   real(dp) function neg_loglik_value(x, theta)
      real(dp), intent(in) :: x(:), theta(npar)
      real(dp) :: location, scale, dof, z
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      dof = 2.0_dp + exp(theta(3))
      neg_loglik_value = real(size(x), dp) * log(scale)
      do i = 1, size(x)
         z = (x(i) - location) / scale
         neg_loglik_value = neg_loglik_value - student_t_logpdf(z, dof)
      end do
   end function neg_loglik_value

   subroutine neg_loglik_grad(x, theta, nll, grad)
      real(dp), intent(in) :: x(:), theta(npar)
      real(dp), intent(out) :: nll, grad(npar)
      real(dp) :: hess(npar, npar)
      call neg_loglik_grad_hess(x, theta, nll, grad, hess)
   end subroutine neg_loglik_grad

   subroutine neg_loglik_grad_hess(x, theta, nll, grad, hess)
      real(dp), intent(in) :: x(:), theta(npar)
      real(dp), intent(out) :: nll, grad(npar), hess(npar, npar)
      real(dp) :: location, scale, dof, eta_deriv, z
      real(dp) :: ell, ell_z, ell_zz, ell_v, ell_zv, ell_vv
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      eta_deriv = exp(theta(3))
      dof = 2.0_dp + eta_deriv
      nll = real(size(x), dp) * log(scale)
      grad = [0.0_dp, real(size(x), dp), 0.0_dp]
      hess = 0.0_dp

      do i = 1, size(x)
         z = (x(i) - location) / scale
         call student_t_logpdf_derivs(z, dof, ell, ell_z, ell_zz, ell_v, ell_zv, ell_vv)
         nll = nll - ell
         grad(1) = grad(1) + ell_z / scale
         grad(2) = grad(2) + z * ell_z
         grad(3) = grad(3) - ell_v * eta_deriv

         hess(1,1) = hess(1,1) - ell_zz / (scale * scale)
         hess(1,2) = hess(1,2) - (ell_z + z * ell_zz) / scale
         hess(2,2) = hess(2,2) - (z * ell_z + z * z * ell_zz)
         hess(1,3) = hess(1,3) + ell_zv * eta_deriv / scale
         hess(2,3) = hess(2,3) + z * ell_zv * eta_deriv
         hess(3,3) = hess(3,3) - (ell_vv * eta_deriv * eta_deriv + ell_v * eta_deriv)
      end do
      hess(2,1) = hess(1,2)
      hess(3,1) = hess(1,3)
      hess(3,2) = hess(2,3)
   end subroutine neg_loglik_grad_hess

   real(dp) function student_t_logpdf(z, dof)
      real(dp), intent(in) :: z, dof
      real(dp) :: q, a

      a = dof - 2.0_dp
      q = a + z * z
      student_t_logpdf = log_gamma(0.5_dp * (dof + 1.0_dp)) - log_gamma(0.5_dp * dof) - &
         0.5_dp * log(acos(-1.0_dp)) - 0.5_dp * log(a) - 0.5_dp * (dof + 1.0_dp) * log(q / a)
   end function student_t_logpdf

   subroutine student_t_logpdf_derivs(z, dof, ell, ell_z, ell_zz, ell_v, ell_zv, ell_vv)
      real(dp), intent(in) :: z, dof
      real(dp), intent(out) :: ell, ell_z, ell_zz, ell_v, ell_zv, ell_vv
      real(dp) :: a, q, b

      a = dof - 2.0_dp
      q = a + z * z
      b = 1.0_dp / q - 1.0_dp / a
      ell = student_t_logpdf(z, dof)
      ell_z = -(dof + 1.0_dp) * z / q
      ell_zz = -(dof + 1.0_dp) * (a - z * z) / (q * q)
      ell_v = 0.5_dp * digamma_approx(0.5_dp * (dof + 1.0_dp)) - 0.5_dp * digamma_approx(0.5_dp * dof) - &
         0.5_dp / a - 0.5_dp * log(q / a) - 0.5_dp * (dof + 1.0_dp) * b
      ell_zv = z * ((dof + 1.0_dp) / (q * q) - 1.0_dp / q)
      ell_vv = 0.25_dp * trigamma_approx(0.5_dp * (dof + 1.0_dp)) - 0.25_dp * trigamma_approx(0.5_dp * dof) + &
         0.5_dp / (a * a) - b - 0.5_dp * (dof + 1.0_dp) * (-1.0_dp / (q * q) + 1.0_dp / (a * a))
   end subroutine student_t_logpdf_derivs

   real(dp) function digamma_approx(x_in)
      real(dp), intent(in) :: x_in
      real(dp) :: x, inv, inv2

      x = x_in
      digamma_approx = 0.0_dp
      do while (x < 8.0_dp)
         digamma_approx = digamma_approx - 1.0_dp / x
         x = x + 1.0_dp
      end do
      inv = 1.0_dp / x
      inv2 = inv * inv
      digamma_approx = digamma_approx + log(x) - 0.5_dp * inv - inv2 * &
         (1.0_dp / 12.0_dp - inv2 * (1.0_dp / 120.0_dp - inv2 * (1.0_dp / 252.0_dp - inv2 / 240.0_dp)))
   end function digamma_approx

   real(dp) function trigamma_approx(x_in)
      real(dp), intent(in) :: x_in
      real(dp) :: x, inv, inv2

      x = x_in
      trigamma_approx = 0.0_dp
      do while (x < 8.0_dp)
         trigamma_approx = trigamma_approx + 1.0_dp / (x * x)
         x = x + 1.0_dp
      end do
      inv = 1.0_dp / x
      inv2 = inv * inv
      trigamma_approx = trigamma_approx + inv + 0.5_dp * inv2 + inv * inv2 * &
         (1.0_dp / 6.0_dp - inv2 * (1.0_dp / 30.0_dp - inv2 * (1.0_dp / 42.0_dp - inv2 / 30.0_dp)))
   end function trigamma_approx

   function sort_indices(values) result(indices)
      real(dp), intent(in) :: values(:)
      integer :: indices(size(values)), i, j, tmp

      indices = [(i, i = 1, size(values))]
      do i = 2, size(values)
         tmp = indices(i)
         j = i - 1
         do while (j >= 1)
            if (values(indices(j)) <= values(tmp)) exit
            indices(j + 1) = indices(j)
            j = j - 1
         end do
         indices(j + 1) = tmp
      end do
   end function sort_indices

   function identity_matrix() result(mat)
      real(dp) :: mat(npar, npar)
      integer :: i
      mat = 0.0_dp
      do i = 1, npar
         mat(i, i) = 1.0_dp
      end do
   end function identity_matrix

   function outer_product(a, b) result(out)
      real(dp), intent(in) :: a(npar), b(npar)
      real(dp) :: out(npar, npar)
      integer :: i
      do i = 1, npar
         out(i, :) = a(i) * b
      end do
   end function outer_product

   logical function solve_spd3(a, b, x)
      real(dp), intent(in) :: a(npar, npar), b(npar)
      real(dp), intent(out) :: x(npar)
      real(dp) :: m(npar, npar), rhs(npar), factor, pivot
      integer :: i, j, k

      m = a
      rhs = b
      solve_spd3 = .false.
      do k = 1, npar - 1
         pivot = m(k, k)
         if (pivot <= 1.0e-12_dp) return
         do i = k + 1, npar
            factor = m(i, k) / pivot
            m(i, k:npar) = m(i, k:npar) - factor * m(k, k:npar)
            rhs(i) = rhs(i) - factor * rhs(k)
         end do
      end do
      if (m(npar, npar) <= 1.0e-12_dp) return
      do i = npar, 1, -1
         x(i) = rhs(i)
         do j = i + 1, npar
            x(i) = x(i) - m(i, j) * x(j)
         end do
         x(i) = x(i) / m(i, i)
      end do
      solve_spd3 = .true.
   end function solve_spd3

end module fit_t_dof_ctypes_mod
