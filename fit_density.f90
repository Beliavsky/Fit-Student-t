module fit_density_mod
   use kind_mod, only: dp
   implicit none
   private
   public :: density_pdf, density_pdf_score, density_pdf_derivs
   public :: fit_density, fit_density_score, fit_density_derivs

   abstract interface
      real(dp) function density_pdf(z)
         import :: dp
         real(dp), intent(in) :: z
      end function density_pdf

      function density_pdf_derivs(z) result(out)
         import :: dp
         real(dp), intent(in) :: z
         real(dp) :: out(3)
      end function density_pdf_derivs

      function density_pdf_score(z) result(out)
         import :: dp
         real(dp), intent(in) :: z
         real(dp) :: out(2)
      end function density_pdf_score
   end interface

contains

   subroutine fit_density(x, pdf, location, scale, log_likelihood, n_iter)
      !> Fit location and scale by maximum likelihood for a standardized density.
      !!
      !! The caller supplies a normalized probability density function with
      !! mean zero and variance one. This routine estimates location and
      !! positive scale in x = location + scale * z by maximizing
      !! sum(log(pdf((x - location) / scale) / scale)).
      real(dp), intent(in) :: x(:)
      procedure(density_pdf) :: pdf
      real(dp), intent(out) :: location, scale
      real(dp), intent(out), optional :: log_likelihood
      integer, intent(out), optional :: n_iter

      integer, parameter :: ndim = 2, max_iter = 500
      real(dp), parameter :: tol = 1.0e-8_dp
      real(dp) :: simplex(ndim, ndim + 1), fval(ndim + 1)
      real(dp) :: centroid(ndim), xr(ndim), xe(ndim), xc(ndim)
      real(dp) :: fr, fe, fc, fspread, xspread, step_loc, step_log_scale
      real(dp) :: xmean, xsd
      integer :: iter, ilo, ihi, inext, j

      call initial_moments(x, xmean, xsd)
      step_loc = max(0.10_dp * xsd, 1.0e-3_dp)
      step_log_scale = 0.10_dp

      simplex(:,1) = [xmean, log(xsd)]
      simplex(:,2) = [xmean + step_loc, log(xsd)]
      simplex(:,3) = [xmean, log(xsd) + step_log_scale]
      do j = 1, ndim + 1
         fval(j) = neg_loglik(x, pdf, simplex(:,j))
      end do

      do iter = 1, max_iter
         call order_simplex(fval, ilo, ihi, inext)
         fspread = maxval(abs(fval - fval(ilo)))
         xspread = maxval(abs(simplex - spread(simplex(:,ilo), 2, ndim + 1)))
         if (fspread < tol * (1.0_dp + abs(fval(ilo))) .and. xspread < sqrt(tol)) exit

         centroid = 0.0_dp
         do j = 1, ndim + 1
            if (j /= ihi) centroid = centroid + simplex(:,j)
         end do
         centroid = centroid / real(ndim, dp)

         xr = centroid + (centroid - simplex(:,ihi))
         fr = neg_loglik(x, pdf, xr)
         if (fr < fval(ilo)) then
            xe = centroid + 2.0_dp * (xr - centroid)
            fe = neg_loglik(x, pdf, xe)
            if (fe < fr) then
               simplex(:,ihi) = xe
               fval(ihi) = fe
            else
               simplex(:,ihi) = xr
               fval(ihi) = fr
            end if
         else if (fr < fval(inext)) then
            simplex(:,ihi) = xr
            fval(ihi) = fr
         else
            if (fr < fval(ihi)) then
               xc = centroid + 0.5_dp * (xr - centroid)
            else
               xc = centroid + 0.5_dp * (simplex(:,ihi) - centroid)
            end if
            fc = neg_loglik(x, pdf, xc)
            if (fc < min(fr, fval(ihi))) then
               simplex(:,ihi) = xc
               fval(ihi) = fc
            else
               do j = 1, ndim + 1
                  if (j == ilo) cycle
                  simplex(:,j) = simplex(:,ilo) + 0.5_dp * (simplex(:,j) - simplex(:,ilo))
                  fval(j) = neg_loglik(x, pdf, simplex(:,j))
               end do
            end if
         end if
      end do

      call order_simplex(fval, ilo, ihi, inext)
      if (ihi == 0 .or. inext == 0) continue
      location = simplex(1,ilo)
      scale = exp(simplex(2,ilo))
      if (present(log_likelihood)) log_likelihood = -fval(ilo)
      if (present(n_iter)) n_iter = min(iter, max_iter)
   end subroutine fit_density

   subroutine fit_density_score(x, pdf_score, location, scale, log_likelihood, n_iter)
      !> Fit location and scale using density values plus the first derivative.
      !!
      !! The supplied function returns [f(z), f'(z)] for a normalized density.
      !! Optimization uses BFGS on theta = [location, log(scale)] with a
      !! backtracking line search for the negative log likelihood.
      real(dp), intent(in) :: x(:)
      procedure(density_pdf_score) :: pdf_score
      real(dp), intent(out) :: location, scale
      real(dp), intent(out), optional :: log_likelihood
      integer, intent(out), optional :: n_iter

      integer, parameter :: max_iter = 200
      real(dp), parameter :: grad_tol = 1.0e-7_dp, step_tol = 1.0e-9_dp
      real(dp) :: theta(2), trial(2), grad(2), grad_new(2), h_inv(2,2)
      real(dp) :: direction(2), svec(2), yvec(2), hy(2)
      real(dp) :: nll, trial_nll, step_scale, grad_norm, sy, yhy, rho
      real(dp) :: xmean, xsd
      integer :: iter, n_backtrack

      call initial_moments(x, xmean, xsd)
      theta = [xmean, log(xsd)]
      call neg_loglik_score(x, pdf_score, theta, nll, grad)
      h_inv = 0.0_dp
      h_inv(1,1) = max(xsd * xsd / real(size(x), dp), 1.0e-6_dp)
      h_inv(2,2) = 1.0_dp / real(max(1, 2 * size(x)), dp)

      do iter = 1, max_iter
         grad_norm = sqrt(sum(grad * grad))
         if (grad_norm < grad_tol * (1.0_dp + abs(nll))) exit
         direction = -matmul(h_inv, grad)
         if (sum(direction * grad) >= 0.0_dp) direction = -grad / max(1.0_dp, grad_norm)

         step_scale = 1.0_dp
         do n_backtrack = 1, 40
            trial = theta + step_scale * direction
            trial_nll = neg_loglik_score_value(x, pdf_score, trial)
            if (trial_nll < nll) exit
            step_scale = 0.5_dp * step_scale
         end do
         if (trial_nll >= nll) exit

         call neg_loglik_score(x, pdf_score, trial, trial_nll, grad_new)
         svec = trial - theta
         yvec = grad_new - grad
         sy = sum(svec * yvec)
         if (sy > 1.0e-12_dp) then
            hy = matmul(h_inv, yvec)
            yhy = sum(yvec * hy)
            rho = (sy + yhy) / (sy * sy)
            h_inv = h_inv + rho * outer_product(svec, svec) - &
               (outer_product(hy, svec) + outer_product(svec, hy)) / sy
         else
            h_inv = 0.0_dp
            h_inv(1,1) = max(xsd * xsd / real(size(x), dp), 1.0e-6_dp)
            h_inv(2,2) = 1.0_dp / real(max(1, 2 * size(x)), dp)
         end if

         theta = trial
         nll = trial_nll
         grad = grad_new
         if (sqrt(sum(svec * svec)) < step_tol * (1.0_dp + sqrt(sum(theta * theta)))) exit
      end do

      location = theta(1)
      scale = exp(theta(2))
      if (present(log_likelihood)) log_likelihood = -nll
      if (present(n_iter)) n_iter = min(iter, max_iter)
   end subroutine fit_density_score

   subroutine fit_density_derivs(x, pdf_derivs, location, scale, log_likelihood, n_iter)
      !> Fit location and scale using density values plus first and second derivatives.
      !!
      !! The supplied function returns [f(z), f'(z), f''(z)] for a normalized
      !! density with mean zero and variance one. Optimization is damped Newton
      !! on theta = [location, log(scale)] for the negative log likelihood.
      real(dp), intent(in) :: x(:)
      procedure(density_pdf_derivs) :: pdf_derivs
      real(dp), intent(out) :: location, scale
      real(dp), intent(out), optional :: log_likelihood
      integer, intent(out), optional :: n_iter

      integer, parameter :: max_iter = 100
      real(dp), parameter :: grad_tol = 1.0e-7_dp, step_tol = 1.0e-9_dp
      real(dp) :: theta(2), grad(2), hess(2,2), step(2), trial(2)
      real(dp) :: nll, trial_nll, det, step_scale, grad_norm, step_norm
      real(dp) :: xmean, xsd
      integer :: iter, n_backtrack
      logical :: used_newton

      call initial_moments(x, xmean, xsd)
      theta = [xmean, log(xsd)]
      call neg_loglik_derivs(x, pdf_derivs, theta, nll, grad, hess)

      do iter = 1, max_iter
         grad_norm = sqrt(sum(grad * grad))
         if (grad_norm < grad_tol * (1.0_dp + abs(nll))) exit

         det = hess(1,1) * hess(2,2) - hess(1,2) * hess(2,1)
         used_newton = hess(1,1) > 0.0_dp .and. det > 1.0e-14_dp
         if (used_newton) then
            step(1) = (-hess(2,2) * grad(1) + hess(1,2) * grad(2)) / det
            step(2) = ( hess(2,1) * grad(1) - hess(1,1) * grad(2)) / det
         else
            step = -grad / max(1.0_dp, grad_norm)
         end if

         step_scale = 1.0_dp
         do n_backtrack = 1, 40
            trial = theta + step_scale * step
            trial_nll = neg_loglik_derivs_value(x, pdf_derivs, trial)
            if (trial_nll < nll) exit
            step_scale = 0.5_dp * step_scale
         end do

         if (trial_nll >= nll) exit
         step_norm = sqrt(sum((step_scale * step)**2))
         theta = trial
         call neg_loglik_derivs(x, pdf_derivs, theta, nll, grad, hess)
         if (step_norm < step_tol * (1.0_dp + sqrt(sum(theta * theta)))) exit
      end do

      location = theta(1)
      scale = exp(theta(2))
      if (present(log_likelihood)) log_likelihood = -nll
      if (present(n_iter)) n_iter = min(iter, max_iter)
   end subroutine fit_density_derivs

   real(dp) function neg_loglik(x, pdf, theta)
      !> Negative log likelihood for location and log-scale parameters.
      real(dp), intent(in) :: x(:), theta(:)
      procedure(density_pdf) :: pdf
      real(dp) :: location, scale, z, f
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      neg_loglik = real(size(x), dp) * log(scale)
      do i = 1, size(x)
         z = (x(i) - location) / scale
         f = max(pdf(z), tiny(1.0_dp))
         neg_loglik = neg_loglik - log(f)
      end do
   end function neg_loglik

   subroutine neg_loglik_score(x, pdf_score, theta, nll, grad)
      !> Negative log likelihood and gradient for location/log-scale.
      real(dp), intent(in) :: x(:), theta(:)
      procedure(density_pdf_score) :: pdf_score
      real(dp), intent(out) :: nll, grad(2)
      real(dp) :: location, scale, z, vals(2), f, score
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      nll = real(size(x), dp) * log(scale)
      grad = [0.0_dp, real(size(x), dp)]
      do i = 1, size(x)
         z = (x(i) - location) / scale
         vals = pdf_score(z)
         f = max(vals(1), tiny(1.0_dp))
         score = vals(2) / f
         nll = nll - log(f)
         grad(1) = grad(1) + score / scale
         grad(2) = grad(2) + z * score
      end do
   end subroutine neg_loglik_score

   real(dp) function neg_loglik_score_value(x, pdf_score, theta)
      !> Negative log likelihood value using a density/first-derivative callback.
      real(dp), intent(in) :: x(:), theta(:)
      procedure(density_pdf_score) :: pdf_score
      real(dp) :: location, scale, z, vals(2), f
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      neg_loglik_score_value = real(size(x), dp) * log(scale)
      do i = 1, size(x)
         z = (x(i) - location) / scale
         vals = pdf_score(z)
         f = max(vals(1), tiny(1.0_dp))
         neg_loglik_score_value = neg_loglik_score_value - log(f)
      end do
   end function neg_loglik_score_value

   subroutine neg_loglik_derivs(x, pdf_derivs, theta, nll, grad, hess)
      !> Negative log likelihood, gradient, and Hessian for location/log-scale.
      real(dp), intent(in) :: x(:), theta(:)
      procedure(density_pdf_derivs) :: pdf_derivs
      real(dp), intent(out) :: nll, grad(2), hess(2,2)
      real(dp) :: location, scale, z, vals(3), f, score, score_deriv
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      nll = real(size(x), dp) * log(scale)
      grad = [0.0_dp, real(size(x), dp)]
      hess = 0.0_dp

      do i = 1, size(x)
         z = (x(i) - location) / scale
         vals = pdf_derivs(z)
         f = max(vals(1), tiny(1.0_dp))
         score = vals(2) / f
         score_deriv = vals(3) / f - score * score

         nll = nll - log(f)
         grad(1) = grad(1) + score / scale
         grad(2) = grad(2) + z * score
         hess(1,1) = hess(1,1) - score_deriv / (scale * scale)
         hess(1,2) = hess(1,2) - (score + z * score_deriv) / scale
         hess(2,2) = hess(2,2) - (z * score + z * z * score_deriv)
      end do
      hess(2,1) = hess(1,2)
   end subroutine neg_loglik_derivs

   real(dp) function neg_loglik_derivs_value(x, pdf_derivs, theta)
      !> Negative log likelihood value using a density-derivative callback.
      real(dp), intent(in) :: x(:), theta(:)
      procedure(density_pdf_derivs) :: pdf_derivs
      real(dp) :: location, scale, z, vals(3), f
      integer :: i

      location = theta(1)
      scale = exp(theta(2))
      neg_loglik_derivs_value = real(size(x), dp) * log(scale)
      do i = 1, size(x)
         z = (x(i) - location) / scale
         vals = pdf_derivs(z)
         f = max(vals(1), tiny(1.0_dp))
         neg_loglik_derivs_value = neg_loglik_derivs_value - log(f)
      end do
   end function neg_loglik_derivs_value

   subroutine initial_moments(x, xmean, xsd)
      !> Compute stable starting values from sample mean and standard deviation.
      real(dp), intent(in) :: x(:)
      real(dp), intent(out) :: xmean, xsd
      real(dp) :: var
      integer :: n

      n = size(x)
      if (n <= 0) error stop "fit_density requires at least one observation"
      xmean = sum(x) / real(n, dp)
      if (n > 1) then
         var = sum((x - xmean)**2) / real(n - 1, dp)
      else
         var = 1.0_dp
      end if
      xsd = sqrt(max(var, 1.0e-12_dp))
   end subroutine initial_moments

   subroutine order_simplex(fval, ilo, ihi, inext)
      !> Return indices of the best, worst, and second-worst simplex points.
      real(dp), intent(in) :: fval(:)
      integer, intent(out) :: ilo, ihi, inext
      integer :: j

      ilo = 1
      ihi = 1
      do j = 2, size(fval)
         if (fval(j) < fval(ilo)) ilo = j
         if (fval(j) > fval(ihi)) ihi = j
      end do

      inext = 0
      do j = 1, size(fval)
         if (j == ihi) cycle
         if (inext == 0) then
            inext = j
         else if (fval(j) > fval(inext)) then
            inext = j
         end if
      end do
   end subroutine order_simplex

   pure function outer_product(a, b) result(out)
      !> Return a 2-by-2 outer product.
      real(dp), intent(in) :: a(2), b(2)
      real(dp) :: out(2,2)

      out(1,1) = a(1) * b(1)
      out(1,2) = a(1) * b(2)
      out(2,1) = a(2) * b(1)
      out(2,2) = a(2) * b(2)
   end function outer_product

end module fit_density_mod
