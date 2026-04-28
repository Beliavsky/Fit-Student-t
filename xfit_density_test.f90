program xfit_density_test
   use iso_fortran_env, only: int32
   use kind_mod, only: dp
   use fit_density_mod, only: fit_density, fit_density_score, fit_density_derivs
   implicit none

   integer, parameter :: nobs = 10**6
   integer, parameter :: nu = 5
   integer, parameter :: seed0 = 97531
   real(dp), parameter :: true_location = 1.25_dp
   real(dp), parameter :: true_scale = 2.50_dp
   logical, parameter :: write_simulated_data = .true.
   logical, parameter :: write_simulated_binary_data = .true.
   character(len=*), parameter :: simulated_data_file = "fit_density_student_t_data.txt"
   character(len=*), parameter :: simulated_binary_data_file = "fit_density_student_t_data.bin"

   real(dp), allocatable :: x(:)
   real(dp) :: location_hat, scale_hat, llf
   real(dp) :: location_hat_score, scale_hat_score, llf_score
   real(dp) :: location_hat_deriv, scale_hat_deriv, llf_deriv
   real(dp) :: elapsed_write, elapsed_binary_write, elapsed_nm, elapsed_score, elapsed_deriv, elapsed_total
   integer :: iter, iter_score, iter_deriv
   integer :: wall_rate, wall_program_start, wall_program_finish
   integer :: wall_fit_start, wall_fit_finish

   call system_clock(wall_program_start, wall_rate)

   allocate(x(nobs))
   call set_random_seed(seed0)
   call simulate_student_t_data(nu, true_location, true_scale, x)
   elapsed_write = 0.0_dp
   elapsed_binary_write = 0.0_dp
   if (write_simulated_data) then
      call system_clock(wall_fit_start)
      call write_simulated_student_t_data(simulated_data_file, x)
      call system_clock(wall_fit_finish)
      elapsed_write = real(wall_fit_finish - wall_fit_start, dp) / real(wall_rate, dp)
   end if
   if (write_simulated_binary_data) then
      call system_clock(wall_fit_start)
      call write_simulated_student_t_binary_data(simulated_binary_data_file, x)
      call system_clock(wall_fit_finish)
      elapsed_binary_write = real(wall_fit_finish - wall_fit_start, dp) / real(wall_rate, dp)
   end if

   call system_clock(wall_fit_start)
   call fit_density(x, standard_student_t_pdf, location_hat, scale_hat, llf, iter)
   call system_clock(wall_fit_finish)
   elapsed_nm = real(wall_fit_finish - wall_fit_start, dp) / real(wall_rate, dp)

   call system_clock(wall_fit_start)
   call fit_density_score(x, standard_student_t_pdf_score, location_hat_score, &
      scale_hat_score, llf_score, iter_score)
   call system_clock(wall_fit_finish)
   elapsed_score = real(wall_fit_finish - wall_fit_start, dp) / real(wall_rate, dp)

   call system_clock(wall_fit_start)
   call fit_density_derivs(x, standard_student_t_pdf_derivs, location_hat_deriv, &
      scale_hat_deriv, llf_deriv, iter_deriv)
   call system_clock(wall_fit_finish)
   elapsed_deriv = real(wall_fit_finish - wall_fit_start, dp) / real(wall_rate, dp)

   call system_clock(wall_program_finish)
   elapsed_total = real(wall_program_finish - wall_program_start, dp) / real(wall_rate, dp)

   print "(A)", "fit_density test: standardized Student-t density"
   print "(A,I0)", "nobs: ", nobs
   print "(A,I0)", "nu: ", nu
   if (write_simulated_data) then
      print "(A,A)", "wrote simulated data to: ", simulated_data_file
      print "(A,F10.6,A)", "data write wall time elapsed: ", elapsed_write, " seconds"
   end if
   if (write_simulated_binary_data) then
      print "(A,A)", "wrote simulated binary data to: ", simulated_binary_data_file
      print "(A,F10.6,A)", "binary data write wall time elapsed: ", elapsed_binary_write, " seconds"
   end if
   print "(/,A)", "Nelder-Mead using density only"
   print "(A,F12.6,A,F12.6)", "location true=", true_location, "  estimated=", location_hat
   print "(A,F12.6,A,F12.6)", "scale true=   ", true_scale, "  estimated=", scale_hat
   print "(A,F0.3)", "log-likelihood: ", llf
   print "(A,I0)", "iterations: ", iter
   print "(A,F10.6,A)", "wall time elapsed: ", elapsed_nm, " seconds"
   print "(/,A)", "BFGS using density and first derivative"
   print "(A,F12.6,A,F12.6)", "location true=", true_location, "  estimated=", location_hat_score
   print "(A,F12.6,A,F12.6)", "scale true=   ", true_scale, "  estimated=", scale_hat_score
   print "(A,F0.3)", "log-likelihood: ", llf_score
   print "(A,I0)", "iterations: ", iter_score
   print "(A,F10.6,A)", "wall time elapsed: ", elapsed_score, " seconds"
   print "(/,A)", "Damped Newton using density and first two derivatives"
   print "(A,F12.6,A,F12.6)", "location true=", true_location, "  estimated=", location_hat_deriv
   print "(A,F12.6,A,F12.6)", "scale true=   ", true_scale, "  estimated=", scale_hat_deriv
   print "(A,F0.3)", "log-likelihood: ", llf_deriv
   print "(A,I0)", "iterations: ", iter_deriv
   print "(A,F10.6,A)", "wall time elapsed: ", elapsed_deriv, " seconds"
   print "(/,A,F10.6,A)", "total wall time elapsed: ", elapsed_total, " seconds"

contains

   real(dp) function standard_student_t_pdf(z)
      !> Student-t density standardized to mean zero and variance one.
      real(dp), intent(in) :: z
      real(dp) :: t, s, log_c

      s = sqrt(real(nu - 2, dp) / real(nu, dp))
      t = z / s
      log_c = log_gamma(0.5_dp * real(nu + 1, dp)) - log_gamma(0.5_dp * real(nu, dp)) - &
         0.5_dp * log(real(nu, dp) * acos(-1.0_dp))
      standard_student_t_pdf = exp(log_c - 0.5_dp * real(nu + 1, dp) * &
         log(1.0_dp + t * t / real(nu, dp))) / s
   end function standard_student_t_pdf

   function standard_student_t_pdf_score(z) result(out)
      !> Standardized Student-t density and its first derivative.
      real(dp), intent(in) :: z
      real(dp) :: out(2)
      real(dp) :: f, score, s, d

      f = standard_student_t_pdf(z)
      s = sqrt(real(nu - 2, dp) / real(nu, dp))
      d = real(nu, dp) * s * s + z * z
      score = -real(nu + 1, dp) * z / d
      out(1) = f
      out(2) = f * score
   end function standard_student_t_pdf_score

   function standard_student_t_pdf_derivs(z) result(out)
      !> Standardized Student-t density and its first two derivatives.
      real(dp), intent(in) :: z
      real(dp) :: out(3)
      real(dp) :: f, score, score_deriv, s, d

      f = standard_student_t_pdf(z)
      s = sqrt(real(nu - 2, dp) / real(nu, dp))
      d = real(nu, dp) * s * s + z * z
      score = -real(nu + 1, dp) * z / d
      score_deriv = -real(nu + 1, dp) * (real(nu, dp) * s * s - z * z) / (d * d)
      out(1) = f
      out(2) = f * score
      out(3) = f * (score_deriv + score * score)
   end function standard_student_t_pdf_derivs

   subroutine simulate_student_t_data(df, location, scale, x)
      !> Draw x = location + scale * z, where z is standardized Student-t.
      integer, intent(in) :: df
      real(dp), intent(in) :: location, scale
      real(dp), intent(out) :: x(:)
      integer :: i, j
      real(dp) :: z, q, g, std_factor

      std_factor = sqrt(real(df - 2, dp) / real(df, dp))
      do i = 1, size(x)
         call random_normal(z)
         q = 0.0_dp
         do j = 1, df
            call random_normal(g)
            q = q + g * g
         end do
         x(i) = location + scale * std_factor * z / sqrt(q / real(df, dp))
      end do
   end subroutine simulate_student_t_data

   subroutine write_simulated_student_t_data(path, x)
      !> Write simulated data with metadata comments followed by one value per row.
      character(len=*), intent(in) :: path
      real(dp), intent(in) :: x(:)
      character(len=8) :: run_date
      character(len=10) :: run_time
      character(len=5) :: run_zone
      integer :: unit, i

      call date_and_time(run_date, run_time, run_zone)
      open(newunit=unit, file=trim(path), status="replace", action="write")
      write(unit,"(A,I0)") "# nobs: ", size(x)
      write(unit,"(A)") "# distribution: standardized Student-t"
      write(unit,"(A,I0)") "# nu: ", nu
      write(unit,"(A,F0.8)") "# location: ", true_location
      write(unit,"(A,F0.8)") "# scale: ", true_scale
      write(unit,"(A,I0)") "# seed: ", seed0
      write(unit,"(A,A4,A,A2,A,A2,A,A2,A,A2,A,A2,A,A)") &
         "# generated_by: xfit_density_test.f90; run_at: ", run_date(1:4), "-", run_date(5:6), "-", &
         run_date(7:8), " ", run_time(1:2), ":", run_time(3:4), ":", run_time(5:6), " ", run_zone
      do i = 1, size(x)
         write(unit,*) x(i)
      end do
      close(unit)
   end subroutine write_simulated_student_t_data

   subroutine write_simulated_student_t_binary_data(path, x)
      !> Write int32 nobs, int32 nu, then real64 observations as an unformatted stream.
      character(len=*), intent(in) :: path
      real(dp), intent(in) :: x(:)
      integer :: unit

      open(newunit=unit, file=trim(path), access="stream", form="unformatted", status="replace", action="write")
      write(unit) int(size(x), int32)
      write(unit) int(nu, int32)
      write(unit) x
      close(unit)
   end subroutine write_simulated_student_t_binary_data

   subroutine set_random_seed(seed)
      !> Initialize the Fortran intrinsic RNG from a scalar integer seed.
      integer, intent(in) :: seed
      integer :: n, i
      integer, allocatable :: seed_vec(:)

      call random_seed(size=n)
      allocate(seed_vec(n))
      do i = 1, n
         seed_vec(i) = seed + 7919 * (i - 1)
      end do
      call random_seed(put=seed_vec)
   end subroutine set_random_seed

   subroutine random_normal(z)
      !> Draw one standard normal variate using the Box-Muller transform.
      real(dp), intent(out) :: z
      real(dp) :: u1, u2
      real(dp), parameter :: two_pi = 6.283185307179586476925286766559005768394_dp

      call random_number(u1)
      call random_number(u2)
      u1 = max(u1, 1.0e-12_dp)
      z = sqrt(-2.0_dp * log(u1)) * cos(two_pi * u2)
   end subroutine random_normal

end program xfit_density_test
