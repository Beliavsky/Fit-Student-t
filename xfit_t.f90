!> Fit fixed-DOF standardized Student-t location and scale from a data file.
!!
!! The input file contains one observation per row and metadata comments that
!! begin with "#". The "# nu: ..." metadata line supplies the fixed Student-t
!! degrees of freedom. Compile-time toggles select density-only Nelder-Mead,
!! first-derivative BFGS, and first/second-derivative damped Newton fits.
program xfit_t
   use iso_fortran_env, only: int32
   use kind_mod, only: dp
   use fit_density_mod, only: fit_density, fit_density_score, fit_density_derivs
   implicit none

   character(len=*), parameter :: default_infile = "fit_density_student_t_data.bin"
   logical, parameter :: run_density_only = .true.
   logical, parameter :: run_first_derivative = .true.
   logical, parameter :: run_second_derivative = .true.

   character(len=512) :: infile
   real(dp), allocatable :: x(:)
   real(dp) :: location_hat, scale_hat, llf
   real(dp) :: elapsed_read, elapsed_fit, elapsed_total
   integer :: nu, iter
   integer :: wall_rate, wall_program_start, wall_program_finish
   integer :: wall_start, wall_finish

   call system_clock(wall_program_start, wall_rate)

   call get_command_argument(1, infile)
   if (len_trim(infile) == 0) infile = default_infile

   call system_clock(wall_start)
   call read_student_t_file(trim(infile), x, nu)
   call system_clock(wall_finish)
   elapsed_read = real(wall_finish - wall_start, dp) / real(wall_rate, dp)

   print "(A)", "xfit_t: fixed-nu standardized Student-t MLE"
   print "(A,A)", "data file: ", trim(infile)
   print "(A,I0)", "nobs: ", size(x)
   print "(A,I0)", "nu: ", nu

   if (run_density_only) then
      call system_clock(wall_start)
      call fit_density(x, standard_student_t_pdf, location_hat, scale_hat, llf, iter)
      call system_clock(wall_finish)
      elapsed_fit = real(wall_finish - wall_start, dp) / real(wall_rate, dp)
      print "(/,A)", "Nelder-Mead using density only"
      call print_fit_result(location_hat, scale_hat, llf, iter, elapsed_fit)
   end if

   if (run_first_derivative) then
      call system_clock(wall_start)
      call fit_density_score(x, standard_student_t_pdf_score, location_hat, scale_hat, llf, iter)
      call system_clock(wall_finish)
      elapsed_fit = real(wall_finish - wall_start, dp) / real(wall_rate, dp)
      print "(/,A)", "BFGS using density and first derivative"
      call print_fit_result(location_hat, scale_hat, llf, iter, elapsed_fit)
   end if

   if (run_second_derivative) then
      call system_clock(wall_start)
      call fit_density_derivs(x, standard_student_t_pdf_derivs, location_hat, scale_hat, llf, iter)
      call system_clock(wall_finish)
      elapsed_fit = real(wall_finish - wall_start, dp) / real(wall_rate, dp)
      print "(/,A)", "Damped Newton using density and first two derivatives"
      call print_fit_result(location_hat, scale_hat, llf, iter, elapsed_fit)
   end if

   call system_clock(wall_program_finish)
   elapsed_total = real(wall_program_finish - wall_program_start, dp) / real(wall_rate, dp)
   print "(/,A,F10.6,A)", "data read wall time elapsed: ", elapsed_read, " seconds"
   print "(A,F10.6,A)", "total wall time elapsed: ", elapsed_total, " seconds"

contains

   subroutine read_student_t_file(path, x, nu)
      !> Dispatch to binary or text reader based on file extension.
      character(len=*), intent(in) :: path
      real(dp), allocatable, intent(out) :: x(:)
      integer, intent(out) :: nu

      if (has_suffix(path, ".bin")) then
         call read_student_t_binary_file(path, x, nu)
      else
         call read_student_t_text_file(path, x, nu)
      end if
   end subroutine read_student_t_file

   subroutine read_student_t_binary_file(path, x, nu)
      !> Read int32 nobs, int32 nu, then real64 observations from a stream file.
      character(len=*), intent(in) :: path
      real(dp), allocatable, intent(out) :: x(:)
      integer, intent(out) :: nu

      integer :: unit
      integer(int32) :: nobs32, nu32

      open(newunit=unit, file=trim(path), access="stream", form="unformatted", status="old", action="read")
      read(unit) nobs32
      read(unit) nu32
      if (nobs32 <= 0_int32) error stop "binary input file has nonpositive nobs"
      allocate(x(int(nobs32)))
      read(unit) x
      close(unit)
      nu = int(nu32)
      if (nu <= 2) error stop "binary input file has invalid nu"
   end subroutine read_student_t_binary_file

   subroutine read_student_t_text_file(path, x, nu)
      !> Read required metadata and the contiguous numeric observation block.
      character(len=*), intent(in) :: path
      real(dp), allocatable, intent(out) :: x(:)
      integer, intent(out) :: nu

      character(len=1024) :: line, first_data_line
      integer :: unit, ios, nobs, i
      logical :: have_nu, have_nobs

      nobs = -1
      nu = -1
      have_nu = .false.
      have_nobs = .false.

      open(newunit=unit, file=trim(path), status="old", action="read")
      do
         read(unit,"(A)", iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0) cycle
         if (line(1:1) == "#") then
            call parse_metadata_line(line, nobs, have_nobs, nu, have_nu)
         else
            first_data_line = line
            exit
         end if
      end do
      close(unit)

      if (.not. have_nobs) error stop "input file is missing required '# nobs: ...' metadata"
      if (.not. have_nu) error stop "input file is missing required '# nu: ...' metadata"
      if (nobs <= 0) error stop "input file contains no observations"

      allocate(x(nobs))
      read(first_data_line,*) x(1)

      open(newunit=unit, file=trim(path), status="old", action="read")
      do
         read(unit,"(A)", iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0) cycle
         if (line(1:1) /= "#") exit
      end do
      do i = 2, nobs
         read(unit,*) x(i)
      end do
      close(unit)
   end subroutine read_student_t_text_file

   subroutine parse_metadata_line(line, nobs, have_nobs, nu, have_nu)
      !> Parse only required "# nobs: ..." and "# nu: ..." metadata lines.
      character(len=*), intent(in) :: line
      integer, intent(inout) :: nobs
      logical, intent(inout) :: have_nobs
      integer, intent(inout) :: nu
      logical, intent(inout) :: have_nu

      character(len=:), allocatable :: text, key, value
      integer :: colon

      text = adjustl(line(2:len_trim(line)))
      colon = index(text, ":")
      if (colon <= 0) return
      key = lowercase(adjustl(text(:colon - 1)))
      value = adjustl(text(colon + 1:))

      select case (trim(key))
      case ("nobs")
         read(value,*) nobs
         have_nobs = .true.
      case ("nu")
         read(value,*) nu
         have_nu = .true.
      end select
   end subroutine parse_metadata_line

   function lowercase(s) result(out)
      !> Return a lowercase copy of a string.
      character(len=*), intent(in) :: s
      character(len=len(s)) :: out
      integer :: i, code

      out = s
      do i = 1, len(out)
         code = iachar(out(i:i))
         if (code >= iachar("A") .and. code <= iachar("Z")) out(i:i) = achar(code + 32)
      end do
   end function lowercase

   logical function has_suffix(s, suffix)
      !> Case-insensitive suffix test for file names.
      character(len=*), intent(in) :: s, suffix
      character(len=:), allocatable :: s_lower, suffix_lower
      integer :: n, m

      s_lower = lowercase(trim(s))
      suffix_lower = lowercase(trim(suffix))
      n = len(s_lower)
      m = len(suffix_lower)
      has_suffix = n >= m
      if (has_suffix) has_suffix = s_lower(n - m + 1:n) == suffix_lower
   end function has_suffix

   subroutine print_fit_result(location_hat, scale_hat, llf, iter, elapsed_fit)
      !> Print estimates and elapsed fit time for one optimization method.
      real(dp), intent(in) :: location_hat, scale_hat, llf, elapsed_fit
      integer, intent(in) :: iter

      print "(A,F12.6)", "location estimated: ", location_hat
      print "(A,F12.6)", "scale estimated:    ", scale_hat
      print "(A,F0.3)", "log-likelihood: ", llf
      print "(A,I0)", "iterations: ", iter
      print "(A,F10.6,A)", "fit wall time elapsed: ", elapsed_fit, " seconds"
   end subroutine print_fit_result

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

end program xfit_t
