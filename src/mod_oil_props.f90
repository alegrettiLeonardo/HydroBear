module mod_oil_props
   !! ========================================================================
   !! WEG_jb - Thermophysical oil properties
   !!
   !! Updated to support:
   !!   - Walther / DIN 51563 kinematic viscosity law from two reference points
   !!   - Dynamic viscosity from mu(T) = rho(T) * nu(T)
   !!   - Optional Roelands pressure correction mu(T,p)
   !!
   !! Notes:
   !!   - For supported ISO VG grades, fallback reference points (nu40, nu100)
   !!     are embedded in this module. Long-term, the preferred path is to read
   !!     them from input / catalog / oil database.
   !!   - The Roelands correction is applied with p_excess = max(p - pa_atm, 0).
   !! ========================================================================
   use mod_kinds,     only : dp
   use mod_types,     only : oil_prop_t
   use mod_constants, only : pa_atm
   implicit none
   private

   public :: viscosity_oil
   public :: viscosity_oil_tp
   public :: density_oil
   public :: cp_oil
   public :: conductivity_oil
   public :: update_oil_property_fields
   public :: normalize_oil_grade
   public :: kinematic_viscosity_din51563
   public :: cache_walther_coefficients
   public :: set_piezoviscosity
   public :: invert_viscosity_bisection

   real(dp), parameter :: kelvin_offset     = 273.15_dp
   real(dp), parameter :: cp_min_default    = 100.0_dp
   real(dp), parameter :: k_min_default     = 1.0e-3_dp
   real(dp), parameter :: nu_shift_walther  = 0.8_dp      ! cSt
   real(dp), parameter :: roelands_p0       = 1.98e8_dp   ! Pa
   real(dp), parameter :: roelands_z_default= 0.60_dp
   real(dp), parameter :: exp_clip_max      = 50.0_dp
   real(dp), parameter :: tiny_nu           = 1.0e-12_dp

   ! ---- Walther coefficient cache (constant for a given ISO VG grade) ----
   integer,  save :: cached_walther_grade   = -999
   real(dp), save :: cached_walther_a       = 0.0_dp
   real(dp), save :: cached_walther_b       = 0.0_dp
   logical,  save :: cached_walther_valid   = .false.

   ! Qualificacao: efeito piezoviscoso (Roelands) habilitado por padrao.
   logical,  save :: piezoviscous_enabled   = .true.

contains

   subroutine set_piezoviscosity(enabled)
      !! Liga/desliga a dependencia mu(p) (Roelands) em viscosity_oil_tp.
      logical, intent(in) :: enabled
      piezoviscous_enabled = enabled
   end subroutine set_piezoviscosity


   pure function normalize_oil_grade(name) result(grade)
      character(len=*), intent(in) :: name
      integer :: grade
      integer :: i, n
      character(len=32) :: digits

      digits = ''
      n = 0

      do i = 1, len_trim(name)
         if (name(i:i) >= '0' .and. name(i:i) <= '9') then
            n = n + 1
            if (n <= len(digits)) digits(n:n) = name(i:i)
         end if
      end do

      if (n == 0) then
         grade = -1
      else
         read(digits(1:n), *, err=100) grade
         return
100      continue
         grade = -1
      end if
   end function normalize_oil_grade


   pure elemental function to_celsius(t_kelvin) result(t_c)
      real(dp), intent(in) :: t_kelvin
      real(dp) :: t_c
      t_c = max(t_kelvin - kelvin_offset, 1.0_dp)
   end function to_celsius


   pure subroutine get_iso_vg_reference_points(grade, nu40_cst, nu100_cst, found)
      integer,  intent(in)  :: grade
      real(dp), intent(out) :: nu40_cst, nu100_cst
      logical,  intent(out) :: found

      found = .true.
      select case (grade)
      case (10)
         nu40_cst  = 10.0_dp
         nu100_cst = 2.7_dp
      case (22)
         nu40_cst  = 21.0_dp
         nu100_cst = 4.5_dp
      case (32)
         nu40_cst  = 31.5_dp
         nu100_cst = 5.3_dp
      case (46)
         nu40_cst  = 44.2_dp
         nu100_cst = 6.7_dp
      case (68)
         nu40_cst  = 71.2_dp
         nu100_cst = 8.5_dp
      case (100)
         nu40_cst  = 95.3_dp
         nu100_cst = 10.9_dp
      case (150)
         nu40_cst  = 142.8_dp
         nu100_cst = 14.3_dp
      case (220)
         nu40_cst  = 216.0_dp
         nu100_cst = 19.2_dp
      case (320)
         nu40_cst  = 318.0_dp
         nu100_cst = 25.0_dp
      case (460)
         nu40_cst  = 457.0_dp
         nu100_cst = 31.0_dp
      case default
         nu40_cst  = -1.0_dp
         nu100_cst = -1.0_dp
         found     = .false.
      end select
   end subroutine get_iso_vg_reference_points


   pure subroutine walther_fit_two_points(t1_k, nu1_cst, t2_k, nu2_cst, a_coef, b_coef, ok)
      real(dp), intent(in)  :: t1_k, nu1_cst, t2_k, nu2_cst
      real(dp), intent(out) :: a_coef, b_coef
      logical,  intent(out) :: ok
      real(dp) :: y1, y2, x1, x2, denom

      ok = .false.
      a_coef = 0.0_dp
      b_coef = 0.0_dp

      if (t1_k <= 0.0_dp .or. t2_k <= 0.0_dp) return
      if (nu1_cst <= 0.0_dp .or. nu2_cst <= 0.0_dp) return

      y1 = log10(log10(max(nu1_cst + nu_shift_walther, 1.0_dp + tiny_nu)))
      y2 = log10(log10(max(nu2_cst + nu_shift_walther, 1.0_dp + tiny_nu)))
      x1 = log10(t1_k)
      x2 = log10(t2_k)
      denom = x2 - x1
      if (abs(denom) <= tiny_nu) return

      b_coef = (y1 - y2) / denom
      a_coef = y1 + b_coef * x1
      ok = .true.
   end subroutine walther_fit_two_points


   pure elemental function walther_eval(t_k, a_coef, b_coef) result(nu_cst)
      real(dp), intent(in) :: t_k, a_coef, b_coef
      real(dp) :: nu_cst
      real(dp) :: yval, inner

      yval  = a_coef - b_coef * log10(max(t_k, 1.0_dp))
      inner = 10.0_dp**yval
      nu_cst = max(10.0_dp**inner - nu_shift_walther, tiny_nu)
   end function walther_eval


   impure elemental function kinematic_viscosity_din51563(t, grade) result(nu_m2s)
      real(dp), intent(in) :: t
      integer,  intent(in) :: grade
      real(dp) :: nu_m2s
      real(dp) :: nu40_cst, nu100_cst, a_coef, b_coef, nu_cst
      logical  :: found, ok

      ! Fast path: use cached Walther coefficients if available for this grade
      if (cached_walther_valid .and. grade == cached_walther_grade) then
         nu_cst = walther_eval(t, cached_walther_a, cached_walther_b)
         nu_m2s = max(nu_cst, tiny_nu) * 1.0e-6_dp
         return
      end if

      call get_iso_vg_reference_points(grade, nu40_cst, nu100_cst, found)
      if (.not. found) then
         nu_m2s = -1.0_dp
         return
      end if

      call walther_fit_two_points(313.15_dp, nu40_cst, 373.15_dp, nu100_cst, a_coef, b_coef, ok)
      if (.not. ok) then
         nu_m2s = -1.0_dp
         return
      end if

      nu_cst = walther_eval(t, a_coef, b_coef)
      nu_m2s = max(nu_cst, tiny_nu) * 1.0e-6_dp
   end function kinematic_viscosity_din51563


   subroutine cache_walther_coefficients(grade, nu40_user, nu100_user)
      !! Pre-compute and cache Walther coefficients for the given ISO VG grade.
      !! Call once at program startup or when the oil grade changes.
      !! Rodada 5 / P0.5: nu40_user/nu100_user (> 0) substituem os pontos internos do grau.
      integer, intent(in) :: grade
      real(dp), intent(in), optional :: nu40_user, nu100_user
      real(dp) :: nu40_cst, nu100_cst
      logical  :: found, ok

      call get_iso_vg_reference_points(grade, nu40_cst, nu100_cst, found)
      if (present(nu40_user) .and. present(nu100_user)) then
         if (nu40_user > 0.0_dp .and. nu100_user > 0.0_dp) then
            nu40_cst = nu40_user
            nu100_cst = nu100_user
            found = .true.
         end if
      end if
      if (.not. found) then
         cached_walther_valid = .false.
         return
      end if

      call walther_fit_two_points(313.15_dp, nu40_cst, 373.15_dp, nu100_cst, &
                                  cached_walther_a, cached_walther_b, ok)
      if (.not. ok) then
         cached_walther_valid = .false.
         return
      end if

      cached_walther_grade = grade
      cached_walther_valid = .true.
   end subroutine cache_walther_coefficients


   impure elemental function viscosity_oil(t, oil, grade) result(mu)
      real(dp),         intent(in) :: t
      type(oil_prop_t), intent(in) :: oil
      integer,          intent(in) :: grade
      real(dp) :: mu, nu_m2s, rho_loc

      nu_m2s = kinematic_viscosity_din51563(t, grade)

      if (nu_m2s > 0.0_dp) then
         rho_loc = density_oil(t, oil, grade)
         mu = rho_loc * nu_m2s
      else
         mu = oil%mu_ref * exp( -oil%beta_mu * (t - oil%t_ref) )
      end if

      mu = max(mu, oil%mu_min)
   end function viscosity_oil


   impure elemental function viscosity_oil_tp(t, p, oil, grade) result(mu)
      real(dp),         intent(in) :: t, p
      type(oil_prop_t), intent(in) :: oil
      integer,          intent(in) :: grade
      real(dp) :: mu, mu_t, p_excess, expo

      mu_t = viscosity_oil(t, oil, grade)
      p_excess = max(p - pa_atm, 0.0_dp)

      if (p_excess <= 0.0_dp .or. .not. piezoviscous_enabled) then
         mu = mu_t
      else
         expo = (log(max(mu_t, oil%mu_min)) + 9.67_dp) * &
                (-1.0_dp + (1.0_dp + p_excess / roelands_p0)**roelands_z_default)
         expo = min(expo, exp_clip_max)
         mu = mu_t * exp(expo)
      end if

      mu = max(mu, oil%mu_min)
   end function viscosity_oil_tp


   pure elemental function cp_oil(t, oil, grade) result(cp)
      real(dp),         intent(in) :: t
      type(oil_prop_t), intent(in) :: oil
      integer,          intent(in) :: grade
      real(dp) :: cp, tc

      tc = to_celsius(t)

      select case (grade)
      case (32)
         cp = 1814.38844739307_dp + 3.65222542362682_dp * tc
      case (46)
         cp = 1810.19830409271_dp + 3.64378894599156_dp * tc
      case (68)
         cp = 1806.03668659992_dp + 3.63541485655583_dp * tc
      case (100)
         cp = 1802.93481447051_dp + 3.62916466775661_dp * tc
      case (150)
         cp = 1800.80_dp + 3.624_dp * tc
      case (220)
         cp = 1800.80_dp + 3.624_dp * tc
      case (320)
         cp = 1798.70_dp + 3.620_dp * tc
      case (460)
         cp = 1796.90_dp + 3.616_dp * tc
      case default
         cp = oil%cp_ref
      end select

      cp = max(cp, cp_min_default)
   end function cp_oil


   pure elemental function density_oil(t, oil, grade) result(rho)
      real(dp),         intent(in) :: t
      type(oil_prop_t), intent(in) :: oil
      integer,          intent(in) :: grade
      real(dp) :: rho, tc

      tc = to_celsius(t)

      select case (grade)
      case (32)
         rho = 869.098314725685_dp - 0.602316979903165_dp * tc
      case (46)
         rho = 873.092595220574_dp - 0.600206007339288_dp * tc
      case (68)
         rho = 877.088581770374_dp - 0.598226765418462_dp * tc
      case (100)
         rho = 880.087059924914_dp - 0.596830182871265_dp * tc
      case (150)
         rho = 882.090_dp - 0.5955_dp * tc
      case (220)
         rho = 882.500_dp - 0.5950_dp * tc
      case (320)
         rho = 884.800_dp - 0.5930_dp * tc
      case (460)
         rho = 887.000_dp - 0.5910_dp * tc
      case default
         rho = oil%rho_ref * (1.0_dp - oil%beta_rho * (t - oil%t_ref))
      end select

      rho = max(rho, oil%rho_min)
   end function density_oil


   pure elemental function conductivity_oil(t, oil, grade) result(kcond)
      !! -----------------------------------------------------------------
      !! Thermal conductivity of mineral oil as a function of temperature.
      !!
      !! For supported ISO VG grades, grade-specific linear correlations
      !! are used (derived from API Technical Data Book / Cragoe equation
      !! for mineral oils):
      !!   k(T) = k0 - k1 * Tc   [W/(m·K)]
      !! where Tc is temperature in Celsius.
      !!
      !! For unsupported grades (grade < 0), a generic Cragoe-type decay
      !! from the user-supplied k_ref is applied:
      !!   k(T) = k_ref * (1 - beta_k * (T - T_ref))
      !! with beta_k = 1.0e-3 K^{-1} (typical for mineral oils).
      !!
      !! The variation over a 40–120 °C range is modest (~5–10 %) but
      !! affects the radial film-to-wall heat transfer coefficient and
      !! the axial/circumferential diffusion terms in the energy equation.
      !! -----------------------------------------------------------------
      real(dp),         intent(in) :: t
      type(oil_prop_t), intent(in) :: oil
      integer,          intent(in) :: grade
      real(dp) :: kcond, tc
      real(dp), parameter :: beta_k_generic = 1.0e-3_dp

      tc = max(t - kelvin_offset, 1.0_dp)

      select case (grade)
      ! Grade-specific linear fits:  k = k0 - k1 * Tc  [W/(m·K)]
      ! Source: API Technical Data Book ch. 12 / Cragoe correlation
      ! for paraffinic mineral oils, cross-checked with Shell Tellus,
      ! Mobil DTE and Castrol Hyspin data sheets.
      case (32)
         kcond = 0.1394_dp - 7.30e-5_dp * tc
      case (46)
         kcond = 0.1388_dp - 7.20e-5_dp * tc
      case (68)
         kcond = 0.1382_dp - 7.10e-5_dp * tc
      case (100)
         kcond = 0.1376_dp - 7.00e-5_dp * tc
      case (150)
         kcond = 0.1368_dp - 6.88e-5_dp * tc
      case (220)
         kcond = 0.1360_dp - 6.76e-5_dp * tc
      case (320)
         kcond = 0.1352_dp - 6.64e-5_dp * tc
      case (460)
         kcond = 0.1344_dp - 6.52e-5_dp * tc
      case default
         ! Generic Cragoe-type linear decay from user-supplied k_ref.
         kcond = oil%k_ref * (1.0_dp - beta_k_generic * (t - oil%t_ref))
      end select

      kcond = max(kcond, k_min_default)
   end function conductivity_oil


   subroutine update_oil_property_fields(t_field, oil, mu_field, rho_field, cp_field, k_field, p_field)
      real(dp),         intent(in)  :: t_field(:,:)
      type(oil_prop_t), intent(in)  :: oil
      real(dp),         intent(out) :: mu_field(size(t_field,1), size(t_field,2))
      real(dp),         intent(out) :: rho_field(size(t_field,1), size(t_field,2))
      real(dp), optional, intent(out) :: cp_field(size(t_field,1), size(t_field,2))
      real(dp), optional, intent(out) :: k_field(size(t_field,1), size(t_field,2))
      real(dp), optional, intent(in)  :: p_field(size(t_field,1), size(t_field,2))

      integer :: i, j, nx, ny, grade
      logical :: do_cp, do_k, do_p

      nx = size(t_field, 1)
      ny = size(t_field, 2)

      grade = normalize_oil_grade(oil%name)
      do_cp = present(cp_field)
      do_k  = present(k_field)
      do_p  = present(p_field)

      !$omp parallel do default(shared) private(i) schedule(static)
      do j = 1, ny
         !$omp simd
         do i = 1, nx
            rho_field(i,j) = density_oil(t_field(i,j), oil, grade)

            if (do_p) then
               mu_field(i,j) = viscosity_oil_tp(t_field(i,j), p_field(i,j), oil, grade)
            else
               mu_field(i,j) = viscosity_oil(t_field(i,j), oil, grade)
            end if

            if (do_cp) cp_field(i,j) = cp_oil(t_field(i,j), oil, grade)
            if (do_k)  k_field(i,j)  = conductivity_oil(t_field(i,j), oil, grade)
         end do
      end do
      !$omp end parallel do

   end subroutine update_oil_property_fields


   function invert_viscosity_bisection(mu_target, oil, grade, t_lo_in, t_hi_in) result(t_eff)
      !! Find T such that viscosity_oil(T, oil, grade) = mu_target via bisection.
      !! viscosity_oil is monotonically decreasing in T, so if mu(t_lo) > mu_target
      !! the root lies toward t_hi.
      real(dp),         intent(in) :: mu_target
      type(oil_prop_t), intent(in) :: oil
      integer,          intent(in) :: grade
      real(dp),         intent(in) :: t_lo_in, t_hi_in
      real(dp) :: t_eff

      real(dp) :: t_lo, t_hi, t_mid, mu_lo, mu_hi, mu_mid
      integer  :: iter
      integer, parameter :: max_bisect = 60
      real(dp), parameter :: tol_mu = 1.0e-8_dp

      t_lo = min(t_lo_in, t_hi_in)
      t_hi = max(t_lo_in, t_hi_in)
      if (t_hi - t_lo < 1.0_dp) t_hi = t_lo + 200.0_dp

      mu_lo = viscosity_oil(t_lo, oil, grade)
      mu_hi = viscosity_oil(t_hi, oil, grade)

      ! Ensure the target is bracketed; extend bounds if needed
      do iter = 1, 10
         if (mu_lo >= mu_target .and. mu_hi <= mu_target) exit
         if (mu_lo < mu_target) t_lo = t_lo - 20.0_dp
         if (mu_hi > mu_target) t_hi = t_hi + 20.0_dp
         t_lo = max(t_lo, 250.0_dp)  ! physical floor ~-23C
         t_hi = min(t_hi, 573.15_dp) ! physical cap ~300C
         mu_lo = viscosity_oil(t_lo, oil, grade)
         mu_hi = viscosity_oil(t_hi, oil, grade)
      end do

      ! Bisection (mu decreasing in T)
      do iter = 1, max_bisect
         t_mid  = 0.5_dp * (t_lo + t_hi)
         mu_mid = viscosity_oil(t_mid, oil, grade)

         if (abs(mu_mid - mu_target) / max(mu_target, 1.0e-20_dp) < tol_mu) exit

         if (mu_mid > mu_target) then
            t_lo = t_mid
         else
            t_hi = t_mid
         end if

         if (t_hi - t_lo < 1.0e-6_dp) exit
      end do

      t_eff = 0.5_dp * (t_lo + t_hi)
   end function invert_viscosity_bisection

end module mod_oil_props
