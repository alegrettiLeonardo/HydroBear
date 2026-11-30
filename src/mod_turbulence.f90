module mod_turbulence
   !! =====================================================================
   !! HydroBear - Optional anisotropic-coefficient turbulence model
   !!
   !! Ng-Pan / Taylor-Dowson / Constantinescu correlations (Phase 1):
   !!
   !!   k_theta(Re) = 12 + 0.0136 * Re^0.90   (circumferential)
   !!   k_z(Re)     = 12 + 0.0043 * Re^0.96   (axial)
   !!
   !! used as anisotropic replacements for the laminar factor "12" in the
   !! mobility h^3 / (k * mu) appearing in Reynolds, in q_z = -h^3/(k mu)*dp/dz
   !! and in the Poiseuille terms of energy. The Couette shear contribution
   !! is kept laminar in Phase 1.
   !!
   !! Activation is gated by ctrl%include_turbulence and by a smooth
   !! transition between re_turb_transition and re_turb_full so that
   !! Re < re_turb_transition reproduces the laminar baseline exactly.
   !!
   !! Default state of the host solver: include_turbulence = .false.
   !! -> turbulence_is_active returns .false. and the helpers below are
   !!    never called, guaranteeing bitwise-identical laminar baseline.
   !! =====================================================================
   use mod_kinds,     only : dp
   use mod_constants, only : zero, one, half, tiny_real
   use mod_types,     only : solver_control_t
   implicit none
   private

   public :: turbulence_is_active
   public :: local_shear_reynolds
   public :: turbulent_coefficients
   public :: turbulence_model_label

contains

   pure function turbulence_is_active(ctrl) result(active)
      type(solver_control_t), intent(in) :: ctrl
      logical :: active
      character(len=32) :: tag

      active = .false.
      if (.not. ctrl%include_turbulence) return

      tag = lower_ascii(ctrl%turbulence_model)
      select case (trim(tag))
      case ('ng_pan', 'ng-pan', 'taylor_dowson', 'taylor-dowson', &
            'constantinescu', '', 'default')
         active = .true.
      case ('none', 'off', 'laminar')
         active = .false.
      case default
         active = .true.   ! unknown name -> still apply default correlation
      end select
   end function turbulence_is_active

   pure function turbulence_model_label(ctrl) result(label)
      type(solver_control_t), intent(in) :: ctrl
      character(len=48) :: label
      character(len=32) :: tag

      if (.not. ctrl%include_turbulence) then
         label = 'laminar (turbulence off)'
         return
      end if

      tag = lower_ascii(ctrl%turbulence_model)
      select case (trim(tag))
      case ('ng_pan', 'ng-pan')
         label = 'Ng-Pan (k_theta, k_z)'
      case ('taylor_dowson', 'taylor-dowson')
         label = 'Taylor-Dowson (k_theta, k_z)'
      case ('constantinescu')
         label = 'Constantinescu (k_theta, k_z)'
      case ('', 'default')
         label = 'Ng-Pan/Taylor-Dowson (default)'
      case default
         label = 'unknown -> default correlation'
      end select
   end function turbulence_model_label

   pure function local_shear_reynolds(rho, u_surf, h, mu) result(re)
      !! Local shear Reynolds number Re = rho * |U| * h / mu, safely
      !! regularised against zero film thickness and viscosity.
      real(dp), intent(in) :: rho, u_surf, h, mu
      real(dp) :: re

      re = rho * abs(u_surf) * max(h, tiny_real) / max(mu, tiny_real)
      if (re < zero) re = zero
   end function local_shear_reynolds

   pure subroutine turbulent_coefficients(ctrl, re, k_theta, k_z)
      !! Return anisotropic Poiseuille coefficients k_theta, k_z given a
      !! local shear Reynolds number. When turbulence is inactive (or
      !! Re is below the laminar transition threshold) returns the
      !! laminar baseline value 12.
      type(solver_control_t), intent(in)  :: ctrl
      real(dp),               intent(in)  :: re
      real(dp),               intent(out) :: k_theta, k_z

      real(dp) :: alpha, re_eff, kt_full, kz_full

      if (.not. turbulence_is_active(ctrl)) then
         k_theta = 12.0_dp
         k_z     = 12.0_dp
         return
      end if

      alpha = blend_factor(ctrl, re)
      if (alpha <= zero) then
         k_theta = 12.0_dp
         k_z     = 12.0_dp
         return
      end if

      re_eff = max(re, zero)
      kt_full = 12.0_dp + 0.0136_dp * re_eff**0.90_dp
      kz_full = 12.0_dp + 0.0043_dp * re_eff**0.96_dp

      ! Cap to avoid runaway values at very high Re.
      kt_full = min(kt_full, max(ctrl%ktheta_max, 12.0_dp))
      kz_full = min(kz_full, max(ctrl%kz_max,     12.0_dp))

      k_theta = (one - alpha) * 12.0_dp + alpha * kt_full
      k_z     = (one - alpha) * 12.0_dp + alpha * kz_full
   end subroutine turbulent_coefficients

   ! ----------------------------------------------------------------------
   ! Internal helpers
   ! ----------------------------------------------------------------------

   pure function blend_factor(ctrl, re) result(alpha)
      type(solver_control_t), intent(in) :: ctrl
      real(dp),               intent(in) :: re
      real(dp) :: alpha, re_lo, re_hi, x

      re_lo = max(ctrl%re_turb_transition, zero)
      re_hi = max(ctrl%re_turb_full, re_lo + tiny_real)

      if (re <= re_lo) then
         alpha = zero
         return
      end if
      if (re >= re_hi) then
         alpha = one
         return
      end if

      x = (re - re_lo) / (re_hi - re_lo)
      if (ctrl%turbulence_smooth_transition) then
         alpha = smoothstep01(x)
      else
         alpha = x
      end if
   end function blend_factor

   pure function smoothstep01(x) result(s)
      !! Cubic Hermite smoothstep on [0,1].
      real(dp), intent(in) :: x
      real(dp) :: s, xc

      xc = max(zero, min(one, x))
      s = xc * xc * (3.0_dp - 2.0_dp * xc)
   end function smoothstep01

   pure function lower_ascii(s) result(r)
      character(len=*), intent(in) :: s
      character(len=len(s)) :: r
      integer :: i, ic

      r = s
      do i = 1, len_trim(s)
         ic = iachar(s(i:i))
         if (ic >= iachar('A') .and. ic <= iachar('Z')) then
            r(i:i) = achar(ic + 32)
         end if
      end do
   end function lower_ascii

end module mod_turbulence
