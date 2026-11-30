module mod_scaling
   !! =====================================================================
   !! HydroWEG / WEG_jb - nondimensional scaling support
   !!
   !! Strategy:
   !!   - the global state remains DIMENSIONAL outside the inner solvers
   !!   - Reynolds / Energy work on local NONDIMENSIONAL copies
   !!   - post-processing, reports, VTK and integrals keep receiving SI fields
   !! =====================================================================
   use mod_kinds,     only : dp, i4
   use mod_constants, only : one, twopi, tiny_real
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solver_control_t
   implicit none
   private

   public :: nondim_scale_t
   public :: build_nondim_scales
   public :: build_nondim_scales_from_fields
   public :: viscosity_ref_from_field
   public :: nondimensionalize_state
   public :: dimensionalize_state

   type :: nondim_scale_t
      real(dp) :: c_ref              = one   !! cold radial clearance [m]
      real(dp) :: r_ref              = one   !! journal radius [m]
      real(dp) :: l_ref              = one   !! bearing length [m]
      real(dp) :: omega_ref          = one   !! shaft speed [rad/s]
      real(dp) :: u_ref              = one   !! surface speed = R*omega [m/s]
      real(dp) :: mu_ref             = one   !! reference viscosity [Pa.s]
      real(dp) :: rho_ref            = one   !! reference density [kg/m3]
      real(dp) :: cp_ref             = one   !! reference cp [J/kg/K]
      real(dp) :: k_ref              = one   !! reference conductivity [W/m/K]
      real(dp) :: t_ref              = one   !! reference temperature [K]
      real(dp) :: p_ref              = one   !! reference Reynolds pressure [Pa]
      real(dp) :: r_over_l           = one   !! R/L
      real(dp) :: lambda_z2          = one   !! (R/L)^2 for Z = z/L
      real(dp) :: dtheta_ref         = one   !! mesh step in theta
      real(dp) :: dzeta_ref          = one   !! mesh step in Z=z/L
      real(dp) :: inv_pe             = one   !! 1/Pe_theta = k/(rho cp U R)
      real(dp) :: visc_source_factor = one   !! viscous source scaling for energy eq.
      real(dp) :: p_inlet_bar        = one
      real(dp) :: p_outlet_bar       = one
      real(dp) :: p_cav_bar          = one
   end type nondim_scale_t

contains


   pure function viscosity_ref_from_field(mu, active) result(mu_ref_field)
      real(dp), intent(in) :: mu(:,:)
      logical,  intent(in), optional :: active(:,:)
      real(dp) :: mu_ref_field
      integer(i4) :: n_active

      if (present(active)) then
         n_active = count(active)
         if (n_active > 0) then
            mu_ref_field = sum(mu, mask=active) / real(n_active, dp)
         else
            mu_ref_field = sum(mu) / real(size(mu), dp)
         end if
      else
         mu_ref_field = sum(mu) / real(size(mu), dp)
      end if

      mu_ref_field = max(mu_ref_field, 1.0e-12_dp)
   end function viscosity_ref_from_field


   subroutine build_nondim_scales(geom, mesh, op, oil, ctrl, scale, mu_ref_override)
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(oil_prop_t),       intent(in)  :: oil
      type(solver_control_t), intent(in)  :: ctrl
      type(nondim_scale_t),   intent(out) :: scale
      real(dp),               intent(in), optional :: mu_ref_override

      real(dp) :: omega_loc, c_cold

      omega_loc = op%omega
      if (abs(omega_loc) <= tiny_real) omega_loc = op%speed_rpm * twopi / 60.0_dp

      c_cold = geom%clearance_cold_rad
      if (c_cold <= tiny_real) c_cold = geom%clearance_rad

      scale%c_ref     = max(c_cold, tiny_real)
      scale%r_ref     = max(geom%radius, tiny_real)
      scale%l_ref     = max(geom%length, tiny_real)
      scale%omega_ref = max(abs(omega_loc), 1.0e-6_dp)
      scale%u_ref     = scale%r_ref * scale%omega_ref

      scale%mu_ref    = max(oil%mu_ref,  1.0e-12_dp)
      if (present(mu_ref_override)) scale%mu_ref = max(mu_ref_override, 1.0e-12_dp)
      scale%rho_ref   = max(oil%rho_ref, 1.0_dp)
      scale%cp_ref    = max(oil%cp_ref,  1.0_dp)
      scale%k_ref     = max(oil%k_ref,   1.0e-9_dp)
      ! Keep a FIXED thermal reference for the whole case.
      ! This avoids changing the temperature scale when the effective
      ! inlet temperature is updated inside the external THD loop.
      scale%t_ref     = max(oil%t_ref, 1.0_dp)
      if (scale%t_ref <= tiny_real) scale%t_ref = max(op%t_inlet, 1.0_dp)

      scale%r_over_l  = scale%r_ref / scale%l_ref
      scale%lambda_z2 = scale%r_over_l**2
      scale%dtheta_ref = max(mesh%dtheta, tiny_real)
      scale%dzeta_ref  = max(mesh%dz / scale%l_ref, tiny_real)

      ! A escala de pressao NAO pode ser grampeada em 1 Pa: o coeficiente 1/2 do
      ! termo de cunha e o termo squeeze adimensional pressupoem exatamente
      ! p_ref = mu_ref*omega_ref*(R/c)^2. (omega_ref >= 1e-6 garante p_ref > 0.)
      scale%p_ref     = max(scale%mu_ref * scale%omega_ref * (scale%r_ref / scale%c_ref)**2, tiny_real)
      scale%inv_pe    = scale%k_ref / max(scale%rho_ref * scale%cp_ref * scale%u_ref * scale%r_ref, tiny_real)
      scale%visc_source_factor = scale%mu_ref * scale%u_ref * scale%r_ref / &
                                 max(scale%rho_ref * scale%cp_ref * scale%c_ref**2 * scale%t_ref, tiny_real)

      scale%p_inlet_bar  = op%p_inlet  / scale%p_ref
      scale%p_outlet_bar = op%p_outlet / scale%p_ref
      scale%p_cav_bar    = ctrl%p_cav  / scale%p_ref
   end subroutine build_nondim_scales


   subroutine build_nondim_scales_from_fields(geom, mesh, op, oil, ctrl, mu, scale)
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(oil_prop_t),       intent(in)  :: oil
      type(solver_control_t), intent(in)  :: ctrl
      real(dp),               intent(in)  :: mu(:,:)
      type(nondim_scale_t),   intent(out) :: scale

      real(dp) :: mu_ref_local

      if (allocated(mesh%active)) then
         mu_ref_local = viscosity_ref_from_field(mu, mesh%active)
      else
         mu_ref_local = viscosity_ref_from_field(mu)
      end if

      call build_nondim_scales(geom, mesh, op, oil, ctrl, scale, mu_ref_override=mu_ref_local)
   end subroutine build_nondim_scales_from_fields


   subroutine nondimensionalize_state(scale, h, p, t_film, mu, rho, h_bar, p_bar, t_bar, mu_bar, rho_bar)
      type(nondim_scale_t), intent(in)  :: scale
      real(dp),             intent(in)  :: h(:,:), p(:,:), t_film(:,:), mu(:,:), rho(:,:)
      real(dp),             intent(out) :: h_bar(size(h,1),size(h,2))
      real(dp),             intent(out) :: p_bar(size(p,1),size(p,2))
      real(dp),             intent(out) :: t_bar(size(t_film,1),size(t_film,2))
      real(dp),             intent(out) :: mu_bar(size(mu,1),size(mu,2))
      real(dp),             intent(out) :: rho_bar(size(rho,1),size(rho,2))

      h_bar   = h      / scale%c_ref
      p_bar   = p      / scale%p_ref
      t_bar   = t_film / scale%t_ref
      mu_bar  = mu     / scale%mu_ref
      rho_bar = rho    / scale%rho_ref
   end subroutine nondimensionalize_state


   subroutine dimensionalize_state(scale, h_bar, p_bar, t_bar, mu_bar, rho_bar, h, p, t_film, mu, rho)
      type(nondim_scale_t), intent(in)  :: scale
      real(dp),             intent(in)  :: h_bar(:,:), p_bar(:,:), t_bar(:,:), mu_bar(:,:), rho_bar(:,:)
      real(dp),             intent(out) :: h(size(h_bar,1),size(h_bar,2))
      real(dp),             intent(out) :: p(size(p_bar,1),size(p_bar,2))
      real(dp),             intent(out) :: t_film(size(t_bar,1),size(t_bar,2))
      real(dp),             intent(out) :: mu(size(mu_bar,1),size(mu_bar,2))
      real(dp),             intent(out) :: rho(size(rho_bar,1),size(rho_bar,2))

      h      = h_bar   * scale%c_ref
      p      = p_bar   * scale%p_ref
      t_film = t_bar   * scale%t_ref
      mu     = mu_bar  * scale%mu_ref
      rho    = rho_bar * scale%rho_ref
   end subroutine dimensionalize_state

end module mod_scaling
