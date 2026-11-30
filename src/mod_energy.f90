module mod_energy
   !! ========================================================================
   !! WEG_jb - Depth-averaged 2D energy equation in the oil film
   !!          solved internally in NONDIMENSIONAL form.
   !!
   !! Scaling used internally:
   !!   H      = h / Cref
   !!   Theta  = x / R = theta
   !!   Z      = z / L
   !!   Pbar   = p / pref
   !!   Tbar   = T / Tref, with Tref = oil reference temperature
   !!   mubar  = mu / mu_ref
   !!
   !! The public interface remains DIMENSIONAL so that I/O, integrals,
   !! dynamics, report and VTK modules remain untouched.
   !! ========================================================================
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_kinds,         only : dp, i4, stdout
   use mod_constants,     only : zero, one, half, twopi, tiny_real
   use mod_types,         only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                                 energy_balance_t
   use mod_oil_props,     only : density_oil, cp_oil, conductivity_oil, normalize_oil_grade
   use mod_solid_thermal, only : compute_equivalent_wall_resistance, compute_wall_heat_flux_from_film
   use mod_scaling,       only : nondim_scale_t, build_nondim_scales, build_nondim_scales_from_fields
   implicit none
   private

   public :: solve_energy_2d_sor
   public :: compute_mean_velocities
   public :: compute_viscous_dissipation
   public :: compute_circumferential_velocity

contains

   pure elemental function harmonic_mean(a, b) result(hm)
      real(dp), intent(in) :: a, b
      real(dp) :: hm
      if (a <= tiny_real .or. b <= tiny_real) then
         hm = zero
      else
         hm = 2.0_dp * a * b / (a + b)
      end if
   end function harmonic_mean


   pure function shaft_surface_speed(geom, op) result(u_surf)
      type(bearing_geom_t),   intent(in) :: geom
      type(operating_cond_t), intent(in) :: op
      real(dp) :: u_surf
      real(dp) :: omega_local

      omega_local = op%omega
      if (omega_local <= zero) omega_local = op%speed_rpm * twopi / 60.0_dp
      u_surf = geom%radius * omega_local
   end function shaft_surface_speed


   subroutine compute_pressure_gradients(geom, mesh, p, dpdx, dpdz)
      type(bearing_geom_t), intent(in)  :: geom
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: p(:,:)
      real(dp),             intent(out) :: dpdx(:,:), dpdz(:,:)

      integer(i4) :: i, j, ie, iw, jm
      real(dp) :: dx, dz

      dx = geom%radius * mesh%dtheta
      dz = mesh%dz

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx(i,j) = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)

            if (mesh%nz == 1) then
               dpdz(i,j) = zero
            else if (j == 1) then
               dpdz(i,j) = (p(i,2) - p(i,1)) / dz
            else if (j == mesh%nz) then
               dpdz(i,j) = (p(i,mesh%nz) - p(i,mesh%nz-1)) / dz
            else
               jm = j - 1
               dpdz(i,j) = (p(i,j+1) - p(i,jm)) / (2.0_dp * dz)
            end if
         end do
      end do
   end subroutine compute_pressure_gradients


   subroutine compute_pressure_gradient_theta(geom, mesh, p, dpdx)
      type(bearing_geom_t), intent(in)  :: geom
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: p(:,:)
      real(dp),             intent(out) :: dpdx(:,:)

      integer(i4) :: i, j, ie, iw
      real(dp) :: dx

      dx = geom%radius * mesh%dtheta

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx(i,j) = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)
         end do
      end do
   end subroutine compute_pressure_gradient_theta


   subroutine compute_mean_velocities(geom, mesh, op, h, mu, p, ubar, wbar, k_theta, k_z)
      !! ---------------------------------------------------------------------
      !! Depth-averaged in-plane velocities (Couette + Poiseuille) in SI.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),               intent(out) :: ubar(:,:), wbar(:,:)
      !! Optional anisotropic turbulence Poiseuille coefficients (k=12 floor).
      !! When absent the routine reproduces the laminar mobility exactly.
      real(dp), optional,     intent(in)  :: k_theta(:,:), k_z(:,:)

      integer(i4) :: i, j, ie, iw, jm
      real(dp) :: u_surf, dx, dz, dpdx, dpdz, inv_kth_mu, inv_kz_mu, h2, kth_loc, kz_loc

      u_surf = shaft_surface_speed(geom, op)
      dx = geom%radius * mesh%dtheta
      dz = mesh%dz

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)

            if (mesh%nz <= 1) then
               dpdz = zero
            else if (j == 1) then
               dpdz = (p(i,2) - p(i,1)) / dz
            else if (j == mesh%nz) then
               dpdz = (p(i,mesh%nz) - p(i,mesh%nz-1)) / dz
            else
               jm = j - 1
               dpdz = (p(i,j+1) - p(i,jm)) / (2.0_dp * dz)
            end if

            h2 = h(i,j) * h(i,j)
            kth_loc = 12.0_dp; if (present(k_theta)) kth_loc = max(k_theta(i,j), 12.0_dp)
            kz_loc  = 12.0_dp; if (present(k_z))     kz_loc  = max(k_z(i,j),     12.0_dp)
            inv_kth_mu = one / (kth_loc * max(mu(i,j), tiny_real))
            inv_kz_mu  = one / (kz_loc  * max(mu(i,j), tiny_real))
            ubar(i,j) = half * u_surf - h2 * inv_kth_mu * dpdx
            wbar(i,j) =              - h2 * inv_kz_mu  * dpdz
         end do
      end do
   end subroutine compute_mean_velocities


   subroutine compute_circumferential_velocity(geom, mesh, op, h, mu, p, ubar, k_theta)
      !! ---------------------------------------------------------------------
      !! Depth-averaged circumferential velocity only (SI). Useful for the THD
      !! carry-over model when the axial velocity is not required.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),               intent(out) :: ubar(:,:)
      real(dp), optional,     intent(in)  :: k_theta(:,:)

      integer(i4) :: i, j, ie, iw
      real(dp) :: u_surf, dx, dpdx, h2, inv_kth_mu, kth_loc

      u_surf = shaft_surface_speed(geom, op)
      dx = geom%radius * mesh%dtheta

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)
            h2 = h(i,j) * h(i,j)
            kth_loc = 12.0_dp; if (present(k_theta)) kth_loc = max(k_theta(i,j), 12.0_dp)
            inv_kth_mu = one / (kth_loc * max(mu(i,j), tiny_real))
            ubar(i,j) = half * u_surf - h2 * inv_kth_mu * dpdx
         end do
      end do
   end subroutine compute_circumferential_velocity


   subroutine compute_viscous_dissipation(geom, mesh, op, h, mu, p, phi_a, k_theta, k_z)
      !! ---------------------------------------------------------------------
      !! Area-based viscous dissipation [W/m^2] in SI.
      !! Couette term mu*U^2/h is kept laminar (wall shear correction is
      !! deferred to the calibrated turbulent-wall phase); only the
      !! Poiseuille pressure-gradient terms are scaled by the anisotropic
      !! turbulence coefficients k_theta, k_z when present.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),               intent(out) :: phi_a(:,:)
      real(dp), optional,     intent(in)  :: k_theta(:,:), k_z(:,:)

      integer(i4) :: i, j, ie, iw, jm
      real(dp) :: u_surf, dx, dz, dpdx, dpdz, mu_loc, h_loc, h3, phi_couette, phi_pressure
      real(dp) :: kth_loc, kz_loc, inv_kth_mu, inv_kz_mu

      u_surf = shaft_surface_speed(geom, op)
      dx = geom%radius * mesh%dtheta
      dz = mesh%dz

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)

            if (mesh%nz <= 1) then
               dpdz = zero
            else if (j == 1) then
               dpdz = (p(i,2) - p(i,1)) / dz
            else if (j == mesh%nz) then
               dpdz = (p(i,mesh%nz) - p(i,mesh%nz-1)) / dz
            else
               jm = j - 1
               dpdz = (p(i,j+1) - p(i,jm)) / (2.0_dp * dz)
            end if

            mu_loc = max(mu(i,j), tiny_real)
            h_loc  = max(h(i,j), tiny_real)
            h3 = h_loc*h_loc*h_loc
            kth_loc = 12.0_dp; if (present(k_theta)) kth_loc = max(k_theta(i,j), 12.0_dp)
            kz_loc  = 12.0_dp; if (present(k_z))     kz_loc  = max(k_z(i,j),     12.0_dp)
            inv_kth_mu = one / (kth_loc * mu_loc)
            inv_kz_mu  = one / (kz_loc  * mu_loc)
            phi_couette  = mu_loc * u_surf*u_surf / h_loc
            phi_pressure = h3 * inv_kth_mu * dpdx*dpdx + h3 * inv_kz_mu * dpdz*dpdz
            phi_a(i,j)   = max(phi_couette + phi_pressure, zero)
         end do
      end do
   end subroutine compute_viscous_dissipation


   subroutine compute_pressure_gradients_nd(scale, mesh, p_bar, dpdtheta, dpdzeta)
      type(nondim_scale_t), intent(in)  :: scale
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: p_bar(:,:)
      real(dp),             intent(out) :: dpdtheta(:,:), dpdzeta(:,:)

      integer(i4) :: i, j, ie, iw, jm
      real(dp) :: dtheta, dzeta

      dtheta = scale%dtheta_ref
      dzeta  = scale%dzeta_ref

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdtheta(i,j) = (p_bar(ie,j) - p_bar(iw,j)) / (2.0_dp * dtheta)

            if (mesh%nz == 1) then
               dpdzeta(i,j) = zero
            else if (j == 1) then
               dpdzeta(i,j) = (p_bar(i,2) - p_bar(i,1)) / dzeta
            else if (j == mesh%nz) then
               dpdzeta(i,j) = (p_bar(i,mesh%nz) - p_bar(i,mesh%nz-1)) / dzeta
            else
               jm = j - 1
               dpdzeta(i,j) = (p_bar(i,j+1) - p_bar(i,jm)) / (2.0_dp * dzeta)
            end if
         end do
      end do
   end subroutine compute_pressure_gradients_nd


   subroutine compute_transport_terms_nd(scale, mesh, h_bar, mu_bar, p_bar, ubar_bar, what_bar, phi_core, k_theta, k_z)
      !! ---------------------------------------------------------------------
      !! Build all transport terms from one pressure-gradient pass.
      !! Optional anisotropic turbulence coefficients (k_theta, k_z) replace
      !! the laminar factor 12 in the Poiseuille mobility and in the
      !! pressure-gradient part of phi_core. The Couette source mu/h is left
      !! unchanged (laminar wall shear).
      !! ---------------------------------------------------------------------
      type(nondim_scale_t), intent(in)  :: scale
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: h_bar(:,:), mu_bar(:,:), p_bar(:,:)
      real(dp),             intent(out) :: ubar_bar(:,:), what_bar(:,:), phi_core(:,:)
      real(dp), optional,   intent(in)  :: k_theta(:,:), k_z(:,:)

      integer(i4) :: i, j, ie, iw, jm
      real(dp) :: dtheta, dzeta, dpdtheta, dpdzeta, mu_loc, h_loc
      real(dp) :: kth_loc, kz_loc, h2_over_kth_mu, h2_over_kz_mu
      real(dp) :: h3_over_kth_mu, h3_over_kz_mu

      dtheta = scale%dtheta_ref
      dzeta  = scale%dzeta_ref

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdtheta = (p_bar(ie,j) - p_bar(iw,j)) / (2.0_dp * dtheta)

            if (mesh%nz <= 1) then
               dpdzeta = zero
            else if (j == 1) then
               dpdzeta = (p_bar(i,2) - p_bar(i,1)) / dzeta
            else if (j == mesh%nz) then
               dpdzeta = (p_bar(i,mesh%nz) - p_bar(i,mesh%nz-1)) / dzeta
            else
               jm = j - 1
               dpdzeta = (p_bar(i,j+1) - p_bar(i,jm)) / (2.0_dp * dzeta)
            end if

            mu_loc = max(mu_bar(i,j), tiny_real)
            h_loc  = max(h_bar(i,j), tiny_real)
            kth_loc = 12.0_dp; if (present(k_theta)) kth_loc = max(k_theta(i,j), 12.0_dp)
            kz_loc  = 12.0_dp; if (present(k_z))     kz_loc  = max(k_z(i,j),     12.0_dp)
            h2_over_kth_mu = (h_loc*h_loc) / (kth_loc * mu_loc)
            h2_over_kz_mu  = (h_loc*h_loc) / (kz_loc  * mu_loc)
            h3_over_kth_mu = h2_over_kth_mu * h_loc
            h3_over_kz_mu  = h2_over_kz_mu  * h_loc

            ubar_bar(i,j) = half - h2_over_kth_mu * dpdtheta
            what_bar(i,j) =      - h2_over_kz_mu  * dpdzeta
            phi_core(i,j) = mu_loc / h_loc &
                          + h3_over_kth_mu * dpdtheta*dpdtheta &
                          + scale%lambda_z2 * h3_over_kz_mu * dpdzeta*dpdzeta
            phi_core(i,j) = max(phi_core(i,j), zero)
         end do
      end do
   end subroutine compute_transport_terms_nd


   subroutine apply_inactive_temperature(mesh, scale, t_bar, tinlet_bar, t_inlet_theta)
      type(mesh_t),           intent(in)    :: mesh
      type(nondim_scale_t),   intent(in)    :: scale
      real(dp),               intent(inout) :: t_bar(:,:)
      real(dp),               intent(in)    :: tinlet_bar
      real(dp), optional,     intent(in)    :: t_inlet_theta(:)

      integer(i4) :: i
      real(dp) :: tinlet_bar_local

      if (present(t_inlet_theta)) then
         do i = 1, mesh%ntheta
            tinlet_bar_local = t_inlet_theta(i) / scale%t_ref
            where (.not. mesh%active(i,:)) t_bar(i,:) = tinlet_bar_local
         end do
      else
         where (.not. mesh%active) t_bar = tinlet_bar
      end if
   end subroutine apply_inactive_temperature


   subroutine solve_energy_2d_sor(geom, mesh, op, oil, solid, ctrl, h, p, mu, t_film, q_wall, converged, niter, res_max, scale_in, t_inlet_theta, k_theta, k_z, &
                                  flux_e, flux_w, flux_n, flux_s, wet, balance)
      !! ---------------------------------------------------------------------
      !! Solve the depth-averaged energy equation by FV + Red/Black Gauss-Seidel
      !! with implicit under-relaxation (Patankar), internally in ND variables.
      !! Coefficients/properties are frozen on t_prev inside each nonlinear sweep.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t),   intent(in)    :: geom
      type(mesh_t),           intent(in)    :: mesh
      type(operating_cond_t), intent(in)    :: op
      type(oil_prop_t),       intent(in)    :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(in)    :: ctrl
      real(dp),               intent(in)    :: h(:,:), p(:,:), mu(:,:)
      real(dp),               intent(inout) :: t_film(:,:)
      real(dp),               intent(out)   :: q_wall(:,:)
      logical,                intent(out)   :: converged
      integer(i4),            intent(out)   :: niter
      real(dp),               intent(out)   :: res_max
      type(nondim_scale_t),   intent(in), optional :: scale_in
      real(dp),               intent(in), optional :: t_inlet_theta(:)
      !! Anisotropic turbulence Poiseuille coefficients (dimensionless,
      !! k=12 floor). Forwarded to compute_transport_terms_nd so that the
      !! energy advection/dissipation uses the same mobility as Reynolds.
      real(dp),               intent(in), optional :: k_theta(:,:), k_z(:,:)
      !! Transporte conservativo (qualificacao P0.2/P0.3): fluxos de massa por
      !! face da discretizacao de Reynolds/JFO (adimensionais, sentido positivo
      !! +theta / +zeta, ja multiplicados pela area da face) e fracao molhada.
      !! Quando presentes, substituem as velocidades medias por diferencas
      !! centrais; dissipacao de Couette e troca de parede sao ponderadas por wet.
      real(dp),               intent(in), optional :: flux_e(:,:), flux_w(:,:), flux_n(:,:), flux_s(:,:), wet(:,:)
      type(energy_balance_t), intent(out), optional :: balance

      logical  :: use_flux
      real(dp) :: wet_p, phi_couette_nd, rho_star
      integer(i4) :: i, j, ie, iw, iter, jm, grade, color, i0
      real(dp) :: dtheta, dzeta, area_theta, area_zeta, vol_nd, t_star, t_new
      real(dp) :: aE, aW, aN, aS, aP, Su, Sp, t_floor, t_ceiling, alpha
      real(dp) :: res_prev_sweep, rho_sweep, err_est   ! rodada 4: parada por erro estimado
      real(dp) :: Df, Mout, qface, hface, uface, wface
      real(dp) :: rho_face, cp_face, k_face, rho_c, cp_c, k_c
      real(dp) :: source_nd, ap_base, coeff_bc, wall_sink_factor, tamb_bar, tinlet_bar, tinlet_bar_local
      real(dp) :: t_face_dim, denom
      real(dp) :: inv_dtheta, inv_dzeta, cond_theta_mul, cond_z_mul, visc_source_mul, wall_sink_nd
      real(dp) :: journal_sink_nd, tjour_bar   ! rodada 5: caminho filme -> munhao
      logical  :: has_t_inlet_theta, use_omp_energy
      type(nondim_scale_t) :: scale

      ! Precomputed property linear coefficients (grade-specific)
      real(dp) :: rho_a, rho_b, cp_a, cp_b, k_a, k_b
      real(dp) :: rho_min_val, cp_min_val, k_min_val
      real(dp) :: inv_rho_ref, inv_cp_ref, inv_k_ref
      real(dp) :: tc_loc
      logical  :: use_inline_props

      ! Automatic arrays (stack) — mesh is small (~2500 cells), avoids malloc overhead.
      real(dp) :: h_bar(mesh%ntheta, mesh%nz), p_bar(mesh%ntheta, mesh%nz)
      real(dp) :: t_bar(mesh%ntheta, mesh%nz), mu_bar(mesh%ntheta, mesh%nz)
      real(dp) :: ubar_bar(mesh%ntheta, mesh%nz), what_bar(mesh%ntheta, mesh%nz)
      real(dp) :: phi_core(mesh%ntheta, mesh%nz), t_prev(mesh%ntheta, mesh%nz)
      real(dp) :: rho_c_arr(mesh%ntheta, mesh%nz), cp_c_arr(mesh%ntheta, mesh%nz)
      real(dp) :: k_c_arr(mesh%ntheta, mesh%nz)
      real(dp) :: rho_e(mesh%ntheta, mesh%nz), cp_e(mesh%ntheta, mesh%nz)
      real(dp) :: k_e(mesh%ntheta, mesh%nz)
      real(dp) :: rho_n(mesh%ntheta, mesh%nz), cp_n(mesh%ntheta, mesh%nz)
      real(dp) :: k_n(mesh%ntheta, mesh%nz)
      real(dp) :: tinlet_bar_arr(mesh%ntheta)

      if (size(t_film,1) /= mesh%ntheta .or. size(t_film,2) /= mesh%nz) then
         error stop 'solve_energy_2d_sor: incompatible t_film array shape.'
      end if
      if (size(q_wall,1) /= mesh%ntheta .or. size(q_wall,2) /= mesh%nz) then
         error stop 'solve_energy_2d_sor: incompatible q_wall array shape.'
      end if
      has_t_inlet_theta = present(t_inlet_theta)
      use_flux = present(flux_e) .and. present(flux_w) .and. present(flux_n) .and. present(flux_s)
      if (has_t_inlet_theta) then
         if (size(t_inlet_theta) /= mesh%ntheta) then
            error stop 'solve_energy_2d_sor: incompatible t_inlet_theta size.'
         end if
      end if

      ! Defensive guard: resistance is normally pre-computed by the THD loop caller.
      if (solid%r_total_eq <= tiny_real) call compute_equivalent_wall_resistance(solid)
      if (present(scale_in)) then
         scale = scale_in
      else
         call build_nondim_scales_from_fields(geom, mesh, op, oil, ctrl, mu, scale)
      end if

      h_bar  = h      / scale%c_ref
      p_bar  = p      / scale%p_ref
      t_bar  = t_film / scale%t_ref
      mu_bar = mu     / scale%mu_ref

      call compute_transport_terms_nd(scale, mesh, h_bar, mu_bar, p_bar, ubar_bar, what_bar, phi_core, &
                                      k_theta=k_theta, k_z=k_z)

      grade = normalize_oil_grade(oil%name)

      ! Precompute grade-specific linear coefficients for inline property
      ! evaluation, eliminating function call + select case overhead per cell.
      ! Properties: rho(T) = rho_a - rho_b * Tc, cp(T) = cp_a + cp_b * Tc,
      !             k(T) = k_a - k_b * Tc, where Tc = max(T_K - 273.15, 1.0)
      use_inline_props = .true.
      select case (grade)
      case (32)
         rho_a = 869.098314725685_dp; rho_b = 0.602316979903165_dp
         cp_a  = 1814.38844739307_dp; cp_b  = 3.65222542362682_dp
         k_a   = 0.1394_dp;           k_b   = 7.30e-5_dp
      case (46)
         rho_a = 873.092595220574_dp; rho_b = 0.600206007339288_dp
         cp_a  = 1810.19830409271_dp; cp_b  = 3.64378894599156_dp
         k_a   = 0.1388_dp;           k_b   = 7.20e-5_dp
      case (68)
         rho_a = 877.088581770374_dp; rho_b = 0.598226765418462_dp
         cp_a  = 1806.03668659992_dp; cp_b  = 3.63541485655583_dp
         k_a   = 0.1382_dp;           k_b   = 7.10e-5_dp
      case (100)
         rho_a = 880.087059924914_dp; rho_b = 0.596830182871265_dp
         cp_a  = 1802.93481447051_dp; cp_b  = 3.62916466775661_dp
         k_a   = 0.1376_dp;           k_b   = 7.00e-5_dp
      case (150)
         rho_a = 882.090_dp; rho_b = 0.5955_dp
         cp_a  = 1800.80_dp; cp_b  = 3.624_dp
         k_a   = 0.1368_dp;  k_b   = 6.88e-5_dp
      case (220)
         rho_a = 882.500_dp; rho_b = 0.5950_dp
         cp_a  = 1800.80_dp; cp_b  = 3.624_dp
         k_a   = 0.1360_dp;  k_b   = 6.76e-5_dp
      case (320)
         rho_a = 884.800_dp; rho_b = 0.5930_dp
         cp_a  = 1798.70_dp; cp_b  = 3.620_dp
         k_a   = 0.1352_dp;  k_b   = 6.64e-5_dp
      case (460)
         rho_a = 887.000_dp; rho_b = 0.5910_dp
         cp_a  = 1796.90_dp; cp_b  = 3.616_dp
         k_a   = 0.1344_dp;  k_b   = 6.52e-5_dp
      case default
         use_inline_props = .false.
         rho_a = zero; rho_b = zero
         cp_a  = zero; cp_b  = zero
         k_a   = zero; k_b   = zero
      end select
      rho_min_val = oil%rho_min
      cp_min_val  = 100.0_dp
      k_min_val   = 1.0e-3_dp
      inv_rho_ref = one / max(scale%rho_ref, tiny_real)
      inv_cp_ref  = one / max(scale%cp_ref, tiny_real)
      inv_k_ref   = one / max(scale%k_ref, tiny_real)

      dtheta = scale%dtheta_ref
      dzeta  = scale%dzeta_ref
      area_theta = dzeta
      area_zeta  = dtheta
      vol_nd = dtheta * dzeta
      inv_dtheta = one / max(dtheta, tiny_real)
      inv_dzeta  = one / max(dzeta, tiny_real)

      alpha = max(0.1_dp, min(ctrl%relax_temperature, 1.0_dp))
      t_floor = min(op%t_inlet, solid%t_amb) / scale%t_ref
      t_ceiling = (200.0_dp + 273.15_dp) / scale%t_ref
      tinlet_bar = op%t_inlet / scale%t_ref
      tamb_bar   = solid%t_amb / scale%t_ref
      wall_sink_factor = solid%h_equiv * scale%r_ref / &
                         max(scale%rho_ref * scale%cp_ref * scale%c_ref * scale%u_ref, tiny_real)

      cond_theta_mul = scale%inv_pe * area_theta * inv_dtheta
      cond_z_mul     = scale%lambda_z2 * scale%inv_pe * area_zeta * inv_dzeta
      ! Rodada 6 / P0.1: o fator da fonte viscosa usa o MESMO t_ref que adimensionaliza T (t_bar = T/t_ref).
      ! scale%visc_source_factor foi calculado em build_reynolds_scales_from_fields com t_ref = T_inlet (oleo
      ! ficticio) e o chamador sobrescreve scale%t_ref = oil%t_ref depois: a dissipacao ficava multiplicada por
      ! oil%t_ref/T_inlet (em K), e T_inlet - que no modo natural so inicializa o laco - entrava na fisica.
      visc_source_mul = scale%mu_ref * scale%u_ref * scale%r_ref / &
                        max(scale%rho_ref * scale%cp_ref * scale%c_ref**2 * scale%t_ref, tiny_real) * vol_nd
      wall_sink_nd    = wall_sink_factor * vol_nd
      ! Rodada 5 / P0.4: sumidouro do munhao (zero => munhao adiabatico, forma discreta inalterada).
      journal_sink_nd = max(solid%h_journal, zero) * scale%r_ref / &
                        max(scale%rho_ref * scale%cp_ref * scale%c_ref * scale%u_ref, tiny_real) * vol_nd
      tjour_bar = solid%t_journal / scale%t_ref
      if (journal_sink_nd > zero) t_floor = min(t_floor, tjour_bar)
      use_omp_energy = (mesh%ntheta * mesh%nz >= 8192_i4)

      if (has_t_inlet_theta) then
         !$omp parallel do if(use_omp_energy) default(shared) private(i) schedule(static)
         do i = 1, mesh%ntheta
            tinlet_bar_arr(i) = t_inlet_theta(i) / scale%t_ref
         end do
         !$omp end parallel do
      else
         tinlet_bar_arr = tinlet_bar
      end if

      call apply_inactive_temperature(mesh, scale, t_bar, tinlet_bar, t_inlet_theta)
      where (t_bar < t_floor)   t_bar = t_floor
      where (t_bar > t_ceiling) t_bar = t_ceiling

      converged = .false.
      res_max = huge(1.0_dp)
      niter = 0
      res_prev_sweep = zero

      do iter = 1, ctrl%max_iter_energy
         t_prev = t_bar

         if (use_inline_props) then
            ! Inline property computation: rho/cp/k are linear in Tc,
            ! precomputed coefficients eliminate function call + select case.

            ! Center cell properties
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  tc_loc = max(t_prev(i,j) * scale%t_ref - 273.15_dp, one)
                  rho_c_arr(i,j) = max(rho_a - rho_b * tc_loc, rho_min_val) * inv_rho_ref
                  cp_c_arr(i,j)  = max(cp_a  + cp_b  * tc_loc, cp_min_val)  * inv_cp_ref
                  k_c_arr(i,j)   = max(k_a   - k_b   * tc_loc, k_min_val)   * inv_k_ref
               end do
            end do

            ! East face properties
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  ie = i + 1
                  if (ie > mesh%ntheta) ie = 1
                  tc_loc = max(half * (t_prev(i,j) + t_prev(ie,j)) * scale%t_ref - 273.15_dp, one)
                  rho_e(i,j) = max(rho_a - rho_b * tc_loc, rho_min_val) * inv_rho_ref
                  cp_e(i,j)  = max(cp_a  + cp_b  * tc_loc, cp_min_val)  * inv_cp_ref
                  k_e(i,j)   = max(k_a   - k_b   * tc_loc, k_min_val)   * inv_k_ref
               end do
            end do

            ! North face properties
            if (mesh%nz > 1) then
               do j = 1, mesh%nz - 1
                  do i = 1, mesh%ntheta
                     tc_loc = max(half * (t_prev(i,j) + t_prev(i,j+1)) * scale%t_ref - 273.15_dp, one)
                     rho_n(i,j) = max(rho_a - rho_b * tc_loc, rho_min_val) * inv_rho_ref
                     cp_n(i,j)  = max(cp_a  + cp_b  * tc_loc, cp_min_val)  * inv_cp_ref
                     k_n(i,j)   = max(k_a   - k_b   * tc_loc, k_min_val)   * inv_k_ref
                  end do
               end do
               rho_n(:,mesh%nz) = rho_c_arr(:,mesh%nz)
               cp_n(:,mesh%nz)  = cp_c_arr(:,mesh%nz)
               k_n(:,mesh%nz)   = k_c_arr(:,mesh%nz)
            else
               rho_n = rho_c_arr
               cp_n  = cp_c_arr
               k_n   = k_c_arr
            end if
         else
            ! Fallback: use module functions for unsupported grades
            rho_c_arr = density_oil(t_prev * scale%t_ref, oil, grade) / scale%rho_ref
            cp_c_arr  = cp_oil(t_prev * scale%t_ref, oil, grade)      / scale%cp_ref
            k_c_arr   = conductivity_oil(t_prev * scale%t_ref, oil, grade) / scale%k_ref

            !$omp parallel do if(use_omp_energy) collapse(2) default(shared) private(i,j,ie,t_face_dim) schedule(static)
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  ie = i + 1
                  if (ie > mesh%ntheta) ie = 1
                  t_face_dim = half * (t_prev(i,j) + t_prev(ie,j)) * scale%t_ref
                  rho_e(i,j) = density_oil(t_face_dim, oil, grade) / scale%rho_ref
                  cp_e(i,j)  = cp_oil(t_face_dim, oil, grade)      / scale%cp_ref
                  k_e(i,j)   = conductivity_oil(t_face_dim, oil, grade) / scale%k_ref
               end do
            end do
            !$omp end parallel do

            if (mesh%nz > 1) then
               !$omp parallel do if(use_omp_energy) collapse(2) default(shared) private(i,j,t_face_dim) schedule(static)
               do j = 1, mesh%nz - 1
                  do i = 1, mesh%ntheta
                     t_face_dim = half * (t_prev(i,j) + t_prev(i,j+1)) * scale%t_ref
                     rho_n(i,j) = density_oil(t_face_dim, oil, grade) / scale%rho_ref
                     cp_n(i,j)  = cp_oil(t_face_dim, oil, grade)      / scale%cp_ref
                     k_n(i,j)   = conductivity_oil(t_face_dim, oil, grade) / scale%k_ref
                  end do
               end do
               !$omp end parallel do
               rho_n(:,mesh%nz) = rho_c_arr(:,mesh%nz)
               cp_n(:,mesh%nz)  = cp_c_arr(:,mesh%nz)
               k_n(:,mesh%nz)   = k_c_arr(:,mesh%nz)
            else
               rho_n = rho_c_arr
               cp_n  = cp_c_arr
               k_n   = k_c_arr
            end if
         end if

         ! Caminho conservativo: o escoamento de Reynolds conserva VOLUME (rho_c
         ! unico), portanto o fluxo de massa usa uma densidade constante (media do
         ! filme); com cp avaliado na temperatura media da face, a forma
         ! sum_in m cp (T_P - T_N) e identica ao balanco de entalpia h(T) = int cp dT.
         rho_star = one
         if (use_flux) rho_star = sum(rho_c_arr, mask=mesh%active) / real(max(count(mesh%active), 1), dp)

         res_max = zero

         do color = 0, 1
            !$omp parallel do if(use_omp_energy) default(shared) &
            !$omp private(j,i0,i,ie,iw,jm,tinlet_bar_local,aE,aW,aN,aS,aP,Su,Sp,source_nd,ap_base,coeff_bc,wet_p,phi_couette_nd, &
            !$omp         rho_c,cp_c,k_c,hface,uface,wface,rho_face,cp_face,k_face,qface,Mout,Df,t_star,t_new,denom) &
            !$omp reduction(max:res_max) schedule(static)
            do j = 1, mesh%nz
               i0 = 1 + iand(j + color, 1_i4)
               do i = i0, mesh%ntheta, 2
                  if (.not. mesh%active(i,j)) then
                     t_bar(i,j) = tinlet_bar_arr(i)
                     cycle
                  end if

                  ie = i + 1
                  if (ie > mesh%ntheta) ie = 1
                  iw = i - 1
                  if (iw < 1) iw = mesh%ntheta

                  tinlet_bar_local = tinlet_bar_arr(i)

                  aE = zero
                  aW = zero
                  aN = zero
                  aS = zero
                  Su = zero
                  Sp = zero

                  ! Fracao molhada: 1 no filme completo; theta < 1 na zona cavitada
                  ! (hipotese de filme estriado: dissipacao de Couette e troca com a
                  ! parede proporcionais a largura molhada).
                  wet_p = one
                  if (present(wet)) wet_p = max(zero, min(one, wet(i,j)))
                  phi_couette_nd = max(mu_bar(i,j), tiny_real) / max(h_bar(i,j), tiny_real)
                  source_nd = visc_source_mul * (wet_p * phi_couette_nd + max(phi_core(i,j) - phi_couette_nd, zero))
                  Su = Su + source_nd

                  Sp = Sp - wall_sink_nd * wet_p
                  Su = Su + wall_sink_nd * wet_p * tamb_bar
                  if (journal_sink_nd > zero) then
                     Sp = Sp - journal_sink_nd * wet_p
                     Su = Su + journal_sink_nd * wet_p * tjour_bar
                  end if

                  rho_c = rho_c_arr(i,j)
                  cp_c  = cp_c_arr(i,j)
                  k_c   = k_c_arr(i,j)

                  ! East face (outward normal +Theta)
                  hface = half * (h_bar(i,j) + h_bar(ie,j))
                  uface = half * (ubar_bar(i,j) + ubar_bar(ie,j))
                  rho_face = rho_e(i,j)
                  cp_face  = cp_e(i,j)
                  k_face   = k_e(i,j)
                  if (use_flux) then
                     qface = flux_e(i,j)
                     Mout = rho_star * cp_face * qface
                  else
                     qface = hface * uface
                     Mout = rho_face * cp_face * qface * area_theta
                  end if

                  if (mesh%active(ie,j)) then
                     ! Condutancia de face: simetrica entre as duas celulas no caminho conservativo
                     ! (a media harmonica com k_c da celula nao e a mesma vista dos dois lados).
                     if (use_flux) then
                        Df = cond_theta_mul * k_face * hface
                     else
                        Df = cond_theta_mul * harmonic_mean(k_face*hface, k_c*h_bar(i,j))
                     end if
                     aE = Df + max(-Mout, zero)
                  else if (qface < zero) then
                     Df = 2.0_dp * cond_theta_mul * k_c * h_bar(i,j)
                     coeff_bc = Df + (-Mout)
                     Sp = Sp - coeff_bc
                     Su = Su + coeff_bc * tinlet_bar_arr(ie)
                  end if

                  ! West face (outward normal -Theta)
                  hface = half * (h_bar(i,j) + h_bar(iw,j))
                  uface = half * (ubar_bar(i,j) + ubar_bar(iw,j))
                  rho_face = rho_e(iw,j)
                  cp_face  = cp_e(iw,j)
                  k_face   = k_e(iw,j)
                  if (use_flux) then
                     qface = flux_w(i,j)
                     Mout = -rho_star * cp_face * qface
                  else
                     qface = hface * uface
                     Mout = -rho_face * cp_face * qface * area_theta
                  end if

                  if (mesh%active(iw,j)) then
                     ! Condutancia de face: simetrica entre as duas celulas no caminho conservativo
                     ! (a media harmonica com k_c da celula nao e a mesma vista dos dois lados).
                     if (use_flux) then
                        Df = cond_theta_mul * k_face * hface
                     else
                        Df = cond_theta_mul * harmonic_mean(k_face*hface, k_c*h_bar(i,j))
                     end if
                     aW = Df + max(-Mout, zero)
                  else if (qface > zero) then
                     Df = 2.0_dp * cond_theta_mul * k_c * h_bar(i,j)
                     coeff_bc = Df + (-Mout)
                     Sp = Sp - coeff_bc
                     Su = Su + coeff_bc * tinlet_bar_local
                  end if

                  ! North face (outward normal +Z)
                  if (j < mesh%nz) then
                     hface = half * (h_bar(i,j) + h_bar(i,j+1))
                     wface = half * (what_bar(i,j) + what_bar(i,j+1))
                     rho_face = rho_n(i,j)
                     cp_face  = cp_n(i,j)
                     k_face   = k_n(i,j)
                     if (use_flux) then
                        qface = flux_n(i,j)
                        Mout = rho_star * cp_face * qface
                     else
                        qface = hface * wface
                        Mout = scale%lambda_z2 * rho_face * cp_face * qface * area_zeta
                     end if
                     if (mesh%active(i,j+1)) then
                        if (use_flux) then
                           Df = cond_z_mul * k_face * hface
                        else
                           Df = cond_z_mul * harmonic_mean(k_face*hface, k_c*h_bar(i,j))
                        end if
                        aN = Df + max(-Mout, zero)
                     else if (qface < zero) then
                        coeff_bc = -Mout
                        Sp = Sp - coeff_bc
                        Su = Su + coeff_bc * tinlet_bar_local
                     end if
                  else
                     hface = h_bar(i,j)
                     wface = what_bar(i,j)
                     if (use_flux) then
                        qface = flux_n(i,j)
                        Mout = rho_star * cp_c * qface
                     else
                        qface = hface * wface
                        Mout = scale%lambda_z2 * rho_c * cp_c * qface * area_zeta
                     end if
                     if (qface < zero) then
                        coeff_bc = -Mout
                        Sp = Sp - coeff_bc
                        Su = Su + coeff_bc * tinlet_bar_local
                     end if
                  end if

                  ! South face (outward normal -Z)
                  if (j > 1) then
                     jm = j - 1
                     hface = half * (h_bar(i,j) + h_bar(i,jm))
                     wface = half * (what_bar(i,j) + what_bar(i,jm))
                     rho_face = rho_n(i,jm)
                     cp_face  = cp_n(i,jm)
                     k_face   = k_n(i,jm)
                     if (use_flux) then
                        qface = flux_s(i,j)
                        Mout = -rho_star * cp_face * qface
                     else
                        qface = hface * wface
                        Mout = -scale%lambda_z2 * rho_face * cp_face * qface * area_zeta
                     end if
                     if (mesh%active(i,jm)) then
                        if (use_flux) then
                           Df = cond_z_mul * k_face * hface
                        else
                           Df = cond_z_mul * harmonic_mean(k_face*hface, k_c*h_bar(i,j))
                        end if
                        aS = Df + max(-Mout, zero)
                     else if (qface > zero) then
                        ! Rodada 7 / P0.9: entrada pela face z- usa a temperatura de alimentacao da COLUNA (como a face z+);
                        ! o T_inlet global do deck so inicializa o laco no modo natural.
                        coeff_bc = -Mout
                        Sp = Sp - coeff_bc
                        Su = Su + coeff_bc * tinlet_bar_local
                     end if
                  else
                     hface = h_bar(i,j)
                     wface = what_bar(i,j)
                     if (use_flux) then
                        qface = flux_s(i,j)
                        Mout = -rho_star * cp_c * qface
                     else
                        qface = hface * wface
                        Mout = -scale%lambda_z2 * rho_c * cp_c * qface * area_zeta
                     end if
                     if (qface > zero) then
                        coeff_bc = -Mout
                        Sp = Sp - coeff_bc
                        Su = Su + coeff_bc * tinlet_bar_local
                     end if
                  end if

                  ap_base = aE + aW + aN + aS - Sp
                  ap_base = max(ap_base, tiny_real)

                  aP = ap_base / alpha
                  Su = Su + (one - alpha) * aP * t_prev(i,j)
                  aP = max(aP, tiny_real)

                  t_star = Su
                  if (mesh%active(ie,j)) t_star = t_star + aE * t_bar(ie,j)
                  if (mesh%active(iw,j)) t_star = t_star + aW * t_bar(iw,j)
                  if (j < mesh%nz) then
                     if (mesh%active(i,j+1)) t_star = t_star + aN * t_bar(i,j+1)
                  end if
                  if (j > 1) then
                     jm = j - 1
                     if (mesh%active(i,jm)) t_star = t_star + aS * t_bar(i,jm)
                  end if
                  t_star = t_star / aP

                  if (.not. ieee_is_finite(t_star)) then
                     t_new = t_prev(i,j)
                  else
                     t_new = t_star
                  end if

                  t_new = min(max(t_new, t_floor), t_ceiling)
                  t_bar(i,j) = t_new

                  if (ieee_is_finite(t_new) .and. ieee_is_finite(t_prev(i,j))) then
                     denom = max(abs(t_new), one)
                     res_max = max(res_max, abs(t_new - t_prev(i,j)) / denom)
                  else
                     res_max = huge(one)
                  end if
               end do
            end do
            !$omp end parallel do
         end do

         call apply_inactive_temperature(mesh, scale, t_bar, tinlet_bar, t_inlet_theta)
         where (t_bar < t_floor)   t_bar = t_floor
         where (t_bar > t_ceiling) t_bar = t_ceiling

         if (ctrl%sor_log_screen) then
            if (mod(iter, max(ctrl%sor_log_every,1_i4)) == 0 .or. iter == 1) then
               write(stdout,'(a,i6,a,es12.5)') '       Energy SOR   (ND) | Iters: ', iter, ' | Res: ', res_max
            end if
         end if

         ! Rodada 4: estimativa a posteriori do erro de uma iteracao linearmente convergente.
         if (iter >= 2 .and. res_prev_sweep > tiny_real .and. res_max < huge(one)) then
            rho_sweep = min(0.999_dp, res_max / res_prev_sweep)
            err_est = res_max * rho_sweep / max(one - rho_sweep, 1.0e-3_dp)
         else
            err_est = huge(one)
         end if
         res_prev_sweep = res_max
         if (err_est <= ctrl%tol_energy) then
            converged = .true.
            niter = iter
            exit
         end if
      end do

      if (.not. converged) niter = ctrl%max_iter_energy

      t_film = t_bar * scale%t_ref
      call compute_wall_heat_flux_from_film(t_film, solid, q_wall)

      if (present(balance)) call integrate_balance()

   contains

      subroutine integrate_balance()
         !! Integra, parcela a parcela, o balanco de massa e de energia do filme
         !! com os MESMOS coeficientes da equacao discreta resolvida acima.
         !! Fator dimensional de energia: E0 = rho_ref cp_ref c_ref u_ref l_ref t_ref [W];
         !! de vazao: Q0 = c_ref u_ref l_ref [m3/s].
         real(dp) :: e0, q0, m0, f(4), mo(4), tup, tp, hsum_out, hsum_in, cap_out, cap_in
         real(dp) :: net_m, d_bc, src_c, src_p, wetp, phic, fr_ref, cellres
         integer(i4) :: ii, jj, iie, iiw, k
         logical :: bnd(4), groove(4)

         e0 = scale%rho_ref * scale%cp_ref * scale%c_ref * scale%u_ref * scale%l_ref * scale%t_ref
         q0 = scale%c_ref * scale%u_ref * scale%l_ref
         ! densidade dimensional do escoamento: constante no caminho conservativo; media do filme no legado
         if (use_flux) then
            m0 = rho_star * scale%rho_ref * q0
         else
            m0 = sum(rho_c_arr, mask=mesh%active) / real(max(count(mesh%active), 1), dp) * scale%rho_ref * q0
         end if
         balance = energy_balance_t()
         balance%evaluated = .true.
         balance%transport = merge('conservative', 'legacy      ', use_flux)
         cap_out = zero; cap_in = zero; hsum_out = zero; hsum_in = zero
         fr_ref = zero

         do jj = 1, mesh%nz
            do ii = 1, mesh%ntheta
               if (.not. mesh%active(ii,jj)) cycle
               iie = ii + 1; if (iie > mesh%ntheta) iie = 1
               iiw = ii - 1; if (iiw < 1) iiw = mesh%ntheta
               tp = t_bar(ii,jj)
               wetp = one
               if (present(wet)) wetp = max(zero, min(one, wet(ii,jj)))

               ! fluxos adimensionais de SAIDA pelas 4 faces (leste, oeste, norte, sul)
               ! e capacidade termica associada (rho*cp*f), como na equacao discreta
               if (use_flux) then
                  f(1) =  flux_e(ii,jj); f(2) = -flux_w(ii,jj); f(3) = flux_n(ii,jj); f(4) = -flux_s(ii,jj)
               else
                  f(1) =  half*(h_bar(ii,jj)+h_bar(iie,jj)) * half*(ubar_bar(ii,jj)+ubar_bar(iie,jj)) * area_theta
                  f(2) = -half*(h_bar(ii,jj)+h_bar(iiw,jj)) * half*(ubar_bar(ii,jj)+ubar_bar(iiw,jj)) * area_theta
                  if (jj < mesh%nz) then
                     f(3) = scale%lambda_z2 * half*(h_bar(ii,jj)+h_bar(ii,jj+1)) * half*(what_bar(ii,jj)+what_bar(ii,jj+1)) * area_zeta
                  else
                     f(3) = scale%lambda_z2 * h_bar(ii,jj) * what_bar(ii,jj) * area_zeta
                  end if
                  if (jj > 1) then
                     f(4) = -scale%lambda_z2 * half*(h_bar(ii,jj)+h_bar(ii,jj-1)) * half*(what_bar(ii,jj)+what_bar(ii,jj-1)) * area_zeta
                  else
                     f(4) = -scale%lambda_z2 * h_bar(ii,jj) * what_bar(ii,jj) * area_zeta
                  end if
               end if
               if (use_flux) then
                  ! fluxo de massa (densidade constante); a entalpia entra via enth(T)
                  mo = rho_star * f
               else
                  mo(1) = rho_e(ii,jj)  * cp_e(ii,jj)  * f(1)
                  mo(2) = rho_e(iiw,jj) * cp_e(iiw,jj) * f(2)
                  if (jj < mesh%nz) then
                     mo(3) = rho_n(ii,jj) * cp_n(ii,jj) * f(3)
                  else
                     mo(3) = rho_c_arr(ii,jj) * cp_c_arr(ii,jj) * f(3)
                  end if
                  if (jj > 1) then
                     mo(4) = rho_n(ii,jj-1) * cp_n(ii,jj-1) * f(4)
                  else
                     mo(4) = rho_c_arr(ii,jj) * cp_c_arr(ii,jj) * f(4)
                  end if
               end if
               bnd(1) = .not. mesh%active(iie,jj)
               bnd(2) = .not. mesh%active(iiw,jj)
               bnd(3) = (jj == mesh%nz)
               if (jj < mesh%nz) bnd(3) = .not. mesh%active(ii,jj+1)
               bnd(4) = (jj == 1)
               if (jj > 1) bnd(4) = .not. mesh%active(ii,jj-1)
               groove(1) = bnd(1); groove(2) = bnd(2)
               groove(3) = bnd(3) .and. (jj < mesh%nz)
               groove(4) = bnd(4) .and. (jj > 1)

               ! defeito de continuidade do campo de transporte (zero se a massa e conservada)
               net_m = sum(mo)
               balance%e_continuity = balance%e_continuity + net_m * enth(tp, cp_c_arr(ii,jj))
               cellres = abs(sum(f))
               fr_ref = max(fr_ref, half * h_bar(ii,jj) * area_theta)
               balance%m_cell_residual_max = max(balance%m_cell_residual_max, cellres)

               do k = 1, 4
                  if (.not. bnd(k)) cycle
                  if (f(k) >= zero) then
                     ! saida: leva a temperatura da celula
                     if (groove(k)) then
                        balance%h_out_groove = balance%h_out_groove + mo(k) * enth(tp, cp_c_arr(ii,jj))
                        balance%q_out_groove = balance%q_out_groove + f(k)
                     else
                        balance%h_out_axial = balance%h_out_axial + mo(k) * enth(tp, cp_c_arr(ii,jj))
                        balance%q_out_axial = balance%q_out_axial + f(k)
                     end if
                     hsum_out = hsum_out + mo(k) * tp
                     if (groove(k) .and. k <= 2) balance%p_flow_work = balance%p_flow_work + f(k) * (scale%p_inlet_bar - scale%p_outlet_bar)
                     cap_out = cap_out + mo(k)
                  else
                     ! entrada: temperatura de contorno usada na equacao discreta
                     select case (k)
                     case (1); tup = tinlet_bar_arr(iie)
                     case (2); tup = tinlet_bar_arr(ii)
                     case default; tup = tinlet_bar_arr(ii)   ! faces z+ e z-: coluna (R7 / P0.9)
                     end select
                     if (groove(k)) then
                        balance%h_in_groove = balance%h_in_groove - mo(k) * enth(tup, cp_c_arr(ii,jj))
                        balance%q_in_groove = balance%q_in_groove - f(k)
                     else
                        balance%h_in_axial = balance%h_in_axial - mo(k) * enth(tup, cp_c_arr(ii,jj))
                        balance%q_in_axial = balance%q_in_axial - f(k)
                     end if
                     hsum_in = hsum_in - mo(k) * tup
                     if (groove(k) .and. k <= 2) balance%p_flow_work = balance%p_flow_work + f(k) * (scale%p_inlet_bar - scale%p_outlet_bar)
                     cap_in = cap_in - mo(k)
                     ! conducao de Dirichlet so existe nas faces circunferenciais de entrada
                     if (k <= 2) then
                        d_bc = 2.0_dp * cond_theta_mul * k_c_arr(ii,jj) * h_bar(ii,jj)
                        balance%q_cond_groove = balance%q_cond_groove + d_bc * (tp - tup)
                     end if
                  end if
               end do

               phic = max(mu_bar(ii,jj), tiny_real) / max(h_bar(ii,jj), tiny_real)
               src_c = visc_source_mul * wetp * phic
               src_p = visc_source_mul * max(phi_core(ii,jj) - phic, zero)
               balance%p_couette    = balance%p_couette + src_c
               balance%p_poiseuille = balance%p_poiseuille + src_p
               balance%q_wall       = balance%q_wall + wall_sink_nd * wetp * (tp - tamb_bar)
               balance%q_journal    = balance%q_journal + journal_sink_nd * wetp * (tp - tjour_bar)
            end do
         end do

         if (cap_out > tiny_real) balance%t_out_mix = hsum_out / cap_out * scale%t_ref
         if (cap_in  > tiny_real) balance%t_in_mix  = hsum_in  / cap_in  * scale%t_ref

         ! conversao para unidades fisicas
         balance%p_couette     = balance%p_couette * e0
         balance%p_poiseuille  = balance%p_poiseuille * e0
         balance%p_source      = balance%p_couette + balance%p_poiseuille
         balance%h_out_axial   = balance%h_out_axial * e0
         balance%h_in_axial    = balance%h_in_axial * e0
         balance%h_out_groove  = balance%h_out_groove * e0
         balance%h_in_groove   = balance%h_in_groove * e0
         balance%q_wall        = balance%q_wall * e0
         balance%q_cond_groove = balance%q_cond_groove * e0
         balance%q_journal     = balance%q_journal * e0
         balance%e_continuity  = balance%e_continuity * e0
         balance%p_flow_work   = balance%p_flow_work * scale%p_ref * q0
         balance%p_shaft       = balance%p_source + balance%p_flow_work
         balance%residual = balance%p_source - (balance%h_out_axial + balance%h_out_groove) &
                          + (balance%h_in_axial + balance%h_in_groove) - balance%q_wall - balance%q_cond_groove &
                          - balance%q_journal + balance%e_continuity
         balance%residual_rel = balance%residual / max(abs(balance%p_source), tiny_real)

         balance%m_cell_residual_max = balance%m_cell_residual_max / max(fr_ref, tiny_real)
         balance%m_in_groove  = balance%q_in_groove  * m0
         balance%m_out_groove = balance%q_out_groove * m0
         balance%m_in_axial   = balance%q_in_axial   * m0
         balance%m_out_axial  = balance%q_out_axial  * m0
         balance%q_in_groove  = balance%q_in_groove  * q0
         balance%q_out_groove = balance%q_out_groove * q0
         balance%q_in_axial   = balance%q_in_axial   * q0
         balance%q_out_axial  = balance%q_out_axial  * q0
         balance%m_residual = balance%m_in_groove + balance%m_in_axial - balance%m_out_groove - balance%m_out_axial
         balance%m_residual_rel = balance%m_residual / max(balance%m_in_groove + balance%m_in_axial, tiny_real)
      end subroutine integrate_balance

      pure function enth(tb, cpb_cell) result(hb)
         !! Entalpia especifica adimensional. Caminho conservativo: int cp dT
         !! (cp linear em Tc = T - 273.15 K; exato com cp de face na temperatura
         !! media). Caminho legado: produto cp*T da forma discreta original (o cp ja
         !! esta em mo).
         real(dp), intent(in) :: tb, cpb_cell
         real(dp) :: hb, tc
         if (.not. use_flux) then
            hb = tb
         else if (use_inline_props) then
            tc = tb * scale%t_ref - 273.15_dp
            hb = (cp_a * tc + half * cp_b * tc * tc) * inv_cp_ref / scale%t_ref
         else
            hb = cpb_cell * tb
         end if
      end function enth

   end subroutine solve_energy_2d_sor

end module mod_energy
