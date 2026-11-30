module mod_reynolds
   !! ========================================================================
   !! WEG_jb - 2D Reynolds equation for journal bearings
   !!
   !! Public API compatibility preserved:
   !!   - solve_reynolds_2d_sor(geom, mesh, op, ctrl, h, dh_dtheta, mu, p, ...)
   !!     DIMENSIONAL wrapper used by legacy callers such as mod_dynamics
   !!
   !!   - solve_reynolds_2d_sor(scale, mesh, op, ctrl, h_bar, dH_dtheta, mu_bar,
   !!     p_bar, ...)
   !!     NONDIMENSIONAL kernel used by the refactored THD solver
   !!
   !! IMPORTANT NOTE ABOUT THIS REFACTOR:
   !!   The public routine name was kept for architectural compatibility, but
   !!   the internal solver now advances the Elrod-Adams / JFO universal
   !!   variable theta = rho/rho_c instead of solving pressure directly.
   !!
   !!   Pressure is reconstructed at the end of the iteration from:
   !!      theta >= 1  ->  p = p_cav + beta * ln(theta)   (full film)
   !!      theta <  1  ->  p = p_cav                     (cavitated zone)
   !!
   !!   The conservative transport equation solved in nondimensional form is:
   !!
   !!      div( g * beta_bar * Gbar grad(theta) )
   !!        = 0.5 d(theta*H)/dTheta + theta*dH/dtbar
   !!
   !!   where:
   !!      Gbar = H^3 / (12*mubar)
   !!      g    = 1 in full film  (theta >= 1)
   !!           = 0 in cavitation (theta <  1)
   !!
   !!   The Couette mass-flux term is discretized with first-order upwind to
   !!   maintain numerical robustness in cavitated regions and at rupture /
   !!   reformation fronts.
   !! ========================================================================
   use mod_kinds,     only : dp, i4, stdout
   use mod_constants, only : zero, one, half, tiny_real, twopi
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, solver_control_t, oil_prop_t
   use mod_scaling,   only : nondim_scale_t, build_nondim_scales_from_fields
   use mod_turbulence, only : turbulence_is_active, local_shear_reynolds, turbulent_coefficients
   implicit none
   private

   ! -------------------------------------------------------------------------
   ! Local fallback bulk modulus [Pa].
   !
   ! The preferred long-term architecture is to store this in oil_prop_t.
   ! However, to preserve the existing public interfaces of mod_reynolds and
   ! the calling stack, this module uses a local fallback when the property is
   ! not yet available upstream.
   !
   ! epsilon_smooth controls the width of the smooth transition of the JFO
   ! switch function around theta = 1.0. Smaller values recover a sharper
   ! front; larger values give a smoother but more diffused transition.
   ! -------------------------------------------------------------------------
   real(dp), parameter :: beta_bulk_dim_default = 1.5e9_dp
   real(dp), parameter :: theta_floor_default   = 1.0e-8_dp
   real(dp), parameter :: theta_cap_default     = 1.0e6_dp

   ! One-shot guard for the full-film + turbulence warning (Phase 1: the
   ! no-cavitation Reynolds path uses the laminar mobility h^3/(12 mu) and
   ! does NOT yet propagate k_theta / k_z. Production inputs use JFO so
   ! this path is rarely entered, but we must warn loudly when it is.)
   logical, save :: warned_full_film_turb = .false.

   public :: assemble_reynolds_coefficients
   public :: solve_reynolds_2d_sor
   public :: initialize_pressure_field
   public :: build_reynolds_scales_from_fields
   public :: compute_conservative_face_fluxes

   interface solve_reynolds_2d_sor
      module procedure solve_reynolds_2d_sor_dim
      module procedure solve_reynolds_2d_sor_nd
   end interface solve_reynolds_2d_sor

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


   pure elemental function mobility_bar(h_bar, mu_bar) result(gamma_bar)
      real(dp), intent(in) :: h_bar, mu_bar
      real(dp) :: gamma_bar

      gamma_bar = h_bar**3 / max(12.0_dp * mu_bar, tiny_real)
   end function mobility_bar


   pure elemental function mobility_bar_k(h_bar, mu_bar, k_factor) result(gamma_bar)
      !! Anisotropic-mobility helper:
      !!    gamma = h^3 / (k * mu)   with k=12 -> laminar baseline.
      real(dp), intent(in) :: h_bar, mu_bar, k_factor
      real(dp) :: gamma_bar, k_eff

      k_eff = max(k_factor, 12.0_dp)
      gamma_bar = h_bar**3 / max(k_eff * mu_bar, tiny_real)
   end function mobility_bar_k


   subroutine fill_turbulent_k_fields(ctrl, scale, h_bar, mu_bar, rho_phys, k_theta_arr, k_z_arr)
      !! Populate cell-wise anisotropic Poiseuille coefficients.
      !! When turbulence is inactive, both arrays are set to 12 (laminar)
      !! preserving the bit-for-bit baseline.
      !!
      !! NOTE on scaling: build_reynolds_scales_from_fields sets oil%mu_ref=1
      !! and oil%rho_ref=1 inside the Reynolds-local nondim_scale. As a
      !! consequence mu_bar = mu_dim (mu_ref = 1) and the dimensional
      !! density needed for the local shear Reynolds must be supplied
      !! externally (rho_phys).
      type(solver_control_t), intent(in)  :: ctrl
      type(nondim_scale_t),   intent(in)  :: scale
      real(dp),               intent(in)  :: h_bar(:,:), mu_bar(:,:)
      real(dp),               intent(in)  :: rho_phys
      real(dp),               intent(out) :: k_theta_arr(:,:), k_z_arr(:,:)

      integer(i4) :: i, j, n1, n2
      real(dp) :: h_dim, mu_dim, re_loc, kt, kz, rho_loc, u_ref

      n1 = size(h_bar,1); n2 = size(h_bar,2)

      if (.not. turbulence_is_active(ctrl)) then
         k_theta_arr = 12.0_dp
         k_z_arr     = 12.0_dp
         return
      end if

      rho_loc = max(rho_phys, tiny_real)
      u_ref   = max(abs(scale%u_ref), tiny_real)
      do j = 1, n2
         do i = 1, n1
            h_dim  = h_bar(i,j) * scale%c_ref
            mu_dim = mu_bar(i,j) * scale%mu_ref
            re_loc = local_shear_reynolds(rho_loc, u_ref, h_dim, mu_dim)
            call turbulent_coefficients(ctrl, re_loc, kt, kz)
            k_theta_arr(i,j) = kt
            k_z_arr(i,j)     = kz
         end do
      end do
   end subroutine fill_turbulent_k_fields


   pure elemental function squeeze_term_bar(theta, op, scale) result(dhdt_bar)
      real(dp),               intent(in) :: theta
      type(operating_cond_t), intent(in) :: op
      type(nondim_scale_t),   intent(in) :: scale
      real(dp) :: dhdt_bar
      real(dp) :: dhdt_dim

      ! Film thickness: h = C - ex*cos(theta) - ey*sin(theta)
      ! Time derivative: dh/dt = -edot_x*cos(theta) - edot_y*sin(theta)
      !
      ! O sinal geométrico pertence a dhdt_dim/dhdt_bar. Na montagem FV
      ! (ap*phi_P - sum a_N*phi_N = su, que discretiza -div(...)), o termo fonte
      ! entra com sinal negativo:  su = -theta_p * dhdt_bar * cell_vol  (JFO)
      ! e  su = -(wedge + dhdt_bar) * cell_vol  (filme completo).
      dhdt_dim = -(op%ecc_dot_x * cos(theta) + op%ecc_dot_y * sin(theta))
      dhdt_bar = dhdt_dim / max(scale%c_ref * scale%omega_ref, tiny_real)
   end function squeeze_term_bar


   pure function wedge_speed_factor(op, scale) result(u_fac)
      !! ---------------------------------------------------------------------
      !! Fator adimensional do termo de cunha (Couette): omega / omega_ref.
      !!
      !! A escala usa omega_ref = max(|omega|, 1e-6) > 0, portanto o sinal e a
      !! eventual rotacao nula precisam ser reintroduzidos explicitamente:
      !!    |omega| >= omega_ref  ->  u_fac = +/-1   (comportamento anterior do JFO)
      !!    omega = 0             ->  u_fac = 0      (squeeze puro, sem cunha)
      !! ---------------------------------------------------------------------
      type(operating_cond_t), intent(in) :: op
      type(nondim_scale_t),   intent(in) :: scale
      real(dp) :: u_fac
      real(dp) :: omega_loc

      omega_loc = op%omega
      if (abs(omega_loc) <= tiny_real) omega_loc = op%speed_rpm * twopi / 60.0_dp
      u_fac = omega_loc / max(scale%omega_ref, tiny_real)
      u_fac = max(-one, min(one, u_fac))
   end function wedge_speed_factor


   pure elemental function pressure_to_theta_bar(p_bar, p_cav_bar, beta_bar) result(theta_bar)
      !! ---------------------------------------------------------------------
      !! Converts the classical pressure field into the Elrod universal
      !! variable theta.
      !!
      !! If the incoming pressure is already at the cavitation floor, the
      !! legacy solver has no information about the local void fraction.
      !! The safest conservative initialization is theta=1 (fully flooded at
      !! cavitation pressure), and the JFO transport equation then develops the
      !! cavitated fraction self-consistently during the SOR sweeps.
      !! ---------------------------------------------------------------------
      real(dp), intent(in) :: p_bar, p_cav_bar, beta_bar
      real(dp) :: theta_bar

      if (p_bar <= p_cav_bar + 1.0e-14_dp) then
         theta_bar = one
      else
         theta_bar = exp((p_bar - p_cav_bar) / max(beta_bar, tiny_real))
      end if
   end function pressure_to_theta_bar


   pure elemental function theta_to_pressure_bar(theta_bar, p_cav_bar, beta_bar) result(p_bar)
      real(dp), intent(in) :: theta_bar, p_cav_bar, beta_bar
      real(dp) :: p_bar

      if (theta_bar < one) then
         p_bar = p_cav_bar
      else
         p_bar = p_cav_bar + beta_bar * log(max(theta_bar, one))
      end if
   end function theta_to_pressure_bar


   pure function effective_epsilon_smooth(ctrl) result(eps_sw)
      type(solver_control_t), intent(in) :: ctrl
      real(dp) :: eps_sw

      if (ctrl%is_dynamic_perturbation) then
         eps_sw = max(ctrl%epsilon_smooth_dyn, tiny_real)
      else
         eps_sw = max(ctrl%epsilon_smooth_eq, tiny_real)
      end if
   end function effective_epsilon_smooth


   pure function lower_ascii(text) result(out)
      character(len=*), intent(in) :: text
      character(len=32) :: out
      integer :: i, code

      out = adjustl(trim(text))
      do i = 1, len_trim(out)
         code = iachar(out(i:i))
         if (code >= iachar('A') .and. code <= iachar('Z')) out(i:i) = achar(code + 32)
      end do
   end function lower_ascii


   pure function is_cavitation_active(ctrl) result(active)
      type(solver_control_t), intent(in) :: ctrl
      logical :: active
      character(len=32) :: model_tag

      model_tag = lower_ascii(ctrl%cavitation_model)
      if (len_trim(model_tag) == 0) model_tag = 'jfo'

      active = ctrl%enforce_cavitation
      if (trim(model_tag) == 'none') active = .false.
   end function is_cavitation_active


   pure elemental function full_film_switch(theta_a, theta_b, eps_sw) result(g_face)
      !! ------------------------------------------------------------------
      !! Chaveamento JFO LEGADO, avaliado na face (baseline; ver
      !! jfo_switch_model = 'legacy_symmetric'):
      !!    theta_med = 0.5 (theta_a + theta_b)
      !!    x = (theta_med - 1)/eps ;  g = 0.5 (1 + x/sqrt(1+x^2))  => g(1) = 0.5
      !!
      !! Defeitos demonstrados (VERIFICACAO_REYNOLDS_JFO.md, secao 4):
      !!  (a) como theta-1 = (p-p_cav)/beta ~ 1e-4..1e-2 no filme pressurizado,
      !!      g < 1 reduz a mobilidade de Poiseuille dentro do filme completo;
      !!  (b) o fluxo difusivo g_face*(theta_N - theta_P) usa a diferenca de
      !!      theta atraves da fronteira de ruptura, e nao a diferenca de
      !!      pressao; no limite eps -> 0 a face fica bloqueada e a pressao
      !!      nao satisfaz dp/dn = 0 na ruptura.
      !! ------------------------------------------------------------------
      real(dp), intent(in) :: theta_a, theta_b, eps_sw
      real(dp) :: g_face
      real(dp) :: theta_med, x, x2

      theta_med = 0.5_dp * (theta_a + theta_b)
      x  = (theta_med - one) / max(eps_sw, tiny_real)
      x2 = x * x
      g_face = 0.5_dp * (one + x / sqrt(one + x2))
   end function full_film_switch


   pure subroutine face_diffusion_coeffs(theta_p, theta_n, d_base, eps_sw, nodal, c_p, c_n, s_f, d_full)
      !! ------------------------------------------------------------------
      !! Coeficientes do fluxo de Poiseuille (em massa) atraves de uma face de
      !! condutancia d_base = Gamma_face * beta_bar * A / delta.
      !!
      !! nodal = .true.  (Elrod-Adams, 'elrod_nodal'; padrao da qualificacao)
      !!    Phi(theta) = max(theta - 1, 0) = (rho/rho_c)(p - p_cav)/beta
      !!    fluxo que SAI de P pela face:  d_base * (Phi_P - Phi_N)
      !!    A parcela do vizinho e devolvida em (c_n, s_f):
      !!       d_base * Phi_N = c_n * theta_N + s_f ,  c_n = d_base g_N ,  s_f = -d_base g_N
      !!    A parcela de P (d_base * Phi_P) NAO entra em c_p: ela e tratada pela
      !!    solucao exata da equacao linear por partes da celula (ver laco SOR),
      !!    com d_full acumulando a condutancia total de filme completo.
      !!    Phi e continua em theta = 1; o fluxo entre uma celula de filme
      !!    completo e uma cavitada e proporcional a (p - p_cav), e a condicao
      !!    de Reynolds (dp/dn = 0, p = p_cav) emerge na ruptura.
      !!
      !! nodal = .false. (legado)
      !!    fluxo = d_base g_face (theta_P - theta_N)  => c_p = c_n = d_base g_face
      !! ------------------------------------------------------------------
      real(dp), intent(in)  :: theta_p, theta_n, d_base, eps_sw
      logical,  intent(in)  :: nodal
      real(dp), intent(out) :: c_p, c_n, s_f, d_full
      real(dp) :: g_n, g_f

      if (nodal) then
         g_n = merge(one, zero, theta_n >= one)
         c_p = zero
         c_n = d_base * g_n
         s_f = -d_base * g_n
         d_full = d_base
      else
         g_f = full_film_switch(theta_p, theta_n, eps_sw)
         c_p = d_base * g_f
         c_n = c_p
         s_f = zero
         d_full = zero
      end if
   end subroutine face_diffusion_coeffs


   subroutine build_reynolds_scales_from_fields(geom, mesh, op, ctrl, mu, scale)
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(solver_control_t), intent(in)  :: ctrl
      real(dp),               intent(in)  :: mu(:,:)
      type(nondim_scale_t),   intent(out) :: scale
      type(oil_prop_t) :: oil_dummy

      oil_dummy%mu_ref  = one
      oil_dummy%rho_ref = one
      oil_dummy%cp_ref  = one
      oil_dummy%k_ref   = one
      oil_dummy%t_ref   = max(op%t_inlet, one)

      call build_nondim_scales_from_fields(geom, mesh, op, oil_dummy, ctrl, mu, scale)
   end subroutine build_reynolds_scales_from_fields


   subroutine initialize_pressure_field(mesh, op, ctrl, p)
      type(mesh_t),            intent(in)    :: mesh
      type(operating_cond_t),  intent(in)    :: op
      type(solver_control_t),  intent(in)    :: ctrl
      real(dp),                intent(inout) :: p(:,:)

      real(dp) :: p_feed

      if (size(p,1) /= mesh%ntheta .or. size(p,2) /= mesh%nz) then
         error stop 'initialize_pressure_field: incompatible pressure array shape.'
      end if

      if (is_cavitation_active(ctrl)) then
         p_feed = max(op%p_inlet, ctrl%p_cav)
      else
         p_feed = op%p_inlet
      end if
      p = p_feed
   end subroutine initialize_pressure_field


   subroutine assemble_reynolds_coefficients(scale, mesh, op, h_bar, dH_dtheta, mu_bar, &
                                             ae, aw, an, as, ap, su)
      !! ---------------------------------------------------------------------
      !! COMPATIBILITY HELPER
      !!
      !! This linear full-film assembly routine is preserved because it is a
      !! public symbol in the original module. The JFO / Elrod solver path no
      !! longer relies on this preassembled operator because the switch function
      !! g(theta) and the upwind mass-flux term must be updated locally inside
      !! the nonlinear SOR loop.
      !!
      !! The routine therefore still builds the legacy full-film coefficients so
      !! that external callers are not broken, but solve_reynolds_2d_sor_nd now
      !! bypasses it and performs the JFO coefficient construction on-the-fly.
      !! ---------------------------------------------------------------------
      type(nondim_scale_t),   intent(in)  :: scale
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h_bar(:,:), dH_dtheta(:,:), mu_bar(:,:)
      real(dp),               intent(out) :: ae(:,:), aw(:,:), an(:,:), as(:,:), ap(:,:), su(:,:)

      integer(i4) :: i, j, ie, iw, js
      real(dp) :: dtheta, dzeta, area_theta, area_zeta, p_feed_bar, p_out_bar
      real(dp) :: gamma_p, gamma_e, gamma_w, gamma_n, gamma_s, dhdt_bar, a_bc, u_fac

      if (size(h_bar,1) /= mesh%ntheta .or. size(h_bar,2) /= mesh%nz) then
         error stop 'assemble_reynolds_coefficients: h_bar shape mismatch.'
      end if
      if (size(mu_bar,1) /= mesh%ntheta .or. size(mu_bar,2) /= mesh%nz) then
         error stop 'assemble_reynolds_coefficients: mu_bar shape mismatch.'
      end if
      if (size(dH_dtheta,1) /= mesh%ntheta .or. size(dH_dtheta,2) /= mesh%nz) then
         error stop 'assemble_reynolds_coefficients: dH_dtheta shape mismatch.'
      end if

      dtheta     = scale%dtheta_ref
      dzeta      = scale%dzeta_ref
      area_theta = dzeta
      area_zeta  = dtheta
      p_feed_bar = max(scale%p_inlet_bar, scale%p_cav_bar)
      p_out_bar  = max(scale%p_outlet_bar, scale%p_cav_bar)

      ae = zero; aw = zero; an = zero; as = zero; ap = zero; su = zero
      u_fac = wedge_speed_factor(op, scale)

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta

            if (.not. mesh%active(i,j)) then
               ap(i,j) = one
               su(i,j) = p_feed_bar
               cycle
            end if

            gamma_p = mobility_bar(h_bar(i,j), mu_bar(i,j))
            dhdt_bar = squeeze_term_bar(mesh%theta(i), op, scale)

            ! Montagem: ap*p_P - sum(a_N*p_N) = su  discretiza  -div(Gamma grad p) dV.
            ! Reynolds:  div(Gamma grad p) = (U/2) dh/ds + dh/dt
            !   =>  su = -( u_fac * 0.5 * dH/dtheta + dH/dtbar ) dV
            ! (ver doc/qualification/VERIFICACAO_REYNOLDS_JFO.md, secao 2)
            su(i,j) = -(u_fac * half * dH_dtheta(i,j) + dhdt_bar) * dtheta * dzeta

            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta

            if (mesh%active(ie,j)) then
               gamma_e = harmonic_mean(gamma_p, mobility_bar(h_bar(ie,j), mu_bar(ie,j)))
               ae(i,j) = gamma_e * area_theta / dtheta
               ap(i,j) = ap(i,j) + ae(i,j)
            else
               a_bc    = 2.0_dp * gamma_p * area_theta / dtheta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_feed_bar
            end if

            if (mesh%active(iw,j)) then
               gamma_w = harmonic_mean(gamma_p, mobility_bar(h_bar(iw,j), mu_bar(iw,j)))
               aw(i,j) = gamma_w * area_theta / dtheta
               ap(i,j) = ap(i,j) + aw(i,j)
            else
               a_bc    = 2.0_dp * gamma_p * area_theta / dtheta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_feed_bar
            end if

            if (j < mesh%nz) then
               if (mesh%active(i,j+1)) then
                  gamma_n = harmonic_mean(gamma_p, mobility_bar(h_bar(i,j+1), mu_bar(i,j+1)))
                  an(i,j) = scale%lambda_z2 * gamma_n * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + an(i,j)
               else
                  a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + a_bc
                  su(i,j) = su(i,j) + a_bc * p_out_bar
               end if
            else
               a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_out_bar
            end if

            if (j > 1) then
               js = j - 1
               if (mesh%active(i,js)) then
                  gamma_s = harmonic_mean(gamma_p, mobility_bar(h_bar(i,js), mu_bar(i,js)))
                  as(i,j) = scale%lambda_z2 * gamma_s * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + as(i,j)
               else
                  a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + a_bc
                  su(i,j) = su(i,j) + a_bc * p_out_bar
               end if
            else
               a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_out_bar
            end if

            ap(i,j) = max(ap(i,j), tiny_real)
         end do
      end do
   end subroutine assemble_reynolds_coefficients


   subroutine assemble_reynolds_coefficients_full_film(scale, mesh, op, h_bar, dH_dtheta, mu_bar, &
                                                       ae, aw, an, as, ap, su)
      type(nondim_scale_t),   intent(in)  :: scale
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h_bar(:,:), dH_dtheta(:,:), mu_bar(:,:)
      real(dp),               intent(out) :: ae(:,:), aw(:,:), an(:,:), as(:,:), ap(:,:), su(:,:)

      integer(i4) :: i, j, ie, iw, js
      real(dp) :: dtheta, dzeta, area_theta, area_zeta, p_feed_bar, p_out_bar
      real(dp) :: gamma_p, gamma_e, gamma_w, gamma_n, gamma_s, dhdt_bar, a_bc, u_fac

      if (size(h_bar,1) /= mesh%ntheta .or. size(h_bar,2) /= mesh%nz) then
         error stop 'assemble_reynolds_coefficients_full_film: h_bar shape mismatch.'
      end if
      if (size(mu_bar,1) /= mesh%ntheta .or. size(mu_bar,2) /= mesh%nz) then
         error stop 'assemble_reynolds_coefficients_full_film: mu_bar shape mismatch.'
      end if
      if (size(dH_dtheta,1) /= mesh%ntheta .or. size(dH_dtheta,2) /= mesh%nz) then
         error stop 'assemble_reynolds_coefficients_full_film: dH_dtheta shape mismatch.'
      end if

      dtheta     = scale%dtheta_ref
      dzeta      = scale%dzeta_ref
      area_theta = dzeta
      area_zeta  = dtheta
      p_feed_bar = scale%p_inlet_bar
      p_out_bar  = scale%p_outlet_bar

      ae = zero; aw = zero; an = zero; as = zero; ap = zero; su = zero
      u_fac = wedge_speed_factor(op, scale)

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) then
               ap(i,j) = one
               su(i,j) = p_feed_bar
               cycle
            end if

            gamma_p = mobility_bar(h_bar(i,j), mu_bar(i,j))
            dhdt_bar = squeeze_term_bar(mesh%theta(i), op, scale)

            ! Montagem: ap*p_P - sum(a_N*p_N) = su  discretiza  -div(Gamma grad p) dV.
            ! Reynolds:  div(Gamma grad p) = (U/2) dh/ds + dh/dt
            !   =>  su = -( u_fac * 0.5 * dH/dtheta + dH/dtbar ) dV
            ! (ver doc/qualification/VERIFICACAO_REYNOLDS_JFO.md, secao 2)
            su(i,j) = -(u_fac * half * dH_dtheta(i,j) + dhdt_bar) * dtheta * dzeta

            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta

            if (mesh%active(ie,j)) then
               gamma_e = harmonic_mean(gamma_p, mobility_bar(h_bar(ie,j), mu_bar(ie,j)))
               ae(i,j) = gamma_e * area_theta / dtheta
               ap(i,j) = ap(i,j) + ae(i,j)
            else
               a_bc    = 2.0_dp * gamma_p * area_theta / dtheta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_feed_bar
            end if

            if (mesh%active(iw,j)) then
               gamma_w = harmonic_mean(gamma_p, mobility_bar(h_bar(iw,j), mu_bar(iw,j)))
               aw(i,j) = gamma_w * area_theta / dtheta
               ap(i,j) = ap(i,j) + aw(i,j)
            else
               a_bc    = 2.0_dp * gamma_p * area_theta / dtheta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_feed_bar
            end if

            if (j < mesh%nz) then
               if (mesh%active(i,j+1)) then
                  gamma_n = harmonic_mean(gamma_p, mobility_bar(h_bar(i,j+1), mu_bar(i,j+1)))
                  an(i,j) = scale%lambda_z2 * gamma_n * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + an(i,j)
               else
                  a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + a_bc
                  su(i,j) = su(i,j) + a_bc * p_out_bar
               end if
            else
               a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_out_bar
            end if

            if (j > 1) then
               js = j - 1
               if (mesh%active(i,js)) then
                  gamma_s = harmonic_mean(gamma_p, mobility_bar(h_bar(i,js), mu_bar(i,js)))
                  as(i,j) = scale%lambda_z2 * gamma_s * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + as(i,j)
               else
                  a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
                  ap(i,j) = ap(i,j) + a_bc
                  su(i,j) = su(i,j) + a_bc * p_out_bar
               end if
            else
               a_bc    = 2.0_dp * scale%lambda_z2 * gamma_p * area_zeta / dzeta
               ap(i,j) = ap(i,j) + a_bc
               su(i,j) = su(i,j) + a_bc * p_out_bar
            end if

            ap(i,j) = max(ap(i,j), tiny_real)
         end do
      end do
   end subroutine assemble_reynolds_coefficients_full_film


   subroutine solve_reynolds_full_film_nd(scale, mesh, op, ctrl, h_bar, dH_dtheta, mu_bar, p_bar, converged, niter, res_max, obstacle)
      !! obstacle = .true.: obstaculo de pressao p >= p_cav por SOR projetado
      !! (condicao de Reynolds/Swift-Stieber; NAO conservativo em massa na
      !! reformacao - modelo distinto do JFO, identificado como tal).
      type(nondim_scale_t),   intent(in)    :: scale
      type(mesh_t),           intent(in)    :: mesh
      type(operating_cond_t), intent(in)    :: op
      type(solver_control_t), intent(in)    :: ctrl
      real(dp),               intent(in)    :: h_bar(:,:), dH_dtheta(:,:), mu_bar(:,:)
      real(dp),               intent(inout) :: p_bar(:,:)
      logical,                intent(out)   :: converged
      integer(i4),            intent(out)   :: niter
      real(dp),               intent(out)   :: res_max
      logical, optional,      intent(in)    :: obstacle

      logical :: use_obstacle
      integer(i4) :: i, j, iter, color, i0, ie, iw, jn, js
      real(dp) :: w, p_old, p_new, p_star, rhs, res_num, p_scale, p_feed_bar, p_out_bar
      real(dp) :: ae(mesh%ntheta, mesh%nz), aw(mesh%ntheta, mesh%nz), an(mesh%ntheta, mesh%nz)
      real(dp) :: as(mesh%ntheta, mesh%nz), ap(mesh%ntheta, mesh%nz), su(mesh%ntheta, mesh%nz)

      ! One-shot warning: this code path is laminar-only in Phase 1.
      if (turbulence_is_active(ctrl) .and. .not. warned_full_film_turb) then
         write(stdout,'(a)') '[WARN] Turbulence requested, but full-film Reynolds path is still laminar-only.'
         write(stdout,'(a)') "[WARN] Use cavitation_model='jfo' for turbulent generalized Reynolds in this version."
         warned_full_film_turb = .true.
      end if

      use_obstacle = .false.
      if (present(obstacle)) use_obstacle = obstacle

      if (use_obstacle) then
         ! contornos limitados inferiormente por p_cav
         call assemble_reynolds_coefficients(scale, mesh, op, h_bar, dH_dtheta, mu_bar, ae, aw, an, as, ap, su)
         p_feed_bar = max(scale%p_inlet_bar,  scale%p_cav_bar)
         p_out_bar  = max(scale%p_outlet_bar, scale%p_cav_bar)
      else
         call assemble_reynolds_coefficients_full_film(scale, mesh, op, h_bar, dH_dtheta, mu_bar, ae, aw, an, as, ap, su)
         p_feed_bar = scale%p_inlet_bar
         p_out_bar  = scale%p_outlet_bar
      end if

      w = ctrl%omega_sor

      where (.not. mesh%active) p_bar = p_feed_bar

      converged = .false.
      res_max = huge(one)
      niter = 0

      do iter = 1, ctrl%max_iter_reynolds
         res_num = zero
         p_scale = max(maxval(abs(p_bar), mask=mesh%active), max(abs(p_feed_bar), abs(p_out_bar), one))

         do color = 0, 1
            do j = 1, mesh%nz
               i0 = 1 + iand(j + color, 1_i4)
               do i = i0, mesh%ntheta, 2
                  if (.not. mesh%active(i,j)) cycle

                  ie = i + 1
                  if (ie > mesh%ntheta) ie = 1
                  iw = i - 1
                  if (iw < 1) iw = mesh%ntheta
                  jn = min(j + 1_i4, mesh%nz)
                  js = max(j - 1_i4, 1_i4)

                  p_old = p_bar(i,j)
                  rhs = su(i,j)
                  if (mesh%active(ie,j)) rhs = rhs + ae(i,j) * p_bar(ie,j)
                  if (mesh%active(iw,j)) rhs = rhs + aw(i,j) * p_bar(iw,j)
                  if (j < mesh%nz .and. mesh%active(i,jn)) rhs = rhs + an(i,j) * p_bar(i,jn)
                  if (j > 1_i4 .and. mesh%active(i,js)) rhs = rhs + as(i,j) * p_bar(i,js)

                  p_star = rhs / max(ap(i,j), tiny_real)
                  p_new = (one - w) * p_old + w * p_star
                  if (use_obstacle) p_new = max(p_new, scale%p_cav_bar)
                  p_bar(i,j) = p_new

                  res_num = max(res_num, abs(p_new - p_old))
               end do
            end do
         end do

         where (.not. mesh%active) p_bar = p_feed_bar
         res_max = res_num / max(p_scale, one)

         if (ctrl%sor_log_screen) then
            if (mod(iter, max(ctrl%sor_log_every,1_i4)) == 0 .or. iter == 1) then
               write(stdout,'(a,i6,a,es12.5)') '       Reynolds SOR (full-film) | Iters: ', iter, ' | P-Res: ', res_max
            end if
         end if

         if (res_max <= ctrl%tol_reynolds) then
            converged = .true.
            niter = iter
            exit
         end if
      end do

      if (.not. converged) niter = ctrl%max_iter_reynolds
   end subroutine solve_reynolds_full_film_nd


   subroutine solve_reynolds_2d_sor_nd(scale, mesh, op, ctrl, h_bar, dH_dtheta, mu_bar, p_bar, converged, niter, res_max, theta_init, theta_out_field, oil, k_theta_out, k_z_out, re_turb_out)
      type(nondim_scale_t),   intent(in)    :: scale
      type(mesh_t),           intent(in)    :: mesh
      type(operating_cond_t), intent(in)    :: op
      type(solver_control_t), intent(in)    :: ctrl
      real(dp),               intent(in)    :: h_bar(:,:), dH_dtheta(:,:), mu_bar(:,:)
      real(dp),               intent(inout) :: p_bar(:,:)
      logical,                intent(out)   :: converged
      integer(i4),            intent(out)   :: niter
      real(dp),               intent(out)   :: res_max
      real(dp), optional,     intent(in)    :: theta_init(:,:)
      real(dp), optional,     intent(out)   :: theta_out_field(:,:)
      type(oil_prop_t), optional, intent(in) :: oil
      real(dp), optional, intent(out) :: k_theta_out(:,:), k_z_out(:,:), re_turb_out(:,:)

      integer(i4) :: i, j, ie, iw, js, jn, iter, color, i0
      integer(i4) :: ie_of_i(mesh%ntheta), iw_of_i(mesh%ntheta)
      logical     :: active_e, active_w, active_n, active_s
      logical     :: has_theta_init, has_theta_out, use_omp_reynolds, sw_nodal
      real(dp) :: w, beta_bar, p_feed_bar, p_out_bar, p_ref_bar
      real(dp) :: theta_feed, theta_bc_out, theta_floor, theta_cap
      real(dp) :: dtheta, dzeta, area_theta, area_zeta, cell_vol, u_sign
      real(dp) :: diff_theta_mul, diff_z_mul, bc_theta_mul, bc_z_mul, conv_theta_mul
      real(dp) :: theta_old, theta_new, theta_star, theta_scale, res_num
      real(dp) :: theta_p, theta_e, theta_w, theta_n, theta_s
      real(dp) :: h_p, gamma_p
      real(dp) :: de, dw, dn, ds, g_face, coef_bc
      real(dp) :: fe, fw, su, ap_loc, ae_loc, aw_loc, an_loc, as_loc
      real(dp) :: dhdt_bar, inv_dtheta, inv_dzeta, eps_sw
      real(dp) :: c_p, c_n, s_f, w_loc, d_f, sum_d
      real(dp) :: res_check, mres
      integer(i4) :: n_stall
      logical     :: mass_checked_once

      ! Automatic arrays (stack) — mesh is small (~2500 cells), avoids malloc overhead.
      real(dp) :: theta_bar(mesh%ntheta, mesh%nz), gamma_arr(mesh%ntheta, mesh%nz), dhdt_arr(mesh%ntheta, mesh%nz)
      real(dp) :: gamma_theta_arr(mesh%ntheta, mesh%nz), gamma_z_arr(mesh%ntheta, mesh%nz)
      real(dp) :: k_theta_arr(mesh%ntheta, mesh%nz), k_z_arr(mesh%ntheta, mesh%nz)
      real(dp) :: gamma_e_face(mesh%ntheta, mesh%nz), gamma_w_face(mesh%ntheta, mesh%nz)
      real(dp) :: gamma_n_face(mesh%ntheta, mesh%nz), gamma_s_face(mesh%ntheta, mesh%nz)
      real(dp) :: h_face_e_arr(mesh%ntheta, mesh%nz), h_face_w_arr(mesh%ntheta, mesh%nz)
      logical  :: active_e_arr(mesh%ntheta, mesh%nz), active_w_arr(mesh%ntheta, mesh%nz)
      logical  :: active_n_arr(mesh%ntheta, mesh%nz), active_s_arr(mesh%ntheta, mesh%nz)
      real(dp) :: gamma_theta_p, gamma_z_p, rho_phys_loc

      if (size(h_bar,1) /= mesh%ntheta .or. size(h_bar,2) /= mesh%nz) then
         error stop 'solve_reynolds_2d_sor_nd: incompatible film-thickness array shape.'
      end if
      if (present(theta_init)) then
         if (size(theta_init,1) /= mesh%ntheta .or. size(theta_init,2) /= mesh%nz) then
            error stop 'solve_reynolds_2d_sor_nd: theta_init shape mismatch.'
         end if
      end if
      if (present(theta_out_field)) then
         if (size(theta_out_field,1) /= mesh%ntheta .or. size(theta_out_field,2) /= mesh%nz) then
            error stop 'solve_reynolds_2d_sor_nd: theta_out_field shape mismatch.'
         end if
      end if

      if (.not. is_cavitation_active(ctrl)) then
         call solve_reynolds_full_film_nd(scale, mesh, op, ctrl, h_bar, dH_dtheta, mu_bar, p_bar, converged, niter, res_max)
         if (present(theta_out_field)) theta_out_field = one
         return
      end if

      if (trim(lower_ascii(ctrl%cavitation_model)) == 'reynolds') then
         call solve_reynolds_full_film_nd(scale, mesh, op, ctrl, h_bar, dH_dtheta, mu_bar, p_bar, converged, niter, res_max, &
                                          obstacle=.true.)
         if (present(theta_out_field)) theta_out_field = one
         if (present(k_theta_out)) k_theta_out = 12.0_dp
         if (present(k_z_out))     k_z_out     = 12.0_dp
         if (present(re_turb_out)) re_turb_out = zero
         return
      end if

      ! ----------------------------------------------------------------------
      ! Nondimensional parameters and numerical guardrails.
      ! ----------------------------------------------------------------------
      w          = ctrl%omega_sor
      beta_bar   = ctrl%jfo_bulk_modulus / max(scale%p_ref, tiny_real)
      p_feed_bar = max(scale%p_inlet_bar,  scale%p_cav_bar)
      p_out_bar  = max(scale%p_outlet_bar, scale%p_cav_bar)
      p_ref_bar  = max(max(abs(p_feed_bar), abs(p_out_bar)), max(abs(scale%p_cav_bar), one))

      theta_feed   = pressure_to_theta_bar(p_feed_bar, scale%p_cav_bar, beta_bar)
      theta_bc_out = pressure_to_theta_bar(p_out_bar,  scale%p_cav_bar, beta_bar)
      theta_floor  = theta_floor_default
      theta_cap    = theta_cap_default
      eps_sw       = effective_epsilon_smooth(ctrl)
      sw_nodal = (trim(lower_ascii(ctrl%jfo_switch_model)) /= 'legacy_symmetric')
      has_theta_init = present(theta_init)
      has_theta_out  = present(theta_out_field)

      dtheta     = scale%dtheta_ref
      dzeta      = scale%dzeta_ref
      area_theta = dzeta
      area_zeta  = dtheta
      cell_vol   = dtheta * dzeta

      inv_dtheta = one / max(dtheta, tiny_real)
      inv_dzeta  = one / max(dzeta, tiny_real)

      diff_theta_mul = beta_bar * area_theta * inv_dtheta
      diff_z_mul     = scale%lambda_z2 * beta_bar * area_zeta * inv_dzeta
      bc_theta_mul   = 2.0_dp * diff_theta_mul
      bc_z_mul       = 2.0_dp * diff_z_mul

      u_sign = wedge_speed_factor(op, scale)
      conv_theta_mul = half * u_sign * area_theta

      use_omp_reynolds = (mesh%ntheta * mesh%nz >= 8192_i4)

      do i = 1, mesh%ntheta
         ie_of_i(i) = i + 1; if (ie_of_i(i) > mesh%ntheta) ie_of_i(i) = 1
         iw_of_i(i) = i - 1; if (iw_of_i(i) < 1) iw_of_i(i) = mesh%ntheta
      end do

      ! ----------------------------------------------------------------------
      ! Initialization of theta and cell invariants.
      ! ----------------------------------------------------------------------
      if (present(oil)) then
         rho_phys_loc = oil%rho_ref
      else
         rho_phys_loc = scale%rho_ref
      end if
      call fill_turbulent_k_fields(ctrl, scale, h_bar, mu_bar, rho_phys_loc, k_theta_arr, k_z_arr)

      !$omp parallel do if(use_omp_reynolds) collapse(2) default(shared) private(i,j) schedule(static)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (mesh%active(i,j)) then
               if (has_theta_init) then
                  theta_bar(i,j) = theta_init(i,j)
               else
                  theta_bar(i,j) = pressure_to_theta_bar(p_bar(i,j), scale%p_cav_bar, beta_bar)
               end if
               theta_bar(i,j) = min(max(theta_bar(i,j), theta_floor), theta_cap)
            else
               theta_bar(i,j) = theta_feed
            end if

            gamma_arr(i,j)       = mobility_bar(h_bar(i,j), mu_bar(i,j))
            gamma_theta_arr(i,j) = mobility_bar_k(h_bar(i,j), mu_bar(i,j), k_theta_arr(i,j))
            gamma_z_arr(i,j)     = mobility_bar_k(h_bar(i,j), mu_bar(i,j), k_z_arr(i,j))
            dhdt_arr(i,j)        = squeeze_term_bar(mesh%theta(i), op, scale)
         end do
      end do
      !$omp end parallel do

      ! ----------------------------------------------------------------------
      ! Precompute face invariants that do not depend on theta.
      ! ----------------------------------------------------------------------
      !$omp parallel do if(use_omp_reynolds) collapse(2) default(shared) private(i,j,ie,iw,jn,js) schedule(static)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = ie_of_i(i)
            iw = iw_of_i(i)
            jn = min(j + 1_i4, mesh%nz)
            js = max(j - 1_i4, 1_i4)

            active_e_arr(i,j) = mesh%active(ie,j)
            active_w_arr(i,j) = mesh%active(iw,j)
            active_n_arr(i,j) = (j < mesh%nz) .and. mesh%active(i,jn)
            active_s_arr(i,j) = (j > 1_i4)    .and. mesh%active(i,js)

            if (active_e_arr(i,j)) then
               gamma_e_face(i,j) = harmonic_mean(gamma_theta_arr(i,j), gamma_theta_arr(ie,j))
               h_face_e_arr(i,j) = half * (h_bar(i,j) + h_bar(ie,j))
            else
               gamma_e_face(i,j) = zero
               h_face_e_arr(i,j) = h_bar(i,j)
            end if

            if (active_w_arr(i,j)) then
               gamma_w_face(i,j) = harmonic_mean(gamma_theta_arr(i,j), gamma_theta_arr(iw,j))
               h_face_w_arr(i,j) = half * (h_bar(i,j) + h_bar(iw,j))
            else
               gamma_w_face(i,j) = zero
               h_face_w_arr(i,j) = h_bar(i,j)
            end if

            if (active_n_arr(i,j)) then
               gamma_n_face(i,j) = harmonic_mean(gamma_z_arr(i,j), gamma_z_arr(i,jn))
            else
               gamma_n_face(i,j) = zero
            end if

            if (active_s_arr(i,j)) then
               gamma_s_face(i,j) = harmonic_mean(gamma_z_arr(i,j), gamma_z_arr(i,js))
            else
               gamma_s_face(i,j) = zero
            end if
         end do
      end do
      !$omp end parallel do

      res_check = huge(1.0_dp)
      n_stall = 0_i4
      mass_checked_once = .false.
      converged = .false.
      res_max = huge(1.0_dp)
      niter = 0

      ! ----------------------------------------------------------------------
      ! Fully parallel red-black Gauss-Seidel SOR.
      ! ----------------------------------------------------------------------
      do iter = 1, ctrl%max_iter_reynolds
         res_num     = zero
         theta_scale = max(p_ref_bar, one)

         !$omp parallel if(use_omp_reynolds) default(shared) &
         !$omp private(j,i0,i,ie,iw,jn,js,theta_old,theta_p,h_p,gamma_p,gamma_theta_p,gamma_z_p,dhdt_bar,ap_loc,ae_loc,aw_loc,an_loc,as_loc,su, &
         !$omp         active_e,theta_e,g_face,de,fe,coef_bc,active_w,theta_w,dw,fw,active_n,theta_n,dn,active_s,theta_s,ds,theta_star,theta_new, &
         !$omp         c_p,c_n,s_f,w_loc,d_f,sum_d)
         do color = 0, 1
            !$omp do reduction(max:res_num,theta_scale) schedule(static)
            do j = 1, mesh%nz
               i0 = 1 + iand(j + color, 1_i4)

               do i = i0, mesh%ntheta, 2
                  if (.not. mesh%active(i,j)) cycle

                  ie = ie_of_i(i)
                  iw = iw_of_i(i)
                  jn = min(j + 1_i4, mesh%nz)
                  js = max(j - 1_i4, 1_i4)

                  theta_old = theta_bar(i,j)
                  theta_p   = theta_old
                  h_p       = h_bar(i,j)
                  gamma_p   = gamma_arr(i,j)
                  gamma_theta_p = gamma_theta_arr(i,j)
                  gamma_z_p     = gamma_z_arr(i,j)
                  dhdt_bar  = dhdt_arr(i,j)

                  ap_loc = zero
                  ae_loc = zero
                  aw_loc = zero
                  an_loc = zero
                  as_loc = zero
                  su     = -theta_p * dhdt_bar * cell_vol
                  sum_d  = zero

                  ! East face
                  active_e = active_e_arr(i,j)
                  if (active_e) then
                     theta_e = theta_bar(ie,j)
                     call face_diffusion_coeffs(theta_p, theta_e, gamma_e_face(i,j) * diff_theta_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     ae_loc = ae_loc + c_n
                     su     = su + s_f

                     fe = conv_theta_mul * h_face_e_arr(i,j)
                     if (fe >= zero) then
                        ap_loc = ap_loc + fe
                     else
                        ae_loc = ae_loc - fe
                     end if
                  else
                     theta_e = theta_feed
                     call face_diffusion_coeffs(theta_p, theta_e, gamma_theta_p * bc_theta_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     su     = su + c_n * theta_e + s_f

                     fe = conv_theta_mul * h_face_e_arr(i,j)
                     if (fe >= zero) then
                        ap_loc = ap_loc + fe
                     else
                        su     = su - fe * theta_e
                     end if
                  end if

                  ! West face
                  active_w = active_w_arr(i,j)
                  if (active_w) then
                     theta_w = theta_bar(iw,j)
                     call face_diffusion_coeffs(theta_p, theta_w, gamma_w_face(i,j) * diff_theta_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     aw_loc = aw_loc + c_n
                     su     = su + s_f

                     fw = conv_theta_mul * h_face_w_arr(i,j)
                     if (fw >= zero) then
                        aw_loc = aw_loc + fw
                     else
                        ap_loc = ap_loc - fw
                     end if
                  else
                     theta_w = theta_feed
                     call face_diffusion_coeffs(theta_p, theta_w, gamma_theta_p * bc_theta_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     su     = su + c_n * theta_w + s_f

                     fw = conv_theta_mul * h_face_w_arr(i,j)
                     if (fw >= zero) then
                        su     = su + fw * theta_w
                     else
                        ap_loc = ap_loc - fw
                     end if
                  end if

                  ! North face
                  active_n = active_n_arr(i,j)
                  if (active_n) then
                     theta_n = theta_bar(i,jn)
                     call face_diffusion_coeffs(theta_p, theta_n, gamma_n_face(i,j) * diff_z_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     an_loc = an_loc + c_n
                     su     = su + s_f
                  else
                     theta_n = theta_bc_out
                     call face_diffusion_coeffs(theta_p, theta_n, gamma_z_p * bc_z_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     su     = su + c_n * theta_n + s_f
                  end if

                  ! South face
                  active_s = active_s_arr(i,j)
                  if (active_s) then
                     theta_s = theta_bar(i,js)
                     call face_diffusion_coeffs(theta_p, theta_s, gamma_s_face(i,j) * diff_z_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     as_loc = as_loc + c_n
                     su     = su + s_f
                  else
                     theta_s = theta_bc_out
                     call face_diffusion_coeffs(theta_p, theta_s, gamma_z_p * bc_z_mul, eps_sw, sw_nodal, c_p, c_n, s_f, d_f)
                     sum_d = sum_d + d_f

                     ap_loc = ap_loc + c_p
                     su     = su + c_n * theta_s + s_f
                  end if

                  ap_loc = max(ap_loc, tiny_real)

                  theta_star = su
                  if (active_e) theta_star = theta_star + ae_loc * theta_bar(ie,j)
                  if (active_w) theta_star = theta_star + aw_loc * theta_bar(iw,j)
                  if (active_n) theta_star = theta_star + an_loc * theta_bar(i,jn)
                  if (active_s) theta_star = theta_star + as_loc * theta_bar(i,js)
                  if (sw_nodal) then
                     ! Equacao da celula (linear por partes, monotona em theta_P):
                     !   F_out*theta_P + sum_d*max(theta_P-1,0) = rhs
                     ! com rhs = fluxos de entrada (Couette upwind + Poiseuille dos
                     ! vizinhos de filme completo) + fonte.  Raiz unica:
                     !   rhs <  F_out  -> celula cavitada   theta_P = rhs/F_out      (< 1)
                     !   rhs >= F_out  -> filme completo    theta_P = (rhs+sum_d)/(F_out+sum_d)  (>= 1)
                     if (theta_star < ap_loc) then
                        theta_star = theta_star / ap_loc
                     else
                        theta_star = (theta_star + sum_d) / (ap_loc + sum_d)
                     end if
                  else
                     theta_star = theta_star / ap_loc
                  end if

                  ! Sobre-relaxacao apenas no regime eliptico (filme completo antes e
                  ! depois da atualizacao); transporte na zona cavitada usa w <= 1.
                  w_loc = w
                  if (sw_nodal .and. (theta_old < one .or. theta_star < one)) w_loc = min(w, one)
                  theta_new = (one - w_loc) * theta_old + w_loc * theta_star
                  theta_new = min(max(theta_new, theta_floor), theta_cap)
                  theta_bar(i,j) = theta_new

                  res_num     = max(res_num, abs(theta_new - theta_old))
                  theta_scale = max(theta_scale, abs(theta_new))
               end do
            end do
            !$omp end do
         end do
         !$omp end parallel

         res_max = res_num / max(theta_scale, one)

         if (ctrl%sor_log_screen) then
            if (mod(iter, max(ctrl%sor_log_every,1_i4)) == 0 .or. iter == 1) then
               write(stdout,'(a,i6,a,es12.5,a,es12.5,a,es12.5)') '       Reynolds SOR (JFO-smooth) | Iters: ', iter, &
                                                        ' | Theta-Res: ', res_max, ' | beta_bar: ', beta_bar, &
                                                        ' | eps_smooth: ', eps_sw
            end if
         end if

         ! P0.1 (rodada 3): a norma de atualizacao abaixo de tol_reynolds so encerra a iteracao
         ! se o residuo VERDADEIRO de massa por celula tambem estiver abaixo de tol_mass_residual
         ! (verificado na primeira vez e depois a cada 50 iteracoes, por custo).
         if (res_max <= ctrl%tol_reynolds) then
            if (.not. mass_checked_once .or. mod(iter, 50_i4) == 0_i4) then
               mass_checked_once = .true.
               mres = jfo_true_mass_residual()
               if (mres <= ctrl%tol_mass_residual) then
                  converged = .true.
                  niter = iter
                  exit
               end if
            end if
         end if

         ! Estagnacao no piso de arredondamento: a cada 200 iteracoes, se a norma de
         ! atualizacao nao caiu ao menos 20 % e ja e pequena (<= 1e-9), avalia-se o
         ! residuo VERDADEIRO de massa; a solucao e aceita se ele for <= tol_mass_residual.
         if (mod(iter, 200_i4) == 0_i4) then
            ! res_check guarda o MENOR residuo de atualizacao ja visto nos pontos de
            ! verificacao; sem novo minimo (queda >= 20 %) em duas verificacoes
            ! consecutivas, a iteracao esta no piso (inclusive se oscila em ciclo limite).
            if (res_max < 0.8_dp * res_check) then
               res_check = res_max
               n_stall = 0_i4
            else
               n_stall = n_stall + 1_i4
            end if
            if (n_stall >= 2_i4 .and. res_max <= 1.0e-9_dp) then
               mres = jfo_true_mass_residual()
               if (mres <= ctrl%tol_mass_residual) then
                  converged = .true.
                  niter = iter
                  exit
               end if
            end if
         end if
      end do

      if (.not. converged) niter = ctrl%max_iter_reynolds

      if (has_theta_out) theta_out_field = theta_bar

      ! ----------------------------------------------------------------------
      ! Reconstruct the classical pressure field.
      ! ----------------------------------------------------------------------
      !$omp parallel do if(use_omp_reynolds) collapse(2) default(shared) private(i,j) schedule(static)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (mesh%active(i,j)) then
               p_bar(i,j) = theta_to_pressure_bar(theta_bar(i,j), scale%p_cav_bar, beta_bar)
            else
               p_bar(i,j) = p_feed_bar
            end if
         end do
      end do
      !$omp end parallel do

      ! ----------------------------------------------------------------------
      ! Optional diagnostic output of turbulence fields.
      ! ----------------------------------------------------------------------
      if (present(k_theta_out)) k_theta_out = k_theta_arr
      if (present(k_z_out))     k_z_out     = k_z_arr
      if (present(re_turb_out)) then
         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               re_turb_out(i,j) = local_shear_reynolds(rho_phys_loc, abs(scale%u_ref), &
                                                       h_bar(i,j)*scale%c_ref, mu_bar(i,j)*scale%mu_ref)
            end do
         end do
      end if

      ! ----------------------------------------------------------------------
      ! Diagnostic banner for turbulence activation (T1b gate). Only printed
      ! when the caller asks for diagnostic outputs (`re_turb_out` present),
      ! which corresponds to the two banner-worthy mod_solver call sites
      ! (THD loop entry + DIAG-E sync). All FD perturbation calls in
      ! mod_dynamics omit those optional arguments, so the banner does not
      ! pollute Kij/Cij logs. Also gated on `ctrl%is_dynamic_perturbation`
      ! as a safety net and on `ctrl%verbose`.
      ! ----------------------------------------------------------------------
      if (turbulence_is_active(ctrl) .and. ctrl%verbose &
          .and. .not. ctrl%is_dynamic_perturbation &
          .and. present(re_turb_out)) then
         block
            real(dp) :: kt_min, kt_max, kz_min, kz_max, re_min, re_max
            real(dp) :: re_loc
            integer(i4) :: ii, jj, nturb
            kt_min = huge(one); kt_max = -huge(one)
            kz_min = huge(one); kz_max = -huge(one)
            re_min = huge(one); re_max = -huge(one)
            nturb  = 0
            do jj = 1, mesh%nz
               do ii = 1, mesh%ntheta
                  if (.not. mesh%active(ii,jj)) cycle
                  kt_min = min(kt_min, k_theta_arr(ii,jj))
                  kt_max = max(kt_max, k_theta_arr(ii,jj))
                  kz_min = min(kz_min, k_z_arr(ii,jj))
                  kz_max = max(kz_max, k_z_arr(ii,jj))
                  re_loc = local_shear_reynolds(rho_phys_loc, abs(scale%u_ref), &
                                                h_bar(ii,jj)*scale%c_ref, &
                                                mu_bar(ii,jj)*scale%mu_ref)
                  re_min = min(re_min, re_loc)
                  re_max = max(re_max, re_loc)
                  if (k_theta_arr(ii,jj) > 12.0_dp + 1.0e-9_dp .or. &
                      k_z_arr(ii,jj)     > 12.0_dp + 1.0e-9_dp) nturb = nturb + 1
               end do
            end do
            write(stdout,'(a)')         '   [TURB] Reynolds-JFO solve completed.'
            write(stdout,'(a,es12.4,a,es12.4)') '          Re_shear    min/max = ', re_min, '  /', re_max
            write(stdout,'(a,f8.3,a,f8.3)')     '          k_theta     min/max = ', kt_min, '  /', kt_max
            write(stdout,'(a,f8.3,a,f8.3)')     '          k_z         min/max = ', kz_min, '  /', kz_max
            write(stdout,'(a,i8,a,i8,a)')       '          cells > laminar     = ', nturb, &
                                               '  of ', count(mesh%active), ' active'
         end block
      end if

   contains

      function jfo_true_mass_residual() result(rmax)
         !! Maior residuo de massa por celula, |fe - fw + fn - fs + theta*dH/dt*vol|,
         !! normalizado pelo fluxo de Couette de filme unitario (0.5*dzeta).
         real(dp) :: rmax
         real(dp) :: qe(mesh%ntheta, mesh%nz), qw(mesh%ntheta, mesh%nz), qn(mesh%ntheta, mesh%nz), qs(mesh%ntheta, mesh%nz)
         integer(i4) :: ii, jj
         call compute_conservative_face_fluxes(scale, mesh, op, ctrl, h_bar, mu_bar, p_bar, theta_bar, qe, qw, qn, qs, &
                                               rho_phys=rho_phys_loc)
         rmax = zero
         do jj = 1, mesh%nz
            do ii = 1, mesh%ntheta
               if (.not. mesh%active(ii,jj)) cycle
               rmax = max(rmax, abs(qe(ii,jj) - qw(ii,jj) + qn(ii,jj) - qs(ii,jj) + theta_bar(ii,jj) * dhdt_arr(ii,jj) * cell_vol))
            end do
         end do
         rmax = rmax / max(half * dzeta, tiny_real)
      end function jfo_true_mass_residual

   end subroutine solve_reynolds_2d_sor_nd


   subroutine solve_reynolds_2d_sor_dim(geom, mesh, op, ctrl, h, dh_dtheta, mu, p, converged, niter, res_max, theta_init, theta_out_field)
      type(bearing_geom_t),   intent(in)    :: geom
      type(mesh_t),           intent(in)    :: mesh
      type(operating_cond_t), intent(in)    :: op
      type(solver_control_t), intent(in)    :: ctrl
      real(dp),               intent(in)    :: h(:,:), dh_dtheta(:,:), mu(:,:)
      real(dp),               intent(inout) :: p(:,:)
      logical,                intent(out)   :: converged
      integer(i4),            intent(out)   :: niter
      real(dp),               intent(out)   :: res_max
      real(dp), optional,     intent(in)    :: theta_init(:,:)
      real(dp), optional,     intent(out)   :: theta_out_field(:,:)

      type(nondim_scale_t) :: scale
      real(dp) :: h_bar(mesh%ntheta, mesh%nz), dhbar_dtheta(mesh%ntheta, mesh%nz)
      real(dp) :: mu_bar(mesh%ntheta, mesh%nz), p_bar(mesh%ntheta, mesh%nz)

      if (size(h,1) /= mesh%ntheta .or. size(h,2) /= mesh%nz) then
         error stop 'solve_reynolds_2d_sor_dim: h shape mismatch.'
      end if
      if (size(mu,1) /= mesh%ntheta .or. size(mu,2) /= mesh%nz) then
         error stop 'solve_reynolds_2d_sor_dim: mu shape mismatch.'
      end if
      if (size(p,1) /= mesh%ntheta .or. size(p,2) /= mesh%nz) then
         error stop 'solve_reynolds_2d_sor_dim: p shape mismatch.'
      end if
      if (size(dh_dtheta,1) /= mesh%ntheta .or. size(dh_dtheta,2) /= mesh%nz) then
         error stop 'solve_reynolds_2d_sor_dim: dh_dtheta shape mismatch.'
      end if
      if (present(theta_init)) then
         if (size(theta_init,1) /= mesh%ntheta .or. size(theta_init,2) /= mesh%nz) then
            error stop 'solve_reynolds_2d_sor_dim: theta_init shape mismatch.'
         end if
      end if
      if (present(theta_out_field)) then
         if (size(theta_out_field,1) /= mesh%ntheta .or. size(theta_out_field,2) /= mesh%nz) then
            error stop 'solve_reynolds_2d_sor_dim: theta_out_field shape mismatch.'
         end if
      end if

      call build_reynolds_scales_from_fields(geom, mesh, op, ctrl, mu, scale)

      h_bar        = h / scale%c_ref
      dhbar_dtheta = dh_dtheta / scale%c_ref
      mu_bar       = mu / scale%mu_ref
      p_bar        = p / scale%p_ref

      if (present(theta_init) .and. present(theta_out_field)) then
         call solve_reynolds_2d_sor_nd(scale, mesh, op, ctrl, h_bar, dhbar_dtheta, mu_bar, p_bar, &
                                       converged, niter, res_max, theta_init=theta_init, theta_out_field=theta_out_field)
      else if (present(theta_init)) then
         call solve_reynolds_2d_sor_nd(scale, mesh, op, ctrl, h_bar, dhbar_dtheta, mu_bar, p_bar, &
                                       converged, niter, res_max, theta_init=theta_init)
      else if (present(theta_out_field)) then
         call solve_reynolds_2d_sor_nd(scale, mesh, op, ctrl, h_bar, dhbar_dtheta, mu_bar, p_bar, &
                                       converged, niter, res_max, theta_out_field=theta_out_field)
      else
         call solve_reynolds_2d_sor_nd(scale, mesh, op, ctrl, h_bar, dhbar_dtheta, mu_bar, p_bar, converged, niter, res_max)
      end if

      p = p_bar * scale%p_ref
   end subroutine solve_reynolds_2d_sor_dim


   subroutine compute_conservative_face_fluxes(scale, mesh, op, ctrl, h_bar, mu_bar, p_bar, theta, &
                                               fe, fw, fn, fs, rho_phys)
      !! ---------------------------------------------------------------------
      !! Fluxos por face da discretizacao de Reynolds/JFO, no MESMO formato usado
      !! na montagem (adimensionais, ja multiplicados pela area da face, sentido
      !! positivo = +theta para fe/fw e +zeta para fn/fs):
      !!
      !!     Q_face [m3/s, normalizado por rho_c] = c_ref * u_ref * l_ref * f
      !!
      !! Residuo de massa da celula (regime permanente, sem squeeze):
      !!     fe - fw + fn - fs = 0
      !!
      !! Modelos:
      !!   jfo nodal        f = conv*h_f*theta_up - D (Phi_N - Phi_P), Phi = beta*max(theta-1,0)
      !!   jfo legado       f = conv*h_f*theta_up - g_face D beta (theta_N - theta_P)
      !!   sem cavitacao /  f = conv*h_f - D (P_N - P_P)        (potencial = pressao)
      !!   obstaculo
      !! Faces de contorno usam a mesma meia-distancia (2*D_P) da montagem.
      !! ---------------------------------------------------------------------
      type(nondim_scale_t),   intent(in)  :: scale
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(solver_control_t), intent(in)  :: ctrl
      real(dp),               intent(in)  :: h_bar(:,:), mu_bar(:,:), p_bar(:,:), theta(:,:)
      real(dp),               intent(out) :: fe(:,:), fw(:,:), fn(:,:), fs(:,:)
      real(dp), optional,     intent(in)  :: rho_phys

      integer(i4) :: i, j, ie, iw, n1, n2, mode
      real(dp) :: dtheta, dzeta, conv, beta_bar, eps_sw, tmul, zmul, p_feed, p_out, th_feed, th_out
      real(dp) :: rho_loc, g_f
      real(dp) :: kth(mesh%ntheta, mesh%nz), kz(mesh%ntheta, mesh%nz)
      real(dp) :: gth(mesh%ntheta, mesh%nz), gz(mesh%ntheta, mesh%nz), pot(mesh%ntheta, mesh%nz), car(mesh%ntheta, mesh%nz)
      real(dp) :: pot_feed, pot_out, car_feed
      character(len=32) :: tag

      n1 = mesh%ntheta; n2 = mesh%nz
      dtheta = scale%dtheta_ref
      dzeta  = scale%dzeta_ref
      conv   = half * wedge_speed_factor(op, scale) * dzeta
      tag = lower_ascii(ctrl%cavitation_model)

      ! mode: 1 = potencial de pressao (sem cavitacao / obstaculo); 2 = JFO nodal; 3 = JFO legado
      if (.not. is_cavitation_active(ctrl)) then
         mode = 1
         p_feed = scale%p_inlet_bar
         p_out  = scale%p_outlet_bar
      else if (trim(tag) == 'reynolds') then
         mode = 1
         p_feed = max(scale%p_inlet_bar,  scale%p_cav_bar)
         p_out  = max(scale%p_outlet_bar, scale%p_cav_bar)
      else if (trim(lower_ascii(ctrl%jfo_switch_model)) == 'legacy_symmetric') then
         mode = 3
      else
         mode = 2
      end if

      rho_loc = scale%rho_ref
      if (present(rho_phys)) rho_loc = rho_phys
      if (mode == 1) then
         kth = 12.0_dp
         kz  = 12.0_dp
      else
         call fill_turbulent_k_fields(ctrl, scale, h_bar, mu_bar, rho_loc, kth, kz)
      end if
      gth = mobility_bar_k(h_bar, mu_bar, kth)
      gz  = mobility_bar_k(h_bar, mu_bar, kz)

      if (mode == 1) then
         pot = p_bar
         car = one
         pot_feed = p_feed
         pot_out  = p_out
         car_feed = one
         tmul = dzeta / dtheta
         zmul = scale%lambda_z2 * dtheta / dzeta
         eps_sw = one
         beta_bar = one
      else
         beta_bar = ctrl%jfo_bulk_modulus / max(scale%p_ref, tiny_real)
         th_feed = pressure_to_theta_bar(max(scale%p_inlet_bar,  scale%p_cav_bar), scale%p_cav_bar, beta_bar)
         th_out  = pressure_to_theta_bar(max(scale%p_outlet_bar, scale%p_cav_bar), scale%p_cav_bar, beta_bar)
         car = theta
         car_feed = th_feed
         tmul = beta_bar * dzeta / dtheta
         zmul = scale%lambda_z2 * beta_bar * dtheta / dzeta
         eps_sw = effective_epsilon_smooth(ctrl)
         if (mode == 2) then
            pot = max(theta - one, zero)
            pot_feed = max(th_feed - one, zero)
            pot_out  = max(th_out  - one, zero)
         else
            pot = theta
            pot_feed = th_feed
            pot_out  = th_out
         end if
      end if

      fe = zero; fw = zero; fn = zero; fs = zero
      do j = 1, n2
         do i = 1, n1
            if (.not. mesh%active(i,j)) cycle
            ie = i + 1; if (ie > n1) ie = 1
            iw = i - 1; if (iw < 1)  iw = n1

            ! ---- leste ----
            if (mesh%active(ie,j)) then
               g_f = one
               if (mode == 3) g_f = full_film_switch(theta(i,j), theta(ie,j), eps_sw)
               fe(i,j) = conv * half * (h_bar(i,j) + h_bar(ie,j)) * merge(car(i,j), car(ie,j), conv >= zero) &
                       - g_f * harmonic_mean(gth(i,j), gth(ie,j)) * tmul * (pot(ie,j) - pot(i,j))
            else
               g_f = one
               if (mode == 3) g_f = full_film_switch(theta(i,j), car_feed, eps_sw)
               fe(i,j) = conv * h_bar(i,j) * merge(car(i,j), car_feed, conv >= zero) &
                       - g_f * 2.0_dp * gth(i,j) * tmul * (pot_feed - pot(i,j))
            end if

            ! ---- oeste ----
            if (mesh%active(iw,j)) then
               g_f = one
               if (mode == 3) g_f = full_film_switch(theta(i,j), theta(iw,j), eps_sw)
               fw(i,j) = conv * half * (h_bar(i,j) + h_bar(iw,j)) * merge(car(iw,j), car(i,j), conv >= zero) &
                       - g_f * harmonic_mean(gth(i,j), gth(iw,j)) * tmul * (pot(i,j) - pot(iw,j))
            else
               g_f = one
               if (mode == 3) g_f = full_film_switch(theta(i,j), car_feed, eps_sw)
               fw(i,j) = conv * h_bar(i,j) * merge(car_feed, car(i,j), conv >= zero) &
                       - g_f * 2.0_dp * gth(i,j) * tmul * (pot(i,j) - pot_feed)
            end if

            ! ---- norte ----
            if (j < n2) then
               if (mesh%active(i,j+1)) then
                  g_f = one
                  if (mode == 3) g_f = full_film_switch(theta(i,j), theta(i,j+1), eps_sw)
                  fn(i,j) = -g_f * harmonic_mean(gz(i,j), gz(i,j+1)) * zmul * (pot(i,j+1) - pot(i,j))
               else
                  g_f = one
                  if (mode == 3) g_f = full_film_switch(theta(i,j), th_out, eps_sw)
                  fn(i,j) = -g_f * 2.0_dp * gz(i,j) * zmul * (pot_out - pot(i,j))
               end if
            else
               g_f = one
               if (mode == 3) g_f = full_film_switch(theta(i,j), th_out, eps_sw)
               fn(i,j) = -g_f * 2.0_dp * gz(i,j) * zmul * (pot_out - pot(i,j))
            end if

            ! ---- sul ----
            if (j > 1) then
               if (mesh%active(i,j-1)) then
                  g_f = one
                  if (mode == 3) g_f = full_film_switch(theta(i,j), theta(i,j-1), eps_sw)
                  fs(i,j) = -g_f * harmonic_mean(gz(i,j), gz(i,j-1)) * zmul * (pot(i,j) - pot(i,j-1))
               else
                  g_f = one
                  if (mode == 3) g_f = full_film_switch(theta(i,j), th_out, eps_sw)
                  fs(i,j) = -g_f * 2.0_dp * gz(i,j) * zmul * (pot(i,j) - pot_out)
               end if
            else
               g_f = one
               if (mode == 3) g_f = full_film_switch(theta(i,j), th_out, eps_sw)
               fs(i,j) = -g_f * 2.0_dp * gz(i,j) * zmul * (pot(i,j) - pot_out)
            end if
         end do
      end do
   end subroutine compute_conservative_face_fluxes

end module mod_reynolds
