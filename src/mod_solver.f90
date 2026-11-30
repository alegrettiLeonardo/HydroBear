
module mod_solver
   !! ========================================================================
   !! WEG_jb - Strongly coupled THD loop for a fixed journal position
   !!
   !! Orchestration for a fixed eccentricity (e_x, e_y):
   !!   1) Build geometry h(theta,z)
   !!   2) Update local oil properties from T
   !!   3) Solve Reynolds for p(theta,z)
   !!   4) Apply pressure under-relaxation
   !!   5) Solve Energy for T(theta,z) using an effective inlet temperature
   !!      with thermal carry-over / hot-oil mixing
   !!   6) Update wall temperatures from the shell thermal network
   !!   7) Check strong-coupling convergence in p and T using STRICTLY
   !!      RELATIVE criteria.
   !!
   !! Thermal carry-over model (robust empirical closure):
   !!   The groove/pad inlet temperature is not held at the cold supply value.
   !!   Instead, an effective inlet temperature is updated in the THD loop as
   !!   a blend of:
   !!      - the cold supply temperature op%%t_inlet
   !!      - the hot oil leaving the bearing (max film temperature from the
   !!        previous outer iteration)
   !!      - a global energy-rise estimate based on power loss and leakage flow
   !!
   !!   T_in_eff <- blend( T_supply,
   !!                      T_hot,
   !!                      T_supply + P_loss/(rho*cp*Q_leak) )
   !!
   !!   This introduces the missing speed-dependent bath heating seen in
   !!   self-lubricated / recirculating bearings and prevents the thermal
   !!   flatline observed previously.
   !! ========================================================================
   use mod_kinds,         only : dp, i4, stdout, stderr
   use mod_constants,     only : zero, one, half, tiny_real, pi, twopi
   use mod_types,         only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                                 energy_balance_t, &
                                 film_state_t, performance_results_t
   use mod_mesh,          only : initialize_mesh
   use mod_geometry,      only : compute_film_geometry
   use mod_oil_props,     only : update_oil_property_fields, viscosity_oil, density_oil, cp_oil, conductivity_oil, normalize_oil_grade, invert_viscosity_bisection
   use mod_reynolds,      only : initialize_pressure_field, solve_reynolds_2d_sor, build_reynolds_scales_from_fields, &
                                 compute_conservative_face_fluxes
   use mod_scaling,       only : nondim_scale_t
   use mod_energy,        only : solve_energy_2d_sor, compute_circumferential_velocity
   use mod_solid_thermal, only : update_wall_temperature_from_heat_flux, compute_equivalent_wall_resistance, &
                                 housing_heat_rejection, solve_sump_temperature
   use mod_integrals,     only : compute_global_performance, compute_lateral_leakage, compute_friction_power, &
                                 compute_hydrodynamic_forces, &
                                 compute_inlet_feed_flow
   use mod_catalog,       only : normalize_catalog_code
   implicit none
   private

   logical :: warned_forced_infer = .false.
   ! Rodada 7 / P0.9: condicoes de contorno da ULTIMA solucao da equacao de energia (so diagnostico, gravadas no
   ! dump de campos para o avaliador local independente): h_equiv [W/m2K], T_amb da parede [K], h_journal [W/m2K],
   ! T_journal [K], T_inlet global usado na face axial z- [K].
   real(dp) :: last_energy_bc(5) = -1.0_dp

   public :: solve_thd_equilibrium_loop
   public :: reset_forced_supply_warning
   public :: mark_case_start, case_budget_exhausted, case_elapsed_s
   ! Rodada 7 / P0.11: relogio do CASO (orcamento max_wall_time_s cobre todas as tentativas de equilibrio)
   integer(8) :: clk_case0 = -1_8, clk_case_rate = 1_8
   logical    :: case_budget_hit = .false.

contains


   subroutine build_pad_inlet_map(geom, mesh, pad_id_col, inlet_pad_col)
      type(bearing_geom_t), intent(in) :: geom
      type(mesh_t),         intent(in) :: mesh
      integer(i4),          intent(out) :: pad_id_col(mesh%ntheta), inlet_pad_col(mesh%ntheta)
      integer(i4) :: i, sector_idx
      real(dp) :: pad_angle, sector_angle, gap_angle, theta0, s, local_angle

      pad_angle    = geom%pad_arc_deg * pi / 180.0_dp
      sector_angle = twopi / real(max(geom%n_pads,1_i4), dp)
      gap_angle    = sector_angle - pad_angle
      theta0       = 0.5_dp * max(gap_angle, zero) + geom%pad_offset_deg * pi / 180.0_dp   ! R8: mesmo giro de mod_mesh

      do i = 1, mesh%ntheta
         s = modulo(mesh%theta(i) - theta0, twopi)
         sector_idx = int(s / sector_angle) + 1
         sector_idx = max(1_i4, min(sector_idx, geom%n_pads))
         local_angle = modulo(mesh%theta(i) - (theta0 + real(sector_idx-1,dp)*sector_angle), twopi)

         if (mesh%active(i,1)) then
            pad_id_col(i) = sector_idx
            inlet_pad_col(i) = sector_idx
         else
            pad_id_col(i) = 0_i4
            inlet_pad_col(i) = modulo(sector_idx, geom%n_pads) + 1_i4
         end if
      end do
   end subroutine build_pad_inlet_map

   subroutine build_theta_inlet_profile(mesh, inlet_pad_col, t_in_eff_pad, t_inlet_theta)
      type(mesh_t),  intent(in) :: mesh
      integer(i4),   intent(in) :: inlet_pad_col(mesh%ntheta)
      real(dp),      intent(in) :: t_in_eff_pad(:)
      real(dp),      intent(out):: t_inlet_theta(mesh%ntheta)
      integer(i4) :: i, ipad
      do i = 1, mesh%ntheta
         ipad = inlet_pad_col(i)
         if (ipad >= 1 .and. ipad <= size(t_in_eff_pad)) then
            t_inlet_theta(i) = t_in_eff_pad(ipad)
         else
            t_inlet_theta(i) = t_in_eff_pad(1)
         end if
      end do
   end subroutine build_theta_inlet_profile


   subroutine compute_pad_pressurized_averages(geom, mesh, pad_id_col, p, t_film, p_cav, p_load_pad, t_press_pad, &
                                               t_fallback_pad, w_rel_floor)
      type(bearing_geom_t), intent(in) :: geom
      type(mesh_t),         intent(in) :: mesh
      integer(i4),          intent(in) :: pad_id_col(mesh%ntheta)
      real(dp),             intent(in) :: p(:,:), t_film(:,:), p_cav
      real(dp),             intent(out):: p_load_pad(:), t_press_pad(:)
      ! Rodada 4: regularizacao continua da media 0/0 para o fallback (t_edge_out_pad).
      real(dp), optional,   intent(in) :: t_fallback_pad(:), w_rel_floor

      integer(i4) :: i, j, ipad
      real(dp) :: pex, w0
      real(dp) :: pt_wsum(size(p_load_pad))

      p_load_pad = zero
      pt_wsum    = zero
      t_press_pad = zero

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle
            ipad = pad_id_col(i)
            if (ipad < 1 .or. ipad > size(p_load_pad)) cycle
            pex = max(p(i,j) - p_cav, zero)
            p_load_pad(ipad) = p_load_pad(ipad) + pex
            pt_wsum(ipad)    = pt_wsum(ipad) + pex * t_film(i,j)
         end do
      end do

      if (present(t_fallback_pad) .and. present(w_rel_floor)) then
         ! Cargas de pressao abaixo da resolucao relativa da solucao de Reynolds nao definem
         ! uma temperatura ponderada: a media tende continuamente ao fallback.
         w0 = max(w_rel_floor, zero) * sum(p_load_pad)
         do ipad = 1, size(p_load_pad)
            if (p_load_pad(ipad) + w0 > tiny_real .and. ipad <= size(t_fallback_pad)) then
               t_press_pad(ipad) = (pt_wsum(ipad) + w0 * t_fallback_pad(ipad)) / (p_load_pad(ipad) + w0)
            end if
         end do
      else
         do ipad = 1, size(p_load_pad)
            if (p_load_pad(ipad) > tiny_real) then
               t_press_pad(ipad) = pt_wsum(ipad) / p_load_pad(ipad)
            end if
         end do
      end if

   end subroutine compute_pad_pressurized_averages

   subroutine ensure_state_allocation(mesh, state, op, solid)
      type(mesh_t),           intent(in)    :: mesh
      type(film_state_t),     intent(inout) :: state
      type(operating_cond_t), intent(in)    :: op
      type(solid_thermal_t),  intent(in)    :: solid

      if (.not. allocated(state%h)) then
         allocate(state%h(mesh%ntheta, mesh%nz))
         state%h = zero
      end if
      if (.not. allocated(state%p)) then
         allocate(state%p(mesh%ntheta, mesh%nz))
         state%p = zero
      end if
      if (.not. allocated(state%theta_jfo)) then
         allocate(state%theta_jfo(mesh%ntheta, mesh%nz))
         state%theta_jfo = one
      end if
      if (.not. allocated(state%t_film)) then
         allocate(state%t_film(mesh%ntheta, mesh%nz))
         state%t_film = zero
      end if
      if (.not. allocated(state%t_wall)) then
         allocate(state%t_wall(mesh%ntheta, mesh%nz))
         state%t_wall = zero
      end if
      if (.not. allocated(state%t_outer)) then
         allocate(state%t_outer(mesh%ntheta, mesh%nz))
         state%t_outer = zero
      end if
      if (.not. allocated(state%q_wall)) then
         allocate(state%q_wall(mesh%ntheta, mesh%nz))
         state%q_wall = zero
      end if
      if (.not. allocated(state%mu)) then
         allocate(state%mu(mesh%ntheta, mesh%nz))
         state%mu = zero
      end if
      if (.not. allocated(state%rho)) then
         allocate(state%rho(mesh%ntheta, mesh%nz))
         state%rho = zero
      end if
      !! ------------------------------------------------------------------
      !! Gate T2: turbulence coefficient fields are allocated
      !! unconditionally and initialised to the laminar floor (k=12,
      !! Re=0). When ctrl%include_turbulence = .false. they stay at this
      !! floor and reproduce the laminar baseline bitwise; when active,
      !! the Reynolds solver overwrites them and the energy / integrals
      !! consume the same fields for physical consistency.
      !! ------------------------------------------------------------------
      if (.not. allocated(state%re_turb)) then
         allocate(state%re_turb(mesh%ntheta, mesh%nz))
         state%re_turb = zero
      end if
      if (.not. allocated(state%k_turb_theta)) then
         allocate(state%k_turb_theta(mesh%ntheta, mesh%nz))
         state%k_turb_theta = 12.0_dp
      end if
      if (.not. allocated(state%k_turb_z)) then
         allocate(state%k_turb_z(mesh%ntheta, mesh%nz))
         state%k_turb_z = 12.0_dp
      end if
   end subroutine ensure_state_allocation



   pure elemental function clamp_dp(x, xmin, xmax) result(y)
      real(dp), intent(in) :: x, xmin, xmax
      real(dp) :: y
      y = min(max(x, xmin), xmax)
   end function clamp_dp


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


   pure function compute_carryover_alpha(ctrl, omega, omega_ref, q_recirc, q_makeup) result(alpha_co)
      type(solver_control_t), intent(in) :: ctrl
      real(dp), intent(in) :: omega, omega_ref, q_recirc, q_makeup
      real(dp) :: alpha_co
      real(dp) :: recirc_ratio

      recirc_ratio = q_recirc / max(q_recirc + q_makeup, tiny_real)
      alpha_co = ctrl%carryover_base                                                     &
               + ctrl%carryover_speed_gain  * min(1.0_dp, abs(omega) / max(omega_ref, tiny_real)) &
               + ctrl%carryover_recirc_gain * recirc_ratio
      alpha_co = clamp_dp(alpha_co, 0.0_dp, 0.95_dp)
   end function compute_carryover_alpha


   subroutine dump_field_state(fname, mesh, state, wet, fe, fw, fn, fs, scale, t_base, t_in_pad, iter, eb, t_in_col)
      !! Rodada 6: campos completos em dupla precisao (CSV) para auditoria de estados THD.
      !! Rodada 7 / P0.9: + linha '# bc' (contorno da ultima solucao de energia), '# eb2' (demais parcelas do balanco)
      !! e coluna t_in_col_k (temperatura de entrada da coluna theta, quando fornecida).  Colunas 1-17 inalteradas.
      character(len=*),       intent(in) :: fname
      type(mesh_t),           intent(in) :: mesh
      type(film_state_t),     intent(in) :: state
      real(dp),               intent(in) :: wet(:,:), fe(:,:), fw(:,:), fn(:,:), fs(:,:)
      type(nondim_scale_t),   intent(in) :: scale
      real(dp),               intent(in) :: t_base, t_in_pad(:)
      integer(i4),            intent(in) :: iter
      type(energy_balance_t), intent(in) :: eb
      real(dp), optional,     intent(in) :: t_in_col(:)
      integer :: iu, i, j, k
      real(dp) :: q0, tcol
      q0 = scale%c_ref * scale%u_ref * scale%l_ref
      open(newunit=iu, file=fname, status='replace', action='write')
      write(iu,'(a,i0)') '# iter=', iter
      write(iu,'(a,es24.16)') '# t_base_K=', t_base
      write(iu,'(a,i0,a,*(es24.16,1x))') '# n_pads=', size(t_in_pad), ' t_in_pad_K=', (t_in_pad(k), k = 1, size(t_in_pad))
      write(iu,'(a,6es24.16)') '# eb p_source,h_out_ax,h_out_gr,h_in_gr,q_wall,residual_rel=', eb%p_source, eb%h_out_axial, &
                                eb%h_out_groove, eb%h_in_groove, eb%q_wall, eb%residual_rel
      write(iu,'(a,6es24.16)') '# eb2 h_in_ax,q_cond_groove,q_journal,e_continuity,p_couette,p_poiseuille=', eb%h_in_axial, &
                                eb%q_cond_groove, eb%q_journal, eb%e_continuity, eb%p_couette, eb%p_poiseuille
      write(iu,'(a,5es24.16)') '# bc h_equiv_wm2k,t_amb_wall_K,h_journal_wm2k,t_journal_K,t_inlet_global_K=', last_energy_bc
      write(iu,'(a,4es24.16)') '# geom radius_m,dtheta_rad,dz_m,u_m_s=', scale%r_ref, mesh%dtheta, mesh%dz, scale%u_ref
      write(iu,'(a)') 'i,j,theta_rad,z_m,active,h_m,p_pa,theta_jfo,t_k,mu_pas,rho,wet,flux_e_m3s,flux_w_m3s,flux_n_m3s,flux_s_m3s,q_wall_wm2,t_in_col_k'
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            tcol = -1.0_dp
            if (present(t_in_col)) tcol = t_in_col(i)
            write(iu,'(i0,",",i0,",",es24.16,",",es24.16,",",i1,13(",",es24.16))') i, j, mesh%theta(i), mesh%z(j), &
               merge(1, 0, mesh%active(i,j)), state%h(i,j), state%p(i,j), state%theta_jfo(i,j), state%t_film(i,j), &
               state%mu(i,j), state%rho(i,j), wet(i,j), fe(i,j) * q0, fw(i,j) * q0, fn(i,j) * q0, fs(i,j) * q0, state%q_wall(i,j), tcol
         end do
      end do
      close(iu)
   end subroutine dump_field_state


   subroutine load_field_state(fname, mesh, p, th, t, mu, t_base, t_in_pad)
      !! Rodada 6: carrega um dump de dump_field_state (mesma malha).
      character(len=*), intent(in)  :: fname
      type(mesh_t),     intent(in)  :: mesh
      real(dp),         intent(out) :: p(:,:), th(:,:), t(:,:), mu(:,:), t_base, t_in_pad(:)
      integer :: iu, ios, i, j, act, k, npads
      real(dp) :: thr, zz, hh, rho, wet, fe, fw, fn, fs, qw
      character(len=4096) :: line
      open(newunit=iu, file=fname, status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'load_field_state: cannot open diag_state_file.'
      t_base = -one; t_in_pad = -one
      do
         read(iu,'(a)', iostat=ios) line
         if (ios /= 0) exit
         if (index(line, '# t_base_K=') == 1) read(line(12:), *) t_base
         if (index(line, '# n_pads=') == 1) then
            k = index(line, 't_in_pad_K=')
            read(line(10:k-1), *) npads
            read(line(k+11:), *) t_in_pad(1:min(npads, size(t_in_pad)))
         end if
         if (index(line, 'i,j,') == 1) exit
      end do
      do k = 1, mesh%ntheta * mesh%nz
         read(iu,*, iostat=ios) i, j, thr, zz, act, hh, p(i,j), th(i,j), t(i,j), mu(i,j), rho, wet, fe, fw, fn, fs, qw
         if (ios /= 0) error stop 'load_field_state: truncated field file.'
      end do
      close(iu)
   end subroutine load_field_state


   pure function enth_lin(t_k, cpa, cpb) result(hh)
      !! Rodada 5: entalpia especifica h = int_0^Tc cp dTc com cp = cpa + cpb*Tc (Tc em C) [J/kg].
      real(dp), intent(in) :: t_k, cpa, cpb
      real(dp) :: hh, tc
      tc = t_k - 273.15_dp
      hh = cpa * tc + 0.5_dp * cpb * tc * tc
   end function enth_lin

   pure function enth_lin_inv(hh, cpa, cpb) result(t_k)
      real(dp), intent(in) :: hh, cpa, cpb
      real(dp) :: t_k
      if (abs(cpb) > 1.0e-12_dp) then
         t_k = 273.15_dp + (-cpa + sqrt(max(cpa * cpa + 2.0_dp * cpb * hh, 0.0_dp))) / cpb
      else
         t_k = 273.15_dp + hh / cpa
      end if
   end function enth_lin_inv

   pure function mix_temperature_enthalpy(mdot_make, cp_make, t_make, mdot_co, cp_co, t_co) result(t_mix)
      real(dp), intent(in) :: mdot_make, cp_make, t_make
      real(dp), intent(in) :: mdot_co,   cp_co,   t_co
      real(dp) :: t_mix
      real(dp) :: denom

      denom = mdot_make * cp_make + mdot_co * cp_co
      if (denom <= tiny_real) then
         t_mix = t_make
      else
         t_mix = (mdot_make * cp_make * t_make + mdot_co * cp_co * t_co) / denom
      end if
   end function mix_temperature_enthalpy


   subroutine update_t_inlet_eff_enthalpy(ctrl, omega, omega_ref, q_recirc, q_makeup, &
                                          t_sump, t_te, cp_sump, cp_te, rho_sump, rho_te, &
                                          t_inlet_eff, alpha_co)
      type(solver_control_t), intent(in) :: ctrl
      real(dp), intent(in)  :: omega, omega_ref
      real(dp), intent(in)  :: q_recirc, q_makeup
      real(dp), intent(in)  :: t_sump, t_te
      real(dp), intent(in)  :: cp_sump, cp_te
      real(dp), intent(in)  :: rho_sump, rho_te
      real(dp), intent(out) :: t_inlet_eff, alpha_co
      real(dp) :: mdot_make, mdot_co

      alpha_co = compute_carryover_alpha(ctrl, omega, omega_ref, q_recirc, q_makeup)

      mdot_co   = alpha_co * max(rho_te,   tiny_real) * max(q_recirc, 0.0_dp)
      mdot_make =            max(rho_sump, tiny_real) * max(q_makeup, 0.0_dp)

      t_inlet_eff = mix_temperature_enthalpy(mdot_make, cp_sump, t_sump, &
                                             mdot_co,   cp_te,   t_te)
   end subroutine update_t_inlet_eff_enthalpy


   subroutine solve_thd_equilibrium_loop(geom, mesh, op, oil, solid, ctrl, state, perf, fx, fy, converged)
      !! AUDIT FIX (Achado 1): geom is now intent(in). All internal
      !! geometry mutation (thermal expansion) operates on a local copy
      !! geom_work. The converged effective clearance is exported via
      !! perf%clearance_eff.
      type(bearing_geom_t),         intent(in)    :: geom
      type(mesh_t),                 intent(inout) :: mesh
      type(operating_cond_t),       intent(in)    :: op
      type(oil_prop_t),             intent(in)    :: oil
      type(solid_thermal_t),        intent(inout) :: solid
      type(solver_control_t),       intent(in)    :: ctrl
      type(film_state_t),           intent(inout) :: state
      type(performance_results_t),  intent(inout) :: perf
      real(dp),                     intent(out)   :: fx, fy
      logical,                      intent(out)   :: converged

      ! ---- AUDIT FIX: local working copy of geometry ----
      type(bearing_geom_t) :: geom_work

      real(dp), allocatable :: dh_dtheta(:,:), dh_dz(:,:), t_old(:,:)
      real(dp), allocatable :: ubar(:,:)
      integer(i4), allocatable :: pad_id_col(:), inlet_pad_col(:)
      logical :: conv_p, conv_t, cavitation_active, is_isothermal
      ! Partida a quente da fracao de preenchimento JFO entre iteracoes externas
      ! (formulacao nodal): evita reiniciar a zona cavitada como 'inundada' a
      ! cada solucao de Reynolds. Nao alocado => argumento opcional ausente.
      real(dp), allocatable :: theta_ws(:,:)
      ! Transporte conservativo: fluxos por face de Reynolds/JFO e fracao molhada
      ! (nao alocados => argumentos opcionais ausentes => formulacao legada).
      real(dp), allocatable :: fx_e(:,:), fx_w(:,:), fx_n(:,:), fx_s(:,:), wet_arr(:,:)
      type(energy_balance_t) :: eb_loc
      logical :: use_cons, jfo_fill
      real(dp) :: q_leak_cons
      integer(i4) :: i_ax
      integer(i4) :: iter_outer, it_p, it_t
      integer(i4) :: i, j, ie, n_active, ipad, prev_pad, n_mix_pads
      real(dp), parameter :: alpha_steel = 1.2e-5_dp
      real(dp), parameter :: t_ref_cold  = 293.15_dp
      real(dp) :: res_p, res_t, dP_rel, dT_rel, torque, power_loss
      real(dp) :: fthd_x, fthd_y, fthd_x_prev, fthd_y_prev, dF_rel, r_e_thd, r_m_thd   ! rodada 4 / P0.3
      real(dp) :: dmix_rel
      logical  :: conv_sim, bal_chk, mass_chk
      type(solver_control_t) :: ctrl_e          ! rodada 4 / P0.3: copia local com tol_energy interna adaptativa
      integer(i4) :: n_e_tight
      ! Rodada 7 / P0.11: deteccao de estagnacao e orcamento de tempo do laco externo THD
      integer(i4) :: n_stag
      integer(8)  :: clk0, clk1, clk_rate
      real(dp)    :: stag_ref, stag_metric, loop_wall
      logical     :: frozen, stop_now
      character(len=32) :: stop_reason
      real(dp) :: p_ref, t_ref, p_scale, t_scale, alpha_p
      type(nondim_scale_t) :: scale
      real(dp), allocatable :: h_bar(:,:), p_bar(:,:), mu_bar(:,:)
      real(dp), allocatable :: dhbar_dtheta(:,:), p_old_bar(:,:)

      ! Groove mixing / recirculation variables
      real(dp) :: q_leak, qn, qs
      real(dp) :: q_out_theta, q_recirc, q_supply_eff
      real(dp) :: qtheta_face, qtheta_wsum
      real(dp), allocatable :: q_out_theta_pad(:), qtheta_wsum_pad(:), t_edge_out_pad(:)
      real(dp), allocatable :: q_recirc_pad(:), q_supply_eff_pad(:), t_recirc_pad(:), t_mix_target_pad(:), t_in_eff_pad(:)
      real(dp), allocatable :: k_mix_pad(:), eta_recirc_pad(:), t_inlet_theta(:)
      real(dp), allocatable :: p_load_pad(:), t_press_pad(:), supply_weight_pad(:), load_ratio_pad(:)
      real(dp) :: hface, uface
      real(dp) :: t_hot, t_edge_out, t_recirc, t_mix_target, t_in_eff, t_makeup
      real(dp) :: qmin, k_mix, t_eff_max, mix_relax
      real(dp) :: t_base, original_t_amb
      real(dp) :: rpm_mix_ref, speed_mix_factor, eta_recirc, gamma_makeup
      real(dp) :: q_supply_total, supply_weight_sum, load_mean, load_ratio_prev, chi_press, t_recirc_ref
      real(dp) :: load_ratio_curr, groove_preheat, t_makeup_loc, loaded_pad_factor
      real(dp) :: omega_ref, cp_sump, cp_te, rho_sump, rho_te, alpha_co
      real(dp) :: v_surface
      real(dp), allocatable :: alpha_co_pad(:)
      integer(i4) :: loaded_pad

      ! Optional shaft-conduction / thermal-expansion variables
      real(dp) :: t_mean_film, delta_R_shaft, delta_R_housing
      real(dp) :: clearance_cold, clearance_target
      real(dp) :: A_cross, L_eff, C_shaft, q_shaft

      type(operating_cond_t) :: op_eff
      ! ---- Rodada 5 / P0.2-P0.4: rede termica consistente ----
      logical  :: net_cons, ok_sump, rng_air
      type(solid_thermal_t) :: solid_e
      real(dp) :: q_into_sump, q_jour_last, t_sump_new, h_air_v, ra_air_v, nu_air_v, q_conv_v, q_rad_v, t_jour
      real(dp) :: q0_flux, t_feed, feed_demand, q_spill_tot, t_base_prev, dsump_rel, t_jour_prev, h_mix
      real(dp) :: t_bath, q_to_bath, t_bath_prev, dbath_rel   ! rodada 6 / P1.1: no do banho separado da carcaca
      real(dp) :: cpa_mix, cpb_mix, g_fj, r_jour, r_jour_prev, t_jour_sec, t_try, slope_j
      logical  :: have_jour_prev
      real(dp), allocatable :: q_in_pad(:), q_tr_pad(:), qt_tr_pad(:), t_tr_pad(:), q_carry_pad(:), q_fresh_pad(:)
      integer(i4) :: iw
      ! ---- Rodada 6: diagnostico de campos ----
      logical  :: frz_thermal, frz_hydro, frz_lin, diag_loaded
      real(dp) :: t_base_ld
      real(dp), allocatable :: t_in_ld(:), mu_ld(:,:), p_ld(:,:), th_ld(:,:)
      character(len=64) :: dump_name

      ! Mass balance diagnostic variables
      real(dp) :: q_feed_diag, q_leak_diag, qn_diag, qs_diag, mass_imbal_ratio
      real(dp) :: p_abs_max, t_film_max, dp_abs_max, dt_abs_max
      real(dp) :: p_ref_pressurized
      real(dp) :: t_iso

      ! ================================================================
      ! AUDIT FIX (Achado 1): Create local working copy of geometry.
      ! All subsequent operations use geom_work exclusively.
      ! The incoming geom (intent(in)) is never modified.
      ! ================================================================
      geom_work = geom

      if (.not. allocated(mesh%theta) .or. .not. allocated(mesh%z) .or. .not. allocated(mesh%active)) then
         call initialize_mesh(geom_work, mesh)
      end if

      call ensure_state_allocation(mesh, state, op, solid)
      cavitation_active = is_cavitation_active(ctrl)
      is_isothermal = (trim(lower_ascii(ctrl%thermal_model)) == 'isothermal')
      if (is_isothermal .and. ctrl%isothermal_temp > zero) then
         t_iso = ctrl%isothermal_temp
      else
         t_iso = op%t_inlet
      end if

      ! Compute shell thermal resistance once before the iterative loop.
      ! Internal callers (compute_wall_heat_flux_from_film, update_wall_temperature_from_heat_flux)
      ! now skip recalculation when r_total_eq is already positive.
      call compute_equivalent_wall_resistance(solid)

      allocate(dh_dtheta(mesh%ntheta, mesh%nz), dh_dz(mesh%ntheta, mesh%nz), &
               t_old(mesh%ntheta, mesh%nz), ubar(mesh%ntheta, mesh%nz), &
               h_bar(mesh%ntheta, mesh%nz), p_bar(mesh%ntheta, mesh%nz), mu_bar(mesh%ntheta, mesh%nz), &
               dhbar_dtheta(mesh%ntheta, mesh%nz), &
               p_old_bar(mesh%ntheta, mesh%nz), pad_id_col(mesh%ntheta), inlet_pad_col(mesh%ntheta), &
               q_out_theta_pad(max(1,geom_work%n_pads)), qtheta_wsum_pad(max(1,geom_work%n_pads)), t_edge_out_pad(max(1,geom_work%n_pads)), &
               q_recirc_pad(max(1,geom_work%n_pads)), q_supply_eff_pad(max(1,geom_work%n_pads)), t_recirc_pad(max(1,geom_work%n_pads)), &
               t_mix_target_pad(max(1,geom_work%n_pads)), t_in_eff_pad(max(1,geom_work%n_pads)), k_mix_pad(max(1,geom_work%n_pads)), &
               eta_recirc_pad(max(1,geom_work%n_pads)), t_inlet_theta(mesh%ntheta), p_load_pad(max(1,geom_work%n_pads)), &
               t_press_pad(max(1,geom_work%n_pads)), supply_weight_pad(max(1,geom_work%n_pads)), load_ratio_pad(max(1,geom_work%n_pads)), &
               alpha_co_pad(max(1,geom_work%n_pads)))

      call compute_film_geometry(geom_work, mesh, state%h, dh_dtheta, dh_dz, &
                                 h_floor=max(1.0e-9_dp, 1.0e-3_dp*geom_work%clearance_rad))
      call build_pad_inlet_map(geom_work, mesh, pad_id_col, inlet_pad_col)
      n_active = count(mesh%active)

      ! Warm-start initialization only when fields are effectively empty.
      if (maxval(abs(state%p)) < 1.0_dp) then
         call initialize_pressure_field(mesh, op, ctrl, state%p)
      else
         if (cavitation_active) then
            where (.not. mesh%active) state%p = max(op%p_inlet, ctrl%p_cav)
            where (state%p < ctrl%p_cav) state%p = ctrl%p_cav
         else
            where (.not. mesh%active) state%p = op%p_inlet
         end if
      end if

      if (.not. cavitation_active) state%theta_jfo = one
      use_cons = (trim(lower_ascii(ctrl%thermal_transport)) /= 'legacy')
      jfo_fill = cavitation_active .and. trim(lower_ascii(ctrl%cavitation_model)) == 'jfo'
      if (use_cons) then
         allocate(fx_e(mesh%ntheta, mesh%nz), fx_w(mesh%ntheta, mesh%nz), fx_n(mesh%ntheta, mesh%nz), &
                  fx_s(mesh%ntheta, mesh%nz), wet_arr(mesh%ntheta, mesh%nz))
         fx_e = zero; fx_w = zero; fx_n = zero; fx_s = zero; wet_arr = one
      end if
      eb_loc = energy_balance_t()
      if (cavitation_active .and. trim(lower_ascii(ctrl%cavitation_model)) == 'jfo' .and. &
          trim(lower_ascii(ctrl%jfo_switch_model)) /= 'legacy_symmetric') then
         allocate(theta_ws(mesh%ntheta, mesh%nz))
         theta_ws = state%theta_jfo
         where (.not. (theta_ws > 0.0_dp .and. theta_ws < 1.0e6_dp)) theta_ws = one
      end if

      if (is_isothermal) then
         state%t_film = t_iso
         state%t_wall = t_iso
         state%t_outer = t_iso
         state%q_wall = zero
      else if (maxval(state%t_film) < 1.0_dp) then
         state%t_film = op%t_inlet
      end if

      if (.not. is_isothermal) then
         if (maxval(state%t_wall) < 1.0_dp) state%t_wall = solid%t_amb
         if (maxval(state%t_outer) < 1.0_dp) state%t_outer = solid%t_amb
      end if

      converged = .false.
      p_ref = max(max(abs(op%p_inlet), abs(op%p_outlet)), 101325.0_dp)
      if (cavitation_active) p_ref = max(p_ref, abs(ctrl%p_cav))
      t_ref = max(max(op%t_inlet, solid%t_amb), 273.15_dp)
      alpha_p = max(0.1_dp, min(ctrl%relax_pressure, 1.0_dp))

      ! Flow-based groove mixing parameters
      qmin      = 1.0e-12_dp
      mix_relax = 0.30_dp    ! Under-relaxation suave para estabilidade
      t_eff_max = 150.0_dp + 273.15_dp
      omega_ref = twopi * 3000.0_dp / 60.0_dp
      ! Qs model parameters (computed once per outer loop)
      v_surface = geom_work%radius * abs(op%omega)
      if (v_surface <= tiny_real) v_surface = geom_work%radius * (op%speed_rpm * twopi / 60.0_dp)
      perf%v_surface_mps = v_surface
      cp_sump   = oil%cp_ref
      cp_te     = oil%cp_ref
      rho_sump  = max(oil%rho_ref, tiny_real)
      rho_te    = max(oil%rho_ref, tiny_real)

      ! Chute inicial para t_in_eff
      t_hot = maxval(state%t_film, mask=mesh%active)
      if (t_hot < op%t_inlet) t_hot = op%t_inlet
      t_in_eff = op%t_inlet + 0.25_dp * (t_hot - op%t_inlet)
      t_in_eff = min(t_eff_max, max(op%t_inlet, t_in_eff))
      t_in_eff_pad = t_in_eff
      if (ctrl%thd_seed_inlet_mixing .and. .not. is_isothermal .and. allocated(state%t_mix_pad)) then
         ! Rodada 5: n_mix_pads ainda nao foi definido neste ponto (0f27e87 o lia sem inicializacao).
         if (size(state%t_mix_pad) == size(t_in_eff_pad)) t_in_eff_pad = state%t_mix_pad
      end if
      alpha_co_pad = zero
      call build_theta_inlet_profile(mesh, inlet_pad_col, t_in_eff_pad, t_inlet_theta)

      clearance_cold = geom_work%clearance_cold_rad
      if (clearance_cold <= tiny_real) clearance_cold = geom_work%clearance_rad

      ctrl_e = ctrl
      n_e_tight = 0_i4
      n_stag = 0_i4; stag_ref = zero; stop_reason = ''
      call system_clock(clk0, clk_rate)
      ! Rodada 6: carga de estado e congelamentos de diagnostico (padrao: nada muda).
      frz_thermal = trim(ctrl%diag_freeze) == 'thermal'
      frz_hydro   = trim(ctrl%diag_freeze) == 'hydro' .or. trim(ctrl%diag_freeze) == 'hydro_linear'
      frz_lin     = trim(ctrl%diag_freeze) == 'hydro_linear'
      diag_loaded = .false.
      if (len_trim(ctrl%diag_state_file) > 0 .and. .not. is_isothermal) then
         allocate(t_in_ld(size(t_in_eff_pad)), mu_ld(mesh%ntheta, mesh%nz), p_ld(mesh%ntheta, mesh%nz), th_ld(mesh%ntheta, mesh%nz))
         call load_field_state(trim(ctrl%diag_state_file), mesh, p_ld, th_ld, state%t_film, mu_ld, t_base_ld, t_in_ld)
         state%p = p_ld
         state%theta_jfo = th_ld
         if (allocated(theta_ws)) theta_ws = th_ld
         state%mu = mu_ld
         t_in_eff_pad = t_in_ld
         call build_theta_inlet_profile(mesh, inlet_pad_col, t_in_eff_pad, t_inlet_theta)
         diag_loaded = .true.
      end if
      if (ctrl%diag_t_init_c > -273.0_dp .and. .not. is_isothermal) then
         where (mesh%active) state%t_film = ctrl%diag_t_init_c + 273.15_dp
         if (.not. frz_thermal) then
            t_in_eff_pad = ctrl%diag_t_init_c + 273.15_dp
            call build_theta_inlet_profile(mesh, inlet_pad_col, t_in_eff_pad, t_inlet_theta)
         end if
      end if
      ! Rodada 5: rede termica consistente (somente com transporte conservativo: usa os fluxos de face).
      net_cons = (trim(lower_ascii(ctrl%thermal_network)) == 'consistent') .and. .not. is_isothermal
      if (net_cons .and. .not. use_cons) error stop 'thermal_network=consistent requires thermal_transport=conservative.'
      perf%net_consistent = net_cons
      allocate(q_in_pad(max(1,geom_work%n_pads)), q_tr_pad(max(1,geom_work%n_pads)), qt_tr_pad(max(1,geom_work%n_pads)), &
               t_tr_pad(max(1,geom_work%n_pads)), q_carry_pad(max(1,geom_work%n_pads)), q_fresh_pad(max(1,geom_work%n_pads)))
      q_in_pad = zero; q_tr_pad = zero; qt_tr_pad = zero; t_tr_pad = op%t_inlet; q_carry_pad = zero; q_fresh_pad = zero
      t_jour = solid%t_amb; t_jour_prev = t_jour; t_base_prev = -one; dsump_rel = zero
      t_bath = -one; t_bath_prev = -one; q_to_bath = zero; dbath_rel = zero
      have_jour_prev = .false.; r_jour = zero; r_jour_prev = zero; t_jour_sec = t_jour; t_try = t_jour; slope_j = zero
      if (net_cons .and. trim(lower_ascii(ctrl%cavitation_model)) /= 'jfo' .and. cavitation_active) &
         error stop 'thermal_network=consistent requires a mass-conserving film (cavitation_model=jfo).'
      q_jour_last = zero; q_into_sump = zero; q_conv_v = zero; q_rad_v = zero; h_air_v = -one; ra_air_v = -one; nu_air_v = -one
      ok_sump = .true.; feed_demand = zero; q_spill_tot = zero; t_feed = op%t_inlet
      ! cp linear em Tc (mesmos coeficientes de cp_oil) para a mistura em entalpia h = int cp dT
      cpb_mix = (cp_oil(373.15_dp, oil, normalize_oil_grade(oil%name)) - cp_oil(323.15_dp, oil, normalize_oil_grade(oil%name))) / 50.0_dp
      cpa_mix = cp_oil(323.15_dp, oil, normalize_oil_grade(oil%name)) - 50.0_dp * cpb_mix
      do iter_outer = 1, ctrl%max_outer_thd

         if (ctrl%include_thermal_expansion) then
            if (n_active > 0) then
               t_mean_film = sum(state%t_film, mask=mesh%active) / real(n_active, dp)
            else
               t_mean_film = op%t_inlet
            end if

            delta_R_shaft   = geom_work%radius * alpha_steel * (t_mean_film - t_ref_cold)
            delta_R_housing = (geom_work%radius + solid%shell_thickness) * alpha_steel * (solid%t_amb - t_ref_cold)

            clearance_target   = clearance_cold + delta_R_housing - delta_R_shaft
            clearance_target   = max(0.20_dp * clearance_cold, clearance_target)
            geom_work%clearance_rad = 0.70_dp * geom_work%clearance_rad + 0.30_dp * clearance_target
            geom_work%clearance_rad = max(0.20_dp * clearance_cold, geom_work%clearance_rad)

            call compute_film_geometry(geom_work, mesh, state%h, dh_dtheta, dh_dz, &
                                       h_floor=max(1.0e-9_dp, 1.0e-3_dp*geom_work%clearance_rad))
         end if

         t_old = state%t_film

         ! 1) Temperature-dependent properties remain dimensional.
         if (frz_lin) then
            state%mu = mu_ld   ! Rodada 6: coeficientes congelados (problema de energia linear)
         else
         call update_oil_property_fields(state%t_film, oil, state%mu, state%rho, p_field=state%p)
         end if

         ! 2) Rebuild the Reynolds scaling INSIDE the external loop.
         !    This keeps the reference clearance/viscosity synchronized with
         !    the current geometry and property fields used by the inner solve.
         call build_reynolds_scales_from_fields(geom_work, mesh, op, ctrl, state%mu, scale)
         scale%t_ref = max(oil%t_ref, 1.0_dp)
         if (scale%t_ref <= tiny_real) scale%t_ref = max(op%t_inlet, 1.0_dp)

         ! 3) Build only the nondimensional fields required by the inner
         !    Reynolds solve.  Temperature, density and dimensional film
         !    thickness are unchanged by this step, so avoid full-state
         !    pack/unpack traffic here.
         h_bar        = state%h  / scale%c_ref
         mu_bar       = state%mu / scale%mu_ref
         p_bar        = state%p  / scale%p_ref
         dhbar_dtheta = dh_dtheta / scale%c_ref
         p_old_bar    = p_bar

         ! 4) Reynolds equation solved in nondimensional form.
         !    Always request the turbulence diagnostic outputs; when
         !    ctrl%include_turbulence is .false. these fields are left at
         !    the laminar floor (k=12, Re=0) and energy/integrals fall
         !    back to the laminar Poiseuille mobility exactly.
         if (frz_hydro .and. diag_loaded) then
            ! Rodada 6: p e theta congelados (do arquivo); os fluxos sao recalculados com o mu corrente.
            p_bar = p_ld / scale%p_ref
            p_old_bar = p_bar
            state%theta_jfo = th_ld
            conv_p = .true.; it_p = 0_i4; res_p = zero
         else
         call solve_reynolds_2d_sor(scale, mesh, op, ctrl, h_bar, dhbar_dtheta, mu_bar, &
                                    p_bar, conv_p, it_p, res_p, theta_init=theta_ws, &
                                    theta_out_field=state%theta_jfo, oil=oil, &
                                    k_theta_out=state%k_turb_theta, k_z_out=state%k_turb_z, &
                                    re_turb_out=state%re_turb)
         end if

         if (allocated(theta_ws)) theta_ws = state%theta_jfo

         ! Fluxos conservativos da solucao de Reynolds recem-obtida (antes da
         ! sub-relaxacao de pressao, que nao satisfaz a equacao discreta).
         if (use_cons) then
            call compute_conservative_face_fluxes(scale, mesh, op, ctrl, h_bar, mu_bar, p_bar, state%theta_jfo, &
                                                  fx_e, fx_w, fx_n, fx_s, rho_phys=oil%rho_ref)
            ! vazao axial de saida pelos MESMOS fluxos conservativos (substitui a
            ! estimativa por gradiente interno no circuito termico)
            q_leak_cons = zero
            do i_ax = 1, mesh%ntheta
               if (mesh%active(i_ax, mesh%nz)) q_leak_cons = q_leak_cons + max(fx_n(i_ax, mesh%nz), zero)
               if (mesh%active(i_ax, 1))       q_leak_cons = q_leak_cons + max(-fx_s(i_ax, 1), zero)
            end do
            q_leak_cons = q_leak_cons * scale%c_ref * scale%u_ref * scale%l_ref
            if (jfo_fill) then
               wet_arr = max(zero, min(one, state%theta_jfo))
            else
               wet_arr = one
            end if
         end if

         ! 5) Pressure under-relaxation in the nondimensional plane.
         p_bar = alpha_p * p_bar + (one - alpha_p) * p_old_bar
         if (cavitation_active) then
            where (.not. mesh%active) p_bar = max(scale%p_inlet_bar, scale%p_cav_bar)
            where (p_bar < scale%p_cav_bar) p_bar = scale%p_cav_bar
         else
            where (.not. mesh%active) p_bar = scale%p_inlet_bar
         end if

         ! 6) Only pressure needs to return to SI here.
         !    Also accumulate the outer pressure-change metric here so the
         !    THD convergence loop does not need to keep a dimensional copy
         !    of the previous pressure field.
         dp_abs_max = zero
         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               state%p(i,j) = p_bar(i,j) * scale%p_ref
               if (mesh%active(i,j)) then
                  dp_abs_max = max(dp_abs_max, abs(p_bar(i,j) - p_old_bar(i,j)) * scale%p_ref)
               end if
            end do
         end do

         ! Explicit isothermal model: Reynolds remains fully active, while
         ! energy, groove thermal mixing and wall heat transfer are bypassed.
         ! Oil properties are kept synchronized with the fixed temperature
         ! and the latest pressure field for every outer iteration.
         if (is_isothermal .or. (frz_thermal .and. diag_loaded)) then
            if (is_isothermal) then
            state%t_film = t_iso
            state%t_wall = t_iso
            state%t_outer = t_iso
            state%q_wall = zero
            end if
            call update_oil_property_fields(state%t_film, oil, state%mu, state%rho, p_field=state%p)
            perf%q_leak = zero
            perf%q_recirc = zero
            perf%q_supply_eff = zero
            perf%t_base = t_iso
            perf%t_in_eff = t_iso
            perf%alpha_co = zero

            conv_t = .true.
            it_t = 0_i4
            res_t = zero
            dT_rel = zero
            p_abs_max = maxval(abs(state%p), mask=mesh%active)
            p_scale = max(p_abs_max, p_ref)
            dP_rel = dp_abs_max / max(p_scale, one)

            if (ctrl%verbose) then
               write(stdout,'(a,i4,a,es12.5,a,l1,a,f8.3)') &
                  '  -> ISO_Iter: ', iter_outer, &
                  ' | dP_rel: ', dP_rel, &
                  ' | Conv: ', (dP_rel <= ctrl%tol_outer_thd .and. conv_p), &
                  ' | Tfilm(C): ', t_iso - 273.15_dp
            end if

            if (dP_rel <= ctrl%tol_outer_thd .and. conv_p) then
               converged = .true.
               exit
            end if
            cycle
         end if

         ! 4) Flow-based groove energy balance (CORRIGIDO)
         !    Pass the turbulence k-fields so axial leakage and the
         !    carry-over circumferential velocity use the same
         !    anisotropic Poiseuille mobility as Reynolds.
         call compute_lateral_leakage(geom_work, mesh, state%h, state%mu, state%p, q_leak, qn, qs, &
                                      k_z=state%k_turb_z)
         if (use_cons) q_leak = q_leak_cons
         call compute_circumferential_velocity(geom_work, mesh, op, state%h, state%mu, state%p, ubar, &
                                               k_theta=state%k_turb_theta)

         q_out_theta = 0.0_dp
         qtheta_wsum = 0.0_dp
         q_out_theta_pad = zero
         qtheta_wsum_pad = zero
         t_edge_out_pad = zero
         n_mix_pads = max(1_i4, geom_work%n_pads)

         ! Fallback: pad 1 until pressure field is developed enough for
         ! dynamic identification (updated after compute_pad_pressurized_averages).
         if (iter_outer <= 1) loaded_pad = 1_i4

         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               if (.not. mesh%active(i,j)) cycle

               ie = i + 1
               if (ie > mesh%ntheta) ie = 1

               ! trailing edge approximation: active cell whose east neighbor is inactive
               if (.not. mesh%active(ie,j)) then
                  hface = state%h(i,j)
                  uface = ubar(i,j)
                  qtheta_face = max(hface * uface, 0.0_dp) * mesh%dz

                  q_out_theta = q_out_theta + qtheta_face
                  qtheta_wsum = qtheta_wsum + qtheta_face * state%t_film(i,j)

                  ipad = pad_id_col(i)
                  if (ipad >= 1 .and. ipad <= n_mix_pads) then
                     q_out_theta_pad(ipad) = q_out_theta_pad(ipad) + qtheta_face
                     qtheta_wsum_pad(ipad) = qtheta_wsum_pad(ipad) + qtheta_face * state%t_film(i,j)
                  end if
               end if
            end do
         end do
         if (q_out_theta > qmin) then
            t_edge_out = qtheta_wsum / q_out_theta
         else
            t_edge_out = maxval(state%t_film, mask=mesh%active)
         end if
         t_edge_out = min(t_eff_max, max(zero, t_edge_out))
         do ipad = 1, n_mix_pads
            if (q_out_theta_pad(ipad) > qmin) then
               t_edge_out_pad(ipad) = qtheta_wsum_pad(ipad) / q_out_theta_pad(ipad)
            else
               t_edge_out_pad(ipad) = t_edge_out
            end if
            t_edge_out_pad(ipad) = min(t_eff_max, max(zero, t_edge_out_pad(ipad)))
         end do

         if (cavitation_active) then
            p_ref_pressurized = ctrl%p_cav
         else
            p_ref_pressurized = min(op%p_inlet, op%p_outlet)
         end if
         call compute_pad_pressurized_averages(geom_work, mesh, pad_id_col, state%p, state%t_film, p_ref_pressurized, p_load_pad, t_press_pad, &
                                               t_fallback_pad=t_edge_out_pad, w_rel_floor=ctrl%tol_reynolds)
         do ipad = 1, n_mix_pads
            if (t_press_pad(ipad) <= zero) t_press_pad(ipad) = t_edge_out_pad(ipad)
         end do
         load_mean = sum(p_load_pad) / real(max(n_mix_pads,1_i4), dp)
         if (load_mean <= tiny_real) load_mean = one
         do ipad = 1, n_mix_pads
            load_ratio_pad(ipad) = max(0.50_dp, min(1.50_dp, p_load_pad(ipad) / load_mean))
         end do

         ! Determine the most heavily loaded pad from the pressure integral.
         ! On the first THD iteration p_load_pad may still be zero; the
         ! initial fallback (loaded_pad = 1) set before the loop covers that case.
         if (maxval(p_load_pad(1:n_mix_pads)) > tiny_real) then
            loaded_pad = maxloc(p_load_pad(1:n_mix_pads), dim=1)
         end if

         original_t_amb = solid%t_amb

         select case (ctrl%lubrication_model)
         case (2)
            ! Oil bath / sump cooling with optional axial shaft heat sink
            ! Friction power kept laminar in Phase 1 (Couette + force-balance
            ! Poiseuille wall shear).  Anisotropic-turbulent wall shear correction
            ! is deferred to a calibrated later phase (Hirs / Moody) -- see Gate T2 notes.
            call compute_friction_power(geom_work, mesh, op, state%h, state%mu, state%p, torque, power_loss)

             ! DIN 31652-like pedestal cooling conductance [W/K]
             ! Now supports legacy (constant), speed_area and natural_ra models.
             block
                 character(len=32) :: qs_model_tag
                 character(len=64) :: catalog_code_norm
                real(dp) :: qs_base_val, qs_speed, qs_sf, qs_shf, qs_sif, qs_af
                real(dp) :: journal_area, catalog_area
                ! natural_ra temporaries
                real(dp) :: t_ref_qs_K, t_amb_K, delta_T
                real(dp) :: tfilm_K, beta_exp, mu_oil, rho_oil, cp_oil_val, k_oil_val
                real(dp) :: qsn_nu, qsn_pr, qsn_gr, qsn_ra, qsn_nusselt, qsn_hraw, qsn_hconv
                real(dp) :: A_journal, A_used
                real(dp) :: qs_raw, qs_limited, qs_legacy_equiv, qs_ratio_val
                integer(i4) :: grade_diag, n_act_diag

                qs_base_val = ctrl%qs_constant * (2.0_dp * geom_work%radius) * geom_work%length
                qs_speed = 1.0_dp
                qs_shf = 1.0_dp
                qs_sif = 1.0_dp
                 qs_af = 1.0_dp
                 catalog_code_norm = normalize_catalog_code(geom_work%catalog_code)

                qs_model_tag = lower_ascii(ctrl%thermal_qs_model)

                if (trim(qs_model_tag) == 'speed_area') then
                   ! Speed factor: v_surface / v_ref
                   qs_speed = max(v_surface / max(ctrl%qs_v_ref, tiny_real), ctrl%qs_f_min)
                   qs_speed = qs_speed ** ctrl%qs_m_speed

                   ! Shell factor by catalog series (EMNLB vs EFNLB)
                   if (index(catalog_code_norm, 'EMNL') > 0) then
                      qs_shf = ctrl%qs_shell_factor_emnlb
                   else if (index(catalog_code_norm, 'EFNL') > 0) then
                      qs_shf = ctrl%qs_shell_factor_efnlb
                   end if

                   ! Size factor by diameter token
                   block
                      character(len=64) :: ccode
                      ccode = catalog_code_norm
                      if (index(ccode, '_9S-') > 0) then
                         qs_sif = ctrl%qs_size_factor_09s
                      else if (index(ccode, '_9-') > 0) then
                         qs_sif = ctrl%qs_size_factor_09
                      else if (index(ccode, '_11-') > 0) then
                         qs_sif = ctrl%qs_size_factor_11
                      else if (index(ccode, '_14-') > 0) then
                         qs_sif = ctrl%qs_size_factor_14
                      else if (index(ccode, '_18-') > 0) then
                         qs_sif = ctrl%qs_size_factor_18
                      else if (index(ccode, '_22-') > 0) then
                         qs_sif = ctrl%qs_size_factor_22
                      else if (index(ccode, '_28-') > 0) then
                         qs_sif = ctrl%qs_size_factor_28
                      end if
                   end block

                   ! Area factor: catalog heat exchange area vs journal area
                   if (solid%use_catalog_heat_area .and. geom_work%heat_exchange_area_m2 > tiny_real) then
                      journal_area = pi * geom_work%diameter * geom_work%length
                      catalog_area = geom_work%heat_exchange_area_m2
                      qs_af = 1.0_dp + ctrl%qs_k_area * (catalog_area / max(journal_area, tiny_real) - 1.0_dp)
                   end if

                   qs = qs_base_val * qs_speed * qs_shf * qs_sif * qs_af

                   ! Store Qs diagnostic components
                   perf%qs_base = qs_base_val
                   perf%qs_speed_factor = qs_speed
                   perf%qs_shell_factor = qs_shf
                   perf%qs_size_factor = qs_sif
                   perf%qs_area_factor = qs_af

                else if (trim(qs_model_tag) == 'natural_ra') then
                   ! --- natural_ra: Rayleigh/Nusselt natural convection ---
                   ! Determine T_ref for DeltaT = T_ref - T_amb
                   ! Use tmean_film (converging through THD iterations)
                   n_act_diag = count(mesh%active)
                   if (n_act_diag > 0) then
                      t_ref_qs_K = sum(state%t_film, mask=mesh%active) / real(n_act_diag, dp)
                   else
                      t_ref_qs_K = op%t_inlet
                   end if
                   t_amb_K = original_t_amb
                   delta_T = max(t_ref_qs_K - t_amb_K, 0.0_dp)

                   ! Oil properties at T_ref (python_compat mode)
                   grade_diag = normalize_oil_grade(oil%name)
                   mu_oil = viscosity_oil(t_ref_qs_K, oil, grade_diag)
                   rho_oil = density_oil(t_ref_qs_K, oil, grade_diag)
                   cp_oil_val = cp_oil(t_ref_qs_K, oil, grade_diag)
                   k_oil_val = ctrl%thermal_nat_k

                   ! Rayleigh number
                   tfilm_K = 0.5_dp * (t_ref_qs_K + t_amb_K)
                   beta_exp = 1.0_dp / max(tfilm_K, tiny_real)
                   qsn_nu = mu_oil / max(rho_oil, tiny_real)
                   qsn_pr = mu_oil * cp_oil_val / max(k_oil_val, tiny_real)

                   if (qsn_nu > tiny_real .and. delta_T > 1.0e-6_dp) then
                      qsn_gr = 9.81_dp * beta_exp * delta_T * (geom_work%diameter**3) / (qsn_nu**2)
                   else
                      qsn_gr = 0.0_dp
                   end if
                   qsn_ra = qsn_pr * qsn_gr
                   qsn_ra = max(qsn_ra, 0.0_dp)

                   ! Nusselt from correlated natural convection
                   qsn_nusselt = ctrl%thermal_nat_C * (qsn_ra ** ctrl%thermal_nat_n)

                   ! Heat transfer coefficient
                   qsn_hraw = qsn_nusselt * k_oil_val / max(geom_work%diameter, tiny_real)
                   qsn_hconv = max(ctrl%thermal_nat_h_min, min(ctrl%thermal_nat_h_max, qsn_hraw))

                   ! Area for Qs calculation
                   A_journal = pi * geom_work%diameter * geom_work%length
                   if (solid%use_catalog_heat_area .and. geom_work%heat_exchange_area_m2 > tiny_real) then
                      A_used = max(geom_work%heat_exchange_area_m2, A_journal)
                   else
                      A_used = A_journal
                   end if

                   ! Raw Qs
                   qs_raw = qsn_hconv * A_used

                   ! Legacy-equivalent Qs for clamping
                   qs_legacy_equiv = ctrl%qs_constant * geom_work%diameter * geom_work%length

                   ! Apply ratio clamp
                   if (qs_legacy_equiv > tiny_real) then
                      qs_limited = max(ctrl%thermal_nat_qs_ratio_min * qs_legacy_equiv, &
                                       min(ctrl%thermal_nat_qs_ratio_max * qs_legacy_equiv, qs_raw))
                      qs_ratio_val = qs_limited / qs_legacy_equiv
                   else
                      qs_limited = qs_raw
                      qs_ratio_val = 1.0_dp
                   end if

                   qs = qs_limited

                   ! Store natural_ra diagnostics
                   perf%qs_base = qs_base_val
                   perf%qs_speed_factor = 1.0_dp
                   perf%qs_shell_factor = 1.0_dp
                   perf%qs_size_factor = 1.0_dp
                   perf%qs_area_factor = 1.0_dp
                   perf%qs_natural_raw = qs_raw
                   perf%qs_natural_limited = qs_limited
                   perf%qs_legacy_equiv = qs_legacy_equiv
                   perf%qs_ratio_legacy = qs_ratio_val
                   perf%h_conv_natural = qsn_hconv
                   perf%Ra_natural = qsn_ra
                   perf%Nu_natural = qsn_nusselt
                   perf%A_boundary_used = A_used
                   perf%T_ref_qs = t_ref_qs_K

                else
                   ! Legacy model: constant Qs
                   qs = qs_base_val
                   perf%qs_base = qs_base_val
                   perf%qs_speed_factor = 1.0_dp
                   perf%qs_shell_factor = 1.0_dp
                   perf%qs_size_factor = 1.0_dp
                   perf%qs_area_factor = 1.0_dp
                end if

                perf%qs_model = qs

                ! Gate I1: SBCalc-style electrically-insulated spherical seating
                if (solid%bearing_insulated) then
                   qs = qs * max(solid%insulated_heat_transfer_factor, 1.0e-12_dp)
                end if
             end block

            if (net_cons) then
               ! Rodada 5 / P0.2: no S (bucha+carcaca+banho) fechado pelos FLUXOS medidos do filme na
               ! ultima solucao de energia; o calor do munhao nao passa pelo no S.
               if (eb_loc%evaluated) then
                  q_into_sump = eb_loc%q_wall + eb_loc%q_cond_groove + (eb_loc%h_out_axial + eb_loc%h_out_groove) &
                              - (eb_loc%h_in_axial + eb_loc%h_in_groove) + ctrl%ring_loss_w
                  q_jour_last = eb_loc%q_journal
               else
                  q_into_sump = power_loss + ctrl%ring_loss_w   ! 1a iteracao: estimativa, nunca publicada
                  q_jour_last = zero
               end if
               if (trim(lower_ascii(ctrl%housing_ambient_model)) == 'air_natural') then
                  call solve_sump_temperature(max(q_into_sump, zero), original_t_amb, ctrl%housing_area_m2, &
                                              ctrl%housing_char_length_m, trim(ctrl%housing_geometry), ctrl%housing_emissivity, &
                                              ctrl%p_ambient_pa, t_sump_new, q_conv_v, q_rad_v, h_air_v, ra_air_v, nu_air_v, ok_sump)
               else
                  t_sump_new = original_t_amb + max(q_into_sump, zero) / max(qs, 1.0e-12_dp)
                  q_conv_v = qs * (t_sump_new - original_t_amb); q_rad_v = zero; ok_sump = .true.
               end if
               q_shaft = q_jour_last
               t_base = t_sump_new
               perf%q_shaft_amb = q_shaft
               perf%p_sump_in = q_into_sump
               perf%t_base_unclamped = t_base
               perf%sump_closure_used = .true.
               t_base = min(t_eff_max, max(original_t_amb, t_base))
               ! Sub-relaxacao do no S (0,5): remove a oscilacao de periodo 2 observada em baixa rotacao
               ! (mapa T_S -> T_amb + P(T_S)/qs com derivada proxima de -1); o ponto fixo nao muda.
               if (t_base_prev > zero) t_base = t_base_prev + 0.5_dp * (t_base - t_base_prev)
               if (t_base_prev > zero) then
                  dsump_rel = abs(t_base - t_base_prev) / max(t_base, one)
               else
                  dsump_rel = huge(one)
               end if
               t_base_prev = t_base
               t_makeup = t_base
               ! Rodada 6 / P1.1: com g_bath_housing > 0 o no S e a CARCACA H (recebe q_parede e rejeita ao ar) e o
               ! banho B recebe a entalpia liquida do oleo, a conducao do sulco e a perda do anel:
               !   B: Q_banho = G_BH (T_B - T_H);  H: q_parede + G_BH (T_B - T_H) = Q_amb(T_H)
               ! A soma dos dois e o balanco do no fundido (T_H = T_S da R5); a alimentacao sai do banho a T_B.
               if (ctrl%g_bath_housing > zero) then
                  if (eb_loc%evaluated) then
                     q_to_bath = eb_loc%q_cond_groove + (eb_loc%h_out_axial + eb_loc%h_out_groove) &
                               - (eb_loc%h_in_axial + eb_loc%h_in_groove) + ctrl%ring_loss_w
                  else
                     q_to_bath = q_into_sump
                  end if
                  t_bath = min(t_eff_max, t_base + max(q_to_bath, zero) / ctrl%g_bath_housing)
                  if (t_bath_prev > zero) then
                     dbath_rel = abs(t_bath - t_bath_prev) / max(t_bath, one)
                  else
                     dbath_rel = huge(one)
                  end if
                  t_bath_prev = t_bath
                  t_makeup = t_bath
               end if
            else
            if (ctrl%include_shaft_conduction) then
               if (n_active > 0) then
                  t_mean_film = sum(state%t_film, mask=mesh%active) / real(n_active, dp)
               else
                  t_mean_film = op%t_inlet
               end if

               A_cross = pi * geom_work%radius**2
               L_eff   = 1.5_dp * geom_work%diameter
               C_shaft = (46.0_dp * A_cross) / max(L_eff, 1.0e-12_dp)
               q_shaft = C_shaft * (t_mean_film - original_t_amb)
            else
               q_shaft = 0.0_dp
            end if

            ! Transporte conservativo: o carter recebe a MESMA potencia dissipada usada
            ! como fonte na equacao de energia do filme (iteracao anterior), e nao a
            ! potencia de atrito da formula original (Couette de filme completo).
            if (use_cons .and. eb_loc%evaluated .and. eb_loc%p_source > zero) power_loss = eb_loc%p_source
            t_base = original_t_amb + max(0.0_dp, power_loss - q_shaft) / max(qs, 1.0e-12_dp)
            perf%q_shaft_amb = q_shaft
            perf%p_sump_in = power_loss
            perf%t_base_unclamped = original_t_amb + (power_loss - q_shaft) / max(qs, 1.0e-12_dp)
            perf%sump_closure_used = .true.
            t_base = min(t_eff_max, max(original_t_amb, t_base))
            t_makeup = t_base
            end if

         case default
            ! Forced lubrication:
            ! replacement oil comes from the external cooler/supply line.
            t_base   = op%t_inlet
            t_makeup = op%t_inlet
         end select

         t_base   = min(t_eff_max, max(zero, t_base))
         t_makeup = min(t_eff_max, max(zero, t_makeup))

         ! Supply partitioning retained; thermal inlet closure is now enthalpic.
         if (net_cons) then
            ! Rodada 5 / P1.3: mistura no sulco conservativa em massa e energia, com os fluxos de face de
            ! Reynolds/JFO: Q_in(sapata) = Q_arraste + Q_novo; arraste = min(f_c Q_saida(anterior), Q_in).
            q0_flux = scale%c_ref * scale%u_ref * scale%l_ref
            q_in_pad = zero; q_tr_pad = zero; qt_tr_pad = zero
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  if (.not. mesh%active(i,j)) cycle
                  ipad = pad_id_col(i)
                  if (ipad < 1 .or. ipad > n_mix_pads) cycle
                  ie = i + 1; if (ie > mesh%ntheta) ie = 1
                  iw = i - 1; if (iw < 1) iw = mesh%ntheta
                  if (.not. mesh%active(ie,j)) then
                     q_tr_pad(ipad)  = q_tr_pad(ipad)  + max(fx_e(i,j), zero) * q0_flux
                     qt_tr_pad(ipad) = qt_tr_pad(ipad) + max(fx_e(i,j), zero) * q0_flux * state%t_film(i,j)
                  end if
                  if (.not. mesh%active(iw,j)) q_in_pad(ipad) = q_in_pad(ipad) + max(fx_w(i,j), zero) * q0_flux
               end do
            end do
            do ipad = 1, n_mix_pads
               if (q_tr_pad(ipad) > qmin) then
                  t_tr_pad(ipad) = qt_tr_pad(ipad) / q_tr_pad(ipad)
               else
                  t_tr_pad(ipad) = t_edge_out_pad(ipad)
               end if
            end do
            if (ctrl%lubrication_model == 2) then
               t_feed = t_base
               if (ctrl%g_bath_housing > zero .and. t_bath > zero) t_feed = t_bath
            else
               t_feed = op%t_inlet
            end if
            feed_demand = zero; q_spill_tot = zero
            do ipad = 1, n_mix_pads
               prev_pad = ipad - 1
               if (prev_pad < 1) prev_pad = n_mix_pads
               q_carry_pad(ipad) = min(ctrl%carryover_fraction * q_tr_pad(prev_pad), q_in_pad(ipad))
               q_fresh_pad(ipad) = max(q_in_pad(ipad) - q_carry_pad(ipad), zero)
               if (q_carry_pad(ipad) + q_fresh_pad(ipad) > qmin) then
                  h_mix = (q_carry_pad(ipad) * enth_lin(t_tr_pad(prev_pad), cpa_mix, cpb_mix) + q_fresh_pad(ipad) * enth_lin(t_feed, cpa_mix, cpb_mix)) &
                        / (q_carry_pad(ipad) + q_fresh_pad(ipad))
                  t_mix_target_pad(ipad) = enth_lin_inv(h_mix, cpa_mix, cpb_mix)
               else
                  t_mix_target_pad(ipad) = t_feed
               end if
               q_spill_tot = q_spill_tot + max(q_tr_pad(prev_pad) - q_carry_pad(ipad), zero)
               feed_demand = feed_demand + q_fresh_pad(ipad)
               t_mix_target_pad(ipad) = min(t_eff_max, max(zero, t_mix_target_pad(ipad)))
               t_in_eff_pad(ipad) = (one - mix_relax) * t_in_eff_pad(ipad) + mix_relax * t_mix_target_pad(ipad)
               t_in_eff_pad(ipad) = min(t_eff_max, max(zero, t_in_eff_pad(ipad)))
               q_recirc_pad(ipad) = q_carry_pad(ipad)
               q_supply_eff_pad(ipad) = q_fresh_pad(ipad)
               t_recirc_pad(ipad) = t_tr_pad(prev_pad)
               alpha_co_pad(ipad) = q_carry_pad(ipad) / max(q_in_pad(ipad), qmin)
            end do
            if (ctrl%lubrication_model == 2) then
               perf%net_feed_available = ctrl%ring_flow
            else
               perf%net_feed_available = op%supply_flow
            end if
            perf%net_feed_starved = perf%net_feed_available > zero .and. feed_demand > perf%net_feed_available * (one + 1.0e-12_dp)
            perf%net_feed_demand = feed_demand
            perf%net_q_spill = q_spill_tot
            perf%net_q_inlet = sum(q_in_pad(1:n_mix_pads))
            perf%net_q_carry = sum(q_carry_pad(1:n_mix_pads))
            perf%net_t_feed = t_feed
         else
         if (ctrl%lubrication_model == 2) then
            speed_mix_factor = min(one, max(zero, abs(op%omega) / max(omega_ref, tiny_real)))
            gamma_makeup   = 3.0_dp - 2.0_dp * speed_mix_factor
            q_supply_total = max(op%supply_flow, gamma_makeup * q_leak)
            if (q_supply_total <= qmin) q_supply_total = max(q_leak, qmin)

            supply_weight_sum = zero
            do ipad = 1, n_mix_pads
               load_ratio_curr = load_ratio_pad(ipad)
               supply_weight_pad(ipad) = one / max(load_ratio_curr, 0.60_dp)**2
               if (ipad == loaded_pad) supply_weight_pad(ipad) = 0.70_dp * supply_weight_pad(ipad)
               supply_weight_sum = supply_weight_sum + supply_weight_pad(ipad)
            end do
            if (supply_weight_sum <= tiny_real) then
               supply_weight_pad = one / real(n_mix_pads, dp)
            else
               supply_weight_pad = supply_weight_pad / supply_weight_sum
            end if
         else
            ! ---- Forced lubrication (model /= 2) ----
            speed_mix_factor = one

            if (op%supply_flow > qmin) then
               ! User-specified supply flow: use it directly.
               q_supply_total = op%supply_flow
            else if (ctrl%infer_forced_supply) then
               ! Automatic closure: infer supply from leakage, like model==2.
               q_supply_total = max(ctrl%gamma_forced_makeup * q_leak, qmin)
               if (.not. warned_forced_infer) then
                  warned_forced_infer = .true.
                  write(stdout,'(a)')        '  WARNING [FORCED CLOSURE]: supply_flow <= 0 with lubrication_model=1.'
                  write(stdout,'(a,l1)')     '    infer_forced_supply   = ', ctrl%infer_forced_supply
                  write(stdout,'(a,f6.2)')   '    gamma_forced_makeup   = ', ctrl%gamma_forced_makeup
                  write(stdout,'(a,es12.4)') '    q_leak                = ', q_leak
                  write(stdout,'(a,es12.4)') '    q_supply_total(infer) = ', q_supply_total
               end if
            else
               ! Strict mode: refuse to continue with degenerate thermal state.
               write(stderr,'(a)') ''
               write(stderr,'(a)') '  ========================================================================'
               write(stderr,'(a)') '  FATAL: lubrication_model=1 (forced) requires supply_flow > 0.'
               write(stderr,'(a)') ''
               write(stderr,'(a)') '  The forced-lubrication branch has no internal fallback for oil renewal.'
               write(stderr,'(a)') '  With supply_flow=0 the thermal solution degenerates (recirculation'
               write(stderr,'(a)') '  dominates, temperatures hit the 200 C ceiling, results are meaningless).'
               write(stderr,'(a)') ''
               write(stderr,'(a)') '  Options:'
               write(stderr,'(a)') '    1) Set supply_flow to a physical value in &OPERATING, or'
               write(stderr,'(a)') '    2) Enable automatic closure in &SOLVER:'
               write(stderr,'(a)') '         infer_forced_supply = .true.'
               write(stderr,'(a)') '         gamma_forced_makeup = 2.0   ! default multiplier on q_leak'
               write(stderr,'(a)') '  ========================================================================'
               write(stderr,'(a)') ''
               error stop 'Forced lubrication requires supply_flow > 0 or infer_forced_supply = .true.'
            end if

            supply_weight_pad = one / real(n_mix_pads, dp)
         end if

         do ipad = 1, n_mix_pads
            prev_pad = ipad - 1
            if (prev_pad < 1) prev_pad = n_mix_pads
            load_ratio_prev = load_ratio_pad(prev_pad)
            load_ratio_curr = load_ratio_pad(ipad)
            loaded_pad_factor = min(1.35_dp, max(0.85_dp, load_ratio_curr))
            if (ipad == loaded_pad) loaded_pad_factor = min(1.45_dp, loaded_pad_factor + 0.10_dp)

            if (ctrl%lubrication_model == 2) then
               chi_press = 0.18_dp + 0.12_dp * speed_mix_factor
            else
               chi_press = zero
            end if

            t_recirc_ref = (one - chi_press) * t_edge_out_pad(prev_pad) + chi_press * t_press_pad(prev_pad)
            t_recirc_ref = min(t_eff_max, max(zero, t_recirc_ref))
            t_recirc_pad(ipad) = t_recirc_ref

            q_recirc_pad(ipad)    = max(q_out_theta_pad(prev_pad), zero)
            q_supply_eff_pad(ipad)= max(q_supply_total * supply_weight_pad(ipad), qmin)
            t_makeup_loc          = min(t_eff_max, max(zero, t_makeup))

            call update_t_inlet_eff_enthalpy(ctrl, op%omega, omega_ref, q_recirc_pad(ipad), q_supply_eff_pad(ipad), &
                                             t_makeup_loc, t_recirc_ref, cp_sump, cp_te, rho_sump, rho_te, &
                                             t_mix_target_pad(ipad), alpha_co_pad(ipad))

            t_mix_target_pad(ipad) = min(t_eff_max, max(zero, t_mix_target_pad(ipad)))
            t_in_eff_pad(ipad) = (one - mix_relax) * t_in_eff_pad(ipad) + mix_relax * t_mix_target_pad(ipad)
            t_in_eff_pad(ipad) = min(t_eff_max, max(zero, t_in_eff_pad(ipad)))
         end do
         end if

      q_recirc = sum(q_recirc_pad)
      q_supply_eff = sum(q_supply_eff_pad)
      t_in_eff = sum(t_in_eff_pad) / real(n_mix_pads, dp)
      t_mix_target = sum(t_mix_target_pad) / real(n_mix_pads, dp)
      ! Store thermal diagnostics
      perf%q_leak = q_leak
      perf%q_recirc = q_recirc
      perf%q_supply_eff = q_supply_eff
      perf%t_base = t_base
      perf%t_in_eff = t_in_eff
      perf%alpha_co = sum(alpha_co_pad) / real(max(n_mix_pads, 1_i4), dp)
      call build_theta_inlet_profile(mesh, inlet_pad_col, t_in_eff_pad, t_inlet_theta)

         ! [DIAG-FORCED] Compact instrumentation — first outer iteration only
         if (ctrl%verbose .and. iter_outer == 1) then
            write(stdout,'(a)')        '  ====== [DIAG-FORCED] THD iter_outer=1 snapshot ======'
            write(stdout,'(a,a)')      '    catalog_code      = ', trim(geom_work%catalog_code)
            write(stdout,'(a,i2)')     '    lubrication_model = ', ctrl%lubrication_model
            write(stdout,'(a,es12.4)') '    p_inlet      [Pa] = ', op%p_inlet
            write(stdout,'(a,f10.3)')  '    t_inlet       [C] = ', op%t_inlet - 273.15_dp
            write(stdout,'(a,es12.4)') '    supply_flow[m3/s] = ', op%supply_flow
            write(stdout,'(a,es12.4)') '    q_supply_total    = ', q_supply_total
            write(stdout,'(a,es12.4)') '    q_leak            = ', q_leak
            write(stdout,'(a,es12.4)') '    q_recirc          = ', q_recirc
            write(stdout,'(a,es12.4)') '    q_supply_eff      = ', q_supply_eff
            write(stdout,'(a,f10.3)')  '    t_base        [C] = ', t_base - 273.15_dp
            write(stdout,'(a,f10.3)')  '    t_makeup      [C] = ', t_makeup - 273.15_dp
            write(stdout,'(a,f10.3)')  '    t_in_eff(avg) [C] = ', t_in_eff - 273.15_dp
            write(stdout,'(a,f10.3)')  '    t_mix_target  [C] = ', t_mix_target - 273.15_dp
            write(stdout,'(a,f10.3)')  '    solid%%t_amb   [C] = ', solid%t_amb - 273.15_dp
            write(stdout,'(a,f10.3)')  '    original_t_amb[C] = ', original_t_amb - 273.15_dp
            write(stdout,'(a,f8.5)')   '    alpha_co(avg)     = ', sum(alpha_co_pad)/real(n_mix_pads,dp)
            do ipad = 1, n_mix_pads
               write(stdout,'(a,i2,a,f8.3,a,f8.3,a,es11.3,a,es11.3,a,f8.5)') &
                  '    pad', ipad, ': Tin_eff=', t_in_eff_pad(ipad)-273.15_dp, &
                  '  Trecirc=', t_recirc_pad(ipad)-273.15_dp, &
                  '  Qrecirc=', q_recirc_pad(ipad), &
                  '  Qsupply=', q_supply_eff_pad(ipad), &
                  '  alpha_co=', alpha_co_pad(ipad)
            end do
            write(stdout,'(a)')        '  ====== [DIAG-FORCED] end snapshot ======'
         end if

         ! 5) Energy equation using the effective mixed inlet temperatures
         op_eff = op
         op_eff%t_inlet = sum(t_in_eff_pad) / real(n_mix_pads, dp)

         if (net_cons) then
            ! Rodada 5 / P0.2-P0.4: filme -> bucha so pela conducao da casca (no S); munhao conforme o modo.
            solid_e = solid
            if (ctrl%lubrication_model == 2) then
               solid_e%t_amb = t_base
               solid_e%r_conv_eq  = zero
               solid_e%r_total_eq = solid%r_cond_eq + ctrl%r_bush_sump
               solid_e%h_equiv    = one / max(solid_e%r_total_eq, tiny_real)
            end if
            select case (trim(lower_ascii(ctrl%shaft_thermal_mode)))
            case ('prescribed')
               solid_e%h_journal = ctrl%h_journal
               t_jour = ctrl%t_shaft_prescribed
            case ('resistance')
               solid_e%h_journal = ctrl%h_journal
               t_jour_prev = t_jour
               ! No J implicito com o filme congelado: Q_J(T_J) = Q_J_ant - G_fj (T_J - T_J_ant) = (T_J - T_amb)/R.
               ! (A iteracao explicita T_J <- T_amb + R Q_J diverge quando R*G_fj > 1.)
               if (eb_loc%evaluated) then
                  if (allocated(wet_arr)) then
                     g_fj = ctrl%h_journal * geom_work%radius * mesh%dtheta * mesh%dz * sum(wet_arr, mask=mesh%active)
                  else
                     g_fj = ctrl%h_journal * geom_work%radius * mesh%dtheta * mesh%dz * real(count(mesh%active), dp)
                  end if
                  ! residuo do no J com a resposta REAL do filme: r(T_J) = Q_J(T_J) - (T_J - T_amb)/R
                  r_jour = eb_loc%q_journal - (t_jour - original_t_amb) / ctrl%r_shaft_axial
                  t_try = (eb_loc%q_journal + g_fj * t_jour + original_t_amb / ctrl%r_shaft_axial) / &
                          (g_fj + one / ctrl%r_shaft_axial)
                  if (have_jour_prev .and. abs(t_jour - t_jour_sec) > 1.0e-12_dp) then
                     slope_j = (r_jour - r_jour_prev) / (t_jour - t_jour_sec)
                     ! secante sobre o acoplamento real (filme + no); salvaguarda: inclinacao negativa e passo limitado
                     if (slope_j < -tiny_real .and. abs(r_jour / slope_j) <= 50.0_dp) t_try = t_jour - r_jour / slope_j
                  end if
                  t_jour_sec = t_jour; r_jour_prev = r_jour; have_jour_prev = .true.
                  t_jour = t_try
               end if
            case default
               solid_e%h_journal = zero
               t_jour = -one
            end select
            if (solid_e%h_journal > zero) solid_e%t_journal = t_jour
            call solve_energy_2d_sor(geom_work, mesh, op_eff, oil, solid_e, ctrl_e, state%h, state%p, state%mu, &
                                     state%t_film, state%q_wall, conv_t, it_t, res_t, scale_in=scale, &
                                     t_inlet_theta=t_inlet_theta, &
                                     k_theta=state%k_turb_theta, k_z=state%k_turb_z, &
                                     flux_e=fx_e, flux_w=fx_w, flux_n=fx_n, flux_s=fx_s, wet=wet_arr, balance=eb_loc)
            last_energy_bc = [solid_e%h_equiv, solid_e%t_amb, solid_e%h_journal, solid_e%t_journal, op_eff%t_inlet]
            call update_wall_temperature_from_heat_flux(state%q_wall, solid_e, state%t_wall, state%t_outer)
         else
         if (ctrl%lubrication_model == 2) then
            ! Couple the radial film-to-wall thermal reference to the hot sump/housing.
            solid%t_amb = t_base
         end if

         call solve_energy_2d_sor(geom_work, mesh, op_eff, oil, solid, ctrl_e, state%h, state%p, state%mu, &
                                  state%t_film, state%q_wall, conv_t, it_t, res_t, scale_in=scale, &
                                  t_inlet_theta=t_inlet_theta, &
                                  k_theta=state%k_turb_theta, k_z=state%k_turb_z, &
                                  flux_e=fx_e, flux_w=fx_w, flux_n=fx_n, flux_s=fx_s, wet=wet_arr, balance=eb_loc)
         last_energy_bc = [solid%h_equiv, solid%t_amb, solid%h_journal, solid%t_journal, op_eff%t_inlet]

         solid%t_amb = original_t_amb

         ! 6) Housing wall update
         call update_wall_temperature_from_heat_flux(state%q_wall, solid, state%t_wall, state%t_outer)
         end if

         ! 7) Relative THD convergence
         p_abs_max = zero
         t_film_max = zero
         dt_abs_max = zero
         !$omp parallel do collapse(2) default(shared) private(i,j) reduction(max:p_abs_max,t_film_max,dt_abs_max)
         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               if (.not. mesh%active(i,j)) cycle
               p_abs_max  = max(p_abs_max,  abs(state%p(i,j)))
               t_film_max = max(t_film_max, state%t_film(i,j))
               dt_abs_max = max(dt_abs_max, abs(state%t_film(i,j) - t_old(i,j)))
            end do
         end do
         !$omp end parallel do

         p_scale = max(p_abs_max, p_ref)
         t_scale = max(t_film_max, t_ref)
         dP_rel = dp_abs_max / max(p_scale, one)
         dT_rel = dt_abs_max / max(t_scale, one)

         if (ctrl%verbose) then
            write(stdout,'(a,i4,a,es12.5,a,es12.5,a,l1,a,f8.3,a,es11.3,a,es11.3)') &
               '  -> THD_Iter: ', iter_outer, &
               ' | dP_rel: ', dP_rel, &
               ' | dT_rel: ', dT_rel, &
               ' | Internal solvers: ', (conv_p .and. conv_t), &
               ' | Tin_eff(C): ', t_in_eff - 273.15_dp, &
               ' | Qrecirc: ', q_recirc, &
               ' | Qleak: ', q_leak
            write(stdout,'(a,f8.5,a,f8.3,a,f8.3)') '     alpha_co(avg)=', &
               sum(alpha_co_pad) / real(max(n_mix_pads,1_i4), dp), ' | Tmakeup(C)=', t_makeup - 273.15_dp, &
               ' | Tte(C)=', t_edge_out - 273.15_dp
            write(stdout,'(a,es13.5,a,es13.5,a,es13.5,a,es13.5,a,es13.5)') &
               '  [THD_STATE] dT_K=', dt_abs_max, ' | dTin_K=', maxval(abs(t_in_eff_pad - t_mix_target_pad)), &
               ' | mass_rel=', eb_loc%m_residual_rel, ' | cell_mass_rel=', eb_loc%m_cell_residual_max, &
               ' | energy_W=', eb_loc%residual
         end if

         if (ctrl%thd_trace) then
            block
               real(dp) :: ftx, fty
               call compute_hydrodynamic_forces(geom_work, mesh, state%p - op%p_outlet, ftx, fty)
               write(stdout,'(a,i4,a,2es12.4,a,2l2,a,2es16.8,a,4f11.6,a,i0,a,i0,a,es11.3,a,es11.3)') ' [THDTRACE] it=', iter_outer, ' dP_rel/dT_rel=', dP_rel, dT_rel, &
                  ' conv_p/t=', conv_p, conv_t, ' F_gauge_N=', ftx, fty, ' Tbase/Tmean/Tin/Tmax_C=', t_base - 273.15_dp, &
                  sum(state%t_film, mask=mesh%active) / real(max(count(mesh%active), 1), dp) - 273.15_dp, t_in_eff - 273.15_dp, &
                  t_film_max - 273.15_dp, ' n_cav=', count(mesh%active .and. state%theta_jfo < 1.0_dp - 1.0e-12_dp), &
                  ' it_t=', it_t, ' res_t=', res_t, ' Ebal_rel=', eb_loc%residual_rel
               do ipad = 1, n_mix_pads
                  write(stdout,'(a,i0,a,i0,a,es13.5,a,f11.5,a,f11.5,a,f9.5,a,f11.5)') ' [THDPADS] pad=', ipad, ' loaded_pad=', loaded_pad, &
                     ' p_load=', p_load_pad(ipad), ' t_press_C=', t_press_pad(ipad) - 273.15_dp, ' t_edge_C=', t_edge_out_pad(ipad) - 273.15_dp, &
                     ' alpha_co=', alpha_co_pad(ipad), ' t_in_pad_C=', t_in_eff_pad(ipad) - 273.15_dp
               end do
            end block
         end if
         ! Rodada 4 / P0.3: convergencia simultanea (pressao, temperatura, forca, energia, massa).
         call compute_hydrodynamic_forces(geom_work, mesh, state%p, fthd_x, fthd_y)
         if (iter_outer > 1) then
            dF_rel = hypot(fthd_x - fthd_x_prev, fthd_y - fthd_y_prev) / max(hypot(fthd_x, fthd_y), tiny_real)
         else
            dF_rel = huge(one)
         end if
         fthd_x_prev = fthd_x
         fthd_y_prev = fthd_y
         bal_chk  = use_cons .and. eb_loc%evaluated
         mass_chk = bal_chk .and. jfo_fill
         r_e_thd = merge(abs(eb_loc%residual_rel), -1.0_dp, bal_chk)
         r_m_thd = merge(eb_loc%m_cell_residual_max, -1.0_dp, mass_chk)
         conv_sim = dF_rel <= ctrl%tol_outer_thd
         if (bal_chk)  conv_sim = conv_sim .and. r_e_thd <= ctrl%tol_energy_balance
         if (mass_chk) conv_sim = conv_sim .and. r_m_thd <= ctrl%tol_mass_residual
         perf%thd_evaluated = .true.; perf%thd_balance_checked = bal_chk; perf%thd_mass_checked = mass_chk
         perf%thd_dp_rel = dP_rel; perf%thd_dt_rel = dT_rel; perf%thd_df_rel = dF_rel
         perf%thd_r_energy = r_e_thd; perf%thd_r_mass = r_m_thd
         if (ctrl%field_dump_every > 0 .and. use_cons) then
            if (mod(iter_outer, ctrl%field_dump_every) == 0 .or. iter_outer <= 2) then
               write(dump_name, '(a,i4.4,a)') 'out/thd_fields_it', iter_outer, '.csv'
               if (allocated(t_inlet_theta)) then
                  call dump_field_state(trim(dump_name), mesh, state, wet_arr, fx_e, fx_w, fx_n, fx_s, scale, t_base, t_in_eff_pad, &
                                        iter_outer, eb_loc, t_in_col=t_inlet_theta)
               else
                  call dump_field_state(trim(dump_name), mesh, state, wet_arr, fx_e, fx_w, fx_n, fx_s, scale, t_base, t_in_eff_pad, &
                                        iter_outer, eb_loc)
               end if
            end if
         end if
         ! Rodada 5 / P0.1 (portado de 0f27e87): ponto fixo da mistura de entrada por sapata.
         dmix_rel = maxval(abs(t_in_eff_pad(1:n_mix_pads) - t_mix_target_pad(1:n_mix_pads))) / max(t_scale, one)
         conv_sim = conv_sim .and. dmix_rel <= ctrl%tol_outer_thd
         if (net_cons) then
            if (ctrl%lubrication_model == 2) conv_sim = conv_sim .and. dsump_rel <= ctrl%tol_outer_thd
            if (ctrl%lubrication_model == 2 .and. ctrl%g_bath_housing > zero) conv_sim = conv_sim .and. dbath_rel <= ctrl%tol_outer_thd
            if (trim(lower_ascii(ctrl%shaft_thermal_mode)) == 'resistance') &
               conv_sim = conv_sim .and. abs(t_jour - t_jour_prev) / max(t_jour, one) <= ctrl%tol_outer_thd
            perf%net_dsump_rel = dsump_rel
         end if
         perf%thd_dmix_rel = dmix_rel
         if (dP_rel <= ctrl%tol_outer_thd .and. dT_rel <= ctrl%tol_outer_thd .and. conv_p .and. conv_t .and. conv_sim) then
            converged = .true.
            exit
         end if
         ! Incrementos convergidos, mas balanco de energia acima de tol_energy_balance: aumenta a precisao
         ! INTERNA do SOR de energia (as tolerancias de aceite nao mudam).
         if (bal_chk .and. r_e_thd > ctrl%tol_energy_balance .and. dP_rel <= ctrl%tol_outer_thd .and. &
             dT_rel <= ctrl%tol_outer_thd .and. dF_rel <= ctrl%tol_outer_thd .and. n_e_tight < 4_i4) then
            ctrl_e%tol_energy = max(1.0e-13_dp, 0.1_dp * ctrl_e%tol_energy)
            n_e_tight = n_e_tight + 1_i4
         end if
         ! Rodada 7 / P0.11: estado congelado, apertos internos esgotados e residuo sem progresso -> encerra como NAO
         ! convergido (o criterio de aceite nao muda; so deixa de iterar sem progresso).  Orcamento de tempo opcional.
         stop_now = .false.
         frozen = dP_rel <= ctrl%tol_outer_thd .and. dT_rel <= ctrl%tol_outer_thd .and. dF_rel <= ctrl%tol_outer_thd .and. &
                  dmix_rel <= ctrl%tol_outer_thd
         stag_metric = zero
         if (bal_chk .and. r_e_thd > ctrl%tol_energy_balance) stag_metric = max(stag_metric, r_e_thd / ctrl%tol_energy_balance)
         if (mass_chk .and. r_m_thd > ctrl%tol_mass_residual) stag_metric = max(stag_metric, r_m_thd / ctrl%tol_mass_residual)
         if (ctrl%thd_stagnation_window > 0_i4 .and. frozen .and. stag_metric > one .and. &
             (n_e_tight >= 4_i4 .or. .not. (bal_chk .and. r_e_thd > ctrl%tol_energy_balance))) then
            if (n_stag == 0_i4) stag_ref = stag_metric
            n_stag = n_stag + 1_i4
            if (n_stag >= ctrl%thd_stagnation_window) then
               if (stag_metric > 0.9_dp * stag_ref) then
                  stop_now = .true.
                  if (bal_chk .and. r_e_thd > ctrl%tol_energy_balance) then
                     stop_reason = 'ENERGY_RESIDUAL_FLOOR'
                  else
                     stop_reason = 'MASS_RESIDUAL_FLOOR'
                  end if
               else
                  n_stag = 0_i4
               end if
            end if
         else
            n_stag = 0_i4
         end if
         if (.not. stop_now) then
            if (case_budget_exhausted(ctrl)) then
               stop_now = .true.
               stop_reason = 'WALL_TIME_BUDGET'
            end if
         end if
         if (stop_now) then
            if (ctrl%verbose) write(stdout,'(a,a,a,i0)') '[WARN] THD outer loop stopped: ', trim(stop_reason), ' at it=', iter_outer
            exit
         end if
      end do
      perf%thd_converged = converged
      call system_clock(clk1)
      loop_wall = real(clk1 - clk0, dp) / real(max(clk_rate, 1_8), dp)
      perf%thd_wall_s = loop_wall
      if (converged) then
         perf%thd_stop_reason = 'CONVERGED'
      else if (len_trim(stop_reason) > 0) then
         perf%thd_stop_reason = stop_reason
      else
         perf%thd_stop_reason = 'MAX_OUTER_THD'
      end if

      ! -----------------------------------------------------------------------
      ! OPTIONAL DIAGNOSTIC PATCH (E residual):
      ! Final Reynolds synchronization pass so that state%p and state%theta_jfo
      ! come from the SAME solve, with no subsequent pressure under-relaxation.
      ! Use this only as a separate A/B diagnostic for p/theta consistency.
      ! -----------------------------------------------------------------------
      if (converged) then
         call build_reynolds_scales_from_fields(geom_work, mesh, op, ctrl, state%mu, scale)
         scale%t_ref = max(oil%t_ref, 1.0_dp)
         if (scale%t_ref <= tiny_real) scale%t_ref = max(op%t_inlet, 1.0_dp)

         h_bar        = state%h  / scale%c_ref
         mu_bar       = state%mu / scale%mu_ref
         p_bar        = state%p  / scale%p_ref
         dhbar_dtheta = dh_dtheta / scale%c_ref

         call solve_reynolds_2d_sor(scale, mesh, op, ctrl, h_bar, dhbar_dtheta, mu_bar, &
                                    p_bar, conv_p, it_p, res_p, theta_init=theta_ws, &
                                    theta_out_field=state%theta_jfo, oil=oil, &
                                    k_theta_out=state%k_turb_theta, k_z_out=state%k_turb_z, &
                                    re_turb_out=state%re_turb)

         if (cavitation_active) then
            where (.not. mesh%active) p_bar = max(scale%p_inlet_bar, scale%p_cav_bar)
            where (p_bar < scale%p_cav_bar) p_bar = scale%p_cav_bar
         else
            where (.not. mesh%active) p_bar = scale%p_inlet_bar
         end if

         if (use_cons) then
            call compute_conservative_face_fluxes(scale, mesh, op, ctrl, h_bar, mu_bar, p_bar, state%theta_jfo, &
                                                  fx_e, fx_w, fx_n, fx_s, rho_phys=oil%rho_ref)
         end if
         if (.not. conv_p) then
            converged = .false.
            perf%thd_converged = .false.
            if (ctrl%verbose) write(stdout,'(a)') '[WARN] Final Reynolds synchronization solve did not converge.'
         end if
         state%p = p_bar * scale%p_ref
         if (is_isothermal) then
            call update_oil_property_fields(state%t_film, oil, state%mu, state%rho, p_field=state%p)
         end if
         if (ctrl%verbose) then
            write(stdout,'(a)') '  [DIAG-E] Final Reynolds synchronization pass applied before dynamics/report.'
            write(stdout,'(a,1x,l1,1x,i6,1x,es11.3E3)') '           conv/it/res =', conv_p, it_p, res_p
         end if
      end if

      if (converged .and. .not. is_isothermal) then
         state%t_mix_pad = t_in_eff_pad
      else if (allocated(state%t_mix_pad)) then
         deallocate(state%t_mix_pad)
      end if

      call compute_global_performance(geom_work, mesh, op, state%h, state%mu, state%p, state%t_film, &
                                      state%t_wall, perf, fx, fy, torque, &
                                      k_theta=state%k_turb_theta, k_z=state%k_turb_z)

      ! -----------------------------------------------------------------------
      ! Diagnostic: Teff viscosity-equivalent (DIN 31652 style).
      ! T such that mu(T) = area-mean(mu) over the active film.
      ! This is a post-processing metric only; it does not alter the solver.
      ! -----------------------------------------------------------------------
      block
         integer :: n_act_diag, grade_diag
         real(dp) :: mu_mean_diag
         n_act_diag = count(mesh%active)
         if (n_act_diag > 0) then
            mu_mean_diag = sum(state%mu, mask=mesh%active) / real(n_act_diag, dp)
            grade_diag = normalize_oil_grade(oil%name)
            ! Rodada 7 / P0.9: o limite inferior nao pode depender so do T_inlet do deck (no modo natural ele so inicializa
            ! o laco): usa o menor entre T_inlet e a menor temperatura do filme (identico quando T_inlet <= T_min do filme).
            perf%teff_visc = invert_viscosity_bisection(mu_mean_diag, oil, grade_diag, &
                                                        min(op%t_inlet, minval(state%t_film, mask=mesh%active)) - 10.0_dp, &
                                                        perf%tmax_film + 50.0_dp)
         else
            perf%teff_visc = op%t_inlet
         end if
      end block

      perf%power_loss_legacy = perf%power_loss
      if (use_cons .and. eb_loc%evaluated .and. eb_loc%p_source > zero) perf%power_loss = eb_loc%p_shaft

      ! Store THD outer iteration count (diagnostic, does not alter physics)
      perf%n_thermal_iters = min(iter_outer, ctrl%max_outer_thd)

      ! Balancos do filme: energia (ultima solucao da equacao de energia) e massa.
      ! No modo isotermico a equacao de energia nao e resolvida: integra-se so a massa.
      if (use_cons .and. .not. eb_loc%evaluated) call integrate_mass_balance(scale, mesh, fx_e, fx_w, fx_n, fx_s, state%rho, eb_loc)
      perf%eb = eb_loc
      ! R8: o dump FINAL tambem vale no modo isotermico (campos p, fill, h e fluxos de face para a topologia de
      ! alimentacao); so com field_dump_every > 0 (padrao 0: nada muda nas configuracoes historicas).
      if (ctrl%field_dump_every > 0 .and. use_cons .and. is_isothermal) then
         call dump_field_state('out/thd_fields_final.csv', mesh, state, wet_arr, fx_e, fx_w, fx_n, fx_s, scale, op%t_inlet, &
                               t_in_eff_pad, 0_i4, eb_loc)
      else if (ctrl%field_dump_every > 0 .and. use_cons) then
         if (allocated(t_inlet_theta)) then
            call dump_field_state('out/thd_fields_final.csv', mesh, state, wet_arr, fx_e, fx_w, fx_n, fx_s, scale, t_base, t_in_eff_pad, &
                                  iter_outer, eb_loc, t_in_col=t_inlet_theta)
         else
            call dump_field_state('out/thd_fields_final.csv', mesh, state, wet_arr, fx_e, fx_w, fx_n, fx_s, scale, t_base, t_in_eff_pad, &
                                  iter_outer, eb_loc)
         end if
      end if
      if (net_cons .and. eb_loc%evaluated) then
         perf%net_p_source      = eb_loc%p_source
         perf%net_q_wall        = eb_loc%q_wall
         perf%net_q_journal     = eb_loc%q_journal
         perf%net_q_cond_groove = eb_loc%q_cond_groove
         perf%net_e_continuity  = eb_loc%e_continuity
         perf%net_h_net         = (eb_loc%h_out_axial + eb_loc%h_out_groove) - (eb_loc%h_in_axial + eb_loc%h_in_groove)
         perf%net_ring_loss     = ctrl%ring_loss_w
         perf%net_film_residual = perf%net_p_source - perf%net_h_net - perf%net_q_wall - perf%net_q_cond_groove &
                                - perf%net_q_journal
         perf%net_q_into_sump   = perf%net_q_wall + perf%net_q_cond_groove + perf%net_h_net + perf%net_ring_loss
         if (ctrl%lubrication_model == 2) then
            perf%net_t_sump = t_base
            if (trim(lower_ascii(ctrl%housing_ambient_model)) == 'air_natural') then
               call housing_heat_rejection(t_base, original_t_amb, ctrl%housing_area_m2, ctrl%housing_char_length_m, &
                                           trim(ctrl%housing_geometry), ctrl%housing_emissivity, ctrl%p_ambient_pa, &
                                           q_conv_v, q_rad_v, h_air_v, ra_air_v, nu_air_v, rng_air)
               perf%net_sump_ok = ok_sump .and. rng_air
            else
               q_conv_v = qs * (t_base - original_t_amb); q_rad_v = zero
               perf%net_sump_ok = ok_sump
            end if
            perf%net_q_conv = q_conv_v; perf%net_q_rad = q_rad_v
            perf%net_h_air = h_air_v; perf%net_ra_air = ra_air_v; perf%net_nu_air = nu_air_v
            perf%net_sump_residual = perf%net_q_into_sump - q_conv_v - q_rad_v
            if (ctrl%g_bath_housing > zero) then
               ! no B com os fluxos FINAIS do filme e o T_B usado na alimentacao
               perf%net_q_to_bath = perf%net_q_cond_groove + perf%net_h_net + perf%net_ring_loss
               perf%net_t_bath = t_bath
               perf%net_bath_residual = perf%net_q_to_bath - ctrl%g_bath_housing * (t_bath - t_base)
            end if
         end if
         select case (trim(lower_ascii(ctrl%shaft_thermal_mode)))
         case ('resistance')
            perf%net_t_journal = t_jour
            perf%net_q_shaft_out = (t_jour - original_t_amb) / ctrl%r_shaft_axial
            perf%net_journal_residual = perf%net_q_journal - perf%net_q_shaft_out
         case ('prescribed')
            perf%net_t_journal = t_jour
            perf%net_q_shaft_out = perf%net_q_journal
         case default
            perf%net_q_shaft_out = zero
         end select
         if (ctrl%lubrication_model == 2) then
            perf%net_global_residual = perf%net_p_source + perf%net_ring_loss - perf%net_q_conv - perf%net_q_rad &
                                     - perf%net_q_shaft_out
         else
            ! alimentacao externa: o oleo deixa o mancal pelo dreno; sem no S, o global e o do filme + munhao
            perf%net_global_residual = perf%net_film_residual + perf%net_journal_residual
         end if
      end if

      ! Store remaining thermal diagnostics from solid/geom types
      perf%h_equiv = solid%h_equiv
      perf%r_total_eq = solid%r_total_eq
      perf%heat_exchange_area_m2 = geom_work%heat_exchange_area_m2
      perf%heat_area_factor = solid%heat_area_factor

      ! [DIAG-FORCED] Post-convergence summary
      if (ctrl%verbose) then
         write(stdout,'(a)')        '  ====== [DIAG-FORCED] Converged state summary ======'
         write(stdout,'(a,i2)')     '    lubrication_model = ', ctrl%lubrication_model
         write(stdout,'(a,f10.3)')  '    tmean_film    [C] = ', perf%tmean_film - 273.15_dp
         write(stdout,'(a,f10.3)')  '    tmax_film     [C] = ', perf%tmax_film - 273.15_dp
         write(stdout,'(a,f10.3)')  '    teff_visc     [C] = ', perf%teff_visc - 273.15_dp
         write(stdout,'(a,f10.3)')  '    tmean_wall    [C] = ', perf%tmean_wall - 273.15_dp
         write(stdout,'(a,f10.3)')  '    tmax_wall     [C] = ', perf%tmax_wall - 273.15_dp
         write(stdout,'(a,es12.4)') '    power_loss    [W] = ', perf%power_loss
         write(stdout,'(a,es12.4)') '    flow_lateral[m3s] = ', perf%flow_lateral
         write(stdout,'(a,es12.4)') '    flow_inlet  [m3s] = ', perf%flow_inlet
         write(stdout,'(a,f10.6)')  '    hmin         [mm] = ', perf%hmin * 1.0e3_dp
         write(stdout,'(a,f10.3)')  '    pmax        [MPa] = ', perf%pmax * 1.0e-6_dp
         write(stdout,'(a,f10.3)')  '    Teff_reported [C] = ', perf%tmean_film - 273.15_dp
         write(stdout,'(a)')        '    NOTE: Teff_reported = tmean_film (arithmetic mean over active cells)'
         write(stdout,'(a)')        '    NOTE: Teff_visc = viscosity-equivalent T (mu(Teff_visc)=mu_mean)'
         write(stdout,'(a)')        '  ====== [DIAG-FORCED] end summary ======'
      end if

      ! ================================================================
      ! AUDIT FIX (Achado 1): Export the converged effective clearance
      ! so that downstream consumers (dynamic coefficients, report)
      ! can use the correct operating geometry.
      ! ================================================================
      perf%clearance_eff = geom_work%clearance_rad

      ! -----------------------------------------------------------------------
      ! Post-convergence mass balance diagnostic.
      ! For incompressible steady-state, inlet feed flow should equal lateral
      ! leakage. A large imbalance signals insufficient mesh resolution or
      ! incomplete convergence of the pressure field.
      ! This is purely diagnostic and does not alter solver results.
      ! -----------------------------------------------------------------------
      if (converged) then
         call compute_inlet_feed_flow(geom_work, mesh, op, state%h, state%mu, state%p, q_feed_diag, &
                                      k_theta=state%k_turb_theta, k_z=state%k_turb_z)
         call compute_lateral_leakage(geom_work, mesh, state%h, state%mu, state%p, q_leak_diag, qn_diag, qs_diag, &
                                      k_z=state%k_turb_z)
         if (q_leak_diag > tiny_real) then
            mass_imbal_ratio = abs(q_feed_diag - q_leak_diag) / q_leak_diag
         else
            mass_imbal_ratio = zero
         end if
         if (ctrl%verbose .and. mass_imbal_ratio > 0.05_dp) then
            write(stdout,'(a)')           '  [DIAG] Mass balance warning after THD convergence:'
            write(stdout,'(a,es12.5,a)')  '         Q_inlet_feed = ', q_feed_diag, ' m^3/s'
            write(stdout,'(a,es12.5,a)')  '         Q_leak_total = ', q_leak_diag, ' m^3/s'
            write(stdout,'(a,f7.2,a)')    '         Imbalance    = ', mass_imbal_ratio*100.0_dp, ' %'
            write(stdout,'(a)')           '         Consider refining mesh or tightening SOR tolerance.'
         end if
      end if

      deallocate(dh_dtheta, dh_dz, t_old, ubar, &
                 h_bar, p_bar, mu_bar, dhbar_dtheta, p_old_bar, &
                 pad_id_col, inlet_pad_col, q_out_theta_pad, qtheta_wsum_pad, t_edge_out_pad, &
                 q_recirc_pad, q_supply_eff_pad, t_recirc_pad, t_mix_target_pad, t_in_eff_pad, &
                 k_mix_pad, eta_recirc_pad, t_inlet_theta, alpha_co_pad)
   end subroutine solve_thd_equilibrium_loop
   ! subroutine solve_thd_equilibrium_loop(geom, mesh, op, oil, solid, ctrl, state, perf, fx, fy, converged)
   !    type(bearing_geom_t),         intent(in)    :: geom
   !    type(mesh_t),                 intent(inout) :: mesh
   !    type(operating_cond_t),       intent(in)    :: op
   !    type(oil_prop_t),             intent(in)    :: oil
   !    type(solid_thermal_t),        intent(inout) :: solid
   !    type(solver_control_t),       intent(in)    :: ctrl
   !    type(film_state_t),           intent(inout) :: state
   !    type(performance_results_t),  intent(inout) :: perf
   !    real(dp),                     intent(out)   :: fx, fy
   !    logical,                      intent(out)   :: converged

   !    real(dp), allocatable :: dh_dtheta(:,:), dh_dz(:,:), p_old(:,:), t_old(:,:)
   !    logical :: conv_p, conv_t
   !    integer(i4) :: iter_outer, it_p, it_t
   !    real(dp) :: res_p, res_t, dP_rel, dT_rel, torque, q_leak, qn, qs
   !    real(dp) :: p_ref, t_ref, p_scale, t_scale, alpha_p
   !    real(dp) :: rho_eff, cp_eff, qmin, mix_factor, carry_factor, t_hot, t_power, t_mix_target, t_in_eff, t_eff_max
   !    type(operating_cond_t) :: op_eff

   !    if (.not. allocated(mesh%theta) .or. .not. allocated(mesh%z) .or. .not. allocated(mesh%active)) then
   !       call initialize_mesh(geom, mesh)
   !    end if

   !    call ensure_state_allocation(mesh, state, op, solid)
   !    allocate(dh_dtheta(mesh%ntheta, mesh%nz), dh_dz(mesh%ntheta, mesh%nz), p_old(mesh%ntheta, mesh%nz), t_old(mesh%ntheta, mesh%nz))

   !    call compute_film_geometry(geom, mesh, state%h, dh_dtheta, dh_dz, h_floor=max(1.0e-9_dp, 1.0e-3_dp*geom%clearance_rad))

   !    ! Warm-start initialization only when fields are effectively empty.
   !    if (maxval(abs(state%p)) < 1.0_dp) then
   !       call initialize_pressure_field(mesh, op, ctrl, state%p)
   !    else
   !       where (.not. mesh%active) state%p = max(op%p_inlet, ctrl%p_cav)
   !       where (state%p < ctrl%p_cav) state%p = ctrl%p_cav
   !    end if

   !    if (maxval(abs(state%t_film)) < 1.0_dp) then
   !       state%t_film = op%t_inlet
   !    else
   !       where (.not. mesh%active) state%t_film = max(state%t_film, op%t_inlet)
   !    end if

   !    if (maxval(abs(state%t_wall)) < 1.0_dp) state%t_wall = solid%t_amb
   !    if (maxval(abs(state%t_outer)) < 1.0_dp) state%t_outer = solid%t_amb

   !    converged = .false.
   !    p_ref = max(max(abs(op%p_inlet), abs(op%p_outlet)), max(abs(ctrl%p_cav), 101325.0_dp))
   !    t_ref = max(max(abs(op%t_inlet), abs(solid%t_amb)), 273.15_dp)
   !    alpha_p = max(0.1_dp, min(ctrl%relax_pressure, 1.0_dp))

   !    ! Carry-over model parameters.
   !    qmin = 1.0e-8_dp
   !    mix_factor = 0.50_dp   ! hot-oil memory in the groove inlet
   !    carry_factor = 0.90_dp ! power-rise contribution to the effective bath temperature
   !    t_eff_max = 200.0_dp + 273.15_dp
   !    t_in_eff = op%t_inlet
   !    if (maxval(abs(state%t_film), mask=mesh%active) > op%t_inlet) then
   !       t_in_eff = min(t_eff_max, max(op%t_inlet, 0.8_dp*op%t_inlet + 0.2_dp*maxval(state%t_film, mask=mesh%active)))
   !    end if

   !    do iter_outer = 1, ctrl%max_outer_thd
   !       p_old = state%p
   !       t_old = state%t_film

   !       ! 1) Temperature-dependent properties.
   !       call update_oil_property_fields(state%t_film, oil, state%mu, state%rho, p_field=state%p)

   !       ! 2) Reynolds equation.
   !       call solve_reynolds_2d_sor(geom, mesh, op, ctrl, state%h, dh_dtheta, state%mu, state%p, conv_p, it_p, res_p)

   !       ! 3) Pressure under-relaxation for outer THD stability.
   !       state%p = alpha_p * state%p + (one - alpha_p) * p_old
   !       where (.not. mesh%active) state%p = max(op%p_inlet, ctrl%p_cav)
   !       where (state%p < ctrl%p_cav) state%p = ctrl%p_cav

   !       ! 4) Estimate recirculated bath heating from the current global state.
   !       call compute_lateral_leakage(geom, mesh, state%h, state%mu, state%p, q_leak, qn, qs)
   !       call compute_friction_power(geom, mesh, op, state%h, state%mu, state%p, torque, perf%power_loss)

   !       rho_eff = max(sum(state%rho, mask=mesh%active) / max(real(count(mesh%active), dp), one), oil%rho_ref)
   !       cp_eff  = max(oil%cp_ref, 100.0_dp)
   !       t_hot = max(maxval(state%t_film, mask=mesh%active), op%t_inlet)
   !       t_power = op%t_inlet + carry_factor * perf%power_loss / max(rho_eff * cp_eff * max(q_leak, qmin), 1.0_dp)
   !       t_mix_target = 0.5_dp * ((one - mix_factor) * op%t_inlet + mix_factor * t_hot + t_power)
   !       t_mix_target = min(t_eff_max, max(op%t_inlet, t_mix_target))

   !       ! Smooth update of the effective inlet temperature.
   !       t_in_eff = 0.7_dp * t_in_eff + 0.3_dp * t_mix_target
   !       t_in_eff = min(t_eff_max, max(op%t_inlet, t_in_eff))

   !       ! 5) Energy equation using the effective mixed inlet temperature.
   !       op_eff = op
   !       op_eff%t_inlet = t_in_eff
   !       call solve_energy_2d_sor(geom, mesh, op_eff, oil, solid, ctrl, state%h, state%p, state%mu, state%t_film, state%q_wall, conv_t, it_t, res_t)

   !       ! 6) Housing wall update via equivalent radial resistance network.
   !       call update_wall_temperature_from_heat_flux(state%q_wall, solid, state%t_wall, state%t_outer)

   !       ! 7) STRICTLY relative strong-coupling convergence metrics.
   !       p_scale = max(maxval(abs(state%p), mask=mesh%active), p_ref)
   !       t_scale = max(maxval(abs(state%t_film), mask=mesh%active), t_ref)

   !       dP_rel = maxval(abs(state%p - p_old), mask=mesh%active) / max(p_scale, one)
   !       dT_rel = maxval(abs(state%t_film - t_old), mask=mesh%active) / max(t_scale, one)

   !       if (ctrl%verbose) then
   !          write(stdout,'(a,i4,a,es12.5,a,es12.5,a,l1,a,f8.3,a)') &
   !             '  -> THD_Iter: ', iter_outer, ' | dP_rel: ', dP_rel, ' | dT_rel: ', dT_rel, ' | Conv: ', &
   !             (dP_rel <= ctrl%tol_outer_thd .and. dT_rel <= ctrl%tol_outer_thd .and. conv_p .and. conv_t), &
   !             ' | Tin_eff(C): ', t_in_eff - 273.15_dp, ''
   !       end if

   !       if (dP_rel <= ctrl%tol_outer_thd .and. dT_rel <= ctrl%tol_outer_thd .and. conv_p .and. conv_t) then
   !          converged = .true.
   !          exit
   !       end if
   !    end do

   !    call compute_global_performance(geom, mesh, op, state%h, state%mu, state%p, state%t_film, state%t_wall, perf, fx, fy, torque)

   !    deallocate(dh_dtheta, dh_dz, p_old, t_old)
   ! end subroutine solve_thd_equilibrium_loop


   subroutine integrate_mass_balance(scale, mesh, fe, fw, fn, fs, rho, eb)
      !! Balanco de massa do filme a partir dos fluxos conservativos por face
      !! (sem equacao de energia: modo isotermico).
      type(nondim_scale_t),   intent(in)    :: scale
      type(mesh_t),           intent(in)    :: mesh
      real(dp),               intent(in)    :: fe(:,:), fw(:,:), fn(:,:), fs(:,:), rho(:,:)
      type(energy_balance_t), intent(inout) :: eb

      integer(i4) :: i, j, ie, iw, k
      real(dp) :: f(4), q0, fr_ref, rho_mean, dzeta
      logical :: bnd(4), groove(4)

      q0 = scale%c_ref * scale%u_ref * scale%l_ref
      dzeta = scale%dzeta_ref
      eb = energy_balance_t()
      eb%evaluated = .true.
      eb%transport = 'conservative'
      fr_ref = zero
      rho_mean = sum(rho, mask=mesh%active) / real(max(count(mesh%active), 1), dp)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1) iw = mesh%ntheta
            f = [fe(i,j), -fw(i,j), fn(i,j), -fs(i,j)]
            bnd(1) = .not. mesh%active(ie,j)
            bnd(2) = .not. mesh%active(iw,j)
            bnd(3) = (j == mesh%nz)
            if (j < mesh%nz) bnd(3) = .not. mesh%active(i,j+1)
            bnd(4) = (j == 1)
            if (j > 1) bnd(4) = .not. mesh%active(i,j-1)
            groove = [bnd(1), bnd(2), bnd(3) .and. j < mesh%nz, bnd(4) .and. j > 1]
            eb%m_cell_residual_max = max(eb%m_cell_residual_max, abs(sum(f)))
            fr_ref = max(fr_ref, half * dzeta)
            do k = 1, 4
               if (.not. bnd(k)) cycle
               if (f(k) >= zero) then
                  if (groove(k)) then
                     eb%q_out_groove = eb%q_out_groove + f(k)
                  else
                     eb%q_out_axial = eb%q_out_axial + f(k)
                  end if
               else
                  if (groove(k)) then
                     eb%q_in_groove = eb%q_in_groove - f(k)
                  else
                     eb%q_in_axial = eb%q_in_axial - f(k)
                  end if
               end if
            end do
         end do
      end do
      eb%m_cell_residual_max = eb%m_cell_residual_max / max(fr_ref, tiny_real)
      eb%q_in_groove = eb%q_in_groove * q0;  eb%q_out_groove = eb%q_out_groove * q0
      eb%q_in_axial  = eb%q_in_axial * q0;   eb%q_out_axial  = eb%q_out_axial * q0
      eb%m_in_groove = eb%q_in_groove * rho_mean;  eb%m_out_groove = eb%q_out_groove * rho_mean
      eb%m_in_axial  = eb%q_in_axial * rho_mean;   eb%m_out_axial  = eb%q_out_axial * rho_mean
      eb%m_residual = eb%m_in_groove + eb%m_in_axial - eb%m_out_groove - eb%m_out_axial
      eb%m_residual_rel = eb%m_residual / max(eb%m_in_groove + eb%m_in_axial, tiny_real)
   end subroutine integrate_mass_balance


   subroutine reset_forced_supply_warning()
      warned_forced_infer = .false.
   end subroutine reset_forced_supply_warning

   subroutine mark_case_start()
      call system_clock(clk_case0, clk_case_rate)
      case_budget_hit = .false.
   end subroutine mark_case_start

   real(dp) function case_elapsed_s()
      integer(8) :: c
      if (clk_case0 < 0_8) then
         case_elapsed_s = zero
         return
      end if
      call system_clock(c)
      case_elapsed_s = real(c - clk_case0, dp) / real(max(clk_case_rate, 1_8), dp)
   end function case_elapsed_s

   logical function case_budget_exhausted(ctrl)
      !! Verdadeiro quando o orcamento de tempo de parede do caso (max_wall_time_s > 0) foi excedido. Uma vez excedido,
      !! permanece excedido ate o proximo mark_case_start (todas as tentativas restantes sao puladas).
      type(solver_control_t), intent(in) :: ctrl
      if (.not. case_budget_hit .and. ctrl%max_wall_time_s > zero) case_budget_hit = case_elapsed_s() > ctrl%max_wall_time_s
      case_budget_exhausted = case_budget_hit
   end function case_budget_exhausted

end module mod_solver
