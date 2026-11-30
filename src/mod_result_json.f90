module mod_result_json
   !! ========================================================================
   !! HydroBear - Saida canonica em JSON (SI) para integracao (P0.3 / P2.1)
   !!
   !!   <report_file>.result.json
   !!
   !! Regras:
   !!   * todas as grandezas em SI;
   !!   * grandezas indisponiveis, nao convergidas ou nao finitas sao escritas
   !!     como null (nunca zero, NaN ou Infinity);
   !!   * K/C so sao publicados quando o equilibrio convergiu E as 16 solucoes
   !!     perturbadas convergiram (dyn%valid);
   !!   * convencoes: ver mod_kc_canonical.
   !! ========================================================================
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_kinds,        only : dp, i4
   use mod_types,        only : bearing_geom_t, mesh_t, operating_cond_t, solver_control_t, &
                                performance_results_t, dynamic_coeffs_t
   use mod_traceability, only : traceability_t
   use mod_kc_canonical, only : kc_matrices_si, kc_load_frame, attitude_angle_deg, load_frame_displacements
   implicit none
   private

   character(len=*), parameter, public :: hydrobear_engine_version = '0.3.0-qual1'
   character(len=*), parameter, public :: hydrobear_result_schema  = 'hydrobear.result/1'

   integer, save :: iu_json = -1
   logical, save :: json_is_open = .false.
   logical, save :: first_case = .true.

   public :: result_json_open
   public :: result_json_case
   public :: result_json_close

contains

   function jnum(x) result(s)
      real(dp), intent(in) :: x
      character(len=:), allocatable :: s
      character(len=32) :: buf
      if (.not. ieee_is_finite(x)) then
         s = 'null'
      else
         write(buf,'(es24.16e3)') x
         s = trim(adjustl(buf))
      end if
   end function jnum


   function jnum_if(x, cond) result(s)
      real(dp), intent(in) :: x
      logical,  intent(in) :: cond
      character(len=:), allocatable :: s
      if (cond) then
         s = jnum(x)
      else
         s = 'null'
      end if
   end function jnum_if


   function jint(i) result(s)
      integer(i4), intent(in) :: i
      character(len=:), allocatable :: s
      character(len=16) :: buf
      write(buf,'(i0)') i
      s = trim(buf)
   end function jint


   function jbool(b) result(s)
      logical, intent(in) :: b
      character(len=:), allocatable :: s
      if (b) then
         s = 'true'
      else
         s = 'false'
      end if
   end function jbool


   function jstr(text) result(s)
      character(len=*), intent(in) :: text
      character(len=:), allocatable :: s
      integer :: i
      character(len=1) :: ch
      s = '"'
      do i = 1, len_trim(text)
         ch = text(i:i)
         select case (ch)
         case ('"');  s = s // '\"'
         case ('\');  s = s // '\\'
         case default
            if (iachar(ch) >= 32) s = s // ch
         end select
      end do
      s = s // '"'
   end function jstr


   function jmat(m, cond) result(s)
      real(dp), intent(in) :: m(2,2)
      logical,  intent(in) :: cond
      character(len=:), allocatable :: s
      if (.not. cond .or. .not. all(ieee_is_finite(m))) then
         s = 'null'
      else
         s = '[[' // jnum(m(1,1)) // ', ' // jnum(m(1,2)) // '], [' // jnum(m(2,1)) // ', ' // jnum(m(2,2)) // ']]'
      end if
   end function jmat


   subroutine result_json_open(filename, geom, mesh, ctrl)
      character(len=*),       intent(in) :: filename
      type(bearing_geom_t),   intent(in) :: geom
      type(mesh_t),           intent(in) :: mesh
      type(solver_control_t), intent(in) :: ctrl

      open(newunit=iu_json, file=trim(filename), status='replace', action='write')
      first_case = .true.
      json_is_open = .true.
      write(iu_json,'(a)') '{'
      write(iu_json,'(a)') '  "schema": ' // jstr(hydrobear_result_schema) // ','
      write(iu_json,'(a)') '  "engine": {"id": "hydrobear", "version": ' // jstr(hydrobear_engine_version) // '},'
      write(iu_json,'(a)') '  "units": "SI",'
      write(iu_json,'(a)') '  "conventions": {'
      write(iu_json,'(a)') '    "film_thickness": "h = c - x cos(theta) - y sin(theta)",'
      write(iu_json,'(a)') '    "force": "film force on journal; Fx = -int p cos(theta) dA, Fy = -int p sin(theta) dA",'
      write(iu_json,'(a)') '    "restoring": "dF = -K dq - C dqdot; K_ij = -dF_i/dq_j; C_ij = -dF_i/dqdot_j",'
      write(iu_json,'(a)') '    "solver_axes": "x, y; theta from +x towards +y; omega > 0 turns +x into +y",'
      write(iu_json,'(a)') '    "load": "load_film_n is the force the film must exert; external load on journal = -load_film_n",'
      write(iu_json,'(a)') '    "load_frame": "axis 2 = external load direction; axis 1 = axis 2 turned 90 deg in the sense of rotation; K_L = A K A^T",'
      write(iu_json,'(a)') '    "attitude_angle": "from external load direction to eccentricity vector, in the sense of rotation",'
      write(iu_json,'(a)') '    "linearization": "thermal field frozen; quasi-static cavitation (no h*dtheta/dt term)"'
      write(iu_json,'(a)') '  },'
      write(iu_json,'(a)') '  "model": {'
      write(iu_json,'(a)') '    "cavitation_model": ' // jstr(ctrl%cavitation_model) // ','
      write(iu_json,'(a)') '    "enforce_cavitation": ' // jbool(ctrl%enforce_cavitation) // ','
      write(iu_json,'(a)') '    "jfo_switch_model": ' // jstr(ctrl%jfo_switch_model) // ','
      write(iu_json,'(a)') '    "jfo_consistent_linearization": ' // jbool(ctrl%jfo_consistent_linearization) // ','
      write(iu_json,'(a)') '    "thermal_model": ' // jstr(ctrl%thermal_model) // ','
      write(iu_json,'(a)') '    "lubrication_model": ' // jint(ctrl%lubrication_model) // ','
      write(iu_json,'(a)') '    "include_thermal_expansion": ' // jbool(ctrl%include_thermal_expansion) // ','
      write(iu_json,'(a)') '    "include_turbulence": ' // jbool(ctrl%include_turbulence) // ','
      write(iu_json,'(a)') '    "mesh": {"ntheta": ' // jint(mesh%ntheta) // ', "nz": ' // jint(mesh%nz) // '},'
      write(iu_json,'(a)') '    "tolerances": {"reynolds": ' // jnum(ctrl%tol_reynolds) // ', "energy": ' // jnum(ctrl%tol_energy) // &
                           ', "outer_thd": ' // jnum(ctrl%tol_outer_thd) // ', "force_abs_n": ' // jnum(ctrl%force_abs_tol_N) // &
                           ', "force_rel": ' // jnum(ctrl%force_rel_tol) // '}'
      write(iu_json,'(a)') '  },'
      write(iu_json,'(a)') '  "geometry": {'
      write(iu_json,'(a)') '    "catalog_code": ' // jstr(geom%catalog_code) // ','
      write(iu_json,'(a)') '    "diameter_m": ' // jnum(geom%diameter) // ','
      write(iu_json,'(a)') '    "length_m": ' // jnum(geom%length) // ','
      write(iu_json,'(a)') '    "clearance_radial_cold_m": ' // jnum(geom%clearance_cold_rad) // ','
      write(iu_json,'(a)') '    "clearance_policy": ' // jstr(geom%clearance_policy) // ','
      write(iu_json,'(a)') '    "n_pads": ' // jint(geom%n_pads) // ','
      write(iu_json,'(a)') '    "pad_arc_deg": ' // jnum(geom%pad_arc_deg) // ','
      write(iu_json,'(a)') '    "pad_arc_discrete_deg": ' // jnum(mesh%pad_arc_discrete_deg) // ','
      write(iu_json,'(a)') '    "pad_arc_discretization_error_deg": ' // jnum(mesh%pad_arc_discrete_deg - geom%pad_arc_deg) // ','
      ! R8: chaves novas so aparecem fora do padrao (JSON das configuracoes historicas inalterado byte a byte)
      if (geom%pad_offset_deg /= 0.0_dp .or. ctrl%prescribed_position) then
         write(iu_json,'(a)') '    "pad_leading_edge_discrete_deg": ' // jnum(mesh%pad_leading_edge_deg) // ','
         write(iu_json,'(a)') '    "pad_offset_deg": ' // jnum(geom%pad_offset_deg) // ','
         write(iu_json,'(a)') '    "prescribed_position": ' // merge('true ', 'false', ctrl%prescribed_position)
      else
         write(iu_json,'(a)') '    "pad_leading_edge_discrete_deg": ' // jnum(mesh%pad_leading_edge_deg)
      end if
      write(iu_json,'(a)') '  },'
      write(iu_json,'(a)') '  "cases": ['
   end subroutine result_json_open


   subroutine result_json_case(icase, geom, op, perf, dyn, tr, fx, fy, converged, niter)
      integer(i4),                 intent(in) :: icase
      type(bearing_geom_t),        intent(in) :: geom
      type(operating_cond_t),      intent(in) :: op
      type(performance_results_t), intent(in) :: perf
      type(dynamic_coeffs_t),      intent(in) :: dyn
      type(traceability_t),        intent(in) :: tr
      real(dp),                    intent(in) :: fx, fy
      logical,                     intent(in) :: converged
      integer(i4),                 intent(in) :: niter

      real(dp) :: k(2,2), c(2,2), k_l(2,2), c_l(2,2), s1, s2, beta, fr, res, c_eff
      logical  :: frame_ok, kc_ok, disp_ok
      character(len=:), allocatable :: status

      if (.not. json_is_open) return
      if (.not. first_case) write(iu_json,'(a)') '    ,'
      first_case = .false.

      fr  = sqrt(op%load_x**2 + op%load_y**2)
      res = sqrt((fx - op%load_x)**2 + (fy - op%load_y)**2)
      c_eff = geom%clearance_rad
      call kc_matrices_si(dyn, k, c)
      call kc_load_frame(dyn, op%load_x, op%load_y, op%omega, k_l, c_l, frame_ok)
      call load_frame_displacements(op%load_x, op%load_y, op%omega, perf%ecc_x, perf%ecc_y, s1, s2, disp_ok)
      beta = attitude_angle_deg(op%load_x, op%load_y, op%omega, perf%ecc_x, perf%ecc_y)
      kc_ok = converged .and. dyn%evaluated .and. dyn%valid

      if (.not. converged) then
         status = 'EQUILIBRIUM_NOT_CONVERGED'
      else if (.not. dyn%evaluated) then
         status = 'KC_NOT_EVALUATED'
      else if (.not. dyn%valid) then
         status = 'KC_INVALID'
      else
         status = 'OK'
      end if

      write(iu_json,'(a)') '    {'
      write(iu_json,'(a)') '      "case": ' // jint(icase) // ','
      write(iu_json,'(a)') '      "status": ' // jstr(status) // ','
      write(iu_json,'(a)') '      "speed_rpm": ' // jnum(op%speed_rpm) // ','
      write(iu_json,'(a)') '      "omega_rad_s": ' // jnum(op%omega) // ','
      write(iu_json,'(a)') '      "load_film_n": [' // jnum(op%load_x) // ', ' // jnum(op%load_y) // '],'
      write(iu_json,'(a)') '      "load_magnitude_n": ' // jnum(fr) // ','
      write(iu_json,'(a)') '      "clearance_radial_effective_m": ' // jnum(c_eff) // ','
      write(iu_json,'(a)') '      "equilibrium": {'
      write(iu_json,'(a)') '        "converged": ' // jbool(converged) // ','
      write(iu_json,'(a)') '        "iterations": ' // jint(niter) // ','
      write(iu_json,'(a)') '        "force_residual_n": ' // jnum(res) // ','
      write(iu_json,'(a)') '        "force_residual_rel": ' // jnum_if(res / max(fr, tiny(1.0_dp)), fr > 0.0_dp) // ','
      write(iu_json,'(a)') '        "inner_tolerance_decades_added": ' // jint(perf%eq_inner_levels) // ','
      write(iu_json,'(a)') '        "reynolds_tolerance_used": ' // jnum(perf%eq_inner_tol_used) // ','
      write(iu_json,'(a)') '        "inner_force_error_n": ' // jnum(perf%eq_inner_force_noise) // ','
      write(iu_json,'(a)') '        "wall_time_budget_exhausted": ' // jbool(perf%case_budget_exhausted) // ','
      write(iu_json,'(a)') '        "case_wall_s": ' // jnum_if(perf%case_wall_s, perf%case_wall_s >= 0.0_dp) // ','
      write(iu_json,'(a)') '        "film_force_n": ' // '[' // jnum_if(fx, converged) // ', ' // jnum_if(fy, converged) // '],'
      write(iu_json,'(a)') '        "position_m": ' // '[' // jnum_if(perf%ecc_x, converged) // ', ' // jnum_if(perf%ecc_y, converged) // '],'
      write(iu_json,'(a)') '        "eccentricity_ratio": ' // jnum_if(tr%epsilon, converged) // ','
      write(iu_json,'(a)') '        "attitude_angle_deg": ' // jnum_if(beta, converged .and. disp_ok) // ','
      write(iu_json,'(a)') '        "displacement_load_frame_m": ' // '[' // jnum_if(s1, converged .and. disp_ok) // ', ' // &
                           jnum_if(s2, converged .and. disp_ok) // '],'
      write(iu_json,'(a)') '        "h_min_m": ' // jnum_if(perf%hmin, converged) // ','
      write(iu_json,'(a)') '        "p_max_abs_pa": ' // jnum_if(perf%pmax, converged) // ','
      write(iu_json,'(a)') '        "last_iterate_position_m": [' // jnum(perf%ecc_x) // ', ' // jnum(perf%ecc_y) // ']'
      write(iu_json,'(a)') '      },'
      write(iu_json,'(a)') '      "film": {'
      write(iu_json,'(a)') '        "t_eff_visc_c": ' // jnum_if(tr%Teff_C, converged) // ','
      write(iu_json,'(a)') '        "t_mean_film_c": ' // jnum_if(perf%tmean_film - 273.15_dp, converged) // ','
      write(iu_json,'(a)') '        "t_max_film_c": ' // jnum_if(perf%tmax_film - 273.15_dp, converged) // ','
      write(iu_json,'(a)') '        "t_inlet_eff_c": ' // jnum_if(perf%t_in_eff - 273.15_dp, converged .and. perf%t_in_eff > 0.0_dp) // ','
      write(iu_json,'(a)') '        "t_sump_c": ' // jnum_if(perf%t_base - 273.15_dp, converged .and. perf%t_base > 0.0_dp) // ','
      write(iu_json,'(a)') '        "viscosity_eff_pa_s": ' // jnum_if(tr%mu_Pa_s, converged) // ','
      write(iu_json,'(a)') '        "density_eff_kg_m3": ' // jnum_if(tr%rho_kg_m3, converged) // ','
      write(iu_json,'(a)') '        "sommerfeld_din": ' // jnum_if(tr%Sommerfeld, converged) // ','
      write(iu_json,'(a)') '        "specific_load_pa": ' // jnum(tr%pqr_MPa * 1.0e6_dp) // ','
      write(iu_json,'(a)') '        "power_loss_w": ' // jnum_if(perf%power_loss, converged) // ','
      write(iu_json,'(a)') '        "heat_removed_w": ' // jnum_if(tr%Q_removed_W, converged) // ','
      write(iu_json,'(a)') '        "energy_balance_residual_w": ' // jnum_if(tr%energy_balance_residual_W, converged) // ','
      write(iu_json,'(a)') '        "flow_lateral_m3_s": ' // jnum_if(perf%flow_lateral, converged) // ','
      write(iu_json,'(a)') '        "flow_inlet_m3_s": ' // jnum_if(perf%flow_inlet, converged) // ','
      write(iu_json,'(a)') '        "thermal_iterations": ' // jint(perf%n_thermal_iters) // ','
      write(iu_json,'(a)') '        "thd_convergence": {'
      write(iu_json,'(a)') '          "evaluated": ' // jbool(perf%thd_evaluated) // ','
      write(iu_json,'(a)') '          "converged": ' // jbool(perf%thd_converged) // ','
      write(iu_json,'(a)') '          "d_pressure_rel": ' // jnum_if(perf%thd_dp_rel, perf%thd_evaluated .and. perf%thd_dp_rel < huge(1.0_dp)) // ','
      write(iu_json,'(a)') '          "d_temperature_rel": ' // jnum_if(perf%thd_dt_rel, perf%thd_evaluated .and. perf%thd_dt_rel < huge(1.0_dp)) // ','
      write(iu_json,'(a)') '          "d_force_rel": ' // jnum_if(perf%thd_df_rel, perf%thd_evaluated .and. perf%thd_df_rel < huge(1.0_dp)) // ','
      write(iu_json,'(a)') '          "d_inlet_mixing_rel": ' // jnum_if(perf%thd_dmix_rel, perf%thd_evaluated .and. perf%thd_dmix_rel >= 0.0_dp) // ','
      write(iu_json,'(a)') '          "energy_residual_rel": ' // jnum_if(perf%thd_r_energy, perf%thd_balance_checked) // ','
      write(iu_json,'(a)') '          "mass_cell_residual": ' // jnum_if(perf%thd_r_mass, perf%thd_mass_checked) // ','
      write(iu_json,'(a)') '          "stop_reason": "' // trim(perf%thd_stop_reason) // '",'
      write(iu_json,'(a)') '          "loop_wall_s": ' // jnum_if(perf%thd_wall_s, perf%thd_wall_s >= 0.0_dp)
      write(iu_json,'(a)') '        },'
      write(iu_json,'(a)') '        "thermal_network": {'
      write(iu_json,'(a)') '          "model": ' // jstr(merge('consistent', 'legacy    ', perf%net_consistent)) // ','
      write(iu_json,'(a)') '          "t_sump_c": ' // jnum_if(perf%net_t_sump - 273.15_dp, perf%net_consistent .and. perf%net_t_sump > 0.0_dp) // ','
      ! rodada 6 / P1.1: no do banho separado (ausente quando bucha+carcaca+banho estao fundidos)
      write(iu_json,'(a)') '          "t_bath_c": ' // jnum_if(perf%net_t_bath - 273.15_dp, perf%net_consistent .and. perf%net_t_bath > 0.0_dp) // ','
      write(iu_json,'(a)') '          "q_to_bath_w": ' // jnum_if(perf%net_q_to_bath, perf%net_consistent .and. perf%net_t_bath > 0.0_dp) // ','
      write(iu_json,'(a)') '          "bath_residual_w": ' // jnum_if(perf%net_bath_residual, perf%net_consistent .and. perf%net_t_bath > 0.0_dp) // ','
      write(iu_json,'(a)') '          "t_journal_c": ' // jnum_if(perf%net_t_journal - 273.15_dp, perf%net_consistent .and. perf%net_t_journal > 0.0_dp) // ','
      write(iu_json,'(a)') '          "t_feed_c": ' // jnum_if(perf%net_t_feed - 273.15_dp, perf%net_consistent .and. perf%net_t_feed > 0.0_dp) // ','
      write(iu_json,'(a)') '          "p_source_w": ' // jnum_if(perf%net_p_source, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_wall_to_sump_w": ' // jnum_if(perf%net_q_wall, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_groove_conduction_w": ' // jnum_if(perf%net_q_cond_groove, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "h_net_oil_to_sump_w": ' // jnum_if(perf%net_h_net, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_film_to_journal_w": ' // jnum_if(perf%net_q_journal, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_journal_to_ambient_w": ' // jnum_if(perf%net_q_shaft_out, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "ring_loss_w": ' // jnum_if(perf%net_ring_loss, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_into_sump_w": ' // jnum_if(perf%net_q_into_sump, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_sump_convection_w": ' // jnum_if(perf%net_q_conv, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "q_sump_radiation_w": ' // jnum_if(perf%net_q_rad, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "h_air_w_m2k": ' // jnum_if(perf%net_h_air, perf%net_consistent .and. perf%net_h_air >= 0.0_dp) // ','
      write(iu_json,'(a)') '          "ra_air": ' // jnum_if(perf%net_ra_air, perf%net_consistent .and. perf%net_ra_air >= 0.0_dp) // ','
      write(iu_json,'(a)') '          "nu_air": ' // jnum_if(perf%net_nu_air, perf%net_consistent .and. perf%net_nu_air >= 0.0_dp) // ','
      write(iu_json,'(a)') '          "sump_correlation_in_range": ' // jbool(perf%net_sump_ok) // ','
      write(iu_json,'(a)') '          "continuity_defect_w": ' // jnum_if(perf%net_e_continuity, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "film_residual_w": ' // jnum_if(perf%net_film_residual, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "sump_residual_w": ' // jnum_if(perf%net_sump_residual, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "journal_residual_w": ' // jnum_if(perf%net_journal_residual, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "global_residual_w": ' // jnum_if(perf%net_global_residual, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "d_sump_rel": ' // jnum_if(perf%net_dsump_rel, perf%net_consistent .and. perf%net_dsump_rel >= 0.0_dp &
                                                     .and. perf%net_dsump_rel < huge(1.0_dp)) // ','
      write(iu_json,'(a)') '          "feed_inlet_m3_s": ' // jnum_if(perf%net_q_inlet, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "feed_carryover_m3_s": ' // jnum_if(perf%net_q_carry, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "feed_fresh_demand_m3_s": ' // jnum_if(perf%net_feed_demand, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "feed_available_m3_s": ' // jnum_if(perf%net_feed_available, perf%net_consistent .and. perf%net_feed_available > 0.0_dp) // ','
      write(iu_json,'(a)') '          "feed_spill_m3_s": ' // jnum_if(perf%net_q_spill, perf%net_consistent) // ','
      write(iu_json,'(a)') '          "feed_starved": ' // jbool(perf%net_feed_starved)
      write(iu_json,'(a)') '        }'
      write(iu_json,'(a)') '      },'
      write(iu_json,'(a)') '      "balance": {'
      write(iu_json,'(a)') '        "evaluated": ' // jbool(perf%eb%evaluated) // ','
      write(iu_json,'(a)') '        "transport": ' // jstr(perf%eb%transport) // ','
      write(iu_json,'(a)') '        "energy_w": {'
      write(iu_json,'(a)') '          "friction_power_reported": ' // jnum_if(perf%power_loss, converged) // ','
      write(iu_json,'(a)') '          "friction_power_legacy_formula": ' // jnum_if(perf%power_loss_legacy, converged) // ','
      write(iu_json,'(a)') '          "shaft_power_consistent": ' // jnum_if(perf%eb%p_shaft, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "flow_work_out": ' // jnum_if(perf%eb%p_flow_work, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "source_couette": ' // jnum_if(perf%eb%p_couette, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "source_poiseuille": ' // jnum_if(perf%eb%p_poiseuille, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "source_total": ' // jnum_if(perf%eb%p_source, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "enthalpy_out_axial": ' // jnum_if(perf%eb%h_out_axial, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "enthalpy_in_axial": ' // jnum_if(perf%eb%h_in_axial, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "enthalpy_out_groove": ' // jnum_if(perf%eb%h_out_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "enthalpy_in_groove": ' // jnum_if(perf%eb%h_in_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "wall_heat": ' // jnum_if(perf%eb%q_wall, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "groove_conduction": ' // jnum_if(perf%eb%q_cond_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "continuity_defect": ' // jnum_if(perf%eb%e_continuity, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "residual": ' // jnum_if(perf%eb%residual, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "residual_over_source": ' // jnum_if(perf%eb%residual_rel, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "legacy_exported_residual": ' // jnum_if(tr%energy_balance_residual_W, converged) // ','
      write(iu_json,'(a)') '          "housing_conductance_w_per_k": ' // jnum_if(perf%qs_model, converged) // ','
      write(iu_json,'(a)') '          "housing_heat_to_ambient": ' // &
                           jnum_if(perf%qs_model * (perf%t_base - op%t_amb), converged .and. perf%t_base > 0.0_dp) // ','
      ! P0.4 (rodada 3): volume de controle do mancal completo (modelo autolubrificado).
      !   potencia de eixo = calor carcaca->ambiente + conducao eixo->ambiente + residuo
      ! As transferencias internas (filme->oleo->carter, filme->paredes) nao aparecem: cancelam-se.
      write(iu_json,'(a)') '          "complete_bearing_evaluated": ' // merge('true ', 'false', converged .and. perf%sump_closure_used) // ','
      write(iu_json,'(a)') '          "complete_bearing_power_in": ' // jnum_if(perf%eb%p_shaft, converged .and. perf%sump_closure_used) // ','
      write(iu_json,'(a)') '          "complete_bearing_sump_power_used": ' // jnum_if(perf%p_sump_in, converged .and. perf%sump_closure_used) // ','
      write(iu_json,'(a)') '          "complete_bearing_shaft_to_ambient": ' // jnum_if(perf%q_shaft_amb, converged .and. perf%sump_closure_used) // ','
      write(iu_json,'(a)') '          "complete_bearing_residual": ' // jnum_if(perf%eb%p_shaft - perf%qs_model * (perf%t_base - op%t_amb) &
                           - perf%q_shaft_amb, converged .and. perf%sump_closure_used) // ','
      write(iu_json,'(a)') '          "sump_temperature_c": ' // jnum_if(perf%t_base - 273.15_dp, converged .and. perf%t_base > 0.0_dp) // ','
      write(iu_json,'(a)') '          "sump_temperature_clamped": ' // merge('true ', 'false', converged .and. perf%sump_closure_used .and. &
                           abs(perf%t_base - perf%t_base_unclamped) > 1.0e-9_dp)
      write(iu_json,'(a)') '        },'
      write(iu_json,'(a)') '        "mass": {'
      write(iu_json,'(a)') '          "in_groove_kg_s": ' // jnum_if(perf%eb%m_in_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "out_groove_kg_s": ' // jnum_if(perf%eb%m_out_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "in_axial_kg_s": ' // jnum_if(perf%eb%m_in_axial, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "out_axial_kg_s": ' // jnum_if(perf%eb%m_out_axial, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "residual_kg_s": ' // jnum_if(perf%eb%m_residual, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "residual_over_inflow": ' // jnum_if(perf%eb%m_residual_rel, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "max_cell_residual_over_couette_flux": ' // jnum_if(perf%eb%m_cell_residual_max, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "in_groove_m3_s": ' // jnum_if(perf%eb%q_in_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "out_groove_m3_s": ' // jnum_if(perf%eb%q_out_groove, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "in_axial_m3_s": ' // jnum_if(perf%eb%q_in_axial, perf%eb%evaluated) // ','
      write(iu_json,'(a)') '          "out_axial_m3_s": ' // jnum_if(perf%eb%q_out_axial, perf%eb%evaluated)
      write(iu_json,'(a)') '        },'
      write(iu_json,'(a)') '        "t_in_mix_c": ' // jnum_if(perf%eb%t_in_mix - 273.15_dp, perf%eb%evaluated .and. perf%eb%t_in_mix > 0.0_dp) // ','
      write(iu_json,'(a)') '        "t_out_mix_c": ' // jnum_if(perf%eb%t_out_mix - 273.15_dp, perf%eb%evaluated .and. perf%eb%t_out_mix > 0.0_dp)
      write(iu_json,'(a)') '      },'
      write(iu_json,'(a)') '      "kc": {'
      write(iu_json,'(a)') '        "evaluated": ' // jbool(dyn%evaluated) // ','
      write(iu_json,'(a)') '        "valid": ' // jbool(kc_ok) // ','
      write(iu_json,'(a)') '        "message": ' // jstr(dyn%message) // ','
      write(iu_json,'(a)') '        "k_n_per_m": ' // jmat(k, kc_ok) // ','
      write(iu_json,'(a)') '        "c_ns_per_m": ' // jmat(c, kc_ok) // ','
      write(iu_json,'(a)') '        "k_load_frame_n_per_m": ' // jmat(k_l, kc_ok .and. frame_ok) // ','
      write(iu_json,'(a)') '        "c_load_frame_ns_per_m": ' // jmat(c_l, kc_ok .and. frame_ok) // ','
      write(iu_json,'(a)') '        "column_valid": {"k_x": ' // jbool(dyn%k_col_valid(1)) // ', "k_y": ' // jbool(dyn%k_col_valid(2)) // &
                           ', "c_x": ' // jbool(dyn%c_col_valid(1)) // ', "c_y": ' // jbool(dyn%c_col_valid(2)) // '},'
      write(iu_json,'(a)') '        "diagnostics": {'
      write(iu_json,'(a)') '          "perturbed_solves": ' // jint(dyn%n_pert_solves) // ','
      write(iu_json,'(a)') '          "perturbed_failed": ' // jint(dyn%n_pert_failed) // ','
      write(iu_json,'(a)') '          "max_iterations": ' // jint(dyn%max_pert_iters) // ','
      write(iu_json,'(a)') '          "max_update_residual": ' // jnum_if(dyn%max_pert_residual, dyn%evaluated .and. dyn%max_pert_residual < huge(1.0_dp)) // ','
      write(iu_json,'(a)') '          "min_perturbed_film_m": ' // jnum_if(dyn%min_pert_film, dyn%evaluated) // ','
      write(iu_json,'(a)') '          "fd_step_m": ' // jnum_if(dyn%fd_dx, dyn%evaluated) // ','
      write(iu_json,'(a)') '          "fd_step_over_clearance": ' // jnum_if(dyn%fd_dx / max(c_eff, tiny(1.0_dp)), dyn%evaluated) // ','
      write(iu_json,'(a)') '          "fd_velocity_step_m_s": ' // jnum_if(dyn%fd_dv, dyn%evaluated) // ','
      write(iu_json,'(a)') '          "fd_velocity_step_over_omega_c": ' // &
                           jnum_if(dyn%fd_dv / max(abs(op%omega) * c_eff, tiny(1.0_dp)), dyn%evaluated) // ','
      write(iu_json,'(a)') '          "richardson_gap_k": ' // jnum_if(dyn%richardson_gap_k, kc_ok) // ','
      write(iu_json,'(a)') '          "richardson_gap_c": ' // jnum_if(dyn%richardson_gap_c, kc_ok) // ','
      write(iu_json,'(a)') '          "eps_smooth_equilibrium": ' // jnum_if(dyn%eps_smooth_eq, dyn%evaluated) // ','
      write(iu_json,'(a)') '          "eps_smooth_stiffness": ' // jnum_if(dyn%eps_smooth_k, dyn%evaluated) // ','
      write(iu_json,'(a)') '          "eps_smooth_damping": ' // jnum_if(dyn%eps_smooth_c, dyn%evaluated) // ','
      write(iu_json,'(a)') '          "thermal_frozen": ' // jbool(dyn%thermal_frozen)
      write(iu_json,'(a)') '        }'
      write(iu_json,'(a)') '      }'
      write(iu_json,'(a)') '    }'
   end subroutine result_json_case


   subroutine result_json_close()
      if (.not. json_is_open) return
      write(iu_json,'(a)') '  ]'
      write(iu_json,'(a)') '}'
      close(iu_json)
      json_is_open = .false.
   end subroutine result_json_close

end module mod_result_json
