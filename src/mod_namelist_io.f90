module mod_namelist_io
   use mod_kinds,     only : dp, i4, stderr
   use mod_constants, only : twopi, zero
   use, intrinsic :: iso_fortran_env, only : input_unit
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                             max_operating_cases
   use mod_catalog,   only : apply_catalog_geometry, normalize_catalog_code
   use mod_clearance_din, only : apply_din_clearance_policy
   use mod_validation, only : validation_reset, validation_fail, validation_finish, check_positive, &
                              check_finite, check_range, is_provided, not_provided, max_ntheta, max_nz
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   implicit none
   private

   public :: read_case_namelist
   public :: read_case_stdin

contains

   subroutine read_case_namelist(filename, geom, mesh, op, oil, solid, ctrl, report_filename)
      character(len=*),       intent(in)    :: filename
      type(bearing_geom_t),   intent(inout) :: geom
      type(mesh_t),           intent(inout) :: mesh
      type(operating_cond_t), intent(inout) :: op
      type(oil_prop_t),       intent(inout) :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(inout) :: ctrl
      character(len=*),       intent(out)   :: report_filename

      integer :: iu, ios
      character(len=512) :: first_line

      open(newunit=iu, file=trim(filename), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         write(stderr,'(a)') 'ERROR: unable to open input file: '//trim(filename)
         error stop 1
      end if

      call next_meaningful_line(iu, first_line, ios)
      close(iu)
      if (ios /= 0) then
         write(stderr,'(a)') 'ERROR: input file has no readable data: '//trim(filename)
         error stop 1
      end if

      if (first_line(1:1) == '&') then
         call read_namelist_file(filename, geom, mesh, op, oil, solid, ctrl, report_filename)
      else
         call read_positional_file(filename, geom, mesh, op, oil, solid, ctrl, report_filename)
      end if
   end subroutine read_case_namelist


   subroutine read_case_stdin(geom, mesh, op, oil, solid, ctrl, report_filename)
      type(bearing_geom_t),   intent(inout) :: geom
      type(mesh_t),           intent(inout) :: mesh
      type(operating_cond_t), intent(inout) :: op
      type(oil_prop_t),       intent(inout) :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(inout) :: ctrl
      character(len=*),       intent(out)   :: report_filename

      integer :: iu_in, iu_tmp, ios
      character(len=512) :: line, first_line, shifted
      character(len=256) :: tmpfile
      logical :: have_first

      tmpfile = '.hydroweg_stdin_input.tmp'
      iu_in = input_unit
      open(newunit=iu_tmp, file=trim(tmpfile), status='replace', action='write', iostat=ios)
      if (ios /= 0) then
         write(stderr,'(a)') 'ERROR: unable to create temporary stdin capture file.'
         error stop 1
      end if

      have_first = .false.
      do
         read(iu_in,'(A)',iostat=ios) line
         if (ios /= 0) exit
         write(iu_tmp,'(a)') trim(line)
         if (.not. have_first) then
            shifted = adjustl(line)
            if (len_trim(shifted) > 0) then
               if (shifted(1:1) /= '!') then
                  first_line = shifted
                  have_first = .true.
               end if
            end if
         end if
      end do
      close(iu_tmp)

      if (.not. have_first) then
         write(stderr,'(a)') 'ERROR: stdin has no readable data for -std mode.'
         open(newunit=iu_tmp, file=trim(tmpfile), status='old', iostat=ios)
         if (ios == 0) close(iu_tmp, status='delete')
         error stop 1
      end if

      if (first_line(1:1) == '&') then
         call read_namelist_file(trim(tmpfile), geom, mesh, op, oil, solid, ctrl, report_filename)
      else
         call read_positional_file(trim(tmpfile), geom, mesh, op, oil, solid, ctrl, report_filename)
      end if

      ctrl%sor_log_screen = .false.
      ctrl%verbose        = .false.

      open(newunit=iu_tmp, file=trim(tmpfile), status='old', iostat=ios)
      if (ios == 0) close(iu_tmp, status='delete')
   end subroutine read_case_stdin

   subroutine read_namelist_file(filename, geom, mesh, op, oil, solid, ctrl, report_filename)
      character(len=*),       intent(in)    :: filename
      type(bearing_geom_t),   intent(inout) :: geom
      type(mesh_t),           intent(inout) :: mesh
      type(operating_cond_t), intent(inout) :: op
      type(oil_prop_t),       intent(inout) :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(inout) :: ctrl
      character(len=*),       intent(out)   :: report_filename

      integer :: iu, ios, k
      character(len=64) :: catalog_code
      real(dp) :: diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, din_ref_speed_rpm
      logical  :: use_din_clearance
      character(len=32) :: clearance_policy
      integer(i4) :: n_pads, ntheta, nz
      real(dp) :: speed_rpm, load_x, load_y, p_inlet, p_outlet, t_inlet_c, t_amb_c
      real(dp) :: ex_um, ey_um, misalign_x, misalign_y
      real(dp) :: mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, rho_min
      real(dp) :: shell_thickness_mm, shell_conductivity, h_ext, wall_relax
      logical  :: use_external_convection, solid_verbose
      ! Gate I1: electrically-insulated spherical seating
      logical  :: bearing_insulated
      real(dp) :: insulated_heat_transfer_factor
      logical  :: use_catalog_heat_area
      integer(i4) :: max_iter_reynolds, max_iter_energy, max_outer_thd, sor_log_every
      integer(i4) :: lubrication_model
      real(dp) :: tol_reynolds, tol_energy, tol_outer_thd, omega_sor, p_cav
      real(dp) :: relax_pressure, relax_temperature, teff_limit_c
      logical  :: sor_log_screen, verbose, enforce_cavitation
      character(len=32) :: cavitation_model
      character(len=32) :: thermal_model
      real(dp) :: isothermal_temp_c
      logical  :: include_shaft_conduction, include_thermal_expansion
      logical  :: infer_forced_supply
      real(dp) :: gamma_forced_makeup
      logical  :: auto_convergence_recovery
      logical  :: auto_retry_load_sign
      logical  :: auto_retry_initial_quadrants
      real(dp) :: lambda_max
      ! ---- Gate R1: robust equilibrium controls ----
      real(dp) :: force_abs_tol_N, force_rel_tol, force_scale_floor_N
      real(dp) :: low_load_threshold_N, eps_small_equilibrium
      real(dp) :: max_delta_eps, ecc_max_fraction
      integer(i4) :: max_broyden_resets, n_load_steps
      logical  :: use_load_continuation
      ! ---- Optional turbulence (defaults preserve laminar baseline) ----
      logical  :: include_turbulence
      character(len=32) :: turbulence_model
      real(dp) :: re_turb_transition, re_turb_full, ktheta_max, kz_max
      logical  :: turbulence_smooth_transition
      ! ---- Qs speed-dependent model ----
      character(len=32) :: thermal_qs_model
      real(dp) :: qs_constant, qs_v_ref, qs_f_min, qs_m_speed, qs_k_area
      real(dp) :: qs_shell_factor_emnlb, qs_shell_factor_efnlb
      real(dp) :: qs_size_factor_09, qs_size_factor_09s, qs_size_factor_11
      real(dp) :: qs_size_factor_14, qs_size_factor_18, qs_size_factor_22, qs_size_factor_28
      real(dp) :: thermal_nat_C, thermal_nat_n, thermal_nat_k
      real(dp) :: thermal_nat_h_min, thermal_nat_h_max
      real(dp) :: thermal_nat_qs_ratio_min, thermal_nat_qs_ratio_max
      character(len=32) :: thermal_nat_tref_mode, thermal_nat_props_mode
      character(len=32)  :: oil_name
      character(len=256) :: report_file
      integer(i4) :: n_cases
      real(dp) :: speed_rpm_vec(max_operating_cases)
      real(dp) :: load_x_vec(max_operating_cases)
      real(dp) :: load_y_vec(max_operating_cases)
      real(dp) :: supply_flow, ecc_dot_x, ecc_dot_y
      ! ---- SBCalc-style additions (defaults preserve old inputs) ----
      real(dp) :: design_speed_rpm
      character(len=16) :: oil_selection
      integer(i4) :: iso_vg
      real(dp) :: eta0_mpas, t0_c, eta1_mpas, t1_c
      real(dp) :: nu40_cst, nu100_cst
      character(len=32) :: report_format

      character(len=32) :: jfo_switch_model
      logical  :: jfo_consistent_linearization, use_persistent_warm_start, write_result_json
      logical  :: include_piezoviscosity
      character(len=24) :: thermal_transport
      real(dp) :: tol_mass_residual, fd_step_fraction, tol_energy_balance
      logical  :: adaptive_inner_tolerance
      integer(i4) :: eq_final_probe
      logical  :: thd_trace
      logical  :: thd_seed_inlet_mixing
      real(dp) :: jfo_bulk_modulus
      integer(i4) :: field_dump_every
      character(len=16) :: diag_freeze
      character(len=256) :: diag_state_file
      real(dp) :: diag_t_init_c
      integer(i4) :: thd_stagnation_window
      real(dp) :: max_wall_time_s
      real(dp) :: epsilon_smooth_eq, epsilon_smooth_dyn
      ! ---- Rodada 8: posicao angular do padrao de sulcos e posicao prescrita ----
      real(dp) :: pad_offset_deg
      logical  :: prescribed_position
      ! ---- Rodada 5: rede termica ----
      character(len=16) :: network_model, shaft_thermal_mode, housing_ambient_model
      character(len=24) :: housing_geometry
      real(dp) :: h_journal, t_shaft_prescribed_c, r_shaft_axial, carryover_fraction, ring_flow, ring_loss_w
      real(dp) :: housing_area_m2, housing_char_length_m, housing_emissivity, p_ambient_pa, r_bush_sump, g_bath_housing
      namelist /THERMAL_NETWORK/ network_model, shaft_thermal_mode, h_journal, t_shaft_prescribed_c, r_shaft_axial, &
                                 carryover_fraction, ring_flow, ring_loss_w, housing_ambient_model, housing_geometry, &
                                 housing_area_m2, housing_char_length_m, housing_emissivity, p_ambient_pa, r_bush_sump, &
                                 g_bath_housing
      namelist /QUALIFICATION/ jfo_switch_model, jfo_consistent_linearization, epsilon_smooth_eq, &
                               epsilon_smooth_dyn, use_persistent_warm_start, write_result_json, &
                               include_piezoviscosity, thermal_transport, tol_mass_residual, tol_energy_balance, &
                               fd_step_fraction, adaptive_inner_tolerance, &
                               eq_final_probe, thd_trace, thd_seed_inlet_mixing, jfo_bulk_modulus, &
                               field_dump_every, diag_freeze, diag_state_file, diag_t_init_c, &
                               thd_stagnation_window, max_wall_time_s, prescribed_position
      namelist /BEARING/ catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, ex_um, ey_um, misalign_x, misalign_y, &
                         use_din_clearance, clearance_policy, din_ref_speed_rpm, pad_offset_deg
      namelist /MESH_INPUT/ ntheta, nz
      namelist /OPERATING/ n_cases, speed_rpm, load_x, load_y, speed_rpm_vec, load_x_vec, load_y_vec, &
                           p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y, &
                           design_speed_rpm
      namelist /OIL_INPUT/ oil_name, mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, rho_min, &
                           oil_selection, iso_vg, eta0_mpas, t0_c, eta1_mpas, t1_c, nu40_cst, nu100_cst
       namelist /SOLID_THERMAL/ shell_thickness_mm, shell_conductivity, h_ext, wall_relax, use_external_convection, solid_verbose, &
                                 bearing_insulated, insulated_heat_transfer_factor, &
                                 use_catalog_heat_area
       namelist /SOLVER/ max_iter_reynolds, max_iter_energy, max_outer_thd, tol_reynolds, tol_energy, tol_outer_thd, omega_sor, &
                         sor_log_every, sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, lubrication_model, &
                         relax_pressure, relax_temperature, teff_limit_c, thermal_model, isothermal_temp_c, &
                         include_shaft_conduction, include_thermal_expansion, &
                         infer_forced_supply, gamma_forced_makeup, auto_convergence_recovery, auto_retry_load_sign, &
                         auto_retry_initial_quadrants, lambda_max, &
                         force_abs_tol_N, force_rel_tol, force_scale_floor_N, &
                         low_load_threshold_N, eps_small_equilibrium, &
                         max_delta_eps, ecc_max_fraction, max_broyden_resets, &
                         use_load_continuation, n_load_steps, &
                         include_turbulence, turbulence_model, re_turb_transition, re_turb_full, &
                         ktheta_max, kz_max, turbulence_smooth_transition, &
                          thermal_qs_model, qs_constant, qs_v_ref, qs_f_min, qs_m_speed, qs_k_area, &
                          qs_shell_factor_emnlb, qs_shell_factor_efnlb, &
                          qs_size_factor_09, qs_size_factor_09s, qs_size_factor_11, &
                          qs_size_factor_14, qs_size_factor_18, qs_size_factor_22, qs_size_factor_28, &
                          thermal_nat_C, thermal_nat_n, thermal_nat_k, &
                          thermal_nat_h_min, thermal_nat_h_max, &
                          thermal_nat_qs_ratio_min, thermal_nat_qs_ratio_max, &
                          thermal_nat_tref_mode, thermal_nat_props_mode
      namelist /OUTPUT/ report_file, report_format

      call seed_from_types(geom, mesh, op, oil, solid, ctrl, catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, &
                           use_din_clearance, clearance_policy, din_ref_speed_rpm, &
                           ex_um, ey_um, misalign_x, misalign_y, ntheta, nz, speed_rpm, load_x, load_y, p_inlet, p_outlet, &
                           t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y, oil_name, mu_ref, rho_ref, cp_ref, k_ref, &
                           t_ref_c, beta_mu, beta_rho, mu_min, rho_min, shell_thickness_mm, shell_conductivity, h_ext, &
                           wall_relax, use_external_convection, solid_verbose, max_iter_reynolds, max_iter_energy, &
                           max_outer_thd, tol_reynolds, tol_energy, tol_outer_thd, omega_sor, sor_log_every, &
                           sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, lubrication_model, relax_pressure, &
                           relax_temperature, teff_limit_c, include_shaft_conduction, include_thermal_expansion, report_file, n_cases, &
                           speed_rpm_vec, load_x_vec, load_y_vec)

      cavitation_model = '__auto__'
      thermal_model = 'thd'
      isothermal_temp_c = -999.0_dp

      ! Seed forced-supply closure controls (not in seed_from_types arg list)
      infer_forced_supply = ctrl%infer_forced_supply
      gamma_forced_makeup = ctrl%gamma_forced_makeup
      auto_convergence_recovery = ctrl%auto_convergence_recovery
      auto_retry_load_sign = ctrl%auto_retry_load_sign
      auto_retry_initial_quadrants = ctrl%auto_retry_initial_quadrants
      lambda_max = ctrl%lambda_max

      ! Gate I1: seed insulated-seating fields (not in seed_from_types arg list)
      bearing_insulated              = solid%bearing_insulated
      insulated_heat_transfer_factor = solid%insulated_heat_transfer_factor

      ! Gate 9S: seed catalog heat area flag (not in seed_from_types arg list)
      use_catalog_heat_area          = solid%use_catalog_heat_area

      ! Seed Gate R1 robust-equilibrium controls
      force_abs_tol_N       = ctrl%force_abs_tol_N
      force_rel_tol         = ctrl%force_rel_tol
      force_scale_floor_N   = ctrl%force_scale_floor_N
      low_load_threshold_N  = ctrl%low_load_threshold_N
      eps_small_equilibrium = ctrl%eps_small_equilibrium
      max_delta_eps         = ctrl%max_delta_eps
      ecc_max_fraction      = ctrl%ecc_max_fraction
      max_broyden_resets    = ctrl%max_broyden_resets
      use_load_continuation = ctrl%use_load_continuation
      n_load_steps          = ctrl%n_load_steps

      ! Seed turbulence controls
      include_turbulence           = ctrl%include_turbulence
      turbulence_model             = ctrl%turbulence_model
      re_turb_transition           = ctrl%re_turb_transition
      re_turb_full                 = ctrl%re_turb_full
      ktheta_max                   = ctrl%ktheta_max
      kz_max                       = ctrl%kz_max
      turbulence_smooth_transition = ctrl%turbulence_smooth_transition

      ! Seed Qs model parameters
      thermal_qs_model      = ctrl%thermal_qs_model
      qs_constant           = ctrl%qs_constant
      qs_v_ref              = ctrl%qs_v_ref
      qs_f_min              = ctrl%qs_f_min
      qs_m_speed            = ctrl%qs_m_speed
      qs_k_area             = ctrl%qs_k_area
      qs_shell_factor_emnlb = ctrl%qs_shell_factor_emnlb
      qs_shell_factor_efnlb = ctrl%qs_shell_factor_efnlb
      qs_size_factor_09     = ctrl%qs_size_factor_09
      qs_size_factor_09s    = ctrl%qs_size_factor_09s
      qs_size_factor_11     = ctrl%qs_size_factor_11
      qs_size_factor_14     = ctrl%qs_size_factor_14
      qs_size_factor_18     = ctrl%qs_size_factor_18
      qs_size_factor_22     = ctrl%qs_size_factor_22
      qs_size_factor_28     = ctrl%qs_size_factor_28

      ! Seed natural_ra model parameters
      thermal_nat_C            = ctrl%thermal_nat_C
      thermal_nat_n            = ctrl%thermal_nat_n
      thermal_nat_k            = ctrl%thermal_nat_k
      thermal_nat_h_min        = ctrl%thermal_nat_h_min
      thermal_nat_h_max        = ctrl%thermal_nat_h_max
      thermal_nat_qs_ratio_min = ctrl%thermal_nat_qs_ratio_min
      thermal_nat_qs_ratio_max = ctrl%thermal_nat_qs_ratio_max
      thermal_nat_tref_mode    = ctrl%thermal_nat_tref_mode
      thermal_nat_props_mode   = ctrl%thermal_nat_props_mode

      ! ---- SBCalc-style new fields: safe defaults (preserve backward compat) ----
      design_speed_rpm = op%design_speed_rpm
      oil_selection    = oil%selection
      iso_vg           = oil%iso_vg
      eta0_mpas        = oil%eta0_mpas
      t0_c             = oil%t0_c
      eta1_mpas        = oil%eta1_mpas
      t1_c             = oil%t1_c
      nu40_cst         = oil%nu40_cst
      nu100_cst        = oil%nu100_cst
      report_format    = ctrl%report_format

      ! P0.4: vetores de varredura iniciam com sentinela de "nao informado", para
      ! distinguir um zero EXPLICITO (invalido para rotacao; valido para carga em
      ! um eixo) de um valor ausente.  Antes, zeros explicitos eram substituidos
      ! silenciosamente pelos escalares padrao (3000 rpm / 1000 N).
      speed_rpm_vec = not_provided
      load_x_vec    = not_provided
      load_y_vec    = not_provided

      ! Controles da qualificacao (grupo opcional &QUALIFICATION)
      jfo_switch_model             = ctrl%jfo_switch_model
      jfo_consistent_linearization = ctrl%jfo_consistent_linearization
      epsilon_smooth_eq            = ctrl%epsilon_smooth_eq
      epsilon_smooth_dyn           = ctrl%epsilon_smooth_dyn
      use_persistent_warm_start    = ctrl%use_persistent_warm_start
      write_result_json            = ctrl%write_result_json
      include_piezoviscosity       = ctrl%include_piezoviscosity
      thermal_transport            = ctrl%thermal_transport
      tol_mass_residual            = ctrl%tol_mass_residual
      tol_energy_balance           = ctrl%tol_energy_balance
      fd_step_fraction             = ctrl%fd_step_fraction
      adaptive_inner_tolerance     = ctrl%adaptive_inner_tolerance
      eq_final_probe               = ctrl%eq_final_probe
      thd_trace                    = ctrl%thd_trace
      thd_seed_inlet_mixing        = ctrl%thd_seed_inlet_mixing
      jfo_bulk_modulus             = ctrl%jfo_bulk_modulus
      field_dump_every             = ctrl%field_dump_every
      diag_freeze                  = ctrl%diag_freeze
      diag_state_file              = ctrl%diag_state_file
      diag_t_init_c                = ctrl%diag_t_init_c
      thd_stagnation_window        = ctrl%thd_stagnation_window
      max_wall_time_s              = ctrl%max_wall_time_s
      prescribed_position          = ctrl%prescribed_position
      pad_offset_deg               = geom%pad_offset_deg
      network_model                = ctrl%thermal_network
      shaft_thermal_mode           = ctrl%shaft_thermal_mode
      h_journal                    = ctrl%h_journal
      t_shaft_prescribed_c         = -999.0_dp
      r_shaft_axial                = ctrl%r_shaft_axial
      carryover_fraction           = ctrl%carryover_fraction
      ring_flow                    = ctrl%ring_flow
      ring_loss_w                  = ctrl%ring_loss_w
      housing_ambient_model        = ctrl%housing_ambient_model
      housing_geometry             = ctrl%housing_geometry
      housing_area_m2              = ctrl%housing_area_m2
      housing_char_length_m        = ctrl%housing_char_length_m
      housing_emissivity           = ctrl%housing_emissivity
      p_ambient_pa                 = ctrl%p_ambient_pa
      r_bush_sump                  = ctrl%r_bush_sump
      g_bath_housing               = ctrl%g_bath_housing

      open(newunit=iu, file=trim(filename), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         call validation_reset()
         call validation_fail('INPUT_FILE', 'unable to open namelist file: '//trim(filename))
         call validation_finish()
      end if

      rewind(iu); read(iu, nml=BEARING, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group BEARING.'
      rewind(iu); read(iu, nml=MESH_INPUT, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group MESH_INPUT.'
      rewind(iu); read(iu, nml=OPERATING, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group OPERATING.'
      rewind(iu); read(iu, nml=OIL_INPUT, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group OIL_INPUT.'
      rewind(iu); read(iu, nml=SOLID_THERMAL, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group SOLID_THERMAL.'
      rewind(iu); read(iu, nml=SOLVER, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group SOLVER.'
      rewind(iu); read(iu, nml=OUTPUT, iostat=ios)
      if (ios /= 0) error stop 'Error reading namelist group OUTPUT.'
      rewind(iu); read(iu, nml=QUALIFICATION, iostat=ios)
      if (ios > 0) error stop 'Error reading namelist group QUALIFICATION.'
      rewind(iu); read(iu, nml=THERMAL_NETWORK, iostat=ios)
      if (ios > 0) error stop 'Error reading namelist group THERMAL_NETWORK.'
      close(iu)

      ctrl%jfo_switch_model             = lower_ascii(jfo_switch_model)
      ctrl%jfo_consistent_linearization = jfo_consistent_linearization
      ctrl%epsilon_smooth_eq            = epsilon_smooth_eq
      ctrl%epsilon_smooth_dyn           = epsilon_smooth_dyn
      ctrl%use_persistent_warm_start    = use_persistent_warm_start
      ctrl%write_result_json            = write_result_json
      ctrl%include_piezoviscosity       = include_piezoviscosity
      ctrl%thermal_transport            = lower_ascii(thermal_transport)
      ctrl%tol_mass_residual            = tol_mass_residual
      if (.not. (tol_energy_balance > 0.0_dp .and. tol_energy_balance < 1.0_dp)) &
         call validation_fail('SOLVER_TOLERANCE', 'tol_energy_balance must be in (0, 1).')
      ctrl%tol_energy_balance           = tol_energy_balance
      if (.not. (fd_step_fraction >= 1.0e-5_dp .and. fd_step_fraction <= 0.5_dp)) then
         error stop 'QUALIFICATION: fd_step_fraction must lie in [1e-5, 0.5]'
      end if
      ctrl%fd_step_fraction             = fd_step_fraction
      ctrl%adaptive_inner_tolerance     = adaptive_inner_tolerance
      ctrl%eq_final_probe               = max(0_i4, min(20_i4, eq_final_probe))
      ctrl%thd_trace                    = thd_trace
      ctrl%thd_seed_inlet_mixing        = thd_seed_inlet_mixing
      if (.not. (jfo_bulk_modulus > 1.0e6_dp .and. jfo_bulk_modulus < 1.0e16_dp)) &
         call validation_fail('SOLVER_TOLERANCE', 'jfo_bulk_modulus must lie in (1e6, 1e16) Pa.')
      ctrl%jfo_bulk_modulus             = jfo_bulk_modulus
      ctrl%field_dump_every             = max(0_i4, field_dump_every)
      ctrl%diag_freeze                  = lower_ascii(diag_freeze)
      ctrl%diag_state_file              = adjustl(diag_state_file)
      ctrl%diag_t_init_c                = diag_t_init_c
      if (thd_stagnation_window < 0_i4) call validation_fail('SOLVER_TOLERANCE', 'thd_stagnation_window must be >= 0.')
      ctrl%thd_stagnation_window        = thd_stagnation_window
      if (.not. (max_wall_time_s >= 0.0_dp .and. max_wall_time_s < huge(1.0_dp))) &
         call validation_fail('SOLVER_TOLERANCE', 'max_wall_time_s must be finite and >= 0.')
      ctrl%max_wall_time_s              = max_wall_time_s
      ctrl%prescribed_position          = prescribed_position
      if (.not. (abs(pad_offset_deg) <= 360.0_dp)) &
         call validation_fail('BEARING_PAD_OFFSET', 'pad_offset_deg must be finite and lie in [-360, 360] degrees.')
      geom%pad_offset_deg               = pad_offset_deg
      select case (trim(ctrl%diag_freeze))
      case ('none', 'thermal', 'hydro', 'hydro_linear')
      case default
         call validation_fail('QUALIFICATION', 'diag_freeze must be none, thermal, hydro or hydro_linear.')
      end select
      if (trim(ctrl%diag_freeze) /= 'none' .and. len_trim(ctrl%diag_state_file) == 0) &
         call validation_fail('QUALIFICATION', 'diag_freeze requires diag_state_file.')
      ! ---- Rodada 5: rede termica (validacao sem valores fisicos implicitos) ----
      ctrl%thermal_network       = lower_ascii(network_model)
      ctrl%shaft_thermal_mode    = lower_ascii(shaft_thermal_mode)
      ctrl%housing_ambient_model = lower_ascii(housing_ambient_model)
      ctrl%housing_geometry      = lower_ascii(housing_geometry)
      ctrl%h_journal             = h_journal
      ctrl%t_shaft_prescribed    = t_shaft_prescribed_c + 273.15_dp
      ctrl%r_shaft_axial         = r_shaft_axial
      ctrl%carryover_fraction    = carryover_fraction
      ctrl%ring_flow             = ring_flow
      ctrl%ring_loss_w           = ring_loss_w
      ctrl%housing_area_m2       = housing_area_m2
      ctrl%housing_char_length_m = housing_char_length_m
      ctrl%housing_emissivity    = housing_emissivity
      ctrl%p_ambient_pa          = p_ambient_pa
      if (.not. (r_bush_sump >= 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'r_bush_sump must be >= 0 [m2 K/W].')
      ctrl%r_bush_sump           = r_bush_sump
      if (.not. (g_bath_housing >= 0.0_dp .and. g_bath_housing < huge(1.0_dp))) &
         call validation_fail('THERMAL_NETWORK', 'g_bath_housing must be finite and >= 0 [W/K] (0 = fused bath/housing node).')
      ctrl%g_bath_housing        = g_bath_housing
      if (trim(ctrl%thermal_network) /= 'legacy' .and. trim(ctrl%thermal_network) /= 'consistent') &
         call validation_fail('THERMAL_NETWORK', 'thermal_network must be legacy or consistent.')
      if (trim(ctrl%thermal_network) == 'consistent') then
         select case (trim(ctrl%shaft_thermal_mode))
         case ('adiabatic')
         case ('prescribed')
            if (.not. (h_journal > 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'shaft_thermal_mode=prescribed requires h_journal > 0.')
            if (.not. (t_shaft_prescribed_c > -273.15_dp)) call validation_fail('THERMAL_NETWORK', 'shaft_thermal_mode=prescribed requires t_shaft_prescribed_c.')
         case ('resistance')
            if (.not. (h_journal > 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'shaft_thermal_mode=resistance requires h_journal > 0.')
            if (.not. (r_shaft_axial > 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'shaft_thermal_mode=resistance requires r_shaft_axial > 0 [K/W].')
         case default
            call validation_fail('THERMAL_NETWORK', 'shaft_thermal_mode must be adiabatic, prescribed or resistance.')
         end select
         if (.not. (carryover_fraction >= 0.0_dp .and. carryover_fraction <= 1.0_dp)) &
            call validation_fail('THERMAL_NETWORK', 'carryover_fraction must lie in [0, 1].')
         if (.not. (ring_loss_w >= 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'ring_loss_w must be >= 0.')
         select case (trim(ctrl%housing_ambient_model))
         case ('qs')
         case ('air_natural')
            if (.not. (housing_area_m2 > 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'air_natural requires housing_area_m2 > 0.')
            if (.not. (housing_char_length_m > 0.0_dp)) call validation_fail('THERMAL_NETWORK', 'air_natural requires housing_char_length_m > 0.')
            if (.not. (housing_emissivity >= 0.0_dp .and. housing_emissivity <= 1.0_dp)) &
               call validation_fail('THERMAL_NETWORK', 'air_natural requires housing_emissivity in [0, 1] (explicit).')
            if (trim(ctrl%housing_geometry) /= 'horizontal_cylinder' .and. trim(ctrl%housing_geometry) /= 'vertical_plate') &
               call validation_fail('THERMAL_NETWORK', 'housing_geometry must be horizontal_cylinder or vertical_plate.')
            if (.not. (p_ambient_pa > 1.0e4_dp)) call validation_fail('THERMAL_NETWORK', 'p_ambient_pa must be > 1e4 Pa.')
         case default
            call validation_fail('THERMAL_NETWORK', 'housing_ambient_model must be qs or air_natural.')
         end select
      end if

      call validation_reset()
      if (n_cases < 1_i4 .or. n_cases > max_operating_cases) then
         call validation_fail('OPERATING_N_CASES', 'n_cases must be between 1 and max_operating_cases.')
         call validation_finish()
      end if

      ! Valores nao informados herdam o escalar (caso 1) ou o caso anterior.
      if (.not. is_provided(speed_rpm_vec(1))) speed_rpm_vec(1) = speed_rpm
      if (.not. is_provided(load_x_vec(1)))    load_x_vec(1)    = load_x
      if (.not. is_provided(load_y_vec(1)))    load_y_vec(1)    = load_y
      do k = 2, n_cases
         if (.not. is_provided(speed_rpm_vec(k))) speed_rpm_vec(k) = speed_rpm_vec(k-1)
         if (.not. is_provided(load_x_vec(k)))    load_x_vec(k)    = load_x_vec(k-1)
         if (.not. is_provided(load_y_vec(k)))    load_y_vec(k)    = load_y_vec(k-1)
      end do
      do k = n_cases + 1, max_operating_cases
         speed_rpm_vec(k) = 0.0_dp
         load_x_vec(k)    = 0.0_dp
         load_y_vec(k)    = 0.0_dp
      end do

      call validate_raw_case(diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, ex_um, ey_um, &
                             misalign_x, misalign_y, ntheta, nz, n_cases, speed_rpm_vec, load_x_vec, load_y_vec, &
                             p_inlet, p_outlet, p_cav, t_inlet_c, t_amb_c, isothermal_temp_c, teff_limit_c, &
                             mu_ref, rho_ref, cp_ref, k_ref, mu_min, rho_min, &
                             tol_reynolds, tol_energy, tol_outer_thd, omega_sor, &
                             max_iter_reynolds, max_iter_energy, max_outer_thd, &
                             epsilon_smooth_eq, epsilon_smooth_dyn, jfo_switch_model)
      call validation_finish()

      call map_to_types(geom, mesh, op, oil, solid, ctrl, catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, &
                        use_din_clearance, clearance_policy, din_ref_speed_rpm, &
                        ex_um, ey_um, misalign_x, misalign_y, ntheta, nz, p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, &
                        ecc_dot_x, ecc_dot_y, oil_name, mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, &
                        rho_min, shell_thickness_mm, shell_conductivity, h_ext, wall_relax, use_external_convection, &
                        solid_verbose, max_iter_reynolds, max_iter_energy, max_outer_thd, tol_reynolds, tol_energy, &
                        tol_outer_thd, omega_sor, sor_log_every, sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, &
                        lubrication_model, relax_pressure, relax_temperature, teff_limit_c, include_shaft_conduction, include_thermal_expansion, &
                        report_file, n_cases, speed_rpm_vec, load_x_vec, load_y_vec, report_filename)

      ctrl%thermal_model = lower_ascii(thermal_model)
      select case (trim(ctrl%thermal_model))
      case ('thd', 'thermal', 'thermohydrodynamic')
         ctrl%thermal_model = 'thd'
      case ('isothermal', 'iso')
         ctrl%thermal_model = 'isothermal'
      case default
         write(stderr,'(a,a,a)') '  WARNING [SOLVER]: thermal_model="', trim(thermal_model), &
                                  '" is invalid. Using THD.'
         ctrl%thermal_model = 'thd'
      end select

      if (isothermal_temp_c >= -273.0_dp) then
         ctrl%isothermal_temp = isothermal_temp_c + 273.15_dp
      else
         ctrl%isothermal_temp = -1.0_dp
      end if

      if (trim(ctrl%thermal_model) == 'isothermal') then
         ctrl%include_shaft_conduction = .false.
         ctrl%include_thermal_expansion = .false.
      end if

      ! Map forced-supply closure fields (not in map_to_types arg list)
      ctrl%infer_forced_supply = infer_forced_supply
      ctrl%gamma_forced_makeup = gamma_forced_makeup
      ctrl%auto_convergence_recovery = auto_convergence_recovery
      ctrl%auto_retry_load_sign = auto_retry_load_sign
      ctrl%auto_retry_initial_quadrants = auto_retry_initial_quadrants
      ctrl%lambda_max = max(1.0e-8_dp, lambda_max)

      ! Gate I1: validate & map electrically-insulated spherical seating fields.
      ! Allowed range: (0, 1]. Anything outside is non-physical (factor>1 would
      ! IMPROVE heat removal, factor<=0 disconnects the housing). Reset to the
      ! conservative default 0.70 with a warning, mirroring SBCalc behaviour.
      if (bearing_insulated) then
         if (insulated_heat_transfer_factor <= 0.0_dp .or. &
             insulated_heat_transfer_factor >  1.0_dp) then
            write(stderr,'(a,es12.4,a)') &
               '  WARNING [SOLID_THERMAL]: insulated_heat_transfer_factor=', &
               insulated_heat_transfer_factor, &
               ' is out of range (0,1]. Resetting to 0.70.'
            insulated_heat_transfer_factor = 0.70_dp
         end if
      end if
      solid%bearing_insulated              = bearing_insulated
      solid%insulated_heat_transfer_factor = insulated_heat_transfer_factor

      ! Gate 9S: map catalog heat area flag
      solid%use_catalog_heat_area          = use_catalog_heat_area

      ! Map Gate R1 robust-equilibrium controls (clamp to safe ranges)
      ctrl%force_abs_tol_N       = max(0.0_dp, force_abs_tol_N)
      ctrl%force_rel_tol         = max(0.0_dp, force_rel_tol)
      ctrl%force_scale_floor_N   = max(1.0_dp, force_scale_floor_N)
      ctrl%low_load_threshold_N  = max(0.0_dp, low_load_threshold_N)
      ctrl%eps_small_equilibrium = max(0.0_dp, min(0.1_dp, eps_small_equilibrium))
      ctrl%max_delta_eps         = max(1.0e-4_dp, min(0.5_dp, max_delta_eps))
      ctrl%ecc_max_fraction      = max(0.50_dp, min(0.999_dp, ecc_max_fraction))
      ctrl%max_broyden_resets    = max(0_i4, max_broyden_resets)
      ctrl%use_load_continuation = use_load_continuation
      ctrl%n_load_steps          = max(1_i4, min(16_i4, n_load_steps))

      ! Map turbulence controls back
      ctrl%include_turbulence           = include_turbulence
      ctrl%turbulence_model             = adjustl(trim(turbulence_model))
      if (len_trim(ctrl%turbulence_model) == 0) ctrl%turbulence_model = 'none'
      ctrl%re_turb_transition           = max(zero, re_turb_transition)
      ctrl%re_turb_full                 = max(ctrl%re_turb_transition + 1.0_dp, re_turb_full)
      ctrl%ktheta_max                   = max(12.0_dp, ktheta_max)
      ctrl%kz_max                       = max(12.0_dp, kz_max)
      ctrl%turbulence_smooth_transition = turbulence_smooth_transition

      ! Map Qs model parameters back
      ctrl%thermal_qs_model      = adjustl(trim(thermal_qs_model))
      if (len_trim(ctrl%thermal_qs_model) == 0) ctrl%thermal_qs_model = 'natural_ra'
      ctrl%qs_constant           = qs_constant
      ctrl%qs_v_ref              = max(tiny(1.0_dp), qs_v_ref)
      ctrl%qs_f_min              = max(1.0e-3_dp, min(1.0_dp, qs_f_min))
      ctrl%qs_m_speed            = qs_m_speed
      ctrl%qs_k_area             = qs_k_area
      ctrl%qs_shell_factor_emnlb = max(zero, qs_shell_factor_emnlb)
      ctrl%qs_shell_factor_efnlb = max(zero, qs_shell_factor_efnlb)
      ctrl%qs_size_factor_09     = max(zero, qs_size_factor_09)
      ctrl%qs_size_factor_09s    = max(zero, qs_size_factor_09s)
      ctrl%qs_size_factor_11     = max(zero, qs_size_factor_11)
      ctrl%qs_size_factor_14     = max(zero, qs_size_factor_14)
      ctrl%qs_size_factor_18     = max(zero, qs_size_factor_18)
      ctrl%qs_size_factor_22     = max(zero, qs_size_factor_22)
      ctrl%qs_size_factor_28     = max(zero, qs_size_factor_28)

      ! Map natural_ra model parameters back
      ctrl%thermal_nat_C            = max(tiny(1.0_dp), thermal_nat_C)
      ctrl%thermal_nat_n            = max(tiny(1.0_dp), min(1.0_dp, thermal_nat_n))
      ctrl%thermal_nat_k            = max(tiny(1.0_dp), thermal_nat_k)
      ctrl%thermal_nat_h_min        = max(tiny(1.0_dp), thermal_nat_h_min)
      ctrl%thermal_nat_h_max        = max(thermal_nat_h_min, thermal_nat_h_max)
      ctrl%thermal_nat_qs_ratio_min = max(tiny(1.0_dp), thermal_nat_qs_ratio_min)
      ctrl%thermal_nat_qs_ratio_max = max(ctrl%thermal_nat_qs_ratio_min, thermal_nat_qs_ratio_max)
      ctrl%thermal_nat_tref_mode    = adjustl(trim(thermal_nat_tref_mode))
      if (len_trim(ctrl%thermal_nat_tref_mode) == 0) ctrl%thermal_nat_tref_mode = 'auto'
      ctrl%thermal_nat_props_mode   = adjustl(trim(thermal_nat_props_mode))
      if (len_trim(ctrl%thermal_nat_props_mode) == 0) ctrl%thermal_nat_props_mode = 'python_compat'

      ! ---- Apply SBCalc-style metadata to types (no physics impact) ----
      op%design_speed_rpm = design_speed_rpm
      oil%selection       = adjustl(trim(oil_selection))
      if (len_trim(oil%selection) == 0) oil%selection = 'manual'
      oil%iso_vg          = iso_vg
      oil%eta0_mpas       = eta0_mpas
      oil%t0_c            = t0_c
      oil%eta1_mpas       = eta1_mpas
      oil%t1_c            = t1_c
      oil%nu40_cst        = nu40_cst
      oil%nu100_cst       = nu100_cst
      if ((nu40_cst > 0.0_dp) .neqv. (nu100_cst > 0.0_dp)) then
         error stop 'OIL_INPUT: nu40_cst and nu100_cst must be given together (both > 0) or omitted.'
      end if
      if (nu40_cst > 0.0_dp .and. .not. (nu40_cst > nu100_cst)) then
         error stop 'OIL_INPUT: nu40_cst must be greater than nu100_cst (viscosity decreases with temperature).'
      end if
      ctrl%report_format  = adjustl(trim(report_format))
      if (len_trim(ctrl%report_format) == 0) ctrl%report_format = 'standard_bearing'

      ! Resolve N0: design_speed_rpm > din_ref_speed_rpm > max(speed_rpm_vec)
      if (op%design_speed_rpm > 0.0_dp) then
         geom%din_ref_speed_rpm = op%design_speed_rpm
      else if (geom%din_ref_speed_rpm <= 0.0_dp .and. op%n_cases >= 1) then
         geom%din_ref_speed_rpm = maxval(op%speed_rpm_vec(1:op%n_cases))
      end if

      ! ISO-VG 'automatic' / 'different' selection: warn (Phase 1 stub)
      if (trim(oil%selection) == 'automatic') then
         write(stderr,'(a)') 'WARNING: oil_selection=automatic not implemented; using oil_name/mu_ref.'
      else if (trim(oil%selection) == 'different') then
         write(stderr,'(a)') 'NOTE: oil_selection=different stored (eta0,T0,eta1,T1); model unchanged in this build.'
      end if

      ! Re-apply DIN clearance policy with resolved N0 (idempotent).
      call apply_din_clearance_policy(geom, geom%din_ref_speed_rpm)

      ctrl%sor_log_screen = .false.
      ctrl%verbose        = .false.
   end subroutine read_namelist_file

   subroutine read_positional_file(filename, geom, mesh, op, oil, solid, ctrl, report_filename)
      character(len=*),       intent(in)    :: filename
      type(bearing_geom_t),   intent(inout) :: geom
      type(mesh_t),           intent(inout) :: mesh
      type(operating_cond_t), intent(inout) :: op
      type(oil_prop_t),       intent(inout) :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(inout) :: ctrl
      character(len=*),       intent(out)   :: report_filename

      integer :: iu, ios, k
      character(len=512) :: line
      character(len=64) :: catalog_code
      real(dp) :: diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, din_ref_speed_rpm
      integer(i4) :: n_pads, ntheta, nz
      logical  :: use_din_clearance
      character(len=32) :: clearance_policy
      real(dp) :: speed_rpm, load_x, load_y, p_inlet, p_outlet, t_inlet_c, t_amb_c
      real(dp) :: ex_um, ey_um, misalign_x, misalign_y
      real(dp) :: mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, rho_min
      real(dp) :: shell_thickness_mm, shell_conductivity, h_ext, wall_relax
      logical  :: use_external_convection, solid_verbose
      integer(i4) :: max_iter_reynolds, max_iter_energy, max_outer_thd, sor_log_every
      integer(i4) :: lubrication_model
      real(dp) :: tol_reynolds, tol_energy, tol_outer_thd, omega_sor, p_cav
      real(dp) :: relax_pressure, relax_temperature, teff_limit_c
      logical  :: sor_log_screen, verbose, enforce_cavitation
      character(len=32) :: cavitation_model
      logical  :: include_shaft_conduction, include_thermal_expansion
      logical  :: infer_forced_supply
      real(dp) :: gamma_forced_makeup
      character(len=32)  :: oil_name
      character(len=256) :: report_file
      integer(i4) :: n_cases
      real(dp) :: speed_rpm_vec(max_operating_cases)
      real(dp) :: load_x_vec(max_operating_cases)
      real(dp) :: load_y_vec(max_operating_cases)
      real(dp) :: supply_flow, ecc_dot_x, ecc_dot_y

      integer(i4) :: use_external_convection_i, solid_verbose_i
      integer(i4) :: sor_log_screen_i, verbose_i, enforce_cavitation_i
      integer(i4) :: include_shaft_conduction_i, include_thermal_expansion_i

      ! Legacy dummy variables reserved for ignored fields in future migrations.
      real(dp) :: inerl, pleft, pright, lemda, hcell
      integer(i4) :: dummy_i
      logical :: dummy_touch

      call seed_from_types(geom, mesh, op, oil, solid, ctrl, catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, &
                           use_din_clearance, clearance_policy, din_ref_speed_rpm, &
                           ex_um, ey_um, misalign_x, misalign_y, ntheta, nz, speed_rpm, load_x, load_y, p_inlet, p_outlet, &
                           t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y, oil_name, mu_ref, rho_ref, cp_ref, k_ref, &
                           t_ref_c, beta_mu, beta_rho, mu_min, rho_min, shell_thickness_mm, shell_conductivity, h_ext, &
                           wall_relax, use_external_convection, solid_verbose, max_iter_reynolds, max_iter_energy, &
                           max_outer_thd, tol_reynolds, tol_energy, tol_outer_thd, omega_sor, sor_log_every, &
                           sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, lubrication_model, relax_pressure, &
                           relax_temperature, teff_limit_c, include_shaft_conduction, include_thermal_expansion, report_file, n_cases, &
                           speed_rpm_vec, load_x_vec, load_y_vec)

      use_external_convection_i = merge(1_i4, 0_i4, use_external_convection)
      solid_verbose_i = merge(1_i4, 0_i4, solid_verbose)
      sor_log_screen_i = merge(1_i4, 0_i4, sor_log_screen)
      verbose_i = merge(1_i4, 0_i4, verbose)
      enforce_cavitation_i = merge(1_i4, 0_i4, enforce_cavitation)
      include_shaft_conduction_i = merge(1_i4, 0_i4, include_shaft_conduction)
      include_thermal_expansion_i = merge(1_i4, 0_i4, include_thermal_expansion)

      inerl = 0.0_dp; pleft = 0.0_dp; pright = 0.0_dp; lemda = 0.0_dp; hcell = 0.0_dp
      dummy_i = 0_i4; dummy_touch = .false.
      if (dummy_touch) write(stderr,'(a,5(1x,es12.4))') 'legacy dummies:', inerl, pleft, pright, lemda, hcell
      if (dummy_i == -huge(dummy_i)) write(stderr,'(a)') 'dummy'

      open(newunit=iu, file=trim(filename), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         write(stderr,'(a)') 'ERROR: unable to open positional input file: '//trim(filename)
         error stop 1
      end if

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'GEOMETRY', ios, line)
      read(line, *, iostat=ios) diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, ex_um, ey_um, misalign_x, misalign_y
      if (ios /= 0) call parse_error(filename, 'GEOMETRY', ios, line)
      catalog_code = 'NONE'

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'MESH_INPUT', ios, line)
      read(line, *, iostat=ios) ntheta, nz
      if (ios /= 0) call parse_error(filename, 'MESH_INPUT', ios, line)

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'OIL_INPUT', ios, line)
      read(line, *, iostat=ios) oil_name, mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, rho_min
      if (ios /= 0) call parse_error(filename, 'OIL_INPUT', ios, line)

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'SOLID_THERMAL', ios, line)
      read(line, *, iostat=ios) shell_thickness_mm, shell_conductivity, h_ext, wall_relax, use_external_convection_i, solid_verbose_i
      if (ios /= 0) call parse_error(filename, 'SOLID_THERMAL', ios, line)

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'SOLVER_CONTROLS', ios, line)
      read(line, *, iostat=ios) max_iter_reynolds, max_iter_energy, max_outer_thd, tol_reynolds, tol_energy, tol_outer_thd, &
                                omega_sor, sor_log_every, sor_log_screen_i, verbose_i
      if (ios /= 0) call parse_error(filename, 'SOLVER_CONTROLS', ios, line)

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'THD_PHYSICS', ios, line)
      read(line, *, iostat=ios) p_cav, enforce_cavitation_i, relax_pressure, relax_temperature, lubrication_model, &
                                teff_limit_c, include_shaft_conduction_i, include_thermal_expansion_i
      if (ios /= 0) then
         read(line, *, iostat=ios) p_cav, enforce_cavitation_i, relax_pressure, relax_temperature, lubrication_model, &
                                   include_shaft_conduction_i, include_thermal_expansion_i
         if (ios /= 0) call parse_error(filename, 'THD_PHYSICS', ios, line)
         teff_limit_c = ctrl%teff_limit - 273.15_dp
      end if

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'OPERATING_GLOBAL', ios, line)
      read(line, *, iostat=ios) p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y
      if (ios /= 0) call parse_error(filename, 'OPERATING_GLOBAL', ios, line)

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'OUTPUT_FILE', ios, line)
      report_file = strip_quotes(line)
      if (len_trim(report_file) == 0) report_file = 'weg_jb_report.out'

      call next_data_line(iu, line, ios)
      if (ios /= 0) call parse_error(filename, 'NCASES', ios, line)
      read(line, *, iostat=ios) n_cases
      if (ios /= 0) call parse_error(filename, 'NCASES', ios, line)
      if (n_cases < 1_i4) n_cases = 1_i4
      if (n_cases > max_operating_cases) error stop 'NCASES exceeds max_operating_cases.'

      speed_rpm_vec = 0.0_dp
      load_x_vec = 0.0_dp
      load_y_vec = 0.0_dp
      do k = 1, n_cases
         call next_data_line(iu, line, ios)
         if (ios /= 0) call parse_error(filename, 'OPERATING_CASE_ROW', ios, line)
         read(line, *, iostat=ios) speed_rpm_vec(k), load_x_vec(k), load_y_vec(k)
         if (ios /= 0) call parse_error(filename, 'OPERATING_CASE_ROW', ios, line)
      end do
      close(iu)

      use_external_convection = (use_external_convection_i /= 0_i4)
      solid_verbose = (solid_verbose_i /= 0_i4)
      sor_log_screen = (sor_log_screen_i /= 0_i4)
      verbose = (verbose_i /= 0_i4)
      enforce_cavitation = (enforce_cavitation_i /= 0_i4)
      cavitation_model = '__auto__'
      include_shaft_conduction = (include_shaft_conduction_i /= 0_i4)
      include_thermal_expansion = (include_thermal_expansion_i /= 0_i4)

      ! Positional format does not carry forced-supply closure; keep defaults.
      infer_forced_supply = ctrl%infer_forced_supply
      gamma_forced_makeup = ctrl%gamma_forced_makeup

      call validation_reset()
      if (n_cases < 1_i4 .or. n_cases > max_operating_cases) then
         call validation_fail('OPERATING_N_CASES', 'n_cases must be between 1 and max_operating_cases.')
         call validation_finish()
      end if
      call validate_raw_case(diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, ex_um, ey_um, &
                             misalign_x, misalign_y, ntheta, nz, n_cases, speed_rpm_vec, load_x_vec, load_y_vec, &
                             p_inlet, p_outlet, p_cav, t_inlet_c, t_amb_c, -999.0_dp, teff_limit_c, &
                             mu_ref, rho_ref, cp_ref, k_ref, mu_min, rho_min, &
                             tol_reynolds, tol_energy, tol_outer_thd, omega_sor, &
                             max_iter_reynolds, max_iter_energy, max_outer_thd, &
                             ctrl%epsilon_smooth_eq, ctrl%epsilon_smooth_dyn, ctrl%jfo_switch_model)
      call validation_finish()

      call map_to_types(geom, mesh, op, oil, solid, ctrl, catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, &
                        use_din_clearance, clearance_policy, din_ref_speed_rpm, &
                        ex_um, ey_um, misalign_x, misalign_y, ntheta, nz, p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, &
                        ecc_dot_x, ecc_dot_y, oil_name, mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, &
                        rho_min, shell_thickness_mm, shell_conductivity, h_ext, wall_relax, use_external_convection, &
                        solid_verbose, max_iter_reynolds, max_iter_energy, max_outer_thd, tol_reynolds, tol_energy, &
                        tol_outer_thd, omega_sor, sor_log_every, sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, &
                        lubrication_model, relax_pressure, relax_temperature, teff_limit_c, include_shaft_conduction, include_thermal_expansion, &
                        report_file, n_cases, speed_rpm_vec, load_x_vec, load_y_vec, report_filename)

      ! Map forced-supply closure fields (not in map_to_types arg list)
      ctrl%infer_forced_supply = infer_forced_supply
      ctrl%gamma_forced_makeup = gamma_forced_makeup

      ctrl%sor_log_screen = .false.
      ctrl%verbose        = .false.
   end subroutine read_positional_file

   subroutine seed_from_types(geom, mesh, op, oil, solid, ctrl, catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, &
                              use_din_clearance, clearance_policy, din_ref_speed_rpm, &
                              ex_um, ey_um, misalign_x, misalign_y, ntheta, nz, speed_rpm, load_x, load_y, p_inlet, p_outlet, &
                              t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y, oil_name, mu_ref, rho_ref, cp_ref, k_ref, &
                              t_ref_c, beta_mu, beta_rho, mu_min, rho_min, shell_thickness_mm, shell_conductivity, h_ext, &
                              wall_relax, use_external_convection, solid_verbose, max_iter_reynolds, max_iter_energy, &
                              max_outer_thd, tol_reynolds, tol_energy, tol_outer_thd, omega_sor, sor_log_every, &
                              sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, lubrication_model, relax_pressure, &
                              relax_temperature, teff_limit_c, include_shaft_conduction, include_thermal_expansion, report_file, n_cases, &
                              speed_rpm_vec, load_x_vec, load_y_vec)
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(oil_prop_t),       intent(in)  :: oil
      type(solid_thermal_t),  intent(in)  :: solid
      type(solver_control_t), intent(in)  :: ctrl
      character(len=64), intent(out) :: catalog_code
      real(dp), intent(out) :: diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, din_ref_speed_rpm
      integer(i4), intent(out) :: n_pads, ntheta, nz
      logical, intent(out) :: use_din_clearance
      character(len=32), intent(out) :: clearance_policy
      real(dp), intent(out) :: speed_rpm, load_x, load_y, p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y
      real(dp), intent(out) :: ex_um, ey_um, misalign_x, misalign_y
      real(dp), intent(out) :: mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, rho_min
      real(dp), intent(out) :: shell_thickness_mm, shell_conductivity, h_ext, wall_relax
      logical, intent(out)  :: use_external_convection, solid_verbose
      integer(i4), intent(out) :: max_iter_reynolds, max_iter_energy, max_outer_thd, sor_log_every
      integer(i4), intent(out) :: lubrication_model
      real(dp), intent(out) :: tol_reynolds, tol_energy, tol_outer_thd, omega_sor, p_cav
      real(dp), intent(out) :: relax_pressure, relax_temperature, teff_limit_c
      logical, intent(out)  :: sor_log_screen, verbose, enforce_cavitation
      character(len=32), intent(out) :: cavitation_model
      logical, intent(out)  :: include_shaft_conduction, include_thermal_expansion
      character(len=*), intent(out) :: oil_name, report_file
      integer(i4), intent(out) :: n_cases
      real(dp), intent(out) :: speed_rpm_vec(max_operating_cases), load_x_vec(max_operating_cases), load_y_vec(max_operating_cases)
      integer :: k

      catalog_code = trim(geom%catalog_code)
      diameter_mm = geom%diameter * 1000.0_dp
      length_mm = geom%length * 1000.0_dp
      clearance_diam_mm = 2.0_dp * geom%clearance_rad * 1000.0_dp
      pad_arc_deg = geom%pad_arc_deg
      n_pads = geom%n_pads
      use_din_clearance = geom%use_din_clearance
      clearance_policy = geom%clearance_policy
      din_ref_speed_rpm = geom%din_ref_speed_rpm
      ex_um = geom%eccentricity_x * 1.0e6_dp
      ey_um = geom%eccentricity_y * 1.0e6_dp
      misalign_x = geom%misalign_x
      misalign_y = geom%misalign_y
      ntheta = mesh%ntheta
      nz = mesh%nz
      speed_rpm = op%speed_rpm
      load_x = op%load_x
      load_y = op%load_y
      p_inlet = op%p_inlet
      p_outlet = op%p_outlet
      t_inlet_c = op%t_inlet - 273.15_dp
      t_amb_c = op%t_amb - 273.15_dp
      supply_flow = op%supply_flow
      ecc_dot_x = op%ecc_dot_x
      ecc_dot_y = op%ecc_dot_y
      oil_name = oil%name
      mu_ref = oil%mu_ref
      rho_ref = oil%rho_ref
      cp_ref = oil%cp_ref
      k_ref = oil%k_ref
      t_ref_c = oil%t_ref - 273.15_dp
      beta_mu = oil%beta_mu
      beta_rho = oil%beta_rho
      mu_min = oil%mu_min
      rho_min = oil%rho_min
      shell_thickness_mm = solid%shell_thickness * 1000.0_dp
      shell_conductivity = solid%shell_conductivity
      h_ext = solid%h_ext
      wall_relax = solid%wall_relax
      use_external_convection = solid%use_external_convection
      solid_verbose = solid%verbose
      max_iter_reynolds = ctrl%max_iter_reynolds
      max_iter_energy = ctrl%max_iter_energy
      max_outer_thd = ctrl%max_outer_thd
      tol_reynolds = ctrl%tol_reynolds
      tol_energy = ctrl%tol_energy
      tol_outer_thd = ctrl%tol_outer_thd
      omega_sor = ctrl%omega_sor
      sor_log_every = ctrl%sor_log_every
      sor_log_screen = ctrl%sor_log_screen
      verbose = ctrl%verbose
      p_cav = ctrl%p_cav
      enforce_cavitation = ctrl%enforce_cavitation
      cavitation_model = ctrl%cavitation_model
      lubrication_model = ctrl%lubrication_model
      relax_pressure = ctrl%relax_pressure
      relax_temperature = ctrl%relax_temperature
      teff_limit_c = ctrl%teff_limit - 273.15_dp
      include_shaft_conduction = ctrl%include_shaft_conduction
      include_thermal_expansion = ctrl%include_thermal_expansion
      report_file = 'weg_jb_report.out'
      n_cases = max(1_i4, op%n_cases)
      speed_rpm_vec = 0.0_dp
      load_x_vec = 0.0_dp
      load_y_vec = 0.0_dp
      do k = 1, min(n_cases, max_operating_cases)
         speed_rpm_vec(k) = op%speed_rpm_vec(k)
         load_x_vec(k) = op%load_x_vec(k)
         load_y_vec(k) = op%load_y_vec(k)
      end do
      if (abs(speed_rpm_vec(1)) <= tiny(1.0_dp)) speed_rpm_vec(1) = op%speed_rpm
      if (n_cases == 1) then
         load_x_vec(1) = op%load_x
         load_y_vec(1) = op%load_y
      end if
   end subroutine seed_from_types

   subroutine map_to_types(geom, mesh, op, oil, solid, ctrl, catalog_code, diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, &
                           use_din_clearance, clearance_policy, din_ref_speed_rpm, &
                           ex_um, ey_um, misalign_x, misalign_y, ntheta, nz, p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, &
                           ecc_dot_x, ecc_dot_y, oil_name, mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, &
                           rho_min, shell_thickness_mm, shell_conductivity, h_ext, wall_relax, use_external_convection, &
                           solid_verbose, max_iter_reynolds, max_iter_energy, max_outer_thd, tol_reynolds, tol_energy, &
                           tol_outer_thd, omega_sor, sor_log_every, sor_log_screen, verbose, p_cav, enforce_cavitation, cavitation_model, &
                           lubrication_model, relax_pressure, relax_temperature, teff_limit_c, include_shaft_conduction, include_thermal_expansion, &
                           report_file, n_cases, speed_rpm_vec, load_x_vec, load_y_vec, report_filename)
      type(bearing_geom_t),   intent(inout) :: geom
      type(mesh_t),           intent(inout) :: mesh
      type(operating_cond_t), intent(inout) :: op
      type(oil_prop_t),       intent(inout) :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(inout) :: ctrl
      character(len=*), intent(in) :: catalog_code
      real(dp), intent(in) :: diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, din_ref_speed_rpm
      integer(i4), intent(in) :: n_pads, ntheta, nz
      logical, intent(in) :: use_din_clearance
      character(len=*), intent(in) :: clearance_policy
      real(dp), intent(in) :: p_inlet, p_outlet, t_inlet_c, t_amb_c, supply_flow, ecc_dot_x, ecc_dot_y
      real(dp), intent(in) :: ex_um, ey_um, misalign_x, misalign_y
      real(dp), intent(in) :: mu_ref, rho_ref, cp_ref, k_ref, t_ref_c, beta_mu, beta_rho, mu_min, rho_min
      real(dp), intent(in) :: shell_thickness_mm, shell_conductivity, h_ext, wall_relax
      logical, intent(in)  :: use_external_convection, solid_verbose
      integer(i4), intent(in) :: max_iter_reynolds, max_iter_energy, max_outer_thd, sor_log_every
      integer(i4), intent(in) :: lubrication_model
      real(dp), intent(in) :: tol_reynolds, tol_energy, tol_outer_thd, omega_sor, p_cav
      real(dp), intent(in) :: relax_pressure, relax_temperature, teff_limit_c
      logical, intent(in)  :: sor_log_screen, verbose, enforce_cavitation
      character(len=*), intent(in) :: cavitation_model
      logical, intent(in)  :: include_shaft_conduction, include_thermal_expansion
      character(len=*), intent(in) :: oil_name, report_file
      integer(i4), intent(in) :: n_cases
      real(dp), intent(in) :: speed_rpm_vec(max_operating_cases), load_x_vec(max_operating_cases), load_y_vec(max_operating_cases)
      character(len=*), intent(out) :: report_filename
      integer(i4) :: effective_lubrication_model
      character(len=32) :: cav_model_norm

      ! Normalize once at the input boundary. A successful lookup then stores
      ! the fully-qualified canonical catalog identifier in geom.
      geom%catalog_code = normalize_catalog_code(catalog_code)
      if (len_trim(geom%catalog_code) == 0) geom%catalog_code = 'NONE'

      geom%diameter = diameter_mm / 1000.0_dp
      geom%radius = 0.5_dp * geom%diameter
      geom%length = length_mm / 1000.0_dp
      geom%clearance_cold_rad = 0.5_dp * clearance_diam_mm / 1000.0_dp
      geom%clearance_catalog_cold_rad = geom%clearance_cold_rad
      geom%clearance_rad = geom%clearance_cold_rad
      geom%pad_arc_deg = pad_arc_deg
      geom%n_pads = n_pads
      geom%use_din_clearance = use_din_clearance
      geom%clearance_policy = adjustl(trim(clearance_policy))
      if (len_trim(geom%clearance_policy) == 0) geom%clearance_policy = 'catalog_cd_validate'
      geom%din_ref_speed_rpm = din_ref_speed_rpm
      geom%eccentricity_x = ex_um * 1.0e-6_dp
      geom%eccentricity_y = ey_um * 1.0e-6_dp
      geom%misalign_x = misalign_x
      geom%misalign_y = misalign_y

      ! Lubrication precedence (preserving established solver semantics):
      !   1) a valid catalog entry is authoritative and supplies its model;
      !   2) without a catalog code, retain the namelist value;
      !   3) if omitted from the namelist, retain the seeded type default.
      ! A non-empty unknown catalog code is rejected by apply_catalog_geometry.
      effective_lubrication_model = lubrication_model
      ctrl%lubrication_model = effective_lubrication_model
      call apply_catalog_geometry(geom, ctrl)
      if (trim(normalize_catalog_code(geom%catalog_code)) /= 'NONE') then
         effective_lubrication_model = ctrl%lubrication_model
      end if

      mesh%ntheta = ntheta
      mesh%nz = nz

      op%n_cases = max(1_i4, min(n_cases, max_operating_cases))
      op%speed_rpm_vec = 0.0_dp
      op%load_x_vec = 0.0_dp
      op%load_y_vec = 0.0_dp
      op%speed_rpm_vec(1:op%n_cases) = speed_rpm_vec(1:op%n_cases)
      op%load_x_vec(1:op%n_cases) = load_x_vec(1:op%n_cases)
      op%load_y_vec(1:op%n_cases) = load_y_vec(1:op%n_cases)
      op%speed_rpm = op%speed_rpm_vec(1)
      op%omega = op%speed_rpm * twopi / 60.0_dp
      op%load_x = op%load_x_vec(1)
      op%load_y = op%load_y_vec(1)
      op%p_inlet = p_inlet
      op%p_outlet = p_outlet
      op%t_inlet = t_inlet_c + 273.15_dp
      op%t_amb = t_amb_c + 273.15_dp
      op%supply_flow = supply_flow
      op%ecc_dot_x = ecc_dot_x
      op%ecc_dot_y = ecc_dot_y
      op%forced_lubrication = (effective_lubrication_model == 1)
      ! SBCalc semantics for design speed N0:
      !   - If the user specified din_ref_speed_rpm explicitly, use it.
      !   - Otherwise, use the FIRST operating case (design speed),
      !     not the maximum of the sweep, per SBCalc manual convention.
      if (geom%din_ref_speed_rpm <= 0.0_dp) then
         geom%din_ref_speed_rpm = op%speed_rpm_vec(1)
         if (geom%din_ref_speed_rpm <= 0.0_dp) geom%din_ref_speed_rpm = op%speed_rpm
      end if
      call apply_din_clearance_policy(geom, geom%din_ref_speed_rpm)

      oil%name = adjustl(trim(oil_name))
      oil%mu_ref = mu_ref
      oil%rho_ref = rho_ref
      oil%cp_ref = cp_ref
      oil%k_ref = k_ref
      oil%t_ref = t_ref_c + 273.15_dp
      oil%beta_mu = beta_mu
      oil%beta_rho = beta_rho
      oil%mu_min = mu_min
      oil%rho_min = rho_min

      solid%shell_thickness = shell_thickness_mm / 1000.0_dp
      solid%shell_conductivity = shell_conductivity
      solid%h_ext = h_ext
      solid%t_amb = op%t_amb
      solid%wall_relax = wall_relax
      solid%use_external_convection = use_external_convection
      solid%verbose = solid_verbose

      ctrl%max_iter_reynolds = max_iter_reynolds
      ctrl%max_iter_energy = max_iter_energy
      ctrl%max_outer_thd = max_outer_thd
      ctrl%tol_reynolds = tol_reynolds
      ctrl%tol_energy = tol_energy
      ctrl%tol_outer_thd = tol_outer_thd
      ctrl%omega_sor = omega_sor
      ctrl%sor_log_every = sor_log_every
      ctrl%sor_log_screen = sor_log_screen
      ctrl%verbose = verbose
      ctrl%p_cav = p_cav
      ctrl%enforce_cavitation = enforce_cavitation
      cav_model_norm = resolve_cavitation_model(cavitation_model, enforce_cavitation)
      ctrl%cavitation_model = cav_model_norm
      ctrl%lubrication_model = effective_lubrication_model
      ctrl%relax_pressure = relax_pressure
      ctrl%relax_temperature = relax_temperature
      ctrl%teff_limit = teff_limit_c + 273.15_dp
      ctrl%include_shaft_conduction = include_shaft_conduction
      ctrl%include_thermal_expansion = include_thermal_expansion

      report_filename = trim(report_file)
   end subroutine map_to_types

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

   pure function resolve_cavitation_model(model_in, enforce_cavitation) result(model_out)
      character(len=*), intent(in) :: model_in
      logical, intent(in) :: enforce_cavitation
      character(len=32) :: model_out
      character(len=32) :: token

      token = lower_ascii(model_in)

      select case (trim(token))
      case ('', '__auto__')
         if (enforce_cavitation) then
            model_out = 'jfo'
         else
            model_out = 'none'
         end if
      case ('jfo', 'elrod', 'elrod-adams', 'jfo/elrod-adams', 'jfo-elrod-adams')
         model_out = 'jfo'
      case ('none')
         model_out = 'none'
      case ('reynolds', 'reynolds_bc', 'swift_stieber', 'swift-stieber', 'obstacle')
         ! Obstaculo de pressao p >= p_cav (Reynolds/Swift-Stieber), SOR projetado.
         model_out = 'reynolds'
      case ('pressure_floor')
         model_out = 'jfo'
      case default
         if (enforce_cavitation) then
            model_out = 'jfo'
         else
            model_out = 'none'
         end if
      end select
   end function resolve_cavitation_model

   subroutine next_meaningful_line(iu, line, ios)
      integer,          intent(in)  :: iu
      character(len=*), intent(out) :: line
      integer,          intent(out) :: ios
      character(len=512) :: raw, cleaned

      line = ''
      do
         read(iu, '(A)', iostat=ios) raw
         if (ios /= 0) return
         cleaned = sanitize_line(raw)
         if (len_trim(cleaned) == 0) cycle
         line = cleaned
         ios = 0
         return
      end do
   end subroutine next_meaningful_line

   subroutine next_data_line(iu, line, ios)
      integer,          intent(in)  :: iu
      character(len=*), intent(out) :: line
      integer,          intent(out) :: ios
      character(len=512) :: raw, cleaned

      line = ''
      do
         read(iu, '(A)', iostat=ios) raw
         if (ios /= 0) then
            line = ''
            return
         end if
         cleaned = sanitize_line(raw)
         if (len_trim(cleaned) == 0) cycle
         if (cleaned(1:1) == '!') cycle
         if (cleaned(1:1) == '#') cycle
         line = cleaned
         ios = 0
         return
      end do
   end subroutine next_data_line

   pure function sanitize_line(raw) result(cleaned)
      character(len=*), intent(in) :: raw
      character(len=512) :: cleaned
      integer :: p
      cleaned = adjustl(raw)
      p = scan(cleaned, '!')
      if (p > 0) cleaned = cleaned(:p-1)
      cleaned = adjustl(cleaned)
   end function sanitize_line

   pure function strip_quotes(text) result(out)
      character(len=*), intent(in) :: text
      character(len=256) :: out
      character(len=256) :: tmp
      integer :: n
      tmp = adjustl(trim(text))
      n = len_trim(tmp)
      if (n >= 2) then
         if ((tmp(1:1) == char(34) .and. tmp(n:n) == char(34)) .or. &
             (tmp(1:1) == achar(39) .and. tmp(n:n) == achar(39))) then
            out = adjustl(tmp(2:n-1))
         else
            out = tmp
         end if
      else
         out = tmp
      end if
   end function strip_quotes

   subroutine parse_error(filename, block_name, ios, line)
      character(len=*), intent(in) :: filename, block_name, line
      integer,          intent(in) :: ios
      write(stderr,'(a)') 'ERROR: failed to parse positional input file.'
      write(stderr,'(a)') '  file  = '//trim(filename)
      write(stderr,'(a)') '  block = '//trim(block_name)
      write(stderr,'(a,i0)') '  iostat = ', ios
      write(stderr,'(a)') '  line  = '//trim(line)
      error stop 1
   end subroutine parse_error


   subroutine validate_raw_case(diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, n_pads, ex_um, ey_um, &
                                misalign_x, misalign_y, ntheta, nz, n_cases, speed_rpm_vec, load_x_vec, load_y_vec, &
                                p_inlet, p_outlet, p_cav, t_inlet_c, t_amb_c, isothermal_temp_c, teff_limit_c, &
                                mu_ref, rho_ref, cp_ref, k_ref, mu_min, rho_min, &
                                tol_reynolds, tol_energy, tol_outer_thd, omega_sor, &
                                max_iter_reynolds, max_iter_energy, max_outer_thd, &
                                epsilon_smooth_eq, epsilon_smooth_dyn, jfo_switch_model)
      !! P0.4 - validacao das entradas brutas, antes de qualquer grandeza derivada.
      real(dp),    intent(in) :: diameter_mm, length_mm, clearance_diam_mm, pad_arc_deg, ex_um, ey_um
      real(dp),    intent(in) :: misalign_x, misalign_y
      integer(i4), intent(in) :: n_pads, ntheta, nz, n_cases
      real(dp),    intent(in) :: speed_rpm_vec(:), load_x_vec(:), load_y_vec(:)
      real(dp),    intent(in) :: p_inlet, p_outlet, p_cav, t_inlet_c, t_amb_c, isothermal_temp_c, teff_limit_c
      real(dp),    intent(in) :: mu_ref, rho_ref, cp_ref, k_ref, mu_min, rho_min
      real(dp),    intent(in) :: tol_reynolds, tol_energy, tol_outer_thd, omega_sor
      integer(i4), intent(in) :: max_iter_reynolds, max_iter_energy, max_outer_thd
      real(dp),    intent(in) :: epsilon_smooth_eq, epsilon_smooth_dyn
      character(len=*), intent(in) :: jfo_switch_model

      logical :: ok_d, ok_l, ok_c, ok_a, ok_x, ok_y, ok_s, ok_lx, ok_ly
      integer(i4) :: k
      character(len=16) :: kbuf
      character(len=32) :: sw
      real(dp) :: e_um

      ! ---- geometria ----
      call check_positive('BEARING_DIAMETER', 'diameter_mm', diameter_mm, ok_d)
      call check_positive('BEARING_LENGTH', 'length_mm', length_mm, ok_l)
      call check_positive('BEARING_CLEARANCE', 'clearance_diam_mm', clearance_diam_mm, ok_c)
      if (ok_d .and. ok_c) then
         if (clearance_diam_mm >= diameter_mm) then
            call validation_fail('BEARING_CLEARANCE', 'clearance_diam_mm must be smaller than diameter_mm.')
            ok_c = .false.
         end if
      end if
      call check_positive('BEARING_PAD_ARC', 'pad_arc_deg', pad_arc_deg, ok_a)
      if (n_pads < 1_i4) then
         call validation_fail('BEARING_N_PADS', 'n_pads must be >= 1.')
      else if (ok_a) then
         if (real(n_pads, dp) * pad_arc_deg > 360.0_dp + 1.0e-9_dp) then
            call validation_fail('BEARING_PAD_ARC', 'n_pads * pad_arc_deg exceeds 360 degrees.')
         end if
      end if
      call check_finite('BEARING_SEED_ECCENTRICITY', 'ex_um', ex_um, ok_x)
      call check_finite('BEARING_SEED_ECCENTRICITY', 'ey_um', ey_um, ok_y)
      if (ok_x .and. ok_y .and. ok_c) then
         e_um = sqrt(ex_um * ex_um + ey_um * ey_um)
         if (e_um >= 0.5_dp * clearance_diam_mm * 1000.0_dp) then
            call validation_fail('BEARING_SEED_ECCENTRICITY', &
                                 'initial eccentricity (ex_um, ey_um) lies outside the clearance circle (h_min <= 0).')
         end if
      end if
      call check_finite('BEARING_MISALIGNMENT', 'misalign_x', misalign_x)
      call check_finite('BEARING_MISALIGNMENT', 'misalign_y', misalign_y)

      ! ---- malha (limites de recurso) ----
      if (ntheta < 8_i4 .or. ntheta > max_ntheta) call validation_fail('MESH_NTHETA', 'ntheta must be in [8, 2048].')
      if (nz < 4_i4 .or. nz > max_nz)             call validation_fail('MESH_NZ', 'nz must be in [4, 512].')

      ! ---- operacao ----
      do k = 1, min(n_cases, int(size(speed_rpm_vec), i4))
         write(kbuf,'(i0)') k
         call check_finite('OPERATING_SPEED', 'speed_rpm_vec('//trim(kbuf)//')', speed_rpm_vec(k), ok_s)
         if (ok_s) then
            if (speed_rpm_vec(k) == 0.0_dp) then
               call validation_fail('OPERATING_SPEED', 'speed_rpm_vec('//trim(kbuf)// &
                                    ') = 0: no hydrodynamic film at zero speed (not replaced by a default).')
            end if
         end if
         call check_finite('OPERATING_LOAD', 'load_x_vec('//trim(kbuf)//')', load_x_vec(k), ok_lx)
         call check_finite('OPERATING_LOAD', 'load_y_vec('//trim(kbuf)//')', load_y_vec(k), ok_ly)
         if (ok_lx .and. ok_ly) then
            if (load_x_vec(k) == 0.0_dp .and. load_y_vec(k) == 0.0_dp) then
               call validation_fail('OPERATING_LOAD', 'load vector of case '//trim(kbuf)// &
                                    ' is zero (not replaced by a default).')
            end if
         end if
      end do
      call check_positive('OPERATING_PRESSURE', 'p_inlet [Pa abs]', p_inlet)
      call check_positive('OPERATING_PRESSURE', 'p_outlet [Pa abs]', p_outlet)
      call check_finite('SOLVER_P_CAV', 'p_cav [Pa abs]', p_cav, ok_s)
      if (ok_s) then
         if (p_cav < 0.0_dp) call validation_fail('SOLVER_P_CAV', 'p_cav must be >= 0 (absolute pressure).')
      end if
      call check_range('OPERATING_TEMPERATURE', 't_inlet_c', t_inlet_c, -273.15_dp, 1.0e4_dp)
      call check_range('OPERATING_TEMPERATURE', 't_amb_c', t_amb_c, -273.15_dp, 1.0e4_dp)
      call check_finite('SOLVER_TEMPERATURE', 'isothermal_temp_c', isothermal_temp_c, ok_s)
      if (ok_s) then
         ! -999 = nao informado
         if (isothermal_temp_c /= -999.0_dp) then
            call check_range('SOLVER_TEMPERATURE', 'isothermal_temp_c', isothermal_temp_c, -273.15_dp, 1.0e4_dp)
         end if
      end if
      call check_range('SOLVER_TEMPERATURE', 'teff_limit_c', teff_limit_c, -273.15_dp, 1.0e4_dp)

      ! ---- lubrificante ----
      call check_positive('OIL_VISCOSITY', 'mu_ref [Pa.s]', mu_ref)
      call check_positive('OIL_DENSITY', 'rho_ref [kg/m3]', rho_ref)
      call check_positive('OIL_CP', 'cp_ref [J/kg/K]', cp_ref)
      call check_positive('OIL_CONDUCTIVITY', 'k_ref [W/m/K]', k_ref)
      call check_positive('OIL_VISCOSITY', 'mu_min [Pa.s]', mu_min)
      call check_positive('OIL_DENSITY', 'rho_min [kg/m3]', rho_min)

      ! ---- controles numericos ----
      call check_range('SOLVER_TOLERANCE', 'tol_reynolds', tol_reynolds, 9.9e-16_dp, 1.0e-1_dp)
      call check_range('SOLVER_TOLERANCE', 'tol_energy', tol_energy, 9.9e-16_dp, 1.0e-1_dp)
      call check_range('SOLVER_TOLERANCE', 'tol_outer_thd', tol_outer_thd, 9.9e-16_dp, 1.0e-1_dp)
      call check_range('SOLVER_RELAXATION', 'omega_sor', omega_sor, 0.0_dp, 2.0_dp)
      if (max_iter_reynolds < 1_i4) call validation_fail('SOLVER_ITERATIONS', 'max_iter_reynolds must be >= 1.')
      if (max_iter_energy < 1_i4)   call validation_fail('SOLVER_ITERATIONS', 'max_iter_energy must be >= 1.')
      if (max_outer_thd < 1_i4)     call validation_fail('SOLVER_ITERATIONS', 'max_outer_thd must be >= 1.')
      call check_range('QUALIFICATION_EPS', 'epsilon_smooth_eq', epsilon_smooth_eq, 0.0_dp, 1.0_dp)
      call check_range('QUALIFICATION_EPS', 'epsilon_smooth_dyn', epsilon_smooth_dyn, 0.0_dp, 1.0_dp)
      sw = lower_ascii(jfo_switch_model)
      if (trim(sw) /= 'elrod_nodal' .and. trim(sw) /= 'legacy_symmetric') then
         call validation_fail('QUALIFICATION_JFO_SWITCH', "jfo_switch_model must be 'elrod_nodal' or 'legacy_symmetric'.")
      end if
   end subroutine validate_raw_case

end module mod_namelist_io
