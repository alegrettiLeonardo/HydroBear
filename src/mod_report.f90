module mod_report
   use mod_kinds,     only : dp, i4, stdout
   use mod_constants, only : zero, tiny_real, twopi
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                             film_state_t, performance_results_t, dynamic_coeffs_t
   use mod_clearance_din, only : lookup_psim_din, lookup_cd_range_din, bore_shape_label, speed_band_label
   use mod_oil_props,     only : viscosity_oil, normalize_oil_grade
   use mod_turbulence,    only : turbulence_is_active, turbulence_model_label
   use mod_catalog,       only : normalize_catalog_code
   use mod_kc_canonical,  only : kc_load_frame, attitude_angle_deg, load_frame_displacements
   implicit none
   private

   type :: case_report_t
      real(dp) :: speed_rpm = zero
      real(dp) :: load_x = zero, load_y = zero
      real(dp) :: ex_c = zero, ey_c = zero
      real(dp) :: mass_flow_kg_s = zero
      real(dp) :: fx_reaction = zero, fy_reaction = zero
      real(dp) :: pfr_kw = zero, keq = zero, wfr = zero
      real(dp) :: torque_nm = zero, pmax_bar = zero, teff_c = zero, tmax_c = zero
      real(dp) :: tin_k = zero, teff_k = zero, ploss_w = zero, qh_w = zero, qs_w = zero, res_w = zero
      real(dp) :: teff_visc_c = zero
      real(dp) :: tmean_wall_c = zero
      real(dp) :: tmax_wall_c = zero
      real(dp) :: q_leak_lmin = zero
      real(dp) :: q_recirc_lmin = zero
      real(dp) :: q_supply_eff_lmin = zero
      real(dp) :: t_base_c = zero
      real(dp) :: t_in_eff_c = zero
      real(dp) :: alpha_co = zero
      real(dp) :: h_equiv = zero
      real(dp) :: r_total_eq = zero
      real(dp) :: heat_exchange_area_m2 = zero
      real(dp) :: heat_area_factor = zero
      real(dp) :: v_surface_mps = zero
      real(dp) :: qs_model = zero
      real(dp) :: qs_base = zero
      real(dp) :: qs_speed_factor = zero
      real(dp) :: qs_shell_factor = zero
      real(dp) :: qs_size_factor = zero
      real(dp) :: qs_area_factor = zero
      real(dp) :: qs_natural_raw = zero
      real(dp) :: qs_natural_limited = zero
      real(dp) :: qs_legacy_equiv = zero
      real(dp) :: qs_ratio_legacy = zero
      real(dp) :: h_conv_natural = zero
      real(dp) :: Ra_natural = zero
      real(dp) :: Nu_natural = zero
      real(dp) :: A_boundary_used = zero
      real(dp) :: T_ref_qs = zero
      real(dp) :: t_inlet_c = zero, t_amb_c = zero, oil_iso_vg = zero
      character(len=32) :: thermal_qs_model = 'natural_ra'
      real(dp) :: thermal_nat_C = 0.07_dp
      real(dp) :: thermal_nat_n = 0.25_dp
      real(dp) :: thermal_nat_qs_ratio_min = 0.50_dp
      real(dp) :: thermal_nat_qs_ratio_max = 1.50_dp
      real(dp) :: kxx = zero, kxy = zero, kyx = zero, kyy = zero
      real(dp) :: cxx = zero, cxy = zero, cyx = zero, cyy = zero
      real(dp) :: fr_kN = zero, uj = zero, pqr_mpa = zero
      real(dp) :: eps = zero, beta_deg = zero, sx_mm = zero, sy_mm = zero, hrmin_mm = zero
      real(dp) :: cd_mm = zero, psim = zero
      real(dp) :: cd_eff_mm = zero
      real(dp) :: cd_catalog_mm = zero
      real(dp) :: so = zero
      real(dp) :: mu_eff_pas = zero
      real(dp) :: teff_lim_c = 93.0_dp
      logical  :: warn_teff = .false., warn_hrmin = .false., warn_no_load = .false.
      real(dp) :: psim_ref_din = -1.0_dp
      real(dp) :: cd_min_din_mm = -1.0_dp
      real(dp) :: cd_max_din_mm = -1.0_dp
      real(dp) :: ref_speed_rpm = zero
      real(dp) :: ref_surface_speed = zero
      logical  :: din_reference_found = .false.
      logical  :: din_cd_range_found = .false.
      logical  :: din_clearance_in_range = .false.
      real(dp) :: c11 = zero, c12 = zero, c21 = zero, c22 = zero
      real(dp) :: d11 = zero, d12 = zero, d21 = zero, d22 = zero
      real(dp) :: fd_dx = zero, fd_dy = zero, fd_dv = zero
      ! P0.3/P0.5: validade da matriz e do referencial da carga
      logical  :: kc_valid = .false., kc_evaluated = .false., kc_frame_ok = .false.
      ! Turbulence field summary (laminar baseline: kth=kz=12, re=0,
      ! n_turbulent_cells=0).
      real(dp) :: re_turb_min = zero, re_turb_mean = zero, re_turb_max = zero
      real(dp) :: kth_min = 12.0_dp, kth_mean = 12.0_dp, kth_max = 12.0_dp
      real(dp) :: kz_min  = 12.0_dp, kz_mean  = 12.0_dp, kz_max  = 12.0_dp
      integer(i4) :: n_active_cells = 0
      integer(i4) :: n_turbulent_cells = 0
   end type case_report_t

    public :: init_report
    public :: append_report_row
    public :: finalize_report
    public :: write_thermal_diagnostics_csv

   logical, save :: stdout_mode = .false.
   integer(i4), save :: n_alloc = 0, n_stored = 0, saved_n_pads = 0, saved_lubrication_model = 1
   real(dp), save :: saved_teff_limit_c = 90.0_dp
   real(dp), save :: saved_ref_speed_rpm = zero
   real(dp), save :: saved_p_cav = 101325.0_dp
   character(len=32), save :: saved_cavitation_model = 'jfo'
   character(len=32), save :: saved_thermal_model = 'thd'
   real(dp), save :: saved_isothermal_temp = -1.0_dp
   type(case_report_t), allocatable, save :: cases(:)
   type(bearing_geom_t), save :: base_geom
   type(operating_cond_t), save :: base_op
   type(oil_prop_t), save :: base_oil
   character(len=256), save :: saved_filename = 'weg_jb_report.out'
   character(len=256), save :: saved_dyn_filename = 'weg_jb_dynamic_matrices.out'
    ! Gate I1: insulated spherical seating state (snapshot for report)
    logical, save  :: saved_bearing_insulated = .false.
    real(dp), save :: saved_insulated_factor  = 0.70_dp
    real(dp), save :: saved_shell_thickness_m = 0.020_dp
    real(dp), save :: saved_shell_conductivity = 46.0_dp
    real(dp), save :: saved_h_ext             = 10.0_dp
    logical, save  :: saved_use_external_convection = .true.
    ! Gate 9S: catalog heat exchange area (snapshot for report)
    logical, save  :: saved_use_catalog_heat_area   = .false.
    real(dp), save :: saved_heat_exchange_area_m2   = 0.0_dp
    real(dp), save :: saved_journal_area_m2         = 0.0_dp
    real(dp), save :: saved_heat_area_factor        = 1.0_dp
    character(len=64), save :: saved_size_token     = ''

contains

   pure function it7_tolerance_um(diameter_mm) result(it7)
      !! -----------------------------------------------------------------
      !! ISO 286-1:2010 — IT7 fundamental tolerance by nominal diameter.
      !! Returns the tolerance in micrometres [µm].
      !! Used for H7 basic hole system: ES_H7 = +IT7, EI_H7 = 0.
      !! -----------------------------------------------------------------
      real(dp), intent(in) :: diameter_mm
      real(dp) :: it7

      if      (diameter_mm <=   3.0_dp) then;  it7 = 10.0_dp
      else if (diameter_mm <=   6.0_dp) then;  it7 = 12.0_dp
      else if (diameter_mm <=  10.0_dp) then;  it7 = 15.0_dp
      else if (diameter_mm <=  18.0_dp) then;  it7 = 18.0_dp
      else if (diameter_mm <=  30.0_dp) then;  it7 = 21.0_dp
      else if (diameter_mm <=  50.0_dp) then;  it7 = 25.0_dp
      else if (diameter_mm <=  80.0_dp) then;  it7 = 30.0_dp
      else if (diameter_mm <= 120.0_dp) then;  it7 = 35.0_dp
      else if (diameter_mm <= 180.0_dp) then;  it7 = 40.0_dp
      else if (diameter_mm <= 250.0_dp) then;  it7 = 46.0_dp
      else if (diameter_mm <= 315.0_dp) then;  it7 = 52.0_dp
      else if (diameter_mm <= 400.0_dp) then;  it7 = 57.0_dp
      else if (diameter_mm <= 500.0_dp) then;  it7 = 63.0_dp
      else;                                    it7 = 70.0_dp
      end if
   end function it7_tolerance_um


   pure function oil_grade_label(name) result(label)
      character(len=*), intent(in) :: name
      character(len=32) :: label
      label = adjustl(trim(name))
      if (len_trim(label) == 0) label = 'GENERIC'
   end function oil_grade_label

   pure function lubrication_label(model) result(label)
      integer(i4), intent(in) :: model
      character(len=48) :: label
      select case (model)
      case (2)
         label = 'self-lubrication / housing convection'
      case default
         label = 'forced lubrication'
      end select
   end function lubrication_label


   pure function lubrication_model_detail(model) result(label)
      integer(i4), intent(in) :: model
      character(len=64) :: label
      select case (model)
      case (2)
         label = '2 (oil bath / sump cooling)'
      case (1)
         label = '1 (forced lubrication)'
      case default
         write(label,'(i0)') model
      end select
   end function lubrication_model_detail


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


   pure function cavitation_model_description(model_tag) result(label)
      character(len=*), intent(in) :: model_tag
      character(len=64) :: label
      character(len=32) :: token

      token = lower_ascii(model_tag)
      if (trim(token) == 'none') then
         label = 'none / full-film Reynolds'
      else if (trim(token) == 'reynolds') then
         label = 'Reynolds / Swift-Stieber (pressure obstacle)'
      else
         label = 'JFO / Elrod-Adams'
      end if
   end function cavitation_model_description

   pure subroutine split_catalog_label(code, model_label, size_label)
      character(len=*), intent(in)  :: code
      character(len=*), intent(out) :: model_label
      character(len=*), intent(out) :: size_label
      character(len=64) :: token
      integer :: p

      model_label = 'MANUAL'
      size_label  = '-'
      token = normalize_catalog_code(code)
      if (len_trim(token) == 0 .or. token == 'NONE') return
      if (index(token, 'RENK_') == 1) token = token(6:)
      if (index(token, 'MIBA_') == 1) token = token(6:)
      p = index(token, '_')
      if (p > 1) then
         model_label = adjustl(trim(token(:p-1)))
         size_label  = adjustl(trim(token(p+1:)))
      else
         model_label = adjustl(trim(token))
      end if
   end subroutine split_catalog_label

   subroutine fill_din_clearance_reference(rec, geom)
      type(case_report_t), intent(inout) :: rec
      type(bearing_geom_t), intent(in)   :: geom

      rec%ref_speed_rpm          = geom%din_ref_speed_rpm
      rec%ref_surface_speed      = geom%din_ref_surface_speed
      rec%psim_ref_din           = geom%psim_ref_din
      rec%cd_min_din_mm          = geom%cd_min_din_mm
      rec%cd_max_din_mm          = geom%cd_max_din_mm
      rec%cd_catalog_mm          = 2.0_dp * geom%clearance_catalog_cold_rad * 1000.0_dp
      rec%din_reference_found    = geom%din_reference_found
      rec%din_cd_range_found     = geom%din_cd_range_found
      rec%din_clearance_in_range = geom%din_clearance_in_range
   end subroutine fill_din_clearance_reference

   pure function calc_id_from_geom(geom) result(label)
      type(bearing_geom_t), intent(in) :: geom
      character(len=64) :: label
      write(label,'(i0,a)') geom%n_pads, ' pad ( 0 pocket) Default data'
   end function calc_id_from_geom

   pure function bearing_designation(geom) result(label)
      type(bearing_geom_t), intent(in) :: geom
      character(len=64) :: label
      character(len=32) :: model_label, size_label

      if (trim(normalize_catalog_code(geom%catalog_code)) /= 'NONE' .and. len_trim(geom%catalog_code) > 0) then
         call split_catalog_label(geom%catalog_code, model_label, size_label)
         write(label,'(a,1x,a,1x,a)') 'HydroBear', trim(model_label), trim(size_label)
      else
         label = 'HydroBear Journal Bearing'
      end if
   end function bearing_designation

   pure function dynamic_report_filename(filename) result(name_out)
      character(len=*), intent(in) :: filename
      character(len=256) :: name_out

      name_out = trim(filename)//'.dynamic_matrices.out'
   end function dynamic_report_filename

   subroutine init_report(filename, geom, op, oil, ctrl, terminal_only, solid)
      character(len=*),       intent(in) :: filename
      type(bearing_geom_t),   intent(in) :: geom
      type(operating_cond_t), intent(in) :: op
      type(oil_prop_t),       intent(in) :: oil
      type(solver_control_t),  intent(in) :: ctrl
      logical, optional,      intent(in) :: terminal_only
      type(solid_thermal_t), optional, intent(in) :: solid

      integer(i4) :: iu
      character(len=32) :: oil_label, bearing_model, bearing_size
      character(len=64) :: lub_model_detail
      logical :: to_stdout

      to_stdout = .false.
      if (present(terminal_only)) to_stdout = terminal_only

      stdout_mode = to_stdout
      saved_filename = trim(filename)
      saved_dyn_filename = dynamic_report_filename(trim(filename))
      base_geom = geom
      base_op = op
      ! N0 (design speed) is stored in geom by apply_din_clearance_policy.
      ! Use it directly instead of deriving from the sweep.
      saved_ref_speed_rpm = geom%din_ref_speed_rpm
      if (saved_ref_speed_rpm <= zero) then
         if (op%n_cases > 0) then
            saved_ref_speed_rpm = op%speed_rpm_vec(1)
         else
            saved_ref_speed_rpm = op%speed_rpm
         end if
      end if
      base_oil = oil
      saved_n_pads = geom%n_pads
      saved_teff_limit_c = ctrl%teff_limit - 273.15_dp
      saved_p_cav = ctrl%p_cav
      saved_cavitation_model = lower_ascii(ctrl%cavitation_model)
      saved_thermal_model = lower_ascii(ctrl%thermal_model)
      saved_isothermal_temp = ctrl%isothermal_temp
      if (len_trim(saved_cavitation_model) == 0) then
         if (ctrl%enforce_cavitation) then
            saved_cavitation_model = 'jfo'
         else
            saved_cavitation_model = 'none'
         end if
      end if
      if (op%forced_lubrication) then
         saved_lubrication_model = 1_i4
      else
         saved_lubrication_model = 2_i4
      end if

      ! Gate I1: snapshot insulated-seating state and shell properties for the
      ! report. When `solid` is not provided (older call sites), the defaults
      ! initialised at module level are used and the insulation block prints as
      ! "no" — matching pre-Gate-I1 behaviour.
      if (present(solid)) then
         saved_bearing_insulated        = solid%bearing_insulated
         saved_insulated_factor         = solid%insulated_heat_transfer_factor
         saved_shell_thickness_m        = solid%shell_thickness
         saved_shell_conductivity       = solid%shell_conductivity
         saved_h_ext                    = solid%h_ext
         saved_use_external_convection  = solid%use_external_convection
         ! Gate 9S: snapshot catalog heat area audit data
         saved_use_catalog_heat_area    = solid%use_catalog_heat_area
         saved_heat_exchange_area_m2    = geom%heat_exchange_area_m2
         saved_journal_area_m2          = acos(-1.0_dp) * geom%diameter * geom%length
         saved_heat_area_factor         = solid%heat_area_factor
      end if
      call split_catalog_label(geom%catalog_code, bearing_model, bearing_size)
      saved_size_token = trim(bearing_size)
      n_alloc = max(1_i4, op%n_cases)
      n_stored = 0
      if (allocated(cases)) deallocate(cases)
      allocate(cases(n_alloc))

      if (to_stdout) return

      oil_label = oil_grade_label(oil%name)
      call split_catalog_label(geom%catalog_code, bearing_model, bearing_size)
      lub_model_detail = lubrication_model_detail(saved_lubrication_model)
      iu = 20
      open(unit=iu, file=trim(filename), action='write', status='replace')
      write(iu,'(a)') '+=======================================================================================================================================================================================================+'
      write(iu,'(a)') '| WEG_jb - MULTI-CASE THD JOURNAL BEARING SUMMARY                                                                                                                                               |'
      write(iu,'(a)') '+=======================================================================================================================================================================================================+'
      write(iu,'(a)') '| * STANDARD BEARING CALCULATION UNDER STEADY-STATE CONDITIONS *                                                                                                                                |'
      write(iu,'(a)') '+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+'
      write(iu,'(a)') '| DATA OF COMPLETE BEARING - PLEASE COMPARE WITH THE PROJECT DATA ALWAYS!                                                                                                                       |'
      write(iu,'(a,f9.3,a,f9.3,a,f10.3,a,i0)') &
         '| Geometry: D=', geom%diameter*1000.0_dp, ' mm  L=', geom%length*1000.0_dp, ' mm  C_d=', 2.0_dp*geom%clearance_rad*1000.0_dp, ' mm  Pads=', geom%n_pads
      write(iu,'(a,a,a,a)') &
         '| Bearing: model=', trim(bearing_model), '  size=', trim(bearing_size)
      write(iu,'(a,a,a)') &
         '| Lubrication model: ', trim(lub_model_detail), ''
      write(iu,'(a,a,a)') &
         '| Cavitation model: ', trim(cavitation_model_description(saved_cavitation_model)), ''
      write(iu,'(a,a)') '| Thermal model = ', trim(saved_thermal_model)
      if (trim(saved_thermal_model) == 'isothermal') then
         if (saved_isothermal_temp > zero) then
            write(iu,'(a,f10.3,a)') '| Isothermal film temperature = ', saved_isothermal_temp - 273.15_dp, ' C'
         else
            write(iu,'(a)') '| Isothermal film temperature = t_inlet_c'
         end if
      end if
      if (is_cavitation_active(ctrl)) then
         write(iu,'(a,es12.4,a)') '| p_cav reference: ', saved_p_cav, ' Pa'
      end if
      if (turbulence_is_active(ctrl)) then
         write(iu,'(a)') '| TURBULENCE MODEL'
         write(iu,'(a)')         '|   Include turbulence        : true'
         write(iu,'(a,a)')       '|   Turbulence model          : ', trim(turbulence_model_label(ctrl))
         write(iu,'(a,f10.2)')   '|   Re transition             : ', ctrl%re_turb_transition
         write(iu,'(a,f10.2)')   '|   Re full turbulent         : ', ctrl%re_turb_full
         write(iu,'(a,f10.2)')   '|   k_theta max limit         : ', ctrl%ktheta_max
         write(iu,'(a,f10.2)')   '|   k_z     max limit         : ', ctrl%kz_max
         if (ctrl%turbulence_smooth_transition) then
            write(iu,'(a)')      '|   Smooth transition         : true (cubic Hermite smoothstep)'
         else
            write(iu,'(a)')      '|   Smooth transition         : false (linear blend)'
         end if
         write(iu,'(a)') '|   Couette wall shear        : laminar (Phase 1 - mu*U/h kept untouched)'
         write(iu,'(a)') '|   Poiseuille mobility       : anisotropic h^3/(k*mu) in Reynolds, energy, integrals'
      else
         write(iu,'(a)') '| TURBULENCE MODEL'
         write(iu,'(a)') '|   Turbulence model          : none (laminar Reynolds, k_theta=k_z=12)'
      end if
      write(iu,'(a,a,a,f10.3,a,f10.3,a)') &
         '| Oil: ISO/Name=', trim(oil_label), '  Tin=', op%t_inlet-273.15_dp, ' C  Tamb=', op%t_amb-273.15_dp, ' C'
      write(iu,'(a,f8.1,a)') '| Design speed (N0): ', saved_ref_speed_rpm, ' rpm'
      if (geom%din_cd_range_found) then
         write(iu,'(a,f7.3,a,f8.3,a,f8.3,a,f8.3,a)') &
            '| DIN 31698: psim=', geom%psim_ref_din*1.0e3_dp, ' E-3  CDmin=', geom%cd_min_din_mm, &
            ' mm  CDmax=', geom%cd_max_din_mm, ' mm  CD(adopted)=', 2.0_dp*geom%clearance_rad*1000.0_dp, ' mm'
      end if
      write(iu,'(a,a)') '| Clearance policy: ', trim(geom%clearance_policy)
      if (saved_use_catalog_heat_area) then
         write(iu,'(a,a)')      '| Catalog heat exchange    : active'
         write(iu,'(a,a)')      '|   size_token             = ', trim(saved_size_token)
         write(iu,'(a,es12.5,a)') '|   heat_exchange_area_m2  = ', saved_heat_exchange_area_m2, ' m2'
         write(iu,'(a,es12.5,a)') '|   journal_area_m2        = ', saved_journal_area_m2, ' m2'
         write(iu,'(a,es12.5)')   '|   heat_area_factor       = ', saved_heat_area_factor
      else
         write(iu,'(a,a)')      '| Catalog heat exchange    : off (geometry-alone mode)'
      end if
      write(iu,'(a,i0)') '| Cases: ', op%n_cases
      write(iu,'(a)') '+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+'
      write(iu,'(a)') '| MULTI-CASE SWEEP SUMMARY                                                                                                                                                                        |'
      write(iu,'(a)') '+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+'
      write(iu,'(a)') '|   RPM   |    Wx    |    Wy    |   ex    |   ey    |  hmin  |  Pmax  | Tmean  |  Tmax  |     Kxx     |     Kxy     |     Kyx     |     Kyy     |     Cxx     |     Cxy     |     Cyx     |     Cyy     |'
      write(iu,'(a)') '|   -     |    N     |    N     |   mm    |   mm    |   mm   |  MPa   |   C    |   C    |   kN/mm     |   kN/mm     |   kN/mm     |   kN/mm     |   kNs/mm    |   kNs/mm    |   kNs/mm    |   kNs/mm    |'
      write(iu,'(a)') '+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+'
      close(iu)

      call init_dynamic_matrix_report(saved_dyn_filename)
   end subroutine init_report

   subroutine append_report_row(filename, geom, mesh, op, oil, solid, ctrl, state, perf, dyn, fx, fy, terminal_only)
      character(len=*),            intent(in) :: filename
      type(bearing_geom_t),        intent(in) :: geom
      type(mesh_t),                intent(in) :: mesh
      type(operating_cond_t),      intent(in) :: op
      type(oil_prop_t),            intent(in) :: oil
      type(solid_thermal_t),       intent(in) :: solid
      type(solver_control_t),      intent(in) :: ctrl
      type(film_state_t),          intent(in) :: state
      type(performance_results_t), intent(in) :: perf
      type(dynamic_coeffs_t),      intent(in) :: dyn
      real(dp),                    intent(in) :: fx, fy
      logical, optional,           intent(in) :: terminal_only

      integer(i4) :: iu, i, j, n_active
      logical :: to_stdout
      real(dp) :: rho_mean, area_cell, qh, qs, qres, a_cross, l_eff, c_shaft
      real(dp) :: clearance, ex_c, ey_c, fr, ecc_mag, beta_deg, mass_flow_kg_s
      type(case_report_t) :: rec

      to_stdout = stdout_mode
      if (present(terminal_only)) to_stdout = terminal_only

      n_active = 0
      rho_mean = oil%rho_ref
      if (allocated(state%rho)) then
         n_active = count(mesh%active)
         if (n_active > 0) rho_mean = sum(state%rho, mask=mesh%active) / real(n_active, dp)
      end if

      qh = zero
      if (allocated(state%q_wall)) then
         area_cell = geom%radius * mesh%dtheta * mesh%dz
         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               if (.not. mesh%active(i,j)) cycle
               qh = qh + state%q_wall(i,j) * area_cell
            end do
         end do
      end if

      qs = zero
      if (ctrl%include_shaft_conduction) then
         a_cross = acos(-1.0_dp) * geom%radius**2
         l_eff   = 1.5_dp * geom%diameter
         c_shaft = (46.0_dp * a_cross) / max(l_eff, 1.0e-12_dp)
         qs      = c_shaft * max(perf%tmean_film - op%t_amb, zero)
      end if

      qres = zero
      clearance = max(geom%clearance_rad, tiny_real)
      ex_c = perf%ecc_x / clearance
      ey_c = -perf%ecc_y / clearance
      fr = sqrt(op%load_x*op%load_x + op%load_y*op%load_y)
      ecc_mag = sqrt(perf%ecc_x*perf%ecc_x + perf%ecc_y*perf%ecc_y)
      if (ecc_mag > tiny_real) then
         rec%keq = fr / ecc_mag
      else
         rec%keq = zero
      end if
      ! beta: da direcao da carga externa ate a excentricidade, no sentido da rotacao
      ! (mod_kc_canonical). Antes: atan2(|ex|,|ey|), que descartava o quadrante.
      beta_deg = attitude_angle_deg(op%load_x, op%load_y, op%omega, perf%ecc_x, perf%ecc_y)
      mass_flow_kg_s = perf%flow_inlet * rho_mean

      rec%speed_rpm = op%speed_rpm
      rec%load_x = op%load_x
      rec%load_y = op%load_y
      rec%ex_c = ex_c
      rec%ey_c = ey_c
      rec%mass_flow_kg_s = mass_flow_kg_s
      rec%fx_reaction = fx
      rec%fy_reaction = fy
      rec%pfr_kw = perf%power_loss / 1000.0_dp
      rec%wfr = zero
      if (abs(op%omega) > tiny_real) then
         rec%torque_nm = perf%power_loss / op%omega
      else
         rec%torque_nm = zero
      end if
      rec%pmax_bar = perf%pmax * 1.0e-5_dp
      rec%teff_c = perf%tmean_film - 273.15_dp
      rec%tmax_c = perf%tmax_film - 273.15_dp
      rec%tin_k = perf%tmean_film
      rec%teff_k = perf%tmean_film
      rec%teff_visc_c = perf%teff_visc - 273.15_dp
      rec%tmean_wall_c = perf%tmean_wall - 273.15_dp
      rec%tmax_wall_c = perf%tmax_wall - 273.15_dp
      rec%q_leak_lmin = perf%q_leak * 60.0_dp * 1000.0_dp
      rec%q_recirc_lmin = perf%q_recirc * 60.0_dp * 1000.0_dp
      rec%q_supply_eff_lmin = perf%q_supply_eff * 60.0_dp * 1000.0_dp
      rec%t_base_c = perf%t_base - 273.15_dp
      rec%t_in_eff_c = perf%t_in_eff - 273.15_dp
      rec%alpha_co = perf%alpha_co
      rec%h_equiv = perf%h_equiv
      rec%r_total_eq = perf%r_total_eq
      rec%heat_exchange_area_m2 = perf%heat_exchange_area_m2
      rec%heat_area_factor = perf%heat_area_factor
      rec%v_surface_mps = perf%v_surface_mps
      rec%qs_model = perf%qs_model
      rec%qs_base = perf%qs_base
      rec%qs_speed_factor = perf%qs_speed_factor
      rec%qs_shell_factor = perf%qs_shell_factor
      rec%qs_size_factor = perf%qs_size_factor
      rec%qs_area_factor = perf%qs_area_factor
      rec%qs_natural_raw = perf%qs_natural_raw
      rec%qs_natural_limited = perf%qs_natural_limited
      rec%qs_legacy_equiv = perf%qs_legacy_equiv
      rec%qs_ratio_legacy = perf%qs_ratio_legacy
      rec%h_conv_natural = perf%h_conv_natural
      rec%Ra_natural = perf%Ra_natural
      rec%Nu_natural = perf%Nu_natural
      rec%A_boundary_used = perf%A_boundary_used
      rec%T_ref_qs = perf%T_ref_qs
      rec%thermal_qs_model = ctrl%thermal_qs_model
      rec%thermal_nat_C = ctrl%thermal_nat_C
      rec%thermal_nat_n = ctrl%thermal_nat_n
      rec%thermal_nat_qs_ratio_min = ctrl%thermal_nat_qs_ratio_min
      rec%thermal_nat_qs_ratio_max = ctrl%thermal_nat_qs_ratio_max
      rec%t_inlet_c = op%t_inlet - 273.15_dp
      rec%t_amb_c = op%t_amb - 273.15_dp
      rec%oil_iso_vg = real(oil%iso_vg, dp)
      rec%ploss_w = perf%power_loss
      rec%qh_w = qh
      rec%qs_w = qs
      rec%res_w = qres
      rec%kxx = dyn%kxx; rec%kxy = dyn%kxy; rec%kyx = dyn%kyx; rec%kyy = dyn%kyy
      rec%cxx = dyn%cxx; rec%cxy = dyn%cxy; rec%cyx = dyn%cyx; rec%cyy = dyn%cyy
      rec%fr_kN = fr / 1000.0_dp
      rec%uj = geom%radius * op%omega
      rec%pqr_mpa = fr / max(geom%diameter * geom%length, tiny_real) * 1.0e-6_dp
      rec%eps = ecc_mag / clearance
      rec%beta_deg = beta_deg
      block
         real(dp) :: s1_m, s2_m
         logical  :: frame_ok
         call load_frame_displacements(op%load_x, op%load_y, op%omega, perf%ecc_x, perf%ecc_y, s1_m, s2_m, frame_ok)
         rec%sx_mm = s1_m * 1000.0_dp
         rec%sy_mm = s2_m * 1000.0_dp
      end block
      rec%hrmin_mm = perf%hmin * 1000.0_dp
      rec%cd_mm = 2.0_dp * geom%clearance_rad * 1000.0_dp
      rec%cd_eff_mm = 2.0_dp * max(perf%clearance_eff, geom%clearance_rad) * 1000.0_dp
      rec%psim = (2.0_dp * geom%clearance_rad) / max(geom%diameter, tiny_real)
      call fill_din_clearance_reference(rec, geom)
      ! ---- SBCalc indicators: So computed from effective film viscosity ----
      ! Sommerfeld number (DIN 31657 / ISO 7902 convention):
      !   So = pqr * psi_m^2 / (mu_eff * omega)
      ! Units:
      !   pqr  [Pa]   = |Fr| / (D[m] * B[m])
      !   psi_m [-]   = CD[m] / D[m]   (mean RELATIVE clearance, dimensionless)
      !   mu_eff [Pa s] = oil viscosity at the viscosity-equivalent effective
      !                   film temperature Teff_visc [K] (from THD solver)
      !   omega [rad/s] = 2*pi*N/60
      ! Earlier we tried to recover mu_eff by inverting Petroff (Pf = mu*omega^2*pi*D*L*R/C).
      ! Petroff assumes a full concentric 360 deg film at uniform viscosity and is
      ! NOT a valid inverse model for a loaded finite-width bearing with
      ! non-uniform film, THD coupling, and possible cavitation. The inferred
      ! mu_eff was systematically too small and So was an order of magnitude
      ! too large. Using viscosity_oil(T_eff_visc) directly is consistent with
      ! the THD field and the SBCalc convention.
      block
         real(dp) :: psi_m, mu_eff, t_for_mu
         integer  :: grade
         psi_m = 2.0_dp * geom%clearance_rad / max(geom%diameter, tiny_real)
         t_for_mu = perf%teff_visc
         if (t_for_mu <= 0.0_dp) t_for_mu = perf%tmean_film
         if (t_for_mu <= 0.0_dp) t_for_mu = op%t_inlet
         grade = normalize_oil_grade(oil%name)
         mu_eff = viscosity_oil(t_for_mu, oil, grade)
         rec%mu_eff_pas = mu_eff
         if (mu_eff > tiny_real .and. abs(op%omega) > tiny_real) then
            rec%so = (rec%pqr_mpa * 1.0e6_dp) * psi_m * psi_m / (mu_eff * abs(op%omega))
         else
            rec%so = zero
         end if
      end block
      rec%teff_lim_c = ctrl%teff_limit - 273.15_dp
      rec%warn_teff   = (rec%teff_c > rec%teff_lim_c)
      rec%warn_hrmin  = .false.   ! hrlim not computed; warning deferred
      rec%warn_no_load = (rec%fr_kN <= tiny_real)
      ! P0.3: UNICA transformacao para o referencial da carga (indices 1, 2),
      ! derivada da representacao canonica em SI:  K_L = A K A^T (passiva).
      ! Para carga em -y e omega > 0:  c11=+Kxx  c12=-Kxy  c21=-Kyx  c22=+Kyy.
      block
         real(dp) :: k_l(2,2), c_l(2,2)
         logical  :: frame_ok
         call kc_load_frame(dyn, op%load_x, op%load_y, op%omega, k_l, c_l, frame_ok)
         rec%kc_frame_ok  = frame_ok
         rec%kc_evaluated = dyn%evaluated
         rec%kc_valid     = dyn%valid .and. frame_ok
         rec%c11 = k_l(1,1) * 1.0e-6_dp
         rec%c12 = k_l(1,2) * 1.0e-6_dp
         rec%c21 = k_l(2,1) * 1.0e-6_dp
         rec%c22 = k_l(2,2) * 1.0e-6_dp
         rec%d11 = c_l(1,1) * 1.0e-6_dp
         rec%d12 = c_l(1,2) * 1.0e-6_dp
         rec%d21 = c_l(2,1) * 1.0e-6_dp
         rec%d22 = c_l(2,2) * 1.0e-6_dp
      end block
      rec%fd_dx = dyn%fd_dx
      rec%fd_dy = dyn%fd_dy
      rec%fd_dv = dyn%fd_dv
      saved_lubrication_model = ctrl%lubrication_model

      ! Turbulence field summary (per case). Fields are always allocated by
      ! mod_solver; when turbulence is off they sit at the laminar floor
      ! (k_theta=k_z=12, Re=0), so n_turbulent_cells == 0.
      block
         integer(i4) :: ii, jj, n_act, n_turb
         real(dp)    :: kth_lo, kth_hi, kz_lo, kz_hi, re_lo, re_hi
         real(dp)    :: kth_sum, kz_sum, re_sum
         real(dp), parameter :: turb_eps = 1.0e-10_dp
         logical :: have_fields
         have_fields = allocated(state%re_turb) .and. allocated(state%k_turb_theta) &
                       .and. allocated(state%k_turb_z)
         n_act = 0; n_turb = 0
         kth_lo =  huge(1.0_dp); kth_hi = -huge(1.0_dp); kth_sum = zero
         kz_lo  =  huge(1.0_dp); kz_hi  = -huge(1.0_dp); kz_sum  = zero
         re_lo  =  huge(1.0_dp); re_hi  = -huge(1.0_dp); re_sum  = zero
         if (have_fields) then
            do jj = 1, mesh%nz
               do ii = 1, mesh%ntheta
                  if (.not. mesh%active(ii,jj)) cycle
                  n_act = n_act + 1
                  kth_lo  = min(kth_lo, state%k_turb_theta(ii,jj))
                  kth_hi  = max(kth_hi, state%k_turb_theta(ii,jj))
                  kth_sum = kth_sum + state%k_turb_theta(ii,jj)
                  kz_lo   = min(kz_lo,  state%k_turb_z(ii,jj))
                  kz_hi   = max(kz_hi,  state%k_turb_z(ii,jj))
                  kz_sum  = kz_sum  + state%k_turb_z(ii,jj)
                  re_lo   = min(re_lo,  state%re_turb(ii,jj))
                  re_hi   = max(re_hi,  state%re_turb(ii,jj))
                  re_sum  = re_sum  + state%re_turb(ii,jj)
                  if (state%k_turb_theta(ii,jj) > 12.0_dp + turb_eps .or. &
                      state%k_turb_z(ii,jj)     > 12.0_dp + turb_eps) then
                     n_turb = n_turb + 1
                  end if
               end do
            end do
         end if
         if (n_act > 0) then
            rec%kth_min = kth_lo; rec%kth_max = kth_hi
            rec%kth_mean = kth_sum / real(n_act, dp)
            rec%kz_min  = kz_lo;  rec%kz_max  = kz_hi
            rec%kz_mean = kz_sum / real(n_act, dp)
            rec%re_turb_min  = re_lo;  rec%re_turb_max  = re_hi
            rec%re_turb_mean = re_sum / real(n_act, dp)
         else
            rec%kth_min = 12.0_dp; rec%kth_mean = 12.0_dp; rec%kth_max = 12.0_dp
            rec%kz_min  = 12.0_dp; rec%kz_mean  = 12.0_dp; rec%kz_max  = 12.0_dp
            rec%re_turb_min = zero; rec%re_turb_mean = zero; rec%re_turb_max = zero
         end if
         rec%n_active_cells   = n_act
         rec%n_turbulent_cells = n_turb
      end block

      if (n_stored < size(cases)) then
         n_stored = n_stored + 1
         cases(n_stored) = rec
      end if

      if (to_stdout) then
         write(stdout,'(a)') ' _______________________________________________________________________________'
         write(stdout,'(3X,"THERMAL MODE SUMMARY: Tin[K]=",F10.3,2X,"Teff[K]=",F10.3,2X,"Ploss[W]=",ES12.4E3,2X,"Qh[W]=",ES12.4E3,2X,"Qs[W]=",ES12.4E3,2X,"Res[W]=",ES12.4E3)') &
            rec%tin_k, rec%teff_k, rec%ploss_w, rec%qh_w, rec%qs_w, rec%res_w
         return
      end if

      iu = 20
      open(unit=iu, file=trim(filename), position='append', status='old', action='write')
      write(iu,'("|",1x,f7.1,1x,"|",1x,es9.2E3,1x,"|",1x,es9.2E3,1x,"|",1x,f7.4,1x,"|",1x,f7.4,1x,"|",1x,f6.4,1x,"|",1x,f6.2,1x,"|",1x,f6.2,1x,"|",1x,f6.2,1x,"|",8(1x,es11.3E3,1x,"|"))') &
         op%speed_rpm,                  &
         op%load_x, op%load_y,          &
         perf%ecc_x*1.0e3_dp,           &
         perf%ecc_y*1.0e3_dp,           &
         perf%hmin*1.0e3_dp,            &
         perf%pmax*1.0e-6_dp,           &
         perf%tmean_film-273.15_dp,     &
         perf%tmax_film-273.15_dp,      &
         dyn%kxx*1.0e-6_dp, dyn%kxy*1.0e-6_dp, dyn%kyx*1.0e-6_dp, dyn%kyy*1.0e-6_dp, &
         dyn%cxx*1.0e-6_dp, dyn%cxy*1.0e-6_dp, dyn%cyx*1.0e-6_dp, dyn%cyy*1.0e-6_dp
      close(iu)

      call append_dynamic_matrix_report(saved_dyn_filename, rec)
   end subroutine append_report_row


   subroutine write_thermal_diagnostics_csv(csv_filename)
      !! ---------------------------------------------------------------------
      !! Write thermal diagnostic variables to CSV for offline analysis.
      !! Called once after all cases have been appended.
      !! ---------------------------------------------------------------------
      character(len=*), intent(in) :: csv_filename
      integer(i4) :: i, iu_csv

      open(newunit=iu_csv, file=trim(csv_filename), action='write', status='replace')
      ! Header
      write(iu_csv,'(a)') 'case_id,speed_rpm,load_x_N,load_y_N,' // &
         'Teff_reported_C,tmean_film_C,teff_visc_C,tmax_film_C,' // &
         'tmean_wall_C,tmax_wall_C,t_base_C,t_in_eff_C,' // &
         'Pfr_kW,power_loss_W,' // &
         'q_leak_Lmin,q_recirc_Lmin,q_supply_eff_Lmin,' // &
         'alpha_co,h_equiv_Wm2K,r_total_eq_m2KW,' // &
         'heat_exchange_area_m2,heat_area_factor,' // &
         'v_surface_mps,' // &
          'qs_model_WK,qs_base_WK,qs_speed_factor,qs_shell_factor,qs_size_factor,qs_area_factor,' // &
          'qs_natural_raw_WK,qs_natural_limited_WK,qs_legacy_equiv_WK,qs_ratio_legacy,' // &
           'h_conv_natural_Wm2K,Ra_natural,Nu_natural,A_boundary_used_m2,T_ref_qs_K,' // &
           'thermal_qs_model,thermal_nat_C,thermal_nat_n,thermal_nat_qs_ratio_min,thermal_nat_qs_ratio_max,' // &
           't_inlet_C,t_amb_C,oil_iso_vg,hrmin_mm'
      ! Data rows
      do i = 1, n_stored
         write(iu_csv,'(i0,",",999(es16.8,","))', advance='no') &
            i, &
            cases(i)%speed_rpm, &
            cases(i)%load_x, &
            cases(i)%load_y, &
            cases(i)%teff_c, &
            cases(i)%teff_c, &         ! tmean_film == Teff_reported
            cases(i)%teff_visc_c, &
            cases(i)%tmax_c, &
            cases(i)%tmean_wall_c, &
            cases(i)%tmax_wall_c, &
            cases(i)%t_base_c, &
            cases(i)%t_in_eff_c, &
            cases(i)%pfr_kw, &
            cases(i)%ploss_w, &
            cases(i)%q_leak_lmin, &
            cases(i)%q_recirc_lmin, &
            cases(i)%q_supply_eff_lmin, &
            cases(i)%alpha_co, &
            cases(i)%h_equiv, &
            cases(i)%r_total_eq, &
            cases(i)%heat_exchange_area_m2, &
            cases(i)%heat_area_factor, &
            cases(i)%v_surface_mps, &
             cases(i)%qs_model, &
             cases(i)%qs_base, &
             cases(i)%qs_speed_factor, &
             cases(i)%qs_shell_factor, &
             cases(i)%qs_size_factor, &
             cases(i)%qs_area_factor, &
             cases(i)%qs_natural_raw, &
             cases(i)%qs_natural_limited, &
             cases(i)%qs_legacy_equiv, &
             cases(i)%qs_ratio_legacy, &
             cases(i)%h_conv_natural, &
             cases(i)%Ra_natural, &
             cases(i)%Nu_natural, &
             cases(i)%A_boundary_used, &
             cases(i)%T_ref_qs
         ! Write character field and remaining numeric columns
         write(iu_csv,'(a,",",5(es16.8,","),3(es16.8,","),es16.8)') &
            trim(cases(i)%thermal_qs_model), &
            cases(i)%thermal_nat_C, &
            cases(i)%thermal_nat_n, &
            cases(i)%thermal_nat_qs_ratio_min, &
            cases(i)%thermal_nat_qs_ratio_max, &
            cases(i)%t_inlet_c, &
            cases(i)%t_amb_c, &
            cases(i)%oil_iso_vg, &
            cases(i)%hrmin_mm
      end do
      close(iu_csv)
   end subroutine write_thermal_diagnostics_csv


   subroutine finalize_report(filename, terminal_only)
      character(len=*), intent(in) :: filename
      logical, optional, intent(in) :: terminal_only
      integer(i4) :: iu
      logical :: to_stdout

      to_stdout = stdout_mode
      if (present(terminal_only)) to_stdout = terminal_only

      if (to_stdout) then
         call print_hydrojet_out()
         call print_technical_report()
         call print_dynamic_matrix_report()
         call print_hydro2rotor_out()
      else
         iu = 20
         open(unit=iu, file=trim(filename), position='append', status='old', action='write')
         call write_standard_bearing_sections(iu)
         write(iu,'(a)') '+=======================================================================================================================================================================================================+'
         close(iu)
         call finalize_dynamic_matrix_report(saved_dyn_filename)
      end if
   end subroutine finalize_report

   subroutine write_standard_bearing_sections(iu)
      !! SBCalc 3.5-style per-record report sections:
      !!   DATA OF COMPLETE BEARING / JOURNAL BEARING DATA / THRUST BEARING DATA / NOTES AND WARNINGS
      integer(i4), intent(in) :: iu
      integer(i4) :: i
      character(len=32) :: model_label, size_label, oil_label
      character(len=64) :: lub_label

      call split_catalog_label(base_geom%catalog_code, model_label, size_label)
      oil_label = oil_grade_label(base_oil%name)
      lub_label = lubrication_model_detail(saved_lubrication_model)

      do i = 1, n_stored
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a,i0,a,f8.1,a)') '| Record No. ', i, '   (N = ', cases(i)%speed_rpm, ' rpm)'
         write(iu,'(a)') '+===========================================================================+'
         write(iu,'(a)') '| DATA OF COMPLETE BEARING                                                  |'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a,a,1x,a)')        '| Bearing type           : ', trim(model_label), trim(size_label)
         write(iu,'(a,a)')             '| Lubrication / cooling  : ', trim(lub_label)
         write(iu,'(a,f7.2,a)')        '| Tamb                   = ', base_op%t_amb-273.15_dp, ' C'
         ! ---- Gate I1: electrically-insulated spherical seating block ----
         block
            real(dp) :: r_cond_only, r_conv_only, r_tot_no_ins, h_house_no_ins, h_eff
            r_cond_only  = saved_shell_thickness_m / max(saved_shell_conductivity, 1.0e-12_dp)
            if (saved_use_external_convection) then
               r_conv_only = 1.0_dp / max(saved_h_ext, 1.0e-12_dp)
            else
               r_conv_only = 0.0_dp
            end if
            r_tot_no_ins  = max(r_cond_only + r_conv_only, 1.0e-12_dp)
            h_house_no_ins = 1.0_dp / r_tot_no_ins
            if (saved_bearing_insulated) then
               h_eff = saved_insulated_factor * h_house_no_ins
               write(iu,'(a)')               '| Electrically insulated spherical seating : yes'
               write(iu,'(a,f7.3)')          '| Insulated heat transfer factor           = ', saved_insulated_factor
            else
               h_eff = h_house_no_ins
               write(iu,'(a)')               '| Electrically insulated spherical seating : no'
            end if
            write(iu,'(a,f10.2,a)')          '| Housing heat transfer conductance        = ', h_house_no_ins, ' W/m2.K'
            write(iu,'(a,f10.2,a)')          '| Effective housing conductance            = ', h_eff,          ' W/m2.K'
          end block
          ! ---- Gate 9S: catalog heat exchange area audit ----
          if (saved_use_catalog_heat_area) then
             write(iu,'(a,a)')               '| Catalog heat exchange area     : active'
             write(iu,'(a,a)')               '|   size_token                   = ', trim(saved_size_token)
             write(iu,'(a,es12.5,a)')        '|   heat_exchange_area_m2        = ', saved_heat_exchange_area_m2, ' m2'
             write(iu,'(a,es12.5,a)')        '|   journal_area_m2              = ', saved_journal_area_m2, ' m2'
             write(iu,'(a,es12.5)')          '|   heat_area_factor             = ', saved_heat_area_factor
          else
             write(iu,'(a)')                 '| Catalog heat exchange area     : off (geometry-alone)'
          end if
          write(iu,'(a,a)')             '| Oil ISO/Name           : ', trim(oil_label)
         if (base_oil%iso_vg > 0) then
            write(iu,'(a,i0)')         '| ISO-VG (user)          = ', base_oil%iso_vg
         end if
         write(iu,'(a,a)')             '| Oil selection          : ', trim(base_oil%selection)
         write(iu,'(a,f7.2,a)')        '| Tefflim                = ', cases(i)%teff_lim_c, ' C'
         write(iu,'(a,f8.1,a)')        '| Design speed N0        = ', saved_ref_speed_rpm, ' 1/min'
         write(iu,'(a,f8.1,a)')        '| Operational speed N    = ', cases(i)%speed_rpm, ' 1/min'
         write(iu,'(a,f7.2,a)')        '| Effective film temp Teff = ', cases(i)%teff_c, ' C'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a)') '| JOURNAL BEARING DATA                                                      |'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a,f9.3,a)')   '| Nominal bore diameter   D       = ', base_geom%diameter*1000.0_dp, ' mm'
         write(iu,'(a,f9.3,a)')   '| Effective bearing width B       = ', base_geom%length*1000.0_dp, ' mm'
         if (cases(i)%psim_ref_din > 0.0_dp) then
            write(iu,'(a,f7.3,a)') '| Mean rel. clearance psim (DIN)  = ', cases(i)%psim_ref_din*1.0e3_dp, ' E-3'
         else
            write(iu,'(a,f7.3,a)') '| Mean rel. clearance psim        = ', cases(i)%psim*1.0e3_dp, ' E-3'
         end if
         write(iu,'(a,f8.3,a)')   '| Mean diametral clearance CD     = ', cases(i)%cd_mm, ' mm'
         if (cases(i)%din_cd_range_found) then
            write(iu,'(a,f8.3,a)') '| Max admissible diam.cl. CDmax  = ', cases(i)%cd_max_din_mm, ' mm'
            write(iu,'(a,f8.3,a)') '| Min admissible diam.cl. CDmin  = ', cases(i)%cd_min_din_mm, ' mm'
            write(iu,'(a,f8.3,a)') '| Shaft over-allowance  es        = ', -cases(i)%cd_min_din_mm, ' mm'
            write(iu,'(a,f8.3,a)') '| Shaft under-allowance ei        = ', -cases(i)%cd_max_din_mm, ' mm'
         end if
         write(iu,'(a,f10.3,a)')  '| Radial bearing load    Fr       = ', cases(i)%fr_kN, ' kN'
         write(iu,'(a,f8.2,a)')   '| Circumferential speed  UJ       = ', cases(i)%uj, ' m/s'
         write(iu,'(a,f8.3,a)')   '| Specific radial load   pqr      = ', cases(i)%pqr_mpa, ' MPa'
         write(iu,'(a)')          '| Min admissible film hrlim       = not calculated'
         write(iu,'(a)')          '| Shaft accuracy grade arlim      = not calculated'
         write(iu,'(a,f12.3)')    '| Sommerfeld number      So       = ', cases(i)%so
         write(iu,'(a,f8.4)')     '| Relative eccentricity  eps      = ', cases(i)%eps
         write(iu,'(a,f8.2,a)')   '| Journal attitude angle beta     = ', cases(i)%beta_deg, ' deg'
         write(iu,'(a,f8.4,a)')   '| Displacement normal     sx      = ', cases(i)%sx_mm, ' mm'
         write(iu,'(a,f8.4,a)')   '| Displacement in load    sy      = ', cases(i)%sy_mm, ' mm'
         write(iu,'(a,f8.4,a)')   '| Minimum film thickness  hrmin   = ', cases(i)%hrmin_mm, ' mm'
         write(iu,'(a)')          '| Shaft accuracy grade armin      = not calculated'
         write(iu,'(a,f8.2,a)')   '| Frictional power loss   Pfr     = ', cases(i)%pfr_kw, ' kW'
         write(iu,'(a)')          '| Transition speed Ntr            = not calculated'
         write(iu,'(a)') '|'
         if (cases(i)%kc_valid) then
            write(iu,'(a)') '| Lubricant film stiffness, load frame (1 = normal, 2 = load) [kN/mm]:'
            write(iu,'(a,f12.3,a,f12.3,a,f12.3,a,f12.3)') &
               '|   c11=', cases(i)%c11, '  c12=', cases(i)%c12, '  c21=', cases(i)%c21, '  c22=', cases(i)%c22
            write(iu,'(a)') '| Lubricant film damping, load frame (1 = normal, 2 = load)   [kNs/mm]:'
            write(iu,'(a,f12.3,a,f12.3,a,f12.3,a,f12.3)') &
               '|   d11=', cases(i)%d11, '  d12=', cases(i)%d12, '  d21=', cases(i)%d21, '  d22=', cases(i)%d22
            write(iu,'(a)') '| Canonical (solver axes x,y; Kij=-dFi/dXj) [kN/mm, kNs/mm]:'
            write(iu,'(a,4(es12.3))') '|   Kraw=', cases(i)%kxx*1.0e-6_dp, cases(i)%kxy*1.0e-6_dp, &
               cases(i)%kyx*1.0e-6_dp, cases(i)%kyy*1.0e-6_dp
            write(iu,'(a,4(es12.3))') '|   Craw=', cases(i)%cxx*1.0e-6_dp, cases(i)%cxy*1.0e-6_dp, &
               cases(i)%cyx*1.0e-6_dp, cases(i)%cyy*1.0e-6_dp
         else
            write(iu,'(a)') '| Lubricant film stiffness cik : NOT AVAILABLE (linearization not valid)'
            write(iu,'(a)') '| Lubricant film damping   dik : NOT AVAILABLE (linearization not valid)'
         end if
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a)') '| TURBULENCE FIELD SUMMARY                                                  |'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         if (cases(i)%n_turbulent_cells > 0) then
            write(iu,'(a,es10.3,a,es10.3,a,es10.3)') &
               '|   Re_turb   min/mean/max  = ', cases(i)%re_turb_min, '  /', cases(i)%re_turb_mean, '  /', cases(i)%re_turb_max
            write(iu,'(a,f8.3,a,f8.3,a,f8.3)') &
               '|   k_theta   min/mean/max  = ', cases(i)%kth_min, '  /', cases(i)%kth_mean, '  /', cases(i)%kth_max
            write(iu,'(a,f8.3,a,f8.3,a,f8.3)') &
               '|   k_z       min/mean/max  = ', cases(i)%kz_min,  '  /', cases(i)%kz_mean,  '  /', cases(i)%kz_max
            write(iu,'(a,i0,a,i0)') &
               '|   Active turbulent cells  = ', cases(i)%n_turbulent_cells, ' / ', cases(i)%n_active_cells
         else
            write(iu,'(a)')         '|   Turbulence model         : none / sub-threshold (laminar)'
            write(iu,'(a,es10.3,a,es10.3)') &
               '|   Re_turb   min/max        = ', cases(i)%re_turb_min, '  /', cases(i)%re_turb_max
            write(iu,'(a)')         '|   k_theta = k_z            = 12 (laminar floor)'
            write(iu,'(a,i0,a,i0)') &
               '|   Active turbulent cells  = 0 / ', cases(i)%n_active_cells
         end if
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a)') '| THRUST BEARING DATA                                                       |'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a)') '| (journal bearing only - no thrust part modelled)                          |'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a)') '| NOTES AND WARNINGS                                                        |'
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
         write(iu,'(a)') '| Dynamic coefficients: restoring-force convention dF = -K dq - C dqdot.'
         write(iu,'(a)') '| Load frame: axis 2 = external load direction, axis 1 = axis 2 turned by'
         write(iu,'(a)') '| 90 deg in the sense of rotation; passive transform c = A K A^T, d = A C A^T'
         write(iu,'(a)') '| from the canonical SI matrices (no global sign change is applied).'
         write(iu,'(a)') '| For load along -y and omega > 0: c11=+Kxx c12=-Kxy c21=-Kyx c22=+Kyy.'
         write(iu,'(a)') '| Thermal field frozen in the linearization (not full THD derivatives).'
         if (cases(i)%warn_teff) then
            write(iu,'(a,f7.2,a,f7.2,a)') '| ATTENTION: Teff = ', cases(i)%teff_c, ' C exceeds Tefflim = ', cases(i)%teff_lim_c, ' C'
         end if
         if (cases(i)%warn_no_load) then
            write(iu,'(a)') '| ATTENTION: |Fr| = 0; static eccentricity is undefined.'
         end if
         if (cases(i)%fr_kN > 10000.0_dp) then
            write(iu,'(a,f9.1,a)') '| ATTENTION: |Fr| = ', cases(i)%fr_kN, ' kN > 10000 kN admissible limit.'
         end if
         if (cases(i)%uj > 150.0_dp) then
            write(iu,'(a,f7.2,a)') '| ATTENTION: UJ = ', cases(i)%uj, ' m/s > 150 m/s admissible limit.'
         end if
         if (cases(i)%pqr_mpa > 10.0_dp) then
            write(iu,'(a,f7.2,a)') '| ATTENTION: pqr = ', cases(i)%pqr_mpa, ' MPa > 10 MPa admissible limit.'
         end if
         if (cases(i)%teff_lim_c < 50.0_dp .or. cases(i)%teff_lim_c > 110.0_dp) then
            write(iu,'(a,f7.2,a)') '| ATTENTION: Tefflim = ', cases(i)%teff_lim_c, ' C outside [50,110] C admissible band.'
         end if
         if (base_op%t_amb-273.15_dp < -50.0_dp .or. base_op%t_amb-273.15_dp > 250.0_dp) then
            write(iu,'(a)') '| ATTENTION: Tamb outside admissible band [-50, 250] C.'
         end if
         write(iu,'(a)') '+---------------------------------------------------------------------------+'
      end do
   end subroutine write_standard_bearing_sections

   subroutine init_dynamic_matrix_report(filename)
      character(len=*), intent(in) :: filename
      integer(i4) :: iu

      iu = 21
      open(unit=iu, file=trim(filename), action='write', status='replace')
      write(iu,'(a)') '+==============================================================================================================+'
      write(iu,'(a)') '| HYDROBEAR DYNAMIC MATRIX CHECK REPORT                                                                        |'
      write(iu,'(a)') '+==============================================================================================================+'
      write(iu,'(a)') '| Dynamic coefficients: frozen thermal field, unified ND scales, Richardson-extrapolated central FD.          |'
      write(iu,'(a)') '|                                                                                                              |'
      write(iu,'(a)') '| SIGN CONVENTION (AUDIT TRACEABILITY):                                                                       |'
      write(iu,'(a)') '|   Raw solver:  Kij = -dFi/dXj,  Cij = -dFi/dXdotj                                                         |'
      write(iu,'(a)') '|   Forces:      Fx = -int(p cos theta dA),  Fy = -int(p sin theta dA)                                       |'
      write(iu,'(a)') '|   Film:        h  = C - ex cos(theta) - ey sin(theta)                                                       |'
      write(iu,'(a)') '|                                                                                                              |'
      write(iu,'(a)') '| MAPPING (Y-axis inversion for SBCalc comparison):                                                           |'
      write(iu,'(a)') '|   c11 = +Kxx   c12 = -Kxy   c21 = -Kyx   c22 = +Kyy   [kN/mm]                                             |'
      write(iu,'(a)') '|   d11 = +Cxx   d12 = -Cxy   d21 = -Cyx   d22 = +Cyy   [kNs/mm]                                            |'
      write(iu,'(a)') '|   Equivalent to:  Kmap = diag(1,-1) * Kraw * diag(1,-1)                                                    |'
      write(iu,'(a)') '|   If SBCalc uses the SAME Y convention as the solver, disable the mapping.                                  |'
      write(iu,'(a)') '+--------------------------------------------------------------------------------------------------------------+'
      close(iu)
   end subroutine init_dynamic_matrix_report

   subroutine append_dynamic_matrix_report(filename, rec)
      character(len=*), intent(in) :: filename
      type(case_report_t), intent(in) :: rec
      integer(i4) :: iu

      iu = 21
      open(unit=iu, file=trim(filename), position='append', status='old', action='write')
      write(iu,'(a,f10.2,a)') '| Case speed [rpm]: ', rec%speed_rpm, '                                                                                   |'
      write(iu,'(a,es12.4E3,a,es12.4E3,a,es12.4E3,a)') '| FD steps: dx=', rec%fd_dx, ' m   dy=', rec%fd_dy, ' m   dv=', rec%fd_dv, ' m/s                                           |'
      write(iu,'(a)') '| Raw solver output (Kij = -dFi/dXj, Cij = -dFi/dXdotj):                                                    |'
      write(iu,'(a)') report_matrix_line('Kraw', rec%kxx*1.0e-6_dp, rec%kxy*1.0e-6_dp, rec%kyx*1.0e-6_dp, rec%kyy*1.0e-6_dp, 'kN/mm')
      write(iu,'(a)') report_matrix_line('Craw', rec%cxx*1.0e-6_dp, rec%cxy*1.0e-6_dp, rec%cyx*1.0e-6_dp, rec%cyy*1.0e-6_dp, 'kNs/mm')
      write(iu,'(a)') '| Mapped output (Y-inversion: c11=+Kxx, c12=-Kxy, c21=-Kyx, c22=+Kyy):                                       |'
      write(iu,'(a)') report_matrix_line('Kmap', rec%c11, rec%c12, rec%c21, rec%c22, 'kN/mm')
      write(iu,'(a)') report_matrix_line('Cmap', rec%d11, rec%d12, rec%d21, rec%d22, 'kNs/mm')
      write(iu,'(a)') '+--------------------------------------------------------------------------------------------------------------+'
      close(iu)
   end subroutine append_dynamic_matrix_report

   subroutine finalize_dynamic_matrix_report(filename)
      character(len=*), intent(in) :: filename
      integer(i4) :: iu

      iu = 21
      open(unit=iu, file=trim(filename), position='append', status='old', action='write')
      write(iu,'(a)') '+==============================================================================================================+'
      close(iu)
   end subroutine finalize_dynamic_matrix_report

   subroutine print_dynamic_matrix_report()
      integer(i4) :: i

      write(stdout,'(/,a)') '#BEGIN dynamic_matrix_report.out'
      write(stdout,'(a)') report_border('=')
      write(stdout,'(a)') report_center('DYNAMIC MATRIX CHECK REPORT')
      write(stdout,'(a)') report_border('-')
      write(stdout,'(a)') report_line('Dynamic coefficients: frozen thermal field, unified ND scales,')
      write(stdout,'(a)') report_line('Richardson-extrapolated central finite differences.')
      write(stdout,'(a)') report_line('Mapping: c = diag(1,-1)*Kraw*diag(1,-1), d = diag(1,-1)*Craw*diag(1,-1)')
      write(stdout,'(a)') report_line('i.e. c11=+Kxx, c12=-Kxy, c21=-Kyx, c22=+Kyy (Y-axis inversion).')
      write(stdout,'(a)') report_border('=')
      do i = 1, n_stored
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Case speed', fmt_real(cases(i)%speed_rpm, '(f8.2)'), 'rpm')
         write(stdout,'(a)') report_kv('Central finite-difference step dx', fmt_real(cases(i)%fd_dx, '(es12.4E3)'), 'm')
         write(stdout,'(a)') report_kv('Central finite-difference step dy', fmt_real(cases(i)%fd_dy, '(es12.4E3)'), 'm')
         write(stdout,'(a)') report_kv('Central finite-difference step dv', fmt_real(cases(i)%fd_dv, '(es12.4E3)'), 'm/s')
         write(stdout,'(a)') report_line('Raw solver output in bearing XY axes:')
         write(stdout,'(a)') report_matrix_line('Kraw', cases(i)%kxx*1.0e-6_dp, cases(i)%kxy*1.0e-6_dp, cases(i)%kyx*1.0e-6_dp, cases(i)%kyy*1.0e-6_dp, 'kN/mm')
         write(stdout,'(a)') report_matrix_line('Craw', cases(i)%cxx*1.0e-6_dp, cases(i)%cxy*1.0e-6_dp, cases(i)%cyx*1.0e-6_dp, cases(i)%cyy*1.0e-6_dp, 'kNs/mm')
         write(stdout,'(a)') report_line('Candidate mapped output for comparison testing only:')
         write(stdout,'(a)') report_matrix_line('Kmap', cases(i)%c11, cases(i)%c12, cases(i)%c21, cases(i)%c22, 'kN/mm')
         write(stdout,'(a)') report_matrix_line('Cmap', cases(i)%d11, cases(i)%d12, cases(i)%d21, cases(i)%d22, 'kNs/mm')
         write(stdout,'(a)') report_border('-')
      end do
      write(stdout,'(a)') report_border('=')
      write(stdout,'(a)') '#END dynamic_matrix_report.out'
   end subroutine print_dynamic_matrix_report

   subroutine print_hydrojet_out()
      integer(i4) :: i
      character(len=64) :: calc_id
      character(len=8) :: date_s, time_s
      character(len=32) :: user_s, oil_label, bearing_model, bearing_size
      character(len=64) :: lub_model_detail
      integer :: ierr

      calc_id = calc_id_from_geom(base_geom)
      oil_label = oil_grade_label(base_oil%name)
      call split_catalog_label(base_geom%catalog_code, bearing_model, bearing_size)
      lub_model_detail = lubrication_model_detail(saved_lubrication_model)
      user_s = 'user'
      call get_environment_variable('USER', user_s, status=ierr)
      if (ierr /= 0 .or. len_trim(user_s) == 0) user_s = 'user'
      call date_and_time(date_s, time_s)

      write(stdout,'(/,a)') '#BEGIN hydrojet.out'
      write(stdout,'(/,a)') 'H Y D R O D Y N A M I C   B E A R I N G   C A L C U L A T I O N   - rev:2025.07'
      write(stdout,'(/,a,a,a,a,a)') '        FROM ', date_s(7:8), '.', date_s(5:6), '.', date_s(3:4)
      write(stdout,'(a,a,a)') '        FILE NAME:   ', trim(calc_id), ''
      write(stdout,'(a)') '        **********************************************************************'
      write(stdout,'(a,a)') '        CALCULATION ID:   ', trim(calc_id)
      write(stdout,'(a,a,2x,a,a)') '        BEARING MODEL:   ', trim(bearing_model), 'SIZE: ', trim(bearing_size)
      write(stdout,'(a,a)') '        LUBRICATION MODEL: ', trim(lub_model_detail)
      write(stdout,'(a)') '        **********************************************************************'
      write(stdout,'(/,a)') '        F L U I D   F I L M   B E A R I N G   P A R A M E T E R S'
      write(stdout,'(/,a)') '        PROGRAM CONTROL PARAMETER:'
      write(stdout,'(a)')  '          - lubricant properties'
      write(stdout,'(a)')  '          - thermal equilibrium calculation'
      write(stdout,'(a)')  '          - dynamic stiffness and damping coefficients'
      write(stdout,'(a)')  '          - mass flow and power loss estimation'
      write(stdout,'(a)')  '          - mechanical reaction analysis'
      write(stdout,'(a)')  '          - eccentricity and stability (WFR) analysis'
      write(stdout,'(/,a)') '        (OPERATING DATA - FIXED LOAD)'
      if (n_stored >= 1) then
         write(stdout,'(a,f11.1,a,f11.1,a,f11.1,a,f11.1,a)') '         LOAD-Y   =', cases(1)%load_y, '   N      L       =', base_geom%length*1000.0_dp, '   mm    D       =', base_geom%diameter*1000.0_dp, '   mm'
         write(stdout,'(a,a,a,f11.1,a,a)') '         LUBRICAN = ', trim(oil_label), '       T-REF   =', base_op%t_amb-273.15_dp, '   C      METHOD  =     STERNLI'
         write(stdout,'(a,f8.2,a,f11.2,a,f11.2,a)') '         P-MAX    =', cases(1)%pmax_bar, ' bar      T-MAX   =', cases(1)%tmax_c, '   C      FR-X    =', cases(1)%fx_reaction, '   N'
      end if
      write(stdout,'(/,a)') '        (STEADY STATE PERFORMANCE)'
      write(stdout,'(a)') '          Speed       ex/C       ey/C    Mass Flow  Fx Reaction  Fy Reaction   Power Loss          Keq      WFR       Torque Max Pressure Effective temperature'
      write(stdout,'(a)') '            rpm        [-]        [-]         kg/s           N           N           kW          N/m        -          N.m          bar               C'
      do i = 1, n_stored
         write(stdout,'(10x,f7.1,5x,f9.5,3x,f9.5,3x,es11.2E3,3x,es11.2E3,3x,es11.2E3,3x,es11.2E3,3x,es11.2E3,3x,f7.4,3x,es11.2E3,3x,f10.2,3x,f10.2)') &
            cases(i)%speed_rpm, cases(i)%ex_c, cases(i)%ey_c, cases(i)%mass_flow_kg_s, cases(i)%fx_reaction, cases(i)%fy_reaction, &
            cases(i)%pfr_kw, cases(i)%keq, cases(i)%wfr, cases(i)%torque_nm, cases(i)%pmax_bar, cases(i)%teff_c
      end do
      write(stdout,'(/,a)') '        T H E R M A L   M O D E   D I A G N O S T I C S'
      write(stdout,'(a)')  '        --------------------------------------------------------------'
      write(stdout,'(a)')  '          Speed      Tin/Teff        Teff     TeffVisc         Ploss      Qhousing        Qshaft      Residual'
      write(stdout,'(a)')  '            rpm           C            C            C             W             W             W             W'
      do i = 1, n_stored
         write(stdout,'(10x,f7.1,4x,f12.2,4x,f12.2,4x,f12.2,4x,es11.2E3,4x,es11.2E3,4x,es11.2E3,4x,es11.2E3)') &
            cases(i)%speed_rpm, cases(i)%teff_c, cases(i)%teff_c, cases(i)%teff_visc_c, cases(i)%ploss_w, cases(i)%qh_w, cases(i)%qs_w, cases(i)%res_w
      end do
      write(stdout,'(/,a)') '        D Y N A M I C   C O E F F I C I E N T S   T A B L E'
      write(stdout,'(a)')  '        -------------------------------------------------'
      write(stdout,'(/,a)') '        I SPEED  I   KXX     I   KYY     I   CXX     I   CYY     I   MXX  I   MYY  I'
      write(stdout,'(a)')  '        I--------I-----------I-----------I-----------I-----------I--------I--------I'
      do i = 1, n_stored
         write(stdout,'(8x,"I",f6.1,1x,"I",1x,es10.3E3,1x,"I",1x,es10.3E3,1x,"I",1x,es10.3E3,1x,"I",1x,es10.3E3,1x,"I",1x,f5.1,1x,"I",1x,f5.1,1x,"I")') &
            cases(i)%speed_rpm, cases(i)%kxx, cases(i)%kyy, cases(i)%cxx, cases(i)%cyy, zero, zero
      end do
      write(stdout,'(/,a)') '        CROSS-COEFFICIENTS (STIFFNESS & DAMPING)'
      write(stdout,'(a)')  '        -------------------------------------------------------'
      write(stdout,'(a)')  '        I SPEED I   KXY    I   KYX    I   CXY    I   CYX    I'
      write(stdout,'(a)')  '        I-------I----------I----------I----------I----------I'
      do i = 1, n_stored
         write(stdout,'(8x,"I",f6.1,1x,"I",1x,es9.2E3,1x,"I",1x,es9.2E3,1x,"I",1x,es9.2E3,1x,"I",1x,es9.2E3,1x,"I")') &
            cases(i)%speed_rpm, cases(i)%kxy, cases(i)%kyx, cases(i)%cxy, cases(i)%cyx
      end do
      write(stdout,'(/,a)') '        NOTE: ALL DYNAMIC COEFFICIENTS ARE CALCULATED FOR NOMINAL CLEARANCE.'
      write(stdout,'(/,a)') '#END hydrojet.out'
   end subroutine print_hydrojet_out


   subroutine put_string(buf, pos, text)
      character(len=*), intent(inout) :: buf
      integer,          intent(in)    :: pos
      character(len=*), intent(in)    :: text
      integer :: n

      if (pos < 1) return
      n = min(len_trim(text), len(buf) - pos + 1)
      if (n > 0) buf(pos:pos+n-1) = text(:n)
   end subroutine put_string

   function fmt_real(x, fmt) result(str)
      real(dp),         intent(in) :: x
      character(len=*), intent(in) :: fmt
      character(len=32) :: str

      write(str, fmt) x
      str = adjustl(trim(str))
   end function fmt_real

   function report_border(ch) result(line)
      character(len=1), intent(in) :: ch
      character(len=78) :: line
      line = '+' // repeat(ch, 76) // '+'
   end function report_border

   function report_line(text) result(line)
      character(len=*), intent(in) :: text
      character(len=78) :: line
      character(len=76) :: inner
      integer :: n

      inner = ' '
      n = min(len_trim(text), len(inner))
      if (n > 0) inner(1:n) = text(:n)
      line = '|' // inner // '|'
   end function report_line

   function report_center(text) result(line)
      character(len=*), intent(in) :: text
      character(len=78) :: line
      character(len=76) :: inner
      integer :: n, start

      inner = ' '
      n = min(len_trim(text), len(inner))
      if (n > 0) then
         start = max(1, (len(inner) - n) / 2 + 1)
         inner(start:start+n-1) = text(:n)
      end if
      line = '|' // inner // '|'
   end function report_center

   function report_header(left, right) result(line)
      character(len=*), intent(in) :: left, right
      character(len=78) :: line
      character(len=76) :: inner
      integer :: nleft, nright, pos_right

      inner = ' '
      nleft  = min(len_trim(left),  len(inner) - 1)
      nright = min(len_trim(right), len(inner) - 1)

      if (nleft > 0) call put_string(inner, 2, left(:nleft))
      if (nright > 0) then
         pos_right = max(2 + nleft + 1, len(inner) - nright)
         call put_string(inner, pos_right, right(:nright))
      end if
      line = '|' // inner // '|'
   end function report_header

   function report_kv(label, value, unit) result(line)
      character(len=*), intent(in) :: label, value, unit
      character(len=78) :: line
      character(len=76) :: inner
      integer, parameter :: eq_col = 53, val_col = 56, unit_col = 70
      integer :: val_end, nval, pos_val

      inner = ' '
      call put_string(inner, 2, trim(label))
      call put_string(inner, eq_col, '=')

      if (len_trim(unit) > 0) then
         val_end = unit_col - 2
      else
         val_end = len(inner) - 1
      end if

      nval = min(len_trim(value), max(1, val_end - val_col + 1))
      pos_val = max(val_col, val_end - nval + 1)
      if (nval > 0) call put_string(inner, pos_val, value(:nval))
      if (len_trim(unit) > 0) call put_string(inner, unit_col, trim(unit))

      line = '|' // inner // '|'
   end function report_kv

   function report_kv_text(label, value) result(line)
      character(len=*), intent(in) :: label, value
      character(len=78) :: line
      character(len=76) :: inner
      integer, parameter :: eq_col = 53, val_col = 56
      integer :: nval

      inner = ' '
      call put_string(inner, 2, trim(label))
      call put_string(inner, eq_col, '=')
      nval = min(len_trim(value), max(1, len(inner) - val_col))
      if (nval > 0) call put_string(inner, val_col, trim(value))
      line = '|' // inner // '|'
   end function report_kv_text

   function report_matrix_line(tag, a11, a12, a21, a22, unit) result(line)
      character(len=*), intent(in) :: tag, unit
      real(dp),         intent(in) :: a11, a12, a21, a22
      character(len=78) :: line
      character(len=76) :: inner
      character(len=20) :: s11, s12, s21, s22
      character(len=76) :: body

      write(s11,'(f9.3)') a11
      write(s12,'(f9.3)') a12
      write(s21,'(f9.3)') a21
      write(s22,'(f9.3)') a22
      write(body,'(a," = [",a,1x,a,"; ",a,1x,a,"] ",a)') trim(tag), adjustl(trim(s11)), adjustl(trim(s12)), &
         adjustl(trim(s21)), adjustl(trim(s22)), trim(unit)

      inner = ' '
      call put_string(inner, 2, trim(body))
      line = '|' // inner // '|'
   end function report_matrix_line


   subroutine print_technical_report()
      integer(i4) :: i
      character(len=64) :: lub_label, desig, lub_model_detail
      character(len=32) :: bearing_model, bearing_size, sval, spage

      desig = bearing_designation(base_geom)
      lub_label = lubrication_label(saved_lubrication_model)
      lub_model_detail = lubrication_model_detail(saved_lubrication_model)
      call split_catalog_label(base_geom%catalog_code, bearing_model, bearing_size)

      write(stdout,'(/,a)') '#BEGIN technical_report.out'
      do i = 1, n_stored
         write(spage,'(i0,a,i0)') i, '/', n_stored

         write(stdout,'(a)') report_border('=')
         write(stdout,'(a)') report_header('HYDROBEAR TECHNICAL REPORT', 'Page '//trim(spage))
         write(stdout,'(a)') report_border('-')
         write(stdout,'(a)') report_center('* STANDARD BEARING CALCULATION UNDER STEADY-STATE CONDITIONS *')
         write(stdout,'(a)') report_border('-')
         write(stdout,'(a)') report_line('Bearing designation:  '//trim(desig))
         write(stdout,'(a)') report_border('=')
         write(stdout,'(a)') report_line('DATA OF COMPLETE BEARING - PLEASE COMPARE WITH THE PROJECT DATA ALWAYS!')
         write(stdout,'(a)') report_border('-')
         write(stdout,'(a)') report_line(' Type of bearing    : journal bearing')
         write(stdout,'(a)') report_line(' Lubrication/Cooling: '//trim(lub_label))
         write(stdout,'(a)') report_line(' Cavitation model   : '//trim(cavitation_model_description(saved_cavitation_model)))
         write(stdout,'(a)') report_line(' Thermal model = '//trim(saved_thermal_model))
         if (trim(saved_thermal_model) == 'isothermal') then
            write(stdout,'(a)') report_kv('Isothermal film temperature', &
               fmt_real(cases(i)%teff_c, '(f10.3)'), 'C')
         end if
         if (trim(saved_cavitation_model) /= 'none') then
            write(stdout,'(a)') report_kv('Cavitation reference pressure                p_cav', fmt_real(saved_p_cav, '(es12.4E3)'), 'Pa')
         end if
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Housing ambient temperature                  Tamb', fmt_real(base_op%t_amb-273.15_dp, '(f8.1)'), 'Cel')
         ! ---- Gate I1: electrically-insulated spherical seating block ----
         block
            real(dp) :: r_cond_only, r_conv_only, r_tot_no_ins, h_house_no_ins, h_eff
            r_cond_only  = saved_shell_thickness_m / max(saved_shell_conductivity, 1.0e-12_dp)
            if (saved_use_external_convection) then
               r_conv_only = 1.0_dp / max(saved_h_ext, 1.0e-12_dp)
            else
               r_conv_only = 0.0_dp
            end if
            r_tot_no_ins  = max(r_cond_only + r_conv_only, 1.0e-12_dp)
            h_house_no_ins = 1.0_dp / r_tot_no_ins
            if (saved_bearing_insulated) then
               h_eff = saved_insulated_factor * h_house_no_ins
               write(stdout,'(a)') report_kv('Electrically insulated spherical seating     ins', 'yes', '')
               write(stdout,'(a)') report_kv('Insulated heat transfer factor               kIns', fmt_real(saved_insulated_factor, '(f8.3)'), '')
            else
               h_eff = h_house_no_ins
               write(stdout,'(a)') report_kv('Electrically insulated spherical seating     ins', 'no ', '')
            end if
            write(stdout,'(a)') report_kv('Housing heat transfer conductance (R_cond+R_conv)  h0', fmt_real(h_house_no_ins, '(f10.2)'), 'W/m2.K')
            write(stdout,'(a)') report_kv('Effective housing conductance                hEff', fmt_real(h_eff, '(f10.2)'), 'W/m2.K')
         end block
         write(stdout,'(a)') report_kv('Lubricant viscosity grade by ISO             ISO-VG', trim(oil_grade_label(base_oil%name)), '')
         write(stdout,'(a)') report_line('  (manual selection)')
         write(stdout,'(a)') report_kv('Min. admissible lubricant temperature        Tlim', 'n/a', '')
         write(stdout,'(a)') report_kv('Max. admissible eff. lubricant film temp.    Tefflim', fmt_real(saved_teff_limit_c, '(f8.1)'), 'Cel')
         write(stdout,'(a)') report_kv('Design speed                                 N0', fmt_real(saved_ref_speed_rpm, '(f8.1)'), '1/min')
         write(stdout,'(a)') report_kv('Operational speed                            N', fmt_real(cases(i)%speed_rpm, '(f8.1)'), '1/min')
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Effective lubricant film temperature         Teff', fmt_real(cases(i)%teff_c, '(f8.1)'), 'Cel')
         write(stdout,'(a)') report_border('-')
         write(stdout,'(a)') report_center('JOURNAL BEARING DATA')
         write(stdout,'(a)') report_border('-')
         write(stdout,'(a)') report_kv('Nominal bore diameter                        D', fmt_real(base_geom%diameter*1000.0_dp, '(f8.1)'), 'mm')
         write(stdout,'(a)') report_kv('Effective bearing width                      B', fmt_real(base_geom%length*1000.0_dp, '(f8.1)'), 'mm')
         if (cases(i)%din_reference_found) then
            write(stdout,'(a)') report_kv('Mean relative bearing clearance by DIN 31698 psim', fmt_real(cases(i)%psim_ref_din*1.0e3_dp, '(f8.2)'), 'E-3')
            write(stdout,'(a)') report_line('  (automatic selection)')
         else
            write(stdout,'(a)') report_kv('Mean relative bearing clearance by DIN 31698 psim', fmt_real(cases(i)%psim*1.0e3_dp, '(f8.2)'), 'E-3')
            write(stdout,'(a)') report_line('  (from geometry)')
         end if
         write(stdout,'(a)') report_kv('Mean diametral clearance                     CD', fmt_real(cases(i)%cd_mm, '(f8.3)'), 'mm')
         if (cases(i)%din_cd_range_found) then
            write(stdout,'(a)') report_kv('Max. admissible diametral clearance          CDmax', fmt_real(cases(i)%cd_max_din_mm, '(f8.3)'), 'mm')
            write(stdout,'(a)') report_kv('Min. admissible diametral clearance          CDmin', fmt_real(cases(i)%cd_min_din_mm, '(f8.3)'), 'mm')
         else
            write(stdout,'(a)') report_kv('Max. admissible diametral clearance          CDmax', 'n/a', '')
            write(stdout,'(a)') report_kv('Min. admissible diametral clearance          CDmin', 'n/a', '')
         end if
         write(stdout,'(a)') report_line(' Shaft deviations by DIN 31698 (basic hole system H7)')
         if (cases(i)%din_cd_range_found) then
            ! ISO 286-1: H7 hole has EI=0, ES=+IT7.
            ! Shaft deviations for clearance fit:
            !   es = -CDmin            (since CDmin = es_shaft - EI_hole = -es)
            !   ei = IT7 - CDmax       (since CDmax = ES_hole - ei_shaft)
            write(stdout,'(a)') report_kv('  upper shaft deviation                       es', &
               fmt_real(-cases(i)%cd_min_din_mm * 1000.0_dp, '(f8.1)'), 'um')
            write(stdout,'(a)') report_kv('  lower shaft deviation                       ei', &
               fmt_real(it7_tolerance_um(base_geom%diameter * 1000.0_dp) &
                        - cases(i)%cd_max_din_mm * 1000.0_dp, '(f8.1)'), 'um')
         else
            write(stdout,'(a)') report_kv('  upper shaft deviation                       es', 'n/a', 'um')
            write(stdout,'(a)') report_kv('  lower shaft deviation                       ei', 'n/a', 'um')
         end if
         if (cases(i)%cd_catalog_mm > 0.0_dp) then
            write(stdout,'(a)') report_kv('Catalog diametral clearance                  CDcat', &
               fmt_real(cases(i)%cd_catalog_mm, '(f8.3)'), 'mm')
         end if
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Radial bearing load                          Fr', fmt_real(cases(i)%fr_kN, '(f8.3)'), 'kN')
         write(stdout,'(a)') report_kv('Circumferential speed of journal             UJ', fmt_real(cases(i)%uj, '(f8.3)'), 'm/s')
         write(stdout,'(a)') report_kv('Specific radial bearing load                 pqr', fmt_real(cases(i)%pqr_mpa, '(f8.3)'), 'MPa')
         write(stdout,'(a)') report_kv('Min. admissible rad.lubricant film thickness hrlim', 'n/a', 'mm')
         write(stdout,'(a)') report_kv('  for rad. shaft deg. of accuracy by DIN31699 arlim', 'n/a', '-')
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Sommerfeld number                            So', fmt_real(cases(i)%so, '(f12.3)'), '-')
         write(stdout,'(a)') report_kv('Relative journal eccentricity                eps', fmt_real(cases(i)%eps, '(f8.3)'), '-')
         write(stdout,'(a)') report_kv('Journal attitude angle                       beta', fmt_real(cases(i)%beta_deg, '(f8.3)'), 'deg')
         write(stdout,'(a)') report_kv('Journal displacement normal to loading dir.  sx', fmt_real(cases(i)%sx_mm, '(f8.3)'), 'mm')
         write(stdout,'(a)') report_kv('Journal displacement in loading direction    sy', fmt_real(cases(i)%sy_mm, '(f8.3)'), 'mm')
         write(stdout,'(a)') report_kv('Minimum radial lubricant film thickness      hrmin', fmt_real(cases(i)%hrmin_mm, '(f8.3)'), 'mm')
         write(stdout,'(a)') report_kv('  reqd.rad.shaft deg.of accuracy by DIN 31699 armin', 'n/a', '-')
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Frictional power loss in the gap             Pfr', fmt_real(cases(i)%pfr_kw, '(f8.3)'), 'kW')
         write(stdout,'(a)') report_kv('Transition rotational speed at Teff          Ntr', 'n/a', '1/min')
         write(stdout,'(a)') report_line('')
         if (cases(i)%kc_valid) then
            write(stdout,'(a)') report_kv('Lubricant film stiffness coeff.              c11', fmt_real(cases(i)%c11, '(f10.3)'), 'kN/mm')
            write(stdout,'(a)') report_kv('Lubricant film stiffness coeff.              c12', fmt_real(cases(i)%c12, '(f10.3)'), 'kN/mm')
            write(stdout,'(a)') report_kv('Lubricant film stiffness coeff.              c21', fmt_real(cases(i)%c21, '(f10.3)'), 'kN/mm')
            write(stdout,'(a)') report_kv('Lubricant film stiffness coeff.              c22', fmt_real(cases(i)%c22, '(f10.3)'), 'kN/mm')
            write(stdout,'(a)') report_line('')
            write(stdout,'(a)') report_kv('Lubricant film damping coeff.                d11', fmt_real(cases(i)%d11, '(f10.3)'), 'kNs/mm')
            write(stdout,'(a)') report_kv('Lubricant film damping coeff.                d12', fmt_real(cases(i)%d12, '(f10.3)'), 'kNs/mm')
            write(stdout,'(a)') report_kv('Lubricant film damping coeff.                d21', fmt_real(cases(i)%d21, '(f10.3)'), 'kNs/mm')
            write(stdout,'(a)') report_kv('Lubricant film damping coeff.                d22', fmt_real(cases(i)%d22, '(f10.3)'), 'kNs/mm')
         else
            write(stdout,'(a)') report_kv('Lubricant film stiffness coeff.              cik', 'n/a', 'kN/mm')
            write(stdout,'(a)') report_kv('Lubricant film damping coeff.                dik', 'n/a', 'kNs/mm')
         end if
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_line('Dynamic coefficients raw audit (solver convention):')
         write(stdout,'(a)') report_matrix_line('Kraw', cases(i)%kxx*1.0e-6_dp, cases(i)%kxy*1.0e-6_dp, cases(i)%kyx*1.0e-6_dp, cases(i)%kyy*1.0e-6_dp, 'kN/mm')
         write(stdout,'(a)') report_matrix_line('Craw', cases(i)%cxx*1.0e-6_dp, cases(i)%cxy*1.0e-6_dp, cases(i)%cyx*1.0e-6_dp, cases(i)%cyy*1.0e-6_dp, 'kNs/mm')
         write(stdout,'(a)') report_line('Reported c/d: load frame (1 = normal, 2 = load), passive transform A K A^T')
         write(stdout,'(a)') report_line('of the canonical SI matrices; no global sign change is applied.')
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_kv('Radial structural stiffness, horizontal      ch', 'n/a', 'kN/mm')
         write(stdout,'(a)') report_kv('Radial structural stiffness, vertical        cv', 'n/a', 'kN/mm')
         write(stdout,'(a)') report_line('')
         write(stdout,'(a)') report_border('=')
         if (i < n_stored) write(stdout,'(/)')
      end do
      write(stdout,'(/,a)') '#END technical_report.out'
   end subroutine print_technical_report

   subroutine print_hydro2rotor_out()
      integer(i4) :: i
      character(len=64) :: calc_id
      calc_id = calc_id_from_geom(base_geom)
      write(stdout,'(/,a)') '#BEGIN hydro2rotor.out'
      write(stdout,'(a,a,a,f5.1,a)') 'TABLE:  ', trim(calc_id), '@ ', base_op%t_amb-273.15_dp, '!C'
      write(stdout,'(8x,i9)') n_stored
      do i = 1, n_stored
         write(stdout,'(5x,f7.2,1x,8(1x,es11.3E3))') cases(i)%speed_rpm, cases(i)%kxx, cases(i)%kxy, cases(i)%kyx, cases(i)%kyy, &
            cases(i)%cxx, cases(i)%cxy, cases(i)%cyx, cases(i)%cyy
      end do
      write(stdout,'(a)') 'EOF0'
      write(stdout,'(a)') '#END hydro2rotor.out'
   end subroutine print_hydro2rotor_out

end module mod_report
