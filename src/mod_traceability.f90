module mod_traceability
   use mod_kinds,       only : dp, i4, stdout
   use mod_constants,   only : zero, one, pi, twopi, tiny_real
   use mod_types,       only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                               film_state_t, performance_results_t, dynamic_coeffs_t
   use mod_oil_props,   only : viscosity_oil, density_oil, cp_oil, kinematic_viscosity_din51563, normalize_oil_grade
   use mod_catalog,     only : normalize_catalog_code
   implicit none
   private

   type, public :: traceability_t
      character(len=64) :: case_id       = ''
      character(len=64) :: catalog_code  = ''
      character(len=32) :: shell_type    = ''
      character(len=32) :: size_token    = ''
      character(len=32) :: clearance_source = ''
      character(len=16) :: status        = 'NA'
      character(len=256) :: message      = ''

      real(dp) :: D_mm               = -huge(one)
      real(dp) :: B_eff_mm           = -huge(one)
      real(dp) :: L_over_D           = -huge(one)
      real(dp) :: journal_area_m2    = -huge(one)
      real(dp) :: heat_exchange_area_m2 = -huge(one)
      real(dp) :: heat_area_factor   = -huge(one)

      real(dp) :: clearance_cold_rad_um = -huge(one)
      real(dp) :: clearance_eff_rad_um  = -huge(one)
      real(dp) :: clearance_diam_um     = -huge(one)
      real(dp) :: psi_m_permille        = -huge(one)

      real(dp) :: rpm           = -huge(one)
      real(dp) :: omega_rad_s   = -huge(one)
      real(dp) :: UJ_m_s        = -huge(one)
      real(dp) :: Fr_N          = -huge(one)
      real(dp) :: pqr_MPa       = -huge(one)

      real(dp) :: oil_iso_vg  = -huge(one)
      character(len=32) :: oil_model = ''
      real(dp) :: Teff_C      = -huge(one)
      real(dp) :: mu_Pa_s     = -huge(one)
      real(dp) :: nu_cSt      = -huge(one)
      real(dp) :: rho_kg_m3   = -huge(one)
      real(dp) :: cp_J_kgK    = -huge(one)

      real(dp) :: Sommerfeld          = -huge(one)
      real(dp) :: eccentricity_x_m    = -huge(one)
      real(dp) :: eccentricity_y_m    = -huge(one)
      real(dp) :: epsilon             = -huge(one)
      real(dp) :: attitude_angle_deg  = -huge(one)

      real(dp) :: hmin_m              = -huge(one)
      real(dp) :: hmin_mm             = -huge(one)
      real(dp) :: hrmin_reconstructed_mm = -huge(one)
      real(dp) :: pmax_Pa             = -huge(one)

      real(dp) :: Pfr_W               = -huge(one)
      character(len=32) :: thermal_qs_model = ''
      real(dp) :: h_conv_W_m2K        = -huge(one)
      real(dp) :: Ra                  = -huge(one)
      real(dp) :: Nu                  = -huge(one)
      real(dp) :: Q_removed_W         = -huge(one)
      real(dp) :: energy_balance_residual_W = -huge(one)

      integer(i4) :: equilibrium_iterations = -1
      integer(i4) :: thermal_iterations     = -1
   end type traceability_t

   public :: collect_traceability
   public :: write_traceability_csv_header
   public :: write_traceability_csv_row
   public :: traceability_csv_filename

contains

   pure function traceability_csv_filename() result(fname)
      character(len=256) :: fname
      fname = 'out/traceability_audit.csv'
   end function traceability_csv_filename

   subroutine collect_traceability(tr, geom, mesh, op, oil, solid, ctrl, state, perf, dyn, &
                                   fx, fy, converged, niter, case_id_str)
      type(traceability_t),        intent(out) :: tr
      type(bearing_geom_t),        intent(in)  :: geom
      type(mesh_t),                intent(in)  :: mesh
      type(operating_cond_t),      intent(in)  :: op
      type(oil_prop_t),            intent(in)  :: oil
      type(solid_thermal_t),       intent(in)  :: solid
      type(solver_control_t),      intent(in)  :: ctrl
      type(film_state_t),          intent(in)  :: state
      type(performance_results_t), intent(in)  :: perf
      type(dynamic_coeffs_t),      intent(in)  :: dyn
      real(dp),                    intent(in)  :: fx, fy
      logical,                     intent(in)  :: converged
      integer(i4),                 intent(in)  :: niter
      character(len=*),            intent(in)  :: case_id_str

      real(dp) :: clearance_rad_m, diameter_m, length_m, fr_N, ecc_mag
      real(dp) :: psi_m, t_for_mu, mu_eff, rho_eff, nu_eff, cp_eff, grade_r
      real(dp) :: qh, area_cell, c_shaft, q_shaft, a_cross, l_eff
      integer(i4) :: grade, i, j
      character(len=32) :: model_label, size_label

      tr%case_id = trim(case_id_str)
      tr%catalog_code = trim(geom%catalog_code)

      call split_catalog_label(geom%catalog_code, model_label, size_label)
      tr%shell_type = trim(model_label)
      tr%size_token = trim(size_label)

      diameter_m = geom%diameter
      length_m   = geom%length

      tr%D_mm     = diameter_m * 1000.0_dp
      tr%B_eff_mm = length_m * 1000.0_dp
      tr%L_over_D = length_m / max(diameter_m, tiny_real)

      tr%journal_area_m2 = pi * diameter_m * length_m
      tr%heat_exchange_area_m2 = geom%heat_exchange_area_m2
      tr%heat_area_factor = solid%heat_area_factor

      clearance_rad_m = geom%clearance_rad
      tr%clearance_source = trim(geom%clearance_policy)

      tr%clearance_cold_rad_um = geom%clearance_cold_rad * 1.0e6_dp
      if (perf%clearance_eff > tiny_real) then
         tr%clearance_eff_rad_um = perf%clearance_eff * 1.0e6_dp
      else
         tr%clearance_eff_rad_um = clearance_rad_m * 1.0e6_dp
      end if
      tr%clearance_diam_um = 2.0_dp * clearance_rad_m * 1.0e6_dp
      tr%psi_m_permille = (2.0_dp * clearance_rad_m / max(diameter_m, tiny_real)) * 1000.0_dp

      tr%rpm = op%speed_rpm
      tr%omega_rad_s = op%omega
      tr%UJ_m_s = perf%v_surface_mps
      if (tr%UJ_m_s <= tiny_real) tr%UJ_m_s = geom%radius * abs(op%omega)

      fr_N = sqrt(op%load_x**2 + op%load_y**2)
      tr%Fr_N = fr_N
      tr%pqr_MPa = fr_N / max(diameter_m * length_m, tiny_real) * 1.0e-6_dp

      tr%oil_iso_vg = real(oil%iso_vg, dp)
      tr%oil_model = trim(oil%name)

      tr%Teff_C = perf%tmean_film - 273.15_dp

      grade = normalize_oil_grade(oil%name)
      grade_r = real(grade, dp)
      tr%oil_iso_vg = grade_r

      t_for_mu = perf%teff_visc
      if (t_for_mu <= 0.0_dp) t_for_mu = perf%tmean_film
      if (t_for_mu <= 0.0_dp) t_for_mu = op%t_inlet

      mu_eff = viscosity_oil(t_for_mu, oil, grade)
      rho_eff = density_oil(t_for_mu, oil, grade)
      cp_eff = cp_oil(t_for_mu, oil, grade)
      nu_eff = kinematic_viscosity_din51563(t_for_mu, grade)

      tr%mu_Pa_s = mu_eff
      tr%rho_kg_m3 = rho_eff
      tr%cp_J_kgK = cp_eff
      if (nu_eff > 0.0_dp) then
         tr%nu_cSt = nu_eff * 1.0e6_dp
      else
         tr%nu_cSt = mu_eff / max(rho_eff, tiny_real) * 1.0e6_dp
      end if

      psi_m = 2.0_dp * clearance_rad_m / max(diameter_m, tiny_real)
      if (mu_eff > tiny_real .and. abs(op%omega) > tiny_real) then
         tr%Sommerfeld = (tr%pqr_MPa * 1.0e6_dp) * psi_m * psi_m / (mu_eff * abs(op%omega))
      else
         tr%Sommerfeld = 0.0_dp
      end if

      tr%eccentricity_x_m = perf%ecc_x
      tr%eccentricity_y_m = perf%ecc_y

      ecc_mag = sqrt(perf%ecc_x**2 + perf%ecc_y**2)
      if (clearance_rad_m > tiny_real) then
         tr%epsilon = ecc_mag / clearance_rad_m
      else
         tr%epsilon = 0.0_dp
      end if

      if (ecc_mag > tiny_real) then
         tr%attitude_angle_deg = atan2(abs(perf%ecc_x), max(abs(perf%ecc_y), tiny_real)) * 180.0_dp / pi
      else
         tr%attitude_angle_deg = 0.0_dp
      end if

      tr%hmin_m  = perf%hmin
      tr%hmin_mm = perf%hmin * 1000.0_dp

      if (clearance_rad_m > tiny_real) then
         tr%hrmin_reconstructed_mm = clearance_rad_m * (1.0_dp - tr%epsilon) * 1000.0_dp
      else
         tr%hrmin_reconstructed_mm = 0.0_dp
      end if

      tr%pmax_Pa = perf%pmax
      tr%Pfr_W   = perf%power_loss

      tr%thermal_qs_model = trim(ctrl%thermal_qs_model)
      tr%h_conv_W_m2K = perf%h_conv_natural
      tr%Ra = perf%Ra_natural
      tr%Nu = perf%Nu_natural

      tr%equilibrium_iterations = niter
      tr%thermal_iterations = perf%n_thermal_iters

      if (converged) then
         tr%status = 'CONVERGED'
      else
         tr%status = 'NOT_CONV'
      end if

      tr%message = ''

      qh = 0.0_dp
      if (allocated(state%q_wall)) then
         area_cell = geom%radius * mesh%dtheta * mesh%dz
         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               if (.not. mesh%active(i,j)) cycle
               qh = qh + state%q_wall(i,j) * area_cell
            end do
         end do
      end if

      q_shaft = 0.0_dp
      if (ctrl%include_shaft_conduction) then
         a_cross = pi * geom%radius**2
         l_eff   = 1.5_dp * geom%diameter
         c_shaft = (46.0_dp * a_cross) / max(l_eff, 1.0e-12_dp)
         q_shaft = c_shaft * max(perf%tmean_film - op%t_amb, 0.0_dp)
      end if

      tr%Q_removed_W = qh + q_shaft

      tr%energy_balance_residual_W = perf%power_loss - qh - q_shaft

      if (allocated(state%q_wall) .and. count(mesh%active) == 0) then
         tr%Q_removed_W = 0.0_dp
         tr%energy_balance_residual_W = 0.0_dp
      end if

   end subroutine collect_traceability

   subroutine write_traceability_csv_header(iu)
      integer(i4), intent(in) :: iu
      write(iu, '(a)') &
         'case_id,' // &
         'catalog_code,' // &
         'shell_type,' // &
         'size_token,' // &
         'D_mm,' // &
         'B_eff_mm,' // &
         'L_over_D,' // &
         'journal_area_m2,' // &
         'heat_exchange_area_m2,' // &
         'heat_area_factor,' // &
         'clearance_source,' // &
         'clearance_cold_rad_um,' // &
         'clearance_eff_rad_um,' // &
         'clearance_diam_um,' // &
         'psi_m_permille,' // &
         'rpm,' // &
         'omega_rad_s,' // &
         'UJ_m_s,' // &
         'Fr_N,' // &
         'pqr_MPa,' // &
         'oil_iso_vg,' // &
         'oil_model,' // &
         'Teff_C,' // &
         'mu_Pa_s,' // &
         'nu_cSt,' // &
         'rho_kg_m3,' // &
         'cp_J_kgK,' // &
         'Sommerfeld,' // &
         'eccentricity_x_m,' // &
         'eccentricity_y_m,' // &
         'epsilon,' // &
         'attitude_angle_deg,' // &
         'hmin_m,' // &
         'hmin_mm,' // &
         'hrmin_reconstructed_mm,' // &
         'pmax_Pa,' // &
         'Pfr_W,' // &
         'thermal_qs_model,' // &
         'h_conv_W_m2K,' // &
         'Ra,' // &
         'Nu,' // &
         'Q_removed_W,' // &
         'energy_balance_residual_W,' // &
         'equilibrium_iterations,' // &
         'thermal_iterations,' // &
         'status,' // &
         'message'
   end subroutine write_traceability_csv_header

   subroutine write_traceability_csv_row(iu, tr)
      integer(i4),         intent(in) :: iu
      type(traceability_t), intent(in) :: tr

      character(len=256) :: msg_esc
      character(len=64)  :: str_val(42)
      integer(i4) :: i

      msg_esc = tr%message
      if (len_trim(msg_esc) == 0) msg_esc = '-'

      write(str_val(1),  '(es16.8)') tr%D_mm
      write(str_val(2),  '(es16.8)') tr%B_eff_mm
      write(str_val(3),  '(es16.8)') tr%L_over_D
      write(str_val(4),  '(es16.8)') tr%journal_area_m2
      write(str_val(5),  '(es16.8)') tr%heat_exchange_area_m2
      write(str_val(6),  '(es16.8)') tr%heat_area_factor
      write(str_val(7),  '(es16.8)') tr%clearance_cold_rad_um
      write(str_val(8),  '(es16.8)') tr%clearance_eff_rad_um
      write(str_val(9),  '(es16.8)') tr%clearance_diam_um
      write(str_val(10), '(es16.8)') tr%psi_m_permille
      write(str_val(11), '(es16.8)') tr%rpm
      write(str_val(12), '(es16.8)') tr%omega_rad_s
      write(str_val(13), '(es16.8)') tr%UJ_m_s
      write(str_val(14), '(es16.8)') tr%Fr_N
      write(str_val(15), '(es16.8)') tr%pqr_MPa
      write(str_val(16), '(es16.8)') tr%oil_iso_vg
      write(str_val(17), '(es16.8)') tr%Teff_C
      write(str_val(18), '(es16.8)') tr%mu_Pa_s
      write(str_val(19), '(es16.8)') tr%nu_cSt
      write(str_val(20), '(es16.8)') tr%rho_kg_m3
      write(str_val(21), '(es16.8)') tr%cp_J_kgK
      write(str_val(22), '(es16.8)') tr%Sommerfeld
      write(str_val(23), '(es16.8)') tr%eccentricity_x_m
      write(str_val(24), '(es16.8)') tr%eccentricity_y_m
      write(str_val(25), '(es16.8)') tr%epsilon
      write(str_val(26), '(es16.8)') tr%attitude_angle_deg
      write(str_val(27), '(es16.8)') tr%hmin_m
      write(str_val(28), '(es16.8)') tr%hmin_mm
      write(str_val(29), '(es16.8)') tr%hrmin_reconstructed_mm
      write(str_val(30), '(es16.8)') tr%pmax_Pa
      write(str_val(31), '(es16.8)') tr%Pfr_W
      write(str_val(32), '(es16.8)') tr%h_conv_W_m2K
      write(str_val(33), '(es16.8)') tr%Ra
      write(str_val(34), '(es16.8)') tr%Nu
      write(str_val(35), '(es16.8)') tr%Q_removed_W
      write(str_val(36), '(es16.8)') tr%energy_balance_residual_W
      write(str_val(37), '(es16.8)') tr%equilibrium_iterations * 1.0_dp
      write(str_val(38), '(es16.8)') tr%thermal_iterations * 1.0_dp

      write(iu, '(a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a,",",a)') &
         trim(tr%case_id), &
         trim(tr%catalog_code), &
         trim(tr%shell_type), &
         trim(tr%size_token), &
         trim(adjustl(str_val(1))), &
         trim(adjustl(str_val(2))), &
         trim(adjustl(str_val(3))), &
         trim(adjustl(str_val(4))), &
         trim(adjustl(str_val(5))), &
         trim(adjustl(str_val(6))), &
         trim(tr%clearance_source), &
         trim(adjustl(str_val(7))), &
         trim(adjustl(str_val(8))), &
         trim(adjustl(str_val(9))), &
         trim(adjustl(str_val(10))), &
         trim(adjustl(str_val(11))), &
         trim(adjustl(str_val(12))), &
         trim(adjustl(str_val(13))), &
         trim(adjustl(str_val(14))), &
         trim(adjustl(str_val(15))), &
         trim(adjustl(str_val(16))), &
         trim(tr%oil_model), &
         trim(adjustl(str_val(17))), &
         trim(adjustl(str_val(18))), &
         trim(adjustl(str_val(19))), &
         trim(adjustl(str_val(20))), &
         trim(adjustl(str_val(21))), &
         trim(adjustl(str_val(22))), &
         trim(adjustl(str_val(23))), &
         trim(adjustl(str_val(24))), &
         trim(adjustl(str_val(25))), &
         trim(adjustl(str_val(26))), &
         trim(adjustl(str_val(27))), &
         trim(adjustl(str_val(28))), &
         trim(adjustl(str_val(29))), &
         trim(adjustl(str_val(30))), &
         trim(adjustl(str_val(31))), &
         trim(tr%thermal_qs_model), &
         trim(adjustl(str_val(32))), &
         trim(adjustl(str_val(33))), &
         trim(adjustl(str_val(34))), &
         trim(adjustl(str_val(35))), &
         trim(adjustl(str_val(36))), &
         trim(adjustl(str_val(37))), &
         trim(adjustl(str_val(38))), &
         trim(tr%status), &
         trim(msg_esc)

   end subroutine write_traceability_csv_row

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

end module mod_traceability
