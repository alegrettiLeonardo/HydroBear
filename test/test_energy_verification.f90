program test_energy_verification
   !! =========================================================================
   !! HydroBear - Verificacao da equacao de energia (transporte conservativo)
   !!
   !!  E1  dissipacao x parede, sem escoamento:  T = T_amb + Phi/h_eq
   !!  E2  conducao circunferencial com fonte modulada (solucao analitica),
   !!      ordem de convergencia
   !!  E3  filme de Couette adiabatico: T(s) = T_in + Phi s / (rho cp h U/2)
   !!  E4  Couette com troca de parede: solucao exponencial, refino de malha
   !!  E5  balanco de volume de controle (todas as parcelas integradas)
   !!  E6  fracao molhada: mesma elevacao de temperatura, metade da potencia
   !!
   !! Fluxos de massa prescritos (adimensionais): f = Q / (c U L).
   !! Tolerancias pre-definidas neste arquivo antes da execucao.
   !! =========================================================================
   use mod_kinds,         only : dp, i4
   use mod_constants,     only : zero, one, half, twopi
   use mod_types,         only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, &
                                 solver_control_t, energy_balance_t
   use mod_mesh,          only : initialize_mesh
   use mod_solid_thermal, only : compute_equivalent_wall_resistance
   use mod_energy,        only : solve_energy_2d_sor
   implicit none

   real(dp), parameter :: pi = 3.14159265358979323846_dp
   real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 100.0e-6_dp
   real(dp), parameter :: rho0 = 850.0_dp, cp0 = 2000.0_dp, k0 = 0.13_dp, mu0 = 0.02_dp
   real(dp), parameter :: t_amb = 320.0_dp, t_in = 330.0_dp
   integer :: n_fail, n_pass, u_csv

   n_fail = 0; n_pass = 0
   open(newunit=u_csv, file='energy_verification.csv', status='replace', action='write')
   write(u_csv,'(a)') 'test,metric,value,tolerance,status'

   call test_source_wall()
   call test_conduction()
   call test_couette_adiabatic()
   call test_couette_wall()
   call test_wet_fraction()

   close(u_csv)
   write(*,'(a,i0,a,i0)') 'SUMMARY|pass=', n_pass, '|fail=', n_fail
   if (n_fail > 0) error stop 1

contains

   subroutine report(test, metric, value, tol, ok)
      character(len=*), intent(in) :: test, metric
      real(dp),         intent(in) :: value, tol
      logical,          intent(in) :: ok
      character(len=4) :: st
      if (ok) then
         st = 'PASS'; n_pass = n_pass + 1
      else
         st = 'FAIL'; n_fail = n_fail + 1
      end if
      write(*,'(a,a,a,a,a,es14.6,a,es10.3,a,a)') 'RESULT|', test, '|', metric, '|', value, '|', tol, '|', st
      write(u_csv,'(a,",",a,",",es16.8,",",es12.4,",",a)') test, metric, value, tol, trim(st)
   end subroutine report

   subroutine info(test, metric, value)
      character(len=*), intent(in) :: test, metric
      real(dp),         intent(in) :: value
      write(*,'(a,a,a,a,a,es14.6)') 'INFO|', test, '|', metric, '|', value
      write(u_csv,'(a,",",a,",",es16.8,",,INFO")') test, metric, value
   end subroutine info

   subroutine setup(nth, nz, npads, arc, omega, h_eq, geom, mesh, op, oil, solid, ctrl)
      integer,  intent(in) :: nth, nz, npads
      real(dp), intent(in) :: arc, omega, h_eq
      type(bearing_geom_t),   intent(out) :: geom
      type(mesh_t),           intent(out) :: mesh
      type(operating_cond_t), intent(out) :: op
      type(oil_prop_t),       intent(out) :: oil
      type(solid_thermal_t),  intent(out) :: solid
      type(solver_control_t), intent(out) :: ctrl

      geom%radius = radius; geom%diameter = 2.0_dp * radius; geom%length = length
      geom%clearance_rad = c; geom%clearance_cold_rad = c
      geom%n_pads = npads; geom%pad_arc_deg = arc
      mesh%ntheta = nth; mesh%nz = nz
      call initialize_mesh(geom, mesh)
      op%omega = omega; op%speed_rpm = omega * 60.0_dp / twopi
      op%t_inlet = t_in; op%t_amb = t_amb
      oil%name = 'PRESCRIBED_CONSTANT'
      oil%mu_ref = mu0; oil%rho_ref = rho0; oil%cp_ref = cp0; oil%k_ref = k0
      oil%t_ref = 313.15_dp; oil%beta_mu = zero; oil%beta_rho = zero
      solid%t_amb = t_amb
      ! resistencia equivalente imposta diretamente: h_eq = 1 / r_total_eq
      solid%r_total_eq = one / h_eq
      solid%h_equiv = h_eq
      ctrl%max_iter_energy = 400000
      ctrl%tol_energy = 1.0e-14_dp
      ctrl%relax_temperature = 1.0_dp
      ctrl%sor_log_screen = .false.
      ctrl%verbose = .false.
   end subroutine setup

   subroutine run(geom, mesh, op, oil, solid, ctrl, mu, fscale, wetv, t, eb, conv)
      !! fscale: fracao do fluxo de Couette de filme completo imposta nas faces
      !!         circunferenciais (0 = sem escoamento); wetv: fracao molhada uniforme.
      type(bearing_geom_t),   intent(in)    :: geom
      type(mesh_t),           intent(in)    :: mesh
      type(operating_cond_t), intent(in)    :: op
      type(oil_prop_t),       intent(in)    :: oil
      type(solid_thermal_t),  intent(inout) :: solid
      type(solver_control_t), intent(in)    :: ctrl
      real(dp),               intent(in)    :: mu(:,:), fscale, wetv
      real(dp), allocatable,  intent(out)   :: t(:,:)
      type(energy_balance_t), intent(out)   :: eb
      logical,                intent(out)   :: conv
      real(dp), allocatable :: h(:,:), p(:,:), q(:,:), fe(:,:), fw(:,:), fn(:,:), fs(:,:), wet(:,:)
      integer(i4) :: it
      real(dp) :: res, dzeta
      integer :: n1, n2

      n1 = mesh%ntheta; n2 = mesh%nz
      allocate(h(n1,n2), p(n1,n2), q(n1,n2), t(n1,n2), fe(n1,n2), fw(n1,n2), fn(n1,n2), fs(n1,n2), wet(n1,n2))
      h = c
      p = 101325.0_dp
      t = t_in
      dzeta = mesh%dz / geom%length
      fe = fscale * half * dzeta        ! H = 1, theta = 1
      fw = fe
      fn = zero; fs = zero
      wet = wetv
      call solve_energy_2d_sor(geom, mesh, op, oil, solid, ctrl, h, p, mu, t, q, conv, it, res, &
                               flux_e=fe, flux_w=fw, flux_n=fn, flux_s=fs, wet=wet, balance=eb)
   end subroutine run

   subroutine test_source_wall()
      type(bearing_geom_t) :: geom; type(mesh_t) :: mesh; type(operating_cond_t) :: op
      type(oil_prop_t) :: oil; type(solid_thermal_t) :: solid; type(solver_control_t) :: ctrl
      type(energy_balance_t) :: eb
      real(dp), allocatable :: t(:,:), mu(:,:)
      real(dp) :: omega, u, phi, h_eq, tex, err
      logical :: conv
      h_eq = 50.0_dp
      u = 2.0_dp; omega = u / radius
      call setup(32, 8, 1, 360.0_dp, omega, h_eq, geom, mesh, op, oil, solid, ctrl)
      allocate(mu(32,8)); mu = mu0
      call run(geom, mesh, op, oil, solid, ctrl, mu, zero, one, t, eb, conv)
      phi = mu0 * u * u / c
      tex = t_amb + phi / h_eq
      err = maxval(abs(t - tex)) / (phi / h_eq)
      call report('source_wall', 'max_rel_error_T_minus_Tamb', err, 1.0e-9_dp, err < 1.0e-9_dp .and. conv)
      call report('source_wall', 'balance_residual_over_source', abs(eb%residual_rel), 1.0e-9_dp, abs(eb%residual_rel) < 1.0e-9_dp)
      err = abs(eb%p_source - phi * twopi * radius * length) / (phi * twopi * radius * length)
      call report('source_wall', 'source_power_vs_mu_U2_over_h_times_area', err, 1.0e-12_dp, err < 1.0e-12_dp)
   end subroutine test_source_wall

   subroutine test_conduction()
      !! mu = mu0 (1 + a cos(theta)):  k h T''/R^2 - h_eq (T - T_amb) + Phi(theta) = 0
      !! T = T_amb + Phi0/h_eq + a Phi0 cos(theta) / (h_eq + k h / R^2)
      type(bearing_geom_t) :: geom; type(mesh_t) :: mesh; type(operating_cond_t) :: op
      type(oil_prop_t) :: oil; type(solid_thermal_t) :: solid; type(solver_control_t) :: ctrl
      type(energy_balance_t) :: eb
      real(dp), allocatable :: t(:,:), mu(:,:)
      real(dp), parameter :: a = 0.5_dp
      real(dp) :: omega, u, phi0, h_eq, kc, err(3), ord, tex
      integer :: nth(3), k, i, j
      logical :: conv
      h_eq = 5.0e-3_dp
      u = 5.0e-3_dp; omega = u / radius
      kc = k0 * c / radius**2
      nth = [16, 32, 64]
      do k = 1, 3
         call setup(nth(k), 4, 1, 360.0_dp, omega, h_eq, geom, mesh, op, oil, solid, ctrl)
         ! A condutividade generica do codigo e k_ref (1 - beta_k (T - t_ref)); a solucao
         ! analitica supoe k constante, entao t_ref e posto na temperatura media do caso.
         oil%t_ref = t_amb + (mu0 * u * u / c) / h_eq
         allocate(mu(nth(k),4))
         do i = 1, nth(k)
            mu(i,:) = mu0 * (one + a * cos(mesh%theta(i)))
         end do
         call run(geom, mesh, op, oil, solid, ctrl, mu, zero, one, t, eb, conv)
         phi0 = mu0 * u * u / c
         err(k) = zero
         do j = 1, 4
            do i = 1, nth(k)
               tex = t_amb + phi0 / h_eq + a * phi0 * cos(mesh%theta(i)) / (h_eq + kc)
               err(k) = max(err(k), abs(t(i,j) - tex))
            end do
         end do
         err(k) = err(k) / (a * phi0 / (h_eq + kc))
         call info('conduction', 'rel_error_of_modulated_amplitude', err(k))
         deallocate(mu, t)
      end do
      ord = log(err(2) / err(3)) / log(2.0_dp)
      call report('conduction', 'rel_error_n64', err(3), 2.0e-3_dp, err(3) < 2.0e-3_dp)
      call report('conduction', 'observed_order', ord, 1.7_dp, ord > 1.7_dp .and. ord < 2.3_dp)
      call report('conduction', 'balance_residual_over_source', abs(eb%residual_rel), 1.0e-8_dp, abs(eb%residual_rel) < 1.0e-8_dp)
   end subroutine test_conduction

   subroutine test_couette_adiabatic()
      !! Sapata unica (340 graus) alimentada por sulco a T_in; parede adiabatica.
      !! rho cp (h U/2) dT/ds = mu U^2 / h  =>  T(s) = T_in + 2 mu U s / (rho cp h^2)
      type(bearing_geom_t) :: geom; type(mesh_t) :: mesh; type(operating_cond_t) :: op
      type(oil_prop_t) :: oil; type(solid_thermal_t) :: solid; type(solver_control_t) :: ctrl
      type(energy_balance_t) :: eb
      real(dp), allocatable :: t(:,:), mu(:,:)
      real(dp) :: omega, u, slope, err, emax, s, tex, arc, qvol, pdiss, dt_out
      integer :: i, ilast, nact
      logical :: conv
      u = 10.0_dp; omega = u / radius
      arc = 340.0_dp
      call setup(180, 6, 1, arc, omega, 1.0e-12_dp, geom, mesh, op, oil, solid, ctrl)
      allocate(mu(180,6)); mu = mu0
      call run(geom, mesh, op, oil, solid, ctrl, mu, one, one, t, eb, conv)
      slope = 2.0_dp * mu0 * u / (rho0 * cp0 * c * c)          ! K/m
      emax = zero; nact = 0; ilast = 0
      do i = 1, mesh%ntheta
         if (.not. mesh%active(i,1)) cycle
         nact = nact + 1
         ilast = i
         s = real(nact, dp) * radius * mesh%dtheta               ! face de saida da celula (upwind)
         tex = t_in + slope * s
         emax = max(emax, abs(t(i,3) - tex))
      end do
      dt_out = slope * real(nact, dp) * radius * mesh%dtheta
      err = emax / dt_out
      call info('couette_adiabatic', 'analytic_outlet_temperature_rise_K', dt_out)
      call report('couette_adiabatic', 'max_error_over_outlet_rise', err, 1.0e-4_dp, err < 1.0e-4_dp .and. conv)
      qvol = half * c * u * length
      pdiss = mu0 * u * u / c * real(nact, dp) * radius * mesh%dtheta * length
      err = abs((eb%h_out_groove - eb%h_in_groove) - pdiss) / pdiss
      call report('couette_adiabatic', 'net_enthalpy_vs_dissipation', err, 1.0e-4_dp, err < 1.0e-4_dp)
      err = abs(eb%q_in_groove - qvol) / qvol
      call report('couette_adiabatic', 'inlet_flow_vs_h_U_L_over_2', err, 1.0e-12_dp, err < 1.0e-12_dp)
      call report('couette_adiabatic', 'mass_residual_over_inflow', abs(eb%m_residual_rel), 1.0e-12_dp, abs(eb%m_residual_rel) < 1.0e-12_dp)
      call report('couette_adiabatic', 'energy_residual_over_source', abs(eb%residual_rel), 1.0e-8_dp, abs(eb%residual_rel) < 1.0e-8_dp)
      err = abs(eb%t_out_mix - t(ilast,3))
      call report('couette_adiabatic', 'outlet_mixing_temperature_error_K', err, 1.0e-9_dp, err < 1.0e-9_dp)
   end subroutine test_couette_adiabatic

   subroutine test_couette_wall()
      !! Com troca de parede: T(s) = Tinf + (T_in - Tinf) exp(-h_eq s / (rho cp h U/2)),
      !! Tinf = T_amb + Phi/h_eq.  Upwind de primeira ordem: erro ~ O(ds).
      type(bearing_geom_t) :: geom; type(mesh_t) :: mesh; type(operating_cond_t) :: op
      type(oil_prop_t) :: oil; type(solid_thermal_t) :: solid; type(solver_control_t) :: ctrl
      type(energy_balance_t) :: eb
      real(dp), allocatable :: t(:,:), mu(:,:)
      real(dp) :: omega, u, h_eq, phi, tinf, lam, err(3), ord, s, tex, e
      integer :: nth(3), k, i, nact
      logical :: conv
      u = 10.0_dp; omega = u / radius
      h_eq = 4000.0_dp
      phi = mu0 * u * u / c
      tinf = t_amb + phi / h_eq
      lam = h_eq / (rho0 * cp0 * half * c * u)
      nth = [90, 180, 360]
      do k = 1, 3
         call setup(nth(k), 4, 1, 340.0_dp, omega, h_eq, geom, mesh, op, oil, solid, ctrl)
         allocate(mu(nth(k),4)); mu = mu0
         call run(geom, mesh, op, oil, solid, ctrl, mu, one, one, t, eb, conv)
         e = zero; nact = 0
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,1)) cycle
            nact = nact + 1
            s = (real(nact, dp) - half) * radius * mesh%dtheta    ! centro da celula
            tex = tinf + (t_in - tinf) * exp(-lam * s)
            e = max(e, abs(t(i,2) - tex))
         end do
         err(k) = e / abs(t_in - tinf)
         call info('couette_wall', 'max_rel_error', err(k))
         call info('couette_wall', 'energy_residual_over_source', eb%residual_rel)
         deallocate(mu, t)
      end do
      ord = log(err(2) / err(3)) / log(2.0_dp)
      call report('couette_wall', 'rel_error_n360', err(3), 2.0e-2_dp, err(3) < 2.0e-2_dp)
      call report('couette_wall', 'observed_order_upwind', ord, 0.8_dp, ord > 0.8_dp .and. ord < 1.3_dp)
      call report('couette_wall', 'energy_residual_over_source', abs(eb%residual_rel), 1.0e-8_dp, abs(eb%residual_rel) < 1.0e-8_dp)
      e = abs(eb%p_source - (eb%h_out_groove - eb%h_in_groove) - eb%q_wall - eb%q_cond_groove) / eb%p_source
      call report('couette_wall', 'explicit_parcels_closure', e, 1.0e-8_dp, e < 1.0e-8_dp)
   end subroutine test_couette_wall

   subroutine test_wet_fraction()
      !! Filme estriado com fracao molhada 0.5 e metade do fluxo de massa:
      !! mesma elevacao de temperatura, metade da potencia dissipada.
      type(bearing_geom_t) :: geom; type(mesh_t) :: mesh; type(operating_cond_t) :: op
      type(oil_prop_t) :: oil; type(solid_thermal_t) :: solid; type(solver_control_t) :: ctrl
      type(energy_balance_t) :: eb1, eb2
      real(dp), allocatable :: t1(:,:), t2(:,:), mu(:,:)
      real(dp) :: omega, u, d
      logical :: conv
      u = 10.0_dp; omega = u / radius
      call setup(120, 4, 1, 340.0_dp, omega, 1.0e-12_dp, geom, mesh, op, oil, solid, ctrl)
      allocate(mu(120,4)); mu = mu0
      call run(geom, mesh, op, oil, solid, ctrl, mu, one, one, t1, eb1, conv)
      call run(geom, mesh, op, oil, solid, ctrl, mu, half, half, t2, eb2, conv)
      d = maxval(abs(t1 - t2), mask=mesh%active) / (maxval(t1, mask=mesh%active) - t_in)
      call report('wet_fraction', 'temperature_field_difference', d, 1.0e-6_dp, d < 1.0e-6_dp)
      d = abs(eb2%p_source / eb1%p_source - half)
      call report('wet_fraction', 'source_power_ratio_minus_half', d, 1.0e-12_dp, d < 1.0e-12_dp)
      call report('wet_fraction', 'energy_residual_over_source', abs(eb2%residual_rel), 1.0e-8_dp, abs(eb2%residual_rel) < 1.0e-8_dp)
   end subroutine test_wet_fraction

end program test_energy_verification
