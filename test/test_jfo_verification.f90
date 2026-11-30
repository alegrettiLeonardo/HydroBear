program test_jfo_verification
   !! =========================================================================
   !! HydroBear - Verificacao do modelo de cavitacao JFO / Elrod-Adams
   !!
   !!  J1  recuperacao do filme completo (sem cavitacao, theta > 1 em todo o dominio)
   !!  J2  balanco de massa local e global (residuo algebrico verdadeiro)
   !!  J3  complementaridade e difusao espuria na zona cavitada
   !!  J4  sensibilidade da forca a largura de regularizacao (eps_smooth)
   !!  J5  coerencia equilibrio x linearizacao (mesma lei de cavitacao)
   !!  J6  comparacao com obstaculo de pressao (Reynolds/Swift-Stieber, PSOR)
   !!
   !! Compilar com -cpp.  -DHB_SWITCH: formulacao nodal de Elrod-Adams;
   !! -DHB_LEGACY: formulacao original selecionada explicitamente; sem macros:
   !! arvore baseline (campos novos de solver_control_t ausentes).
   !! Tolerancias pre-definidas neste arquivo antes da execucao.
   !! =========================================================================
   use mod_kinds,     only : dp, i4
   use mod_constants, only : zero, one, half, twopi
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, solver_control_t
   use mod_mesh,      only : initialize_mesh
   use mod_geometry,  only : compute_film_geometry
   use mod_reynolds,  only : solve_reynolds_2d_sor, assemble_reynolds_coefficients, build_reynolds_scales_from_fields
   use mod_scaling,   only : nondim_scale_t
   use mod_integrals, only : compute_hydrodynamic_forces
   implicit none

   real(dp), parameter :: pi = 3.14159265358979323846_dp
   real(dp), parameter :: beta_bulk = 1.5e9_dp
   integer :: n_fail, n_pass, u_csv
   character(len=32) :: switch_tag

   n_fail = 0; n_pass = 0
#ifdef HB_SWITCH
   switch_tag = 'elrod_nodal'
#else
   switch_tag = 'legacy_symmetric'
#endif
   open(newunit=u_csv, file='jfo_verification_'//trim(switch_tag)//'.csv', status='replace', action='write')
   write(u_csv,'(a)') 'test,metric,value,tolerance,status'

   call test_full_film_recovery()
   call test_mass_balance()
   call test_eps_sensitivity()
   call test_model_comparison()

   close(u_csv)
   write(*,'(a,a,a,i0,a,i0)') 'SUMMARY|', trim(switch_tag), '|pass=', n_pass, '|fail=', n_fail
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

   subroutine setup(nth, nz, npads, arc, radius, length, c, omega, p_amb, p_cav, geom, mesh, op, ctrl)
      integer,  intent(in) :: nth, nz, npads
      real(dp), intent(in) :: arc, radius, length, c, omega, p_amb, p_cav
      type(bearing_geom_t),   intent(out) :: geom
      type(mesh_t),           intent(out) :: mesh
      type(operating_cond_t), intent(out) :: op
      type(solver_control_t), intent(out) :: ctrl

      geom%radius = radius
      geom%diameter = 2.0_dp * radius
      geom%length = length
      geom%clearance_rad = c
      geom%clearance_cold_rad = c
      geom%n_pads = npads
      geom%pad_arc_deg = arc
      mesh%ntheta = nth
      mesh%nz = nz
      call initialize_mesh(geom, mesh)
      op%omega = omega
      op%speed_rpm = omega * 60.0_dp / twopi
      op%p_inlet = p_amb
      op%p_outlet = p_amb
      ctrl%max_iter_reynolds = 400000
      ctrl%tol_reynolds = 1.0e-13_dp
      ctrl%omega_sor = 1.25_dp
      ctrl%sor_log_screen = .false.
      ctrl%verbose = .false.
      ctrl%p_cav = p_cav
      ctrl%enforce_cavitation = .true.
      ctrl%cavitation_model = 'jfo'
#ifdef HB_SWITCH
      ctrl%jfo_switch_model = 'elrod_nodal'
#endif
#ifdef HB_LEGACY
      ! formulacao original (por face, tres larguras de suavizacao)
      ctrl%jfo_switch_model = 'legacy_symmetric'
#endif
   end subroutine setup

   subroutine solve_jfo(geom, mesh, op, ctrl, ex, ey, vx, vy, mu0, p, th, fx, fy, conv, it)
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(solver_control_t), intent(in)  :: ctrl
      real(dp), intent(in) :: ex, ey, vx, vy, mu0
      real(dp), allocatable, intent(out) :: p(:,:), th(:,:)
      real(dp), intent(out) :: fx, fy
      logical,  intent(out) :: conv
      integer(i4), intent(out) :: it
      type(bearing_geom_t) :: g
      type(operating_cond_t) :: o
      real(dp), allocatable :: h(:,:), dh(:,:), mu(:,:), pg(:,:)
      real(dp) :: res

      g = geom; g%eccentricity_x = ex; g%eccentricity_y = ey
      o = op;   o%ecc_dot_x = vx;      o%ecc_dot_y = vy
      allocate(h(mesh%ntheta,mesh%nz), dh(mesh%ntheta,mesh%nz), mu(mesh%ntheta,mesh%nz))
      allocate(p(mesh%ntheta,mesh%nz), th(mesh%ntheta,mesh%nz), pg(mesh%ntheta,mesh%nz))
      call compute_film_geometry(g, mesh, h, dh)
      mu = mu0
      p = max(o%p_inlet, ctrl%p_cav)
      call solve_reynolds_2d_sor(g, mesh, o, ctrl, h, dh, mu, p, conv, it, res, theta_out_field=th)
      pg = p - o%p_outlet
      call compute_hydrodynamic_forces(g, mesh, pg, fx, fy)
   end subroutine solve_jfo

   subroutine solve_psor(geom, mesh, op, ctrl, ex, ey, mu0, p, fx, fy, cavitate)
      !! Referencia interna: Reynolds de filme completo (cavitate=.false.) ou
      !! obstaculo p >= p_cav por SOR projetado (Reynolds/Swift-Stieber).
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      type(solver_control_t), intent(in)  :: ctrl
      real(dp), intent(in) :: ex, ey, mu0
      real(dp), allocatable, intent(out) :: p(:,:)
      real(dp), intent(out) :: fx, fy
      logical, intent(in) :: cavitate
      type(bearing_geom_t) :: g
      type(nondim_scale_t) :: sc
      real(dp), allocatable :: h(:,:), dh(:,:), mu(:,:), ae(:,:), aw(:,:), an(:,:), as(:,:), ap(:,:), su(:,:), pg(:,:)
      integer :: i, j, ie, iw, iter, n1, n2
      real(dp) :: rhs, pnew, dmax, pc, w

      n1 = mesh%ntheta; n2 = mesh%nz
      g = geom; g%eccentricity_x = ex; g%eccentricity_y = ey
      allocate(h(n1,n2), dh(n1,n2), mu(n1,n2), p(n1,n2), pg(n1,n2))
      allocate(ae(n1,n2), aw(n1,n2), an(n1,n2), as(n1,n2), ap(n1,n2), su(n1,n2))
      call compute_film_geometry(g, mesh, h, dh)
      mu = mu0
      call build_reynolds_scales_from_fields(g, mesh, op, ctrl, mu, sc)
      call assemble_reynolds_coefficients(sc, mesh, op, h / sc%c_ref, dh / sc%c_ref, mu / sc%mu_ref, ae, aw, an, as, ap, su)
      pc = sc%p_cav_bar
      p = sc%p_inlet_bar
      w = 1.7_dp
      do iter = 1, 400000
         dmax = zero
         do j = 1, n2
            do i = 1, n1
               if (.not. mesh%active(i,j)) cycle
               ie = i + 1; if (ie > n1) ie = 1
               iw = i - 1; if (iw < 1) iw = n1
               rhs = su(i,j) + ae(i,j) * p(ie,j) + aw(i,j) * p(iw,j)
               if (j < n2) rhs = rhs + an(i,j) * p(i,j+1)
               if (j > 1)  rhs = rhs + as(i,j) * p(i,j-1)
               pnew = (one - w) * p(i,j) + w * rhs / ap(i,j)
               if (cavitate) pnew = max(pnew, pc)
               dmax = max(dmax, abs(pnew - p(i,j)))
               p(i,j) = pnew
            end do
         end do
         if (dmax < 1.0e-13_dp * max(maxval(abs(p)), one)) exit
      end do
      p = p * sc%p_ref
      pg = p - op%p_outlet
      call compute_hydrodynamic_forces(g, mesh, pg, fx, fy)
   end subroutine solve_psor

   subroutine test_full_film_recovery()
      !! Mancal 360 graus pressurizado: p_amb >> queda de pressao hidrodinamica e
      !! p_cav = 0 (absoluta) => theta > 1 em todo o dominio.  O JFO deve reproduzir
      !! o Reynolds de filme completo (a menos da compressibilidade p/beta).
      real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 70.0e-6_dp, omega = 100.0_dp, mu0 = 0.02_dp
      type(bearing_geom_t) :: geom
      type(mesh_t) :: mesh
      type(operating_cond_t) :: op
      type(solver_control_t) :: ctrl
      real(dp), allocatable :: p(:,:), th(:,:), pff(:,:)
      real(dp) :: fx, fy, fxr, fyr, d, pamb(2), epsv(4), tol
      logical :: conv
      integer(i4) :: it
      integer :: k, m
      character(len=40) :: tag

      pamb = [0.5e6_dp, 2.0e6_dp]
      epsv = [1.0e-3_dp, 1.0e-4_dp, 1.0e-5_dp, 1.0e-6_dp]
      do k = 1, 2
         call setup(64, 16, 1, 360.0_dp, radius, length, c, omega, pamb(k), zero, geom, mesh, op, ctrl)
         call solve_psor(geom, mesh, op, ctrl, 0.3_dp * c, zero, mu0, pff, fxr, fyr, .false.)
         call info('full_film_recovery', 'reference_min_abs_pressure_Pa', minval(pff))
         deallocate(pff)
         do m = 1, 4
            ctrl%epsilon_smooth_eq = epsv(m)
            call solve_jfo(geom, mesh, op, ctrl, 0.3_dp * c, zero, zero, zero, mu0, p, th, fx, fy, conv, it)
            d = sqrt((fx - fxr)**2 + (fy - fyr)**2) / sqrt(fxr**2 + fyr**2)
            write(tag,'(a,i0,a,es7.1)') 'force_rel_dev_pamb', nint(pamb(k) / 1.0e5_dp), 'bar_eps', epsv(m)
            ! tolerancia: compressibilidade p/beta (~1.3e-3 a 20 bar) + discretizacao upwind => 1%
            tol = 1.0e-2_dp
            if (m == 1) then
               call report('full_film_recovery', trim(tag), d, tol, d < tol .and. conv)
            else
               call info('full_film_recovery', trim(tag), d)
            end if
            call info('full_film_recovery', trim(tag)//'_min_theta_minus_1', minval(th) - one)
            deallocate(p, th)
         end do
      end do
   end subroutine test_full_film_recovery

   subroutine mass_residual(geom, mesh, op, ctrl, ex, ey, mu0, th, eps_sw, nodal, rloc, rglob, qscale, leak, spur)
      !! Recalcula independentemente os fluxos conservativos (adimensionais):
      !!   q_theta = 0.5 u h theta_upwind - (fluxo de Poiseuille) ;  q_z = -(fluxo de Poiseuille axial)
      !! Poiseuille nodal (Elrod-Adams):  D (Phi_N - Phi_P), Phi = max(theta-1, 0)
      !! Poiseuille legado (por face):    D g_face (theta_N - theta_P)
      !! "spur": soma |fluxo de Poiseuille| nas faces entre DUAS celulas cavitadas
      !!         (onde p = p_cav e o fluxo de pressao deve ser nulo) / soma do fluxo de Couette.
      type(bearing_geom_t),   intent(in) :: geom
      type(mesh_t),           intent(in) :: mesh
      type(operating_cond_t), intent(in) :: op
      type(solver_control_t), intent(in) :: ctrl
      real(dp), intent(in) :: ex, ey, mu0, th(:,:), eps_sw
      logical,  intent(in) :: nodal
      real(dp), intent(out) :: rloc, rglob, qscale, leak, spur
      type(bearing_geom_t) :: g
      type(nondim_scale_t) :: sc
      real(dp), allocatable :: h(:,:), dh(:,:), mu(:,:), gam(:,:)
      integer :: i, j, ie, iw, n1, n2
      real(dp) :: bb, dth, dze, qe, qw, qn, qs, r, thf, hf, cav_diff, cav_conv, d

      n1 = mesh%ntheta; n2 = mesh%nz
      g = geom; g%eccentricity_x = ex; g%eccentricity_y = ey
      allocate(h(n1,n2), dh(n1,n2), mu(n1,n2), gam(n1,n2))
      call compute_film_geometry(g, mesh, h, dh)
      mu = mu0
      call build_reynolds_scales_from_fields(g, mesh, op, ctrl, mu, sc)
      h = h / sc%c_ref
      gam = h**3 / (12.0_dp * mu / sc%mu_ref)
      bb = beta_bulk / sc%p_ref
      dth = sc%dtheta_ref; dze = sc%dzeta_ref
      thf = one
      if (sc%p_inlet_bar > sc%p_cav_bar) thf = exp((sc%p_inlet_bar - sc%p_cav_bar) / bb)
      rloc = zero; rglob = zero; qscale = zero; leak = zero
      cav_diff = zero; cav_conv = zero
      do j = 1, n2
         do i = 1, n1
            if (.not. mesh%active(i,j)) cycle
            ie = i + 1; if (ie > n1) ie = 1
            iw = i - 1; if (iw < 1) iw = n1
            ! leste (fluxo no sentido +theta)
            if (mesh%active(ie,j)) then
               hf = half * (h(i,j) + h(ie,j))
               d = pois(th(i,j), th(ie,j), hm(gam(i,j), gam(ie,j)) * bb / dth, nodal, eps_sw)
               qe = half * hf * th(i,j) - d
               if (th(i,j) < one .and. th(ie,j) < one) cav_diff = cav_diff + abs(d)
            else
               hf = h(i,j)
               d = pois(th(i,j), thf, gam(i,j) * bb * 2.0_dp / dth, nodal, eps_sw)
               qe = half * hf * th(i,j) - d
            end if
            if (th(i,j) < one) cav_conv = cav_conv + half * hf * th(i,j)
            ! oeste
            if (mesh%active(iw,j)) then
               hf = half * (h(i,j) + h(iw,j))
               qw = half * hf * th(iw,j) - pois(th(iw,j), th(i,j), hm(gam(i,j), gam(iw,j)) * bb / dth, nodal, eps_sw)
            else
               hf = h(i,j)
               qw = half * hf * thf - pois(thf, th(i,j), gam(i,j) * bb * 2.0_dp / dth, nodal, eps_sw)
            end if
            ! norte / sul (fluxo no sentido +z)
            if (j < n2) then
               d = pois(th(i,j), th(i,j+1), sc%lambda_z2 * hm(gam(i,j), gam(i,j+1)) * bb / dze, nodal, eps_sw)
               qn = -d
               if (th(i,j) < one .and. th(i,j+1) < one) cav_diff = cav_diff + abs(d)
            else
               qn = -pois(th(i,j), thf, sc%lambda_z2 * gam(i,j) * bb * 2.0_dp / dze, nodal, eps_sw)
               leak = leak + qn * dth
            end if
            if (j > 1) then
               qs = -pois(th(i,j-1), th(i,j), sc%lambda_z2 * hm(gam(i,j), gam(i,j-1)) * bb / dze, nodal, eps_sw)
            else
               qs = -pois(thf, th(i,j), sc%lambda_z2 * gam(i,j) * bb * 2.0_dp / dze, nodal, eps_sw)
               leak = leak - qs * dth
            end if
            r = (qe - qw) * dze + (qn - qs) * dth
            rloc = max(rloc, abs(r))
            rglob = rglob + r
            qscale = max(qscale, half * h(i,j) * dze)
         end do
      end do
      spur = cav_diff / max(cav_conv, 1.0e-300_dp)

   end subroutine mass_residual

   pure function pois(ta, tb, dcoef, nodal, eps_sw) result(f)
      !! "gradiente" discreto de Poiseuille de a para b
      real(dp), intent(in) :: ta, tb, dcoef, eps_sw
      logical,  intent(in) :: nodal
      real(dp) :: f
      if (nodal) then
         f = dcoef * (max(tb - one, zero) - max(ta - one, zero))
      else
         f = sw(ta, tb, eps_sw) * dcoef * (tb - ta)
      end if
   end function pois

   pure function hm(a, b) result(m)
      real(dp), intent(in) :: a, b
      real(dp) :: m
      m = 2.0_dp * a * b / (a + b)
   end function hm

   pure function sw(ta, tb, eps_sw) result(gf)
      real(dp), intent(in) :: ta, tb, eps_sw
      real(dp) :: gf, x
      x = (half * (ta + tb) - one) / eps_sw
      gf = half * (one + x / sqrt(one + x * x))
   end function sw

   subroutine test_mass_balance()
      !! Mancal de 2 sapatas (130 graus), carregado, com cavitacao.
      real(dp), parameter :: radius = 0.04_dp, length = 0.0614_dp, c = 71.0e-6_dp, mu0 = 0.0165_dp
      type(bearing_geom_t) :: geom
      type(mesh_t) :: mesh
      type(operating_cond_t) :: op
      type(solver_control_t) :: ctrl
      real(dp), allocatable :: p(:,:), th(:,:)
      real(dp) :: fx, fy, rloc, rglob, qs, leak, spur, omega, eps_sw
      logical :: conv, nodal
      integer(i4) :: it

      omega = 1000.0_dp * twopi / 60.0_dp
      call setup(120, 30, 2, 130.0_dp, radius, length, c, omega, 101325.0_dp, 101325.0_dp, geom, mesh, op, ctrl)
      eps_sw = ctrl%epsilon_smooth_eq
#ifdef HB_SWITCH
      nodal = .true.
#else
      nodal = .false.
#endif
      call solve_jfo(geom, mesh, op, ctrl, 0.35_dp * c, -0.55_dp * c, zero, zero, mu0, p, th, fx, fy, conv, it)
      call mass_residual(geom, mesh, op, ctrl, 0.35_dp * c, -0.55_dp * c, mu0, th, eps_sw, nodal, rloc, rglob, qs, leak, spur)
      call info('mass_balance', 'sor_iterations', real(it, dp))
      call info('mass_balance', 'fx_N', fx)
      call info('mass_balance', 'fy_N', fy)
      call info('mass_balance', 'min_theta', minval(th, mask=mesh%active))
      call info('mass_balance', 'cavitated_area_fraction', real(count(th < one .and. mesh%active), dp) / real(count(mesh%active), dp))
      call info('mass_balance', 'axial_leakage_nd', leak)
      call report('mass_balance', 'converged', merge(one, zero, conv), one, conv)
      call report('mass_balance', 'max_local_residual_over_couette_flux', rloc / qs, 1.0e-8_dp, rloc / qs < 1.0e-8_dp)
      call report('mass_balance', 'global_residual_over_couette_flux', abs(rglob) / qs, 1.0e-8_dp, abs(rglob) / qs < 1.0e-8_dp)
      call report('mass_balance', 'min_gauge_pressure_ge_0', minval(p - ctrl%p_cav, mask=mesh%active), zero, &
                  minval(p - ctrl%p_cav, mask=mesh%active) >= zero)
      call report('mass_balance', 'complementarity_max_(p-pc)(1-theta)', &
                  maxval(abs((p - ctrl%p_cav) * (one - min(th, one))), mask=mesh%active), zero, &
                  maxval(abs((p - ctrl%p_cav) * (one - min(th, one))), mask=mesh%active) <= zero)
      ! difusao espuria: fluxo "de Poiseuille" residual dentro da zona cavitada / fluxo de Couette
      call report('mass_balance', 'spurious_diffusion_ratio_in_cavitated_zone', spur, 5.0e-2_dp, spur < 5.0e-2_dp)
   end subroutine test_mass_balance

   subroutine test_eps_sensitivity()
      !! Forca na posicao fixa em funcao de eps_smooth; referencia = menor eps convergido.
      real(dp), parameter :: radius = 0.04_dp, length = 0.0614_dp, c = 71.0e-6_dp, mu0 = 0.0165_dp
      type(bearing_geom_t) :: geom
      type(mesh_t) :: mesh
      type(operating_cond_t) :: op
      type(solver_control_t) :: ctrl
      real(dp), allocatable :: p(:,:), th(:,:)
      real(dp) :: fx(6), fy(6), epsv(6), omega, d, dmax
      logical :: conv(6)
      integer(i4) :: it
      integer :: m
      character(len=40) :: tag

      omega = 1000.0_dp * twopi / 60.0_dp
      epsv = [5.0e-3_dp, 2.236e-3_dp, 1.0e-3_dp, 1.0e-4_dp, 1.0e-5_dp, 1.0e-6_dp]
      call setup(120, 30, 2, 130.0_dp, radius, length, c, omega, 101325.0_dp, 101325.0_dp, geom, mesh, op, ctrl)
      do m = 1, 6
         ctrl%epsilon_smooth_eq = epsv(m)
         call solve_jfo(geom, mesh, op, ctrl, 0.35_dp * c, -0.55_dp * c, zero, zero, mu0, p, th, fx(m), fy(m), conv(m), it)
         write(tag,'(a,es8.2)') 'eps', epsv(m)
         call info('eps_sensitivity', trim(tag)//'_fx_N', fx(m))
         call info('eps_sensitivity', trim(tag)//'_fy_N', fy(m))
         call info('eps_sensitivity', trim(tag)//'_converged', merge(one, zero, conv(m)))
         call info('eps_sensitivity', trim(tag)//'_iterations', real(it, dp))
         deallocate(p, th)
      end do
      ! J5: as tres larguras usadas pelo codigo original (eq 1e-3, stiff 2.236e-3, damp 5e-3)
      ! devem produzir a MESMA forca na posicao de equilibrio para que K/C sejam a
      ! linearizacao de um unico modelo de forcas.
      dmax = zero
      do m = 1, 2
         d = sqrt((fx(m) - fx(3))**2 + (fy(m) - fy(3))**2) / sqrt(fx(3)**2 + fy(3)**2)
         dmax = max(dmax, d)
      end do
      call report('eps_sensitivity', 'force_spread_eq_vs_stiff_vs_damp_widths', dmax, 1.0e-3_dp, dmax < 1.0e-3_dp)
      d = sqrt((fx(3) - fx(6))**2 + (fy(3) - fy(6))**2) / sqrt(fx(6)**2 + fy(6)**2)
      call report('eps_sensitivity', 'force_bias_default_eps_vs_sharp_limit', d, 1.0e-2_dp, d < 1.0e-2_dp .and. conv(6))
   end subroutine test_eps_sensitivity

   subroutine test_model_comparison()
      !! JFO x obstaculo de pressao (Reynolds/Swift-Stieber) x filme completo, mesma posicao.
      real(dp), parameter :: radius = 0.04_dp, length = 0.0614_dp, c = 71.0e-6_dp, mu0 = 0.0165_dp
      type(bearing_geom_t) :: geom
      type(mesh_t) :: mesh
      type(operating_cond_t) :: op
      type(solver_control_t) :: ctrl
      real(dp), allocatable :: p(:,:), th(:,:), pr(:,:)
      real(dp) :: fx, fy, fxo, fyo, fxf, fyf, omega, d
      logical :: conv
      integer(i4) :: it

      omega = 1000.0_dp * twopi / 60.0_dp
      call setup(120, 30, 2, 130.0_dp, radius, length, c, omega, 101325.0_dp, 101325.0_dp, geom, mesh, op, ctrl)
      call solve_jfo(geom, mesh, op, ctrl, 0.35_dp * c, -0.55_dp * c, zero, zero, mu0, p, th, fx, fy, conv, it)
      call solve_psor(geom, mesh, op, ctrl, 0.35_dp * c, -0.55_dp * c, mu0, pr, fxo, fyo, .true.)
      deallocate(pr)
      call solve_psor(geom, mesh, op, ctrl, 0.35_dp * c, -0.55_dp * c, mu0, pr, fxf, fyf, .false.)
      call info('model_comparison', 'jfo_fx_N', fx);        call info('model_comparison', 'jfo_fy_N', fy)
      call info('model_comparison', 'obstacle_fx_N', fxo);  call info('model_comparison', 'obstacle_fy_N', fyo)
      call info('model_comparison', 'fullfilm_fx_N', fxf);  call info('model_comparison', 'fullfilm_fy_N', fyf)
      d = sqrt((fx - fxo)**2 + (fy - fyo)**2) / sqrt(fxo**2 + fyo**2)
      ! Com sulcos inundados a montante de cada sapata, a reformacao ocorre no sulco e
      ! JFO e Swift-Stieber devem coincidir na zona de pressao (diferenca: upwind 1a ordem).
      call report('model_comparison', 'jfo_vs_obstacle_force_rel_dev', d, 3.0e-2_dp, d < 3.0e-2_dp)
   end subroutine test_model_comparison

end program test_jfo_verification
