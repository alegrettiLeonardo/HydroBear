program test_reynolds_verification
   !! =========================================================================
   !! HydroBear - Verificacao do operador de Reynolds (ramo de filme completo)
   !!
   !! Convencoes (identicas as do solver):
   !!   h  = c - ex cos(theta) - ey sin(theta)
   !!   Fx = -int p cos(theta) dA ,  Fy = -int p sin(theta) dA   (forca no munhao)
   !!   Reynolds:  div( h^3/(12 mu) grad p ) = (U/2) dh/ds + dh/dt ,  s = R theta
   !!
   !! Tolerancias pre-definidas neste arquivo ANTES da execucao (nao ajustar
   !! retrospectivamente).  Saida: linhas "RESULT|id|metrica|valor|tol|status".
   !! =========================================================================
   use mod_kinds,     only : dp, i4
   use mod_constants, only : zero, one, half, twopi
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, solver_control_t
   use mod_mesh,      only : initialize_mesh
   use mod_geometry,  only : compute_film_geometry
   use mod_reynolds,  only : solve_reynolds_2d_sor
   use mod_integrals, only : compute_hydrodynamic_forces
   implicit none

   real(dp), parameter :: pi = 3.14159265358979323846_dp
   real(dp), parameter :: pa = 101325.0_dp
   integer :: n_fail, n_pass
   integer :: u_csv

   n_fail = 0
   n_pass = 0
   open(newunit=u_csv, file='reynolds_verification.csv', status='replace', action='write')
   write(u_csv,'(a)') 'test,metric,value,tolerance,status'

   call test_mms()
   call test_ocvirk()
   call test_sommerfeld_long()
   call test_concentric()
   call test_pure_squeeze()
   call test_squeeze_zero_speed()
   call test_velocity_inversion()
   call test_rotation_covariance()
   call test_spin_reversal()
   call test_discrete_residual()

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

   subroutine setup(nth, nz, radius, length, c, omega, geom, mesh, op, ctrl)
      integer,  intent(in) :: nth, nz
      real(dp), intent(in) :: radius, length, c, omega
      type(bearing_geom_t),   intent(out) :: geom
      type(mesh_t),           intent(out) :: mesh
      type(operating_cond_t), intent(out) :: op
      type(solver_control_t), intent(out) :: ctrl

      geom%radius = radius
      geom%diameter = 2.0_dp * radius
      geom%length = length
      geom%clearance_rad = c
      geom%clearance_cold_rad = c
      geom%n_pads = 1
      geom%pad_arc_deg = 360.0_dp
      geom%eccentricity_x = zero
      geom%eccentricity_y = zero
      mesh%ntheta = nth
      mesh%nz = nz
      call initialize_mesh(geom, mesh)
      op%omega = omega
      op%speed_rpm = omega * 60.0_dp / twopi
      op%p_inlet = pa
      op%p_outlet = pa
      op%ecc_dot_x = zero
      op%ecc_dot_y = zero
      ctrl%max_iter_reynolds = 400000
      ctrl%tol_reynolds = 1.0e-13_dp
      ctrl%omega_sor = 1.90_dp
      ctrl%sor_log_screen = .false.
      ctrl%verbose = .false.
      ctrl%p_cav = pa
      ctrl%enforce_cavitation = .false.
      ctrl%cavitation_model = 'none'
   end subroutine setup

   ! ----------------------------------------------------------------------
   ! Campos manufaturados
   ! ----------------------------------------------------------------------
   pure function mms_h(th, z, c, length) result(h)
      real(dp), intent(in) :: th, z, c, length
      real(dp) :: h
      h = c * (one - 0.5_dp * cos(th)) * (one + 0.2_dp * z / length)
   end function mms_h

   pure function mms_mu(th, z, length) result(mu)
      real(dp), intent(in) :: th, z, length
      real(dp) :: mu
      mu = 0.02_dp * (one + 0.3_dp * sin(th)) * (one + 0.2_dp * cos(pi * z / length))
   end function mms_mu

   pure function mms_p(th, z, length) result(p)
      real(dp), intent(in) :: th, z, length
      real(dp) :: p
      p = pa + 1.0e6_dp * cos(pi * z / length) * (one + 0.5_dp * sin(th) + 0.3_dp * cos(2.0_dp * th))
   end function mms_p

   pure function mms_flux_s(th, z, c, radius, length) result(f)
      !! Gamma * dp/ds  (s = R theta)
      real(dp), intent(in) :: th, z, c, radius, length
      real(dp) :: f, dpdth
      dpdth = 1.0e6_dp * cos(pi * z / length) * (0.5_dp * cos(th) - 0.6_dp * sin(2.0_dp * th))
      f = mms_h(th, z, c, length)**3 / (12.0_dp * mms_mu(th, z, length)) * dpdth / radius
   end function mms_flux_s

   pure function mms_flux_z(th, z, c, length) result(f)
      real(dp), intent(in) :: th, z, c, length
      real(dp) :: f, dpdz
      dpdz = -1.0e6_dp * (pi / length) * sin(pi * z / length) * (one + 0.5_dp * sin(th) + 0.3_dp * cos(2.0_dp * th))
      f = mms_h(th, z, c, length)**3 / (12.0_dp * mms_mu(th, z, length)) * dpdz
   end function mms_flux_z

   pure function mms_source(th, z, c, radius, length) result(s)
      !! S = d/ds(Gamma dp/ds) + d/dz(Gamma dp/dz), derivadas centrais de 4a ordem
      real(dp), intent(in) :: th, z, c, radius, length
      real(dp) :: s, dth, dz
      dth = 1.0e-3_dp
      dz  = 1.0e-3_dp * length
      s = ( -mms_flux_s(th + 2*dth, z, c, radius, length) + 8*mms_flux_s(th + dth, z, c, radius, length) &
            - 8*mms_flux_s(th - dth, z, c, radius, length) + mms_flux_s(th - 2*dth, z, c, radius, length) ) &
          / (12.0_dp * dth * radius) &
        + ( -mms_flux_z(th, z + 2*dz, c, length) + 8*mms_flux_z(th, z + dz, c, length) &
            - 8*mms_flux_z(th, z - dz, c, length) + mms_flux_z(th, z - 2*dz, c, length) ) / (12.0_dp * dz)
   end function mms_source

   subroutine test_mms()
      !! Solucao manufaturada com h(theta,z) e mu(theta,z) variaveis.
      !! A fonte e imposta via campo "dh_dtheta" equivalente: (omega/2) dh/dtheta = S.
      integer, parameter :: nlev = 4
      integer :: nth(nlev), nzz(nlev), k, i, j
      real(dp) :: err(nlev), ord, corr
      real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 70.0e-6_dp, omega = 100.0_dp
      type(bearing_geom_t) :: geom
      type(mesh_t) :: mesh
      type(operating_cond_t) :: op
      type(solver_control_t) :: ctrl
      real(dp), allocatable :: h(:,:), dh(:,:), mu(:,:), p(:,:), pex(:,:)
      logical :: conv
      integer(i4) :: it
      real(dp) :: res

      nth = [24, 48, 96, 192]
      nzz = [12, 24, 48, 96]
      do k = 1, nlev
         call setup(nth(k), nzz(k), radius, length, c, omega, geom, mesh, op, ctrl)
         allocate(h(nth(k),nzz(k)), dh(nth(k),nzz(k)), mu(nth(k),nzz(k)), p(nth(k),nzz(k)), pex(nth(k),nzz(k)))
         do j = 1, nzz(k)
            do i = 1, nth(k)
               h(i,j)   = mms_h(mesh%theta(i), mesh%z(j), c, length)
               mu(i,j)  = mms_mu(mesh%theta(i), mesh%z(j), length)
               pex(i,j) = mms_p(mesh%theta(i), mesh%z(j), length)
               dh(i,j)  = 2.0_dp * mms_source(mesh%theta(i), mesh%z(j), c, radius, length) / omega
            end do
         end do
         p = pa
         call solve_reynolds_2d_sor(geom, mesh, op, ctrl, h, dh, mu, p, conv, it, res)
         err(k) = sqrt(sum((p - pex)**2) / sum((pex - pa)**2))
         if (k == nlev) then
            ! correlacao de sinal: +1 = pressao correta, -1 = pressao espelhada
            corr = sum((p - pa) * (pex - pa)) / sqrt(sum((p - pa)**2) * sum((pex - pa)**2))
         end if
         call info('mms', 'rel_l2_error_n' // trim(itoa(nth(k))), err(k))
         deallocate(h, dh, mu, p, pex)
      end do
      ord = log(err(nlev-1) / err(nlev)) / log(2.0_dp)
      call report('mms', 'sign_correlation', corr, 0.999_dp, corr > 0.999_dp)
      call report('mms', 'rel_l2_error_finest', err(nlev), 5.0e-4_dp, err(nlev) < 5.0e-4_dp)
      call report('mms', 'observed_order', ord, 1.7_dp, ord > 1.7_dp .and. ord < 2.3_dp)
   end subroutine test_mms

   subroutine solve_plain(nth, nz, radius, length, c, omega, ex, ey, vx, vy, mu0, p, fx, fy, mesh_out, conv_out)
      integer,  intent(in) :: nth, nz
      real(dp), intent(in) :: radius, length, c, omega, ex, ey, vx, vy, mu0
      real(dp), allocatable, intent(out) :: p(:,:)
      real(dp), intent(out) :: fx, fy
      type(mesh_t), intent(out), optional :: mesh_out
      logical, intent(out), optional :: conv_out
      type(bearing_geom_t) :: geom
      type(mesh_t) :: mesh
      type(operating_cond_t) :: op
      type(solver_control_t) :: ctrl
      real(dp), allocatable :: h(:,:), dh(:,:), mu(:,:)
      logical :: conv
      integer(i4) :: it
      real(dp) :: res

      call setup(nth, nz, radius, length, c, omega, geom, mesh, op, ctrl)
      geom%eccentricity_x = ex
      geom%eccentricity_y = ey
      op%ecc_dot_x = vx
      op%ecc_dot_y = vy
      allocate(h(nth,nz), dh(nth,nz), mu(nth,nz), p(nth,nz))
      call compute_film_geometry(geom, mesh, h, dh)
      mu = mu0
      p = pa
      call solve_reynolds_2d_sor(geom, mesh, op, ctrl, h, dh, mu, p, conv, it, res)
      p = p - pa
      call compute_hydrodynamic_forces(geom, mesh, p, fx, fy)
      if (present(mesh_out)) mesh_out = mesh
      if (present(conv_out)) conv_out = conv
   end subroutine solve_plain

   subroutine test_ocvirk()
      !! Mancal curto: p - pa = -3 mu U e sin(theta) (L^2/4 - z^2) / (R h^3)
      real(dp), parameter :: radius = 0.04_dp, c = 70.0e-6_dp, omega = 100.0_dp, mu0 = 0.02_dp
      real(dp) :: ld(2), err(2), length, e, hloc, pan, num, den, corr, ratio
      real(dp), allocatable :: p(:,:)
      real(dp) :: fx, fy
      type(mesh_t) :: mesh
      integer :: k, i, j

      ld = [0.10_dp, 0.05_dp]
      e = 0.5_dp * c
      corr = zero
      do k = 1, 2
         length = ld(k) * 2.0_dp * radius
         call solve_plain(128, 24, radius, length, c, omega, e, zero, zero, zero, mu0, p, fx, fy, mesh)
         num = zero; den = zero; corr = zero
         do j = 1, mesh%nz
            do i = 1, mesh%ntheta
               hloc = c - e * cos(mesh%theta(i))
               pan = -3.0_dp * mu0 * (omega * radius) * e * sin(mesh%theta(i)) * &
                     (0.25_dp * length**2 - mesh%z(j)**2) / (radius * hloc**3)
               num = num + (p(i,j) - pan)**2
               den = den + pan**2
               corr = corr + p(i,j) * pan
            end do
         end do
         corr = corr / sqrt(den * sum(p**2))
         err(k) = sqrt(num / den)
         call info('ocvirk', 'rel_l2_error_LD_' // trim(ftoa(ld(k))), err(k))
         deallocate(p)
      end do
      ratio = err(2) / err(1)
      call report('ocvirk', 'sign_correlation', corr, 0.99_dp, corr > 0.99_dp)
      call report('ocvirk', 'rel_l2_error_LD_0.05', err(2), 2.0e-2_dp, err(2) < 2.0e-2_dp)
      call report('ocvirk', 'error_ratio_LD_halved', ratio, 0.35_dp, ratio < 0.35_dp)
   end subroutine test_ocvirk

   subroutine test_sommerfeld_long()
      !! Mancal longo (plano medio): com phi = theta - pi, h = c (1 + eps cos phi)
      !! p - p0 = (6 mu U R / c^2) eps sin(phi) (2 + eps cos phi) / ((2+eps^2)(1+eps cos phi)^2)
      real(dp), parameter :: radius = 0.04_dp, c = 70.0e-6_dp, omega = 100.0_dp, mu0 = 0.02_dp
      real(dp), parameter :: eps = 0.4_dp
      real(dp) :: length, phi, pan, num, den, err, corr, pp
      real(dp), allocatable :: p(:,:)
      real(dp) :: fx, fy
      type(mesh_t) :: mesh
      integer :: i, jm

      length = 8.0_dp * 2.0_dp * radius
      call solve_plain(96, 128, radius, length, c, omega, eps * c, zero, zero, zero, mu0, p, fx, fy, mesh)
      jm = mesh%nz / 2
      num = zero; den = zero; corr = zero; pp = zero
      do i = 1, mesh%ntheta
         phi = mesh%theta(i) - pi
         pan = 6.0_dp * mu0 * (omega * radius) * radius / c**2 * eps * sin(phi) * (2.0_dp + eps * cos(phi)) / &
               ((2.0_dp + eps**2) * (one + eps * cos(phi))**2)
         num = num + (0.5_dp * (p(i,jm) + p(i,jm+1)) - pan)**2
         den = den + pan**2
         corr = corr + 0.5_dp * (p(i,jm) + p(i,jm+1)) * pan
         pp = pp + (0.5_dp * (p(i,jm) + p(i,jm+1)))**2
      end do
      err = sqrt(num / den)
      corr = corr / sqrt(den * pp)
      call report('sommerfeld_long', 'sign_correlation', corr, 0.99_dp, corr > 0.99_dp)
      call report('sommerfeld_long', 'midplane_rel_l2_error', err, 1.0e-2_dp, err < 1.0e-2_dp)
      ! Em Sommerfeld (filme 2*pi) com ex>0 e rotacao anti-horaria: Fy>0 e Fx ~ 0
      call report('sommerfeld_long', 'fy_positive_for_ex_positive', fy, zero, fy > zero)
      call report('sommerfeld_long', 'abs_fx_over_fy', abs(fx) / max(abs(fy), 1.0e-30_dp), 1.0e-3_dp, &
                  abs(fx) < 1.0e-3_dp * abs(fy))
   end subroutine test_sommerfeld_long

   subroutine test_concentric()
      real(dp), allocatable :: p(:,:)
      real(dp) :: fx, fy, v
      call solve_plain(64, 16, 0.04_dp, 0.06_dp, 70.0e-6_dp, 100.0_dp, zero, zero, zero, zero, 0.02_dp, p, fx, fy)
      v = maxval(abs(p)) / pa
      call report('concentric', 'max_abs_gauge_pressure_over_pa', v, 1.0e-10_dp, v < 1.0e-10_dp)
   end subroutine test_concentric

   subroutine test_pure_squeeze()
      !! Munhao concentrico com velocidade vx: mancal curto, filme completo
      !!   p - pa = 6 mu vx cos(theta) (L^2/4 - z^2) / c^3 ;  Fx = -pi mu R L^3 vx / c^3
      real(dp), parameter :: radius = 0.04_dp, c = 70.0e-6_dp, mu0 = 0.02_dp, vx = 1.0e-3_dp
      real(dp) :: length, fx, fy, fan, err, ld(2), e(2)
      real(dp), allocatable :: p(:,:)
      integer :: k
      ld = [0.10_dp, 0.05_dp]
      do k = 1, 2
         length = ld(k) * 2.0_dp * radius
         call solve_plain(128, 24, radius, length, c, 10.0_dp, zero, zero, vx, zero, mu0, p, fx, fy)
         fan = -pi * mu0 * radius * length**3 * vx / c**3
         e(k) = (fx - fan) / abs(fan)
         call info('pure_squeeze', 'fx_N_LD_' // trim(ftoa(ld(k))), fx)
         call info('pure_squeeze', 'fx_short_bearing_N_LD_' // trim(ftoa(ld(k))), fan)
         deallocate(p)
      end do
      err = abs(e(2))
      call report('pure_squeeze', 'fx_opposes_velocity', fx, zero, fx < zero)
      call report('pure_squeeze', 'rel_error_vs_short_bearing_LD_0.05', err, 2.0e-2_dp, err < 2.0e-2_dp)
      call report('pure_squeeze', 'abs_fy_over_fx', abs(fy) / max(abs(fx), 1.0e-30_dp), 1.0e-8_dp, abs(fy) < 1.0e-8_dp * abs(fx))
   end subroutine test_pure_squeeze

   subroutine test_squeeze_zero_speed()
      !! Mesmo caso com rotacao nula (escala de pressao nao pode ser grampeada).
      real(dp), parameter :: radius = 0.04_dp, c = 70.0e-6_dp, mu0 = 0.02_dp, vx = 1.0e-3_dp
      real(dp) :: length, fx, fy, fan, err
      real(dp), allocatable :: p(:,:)
      length = 0.05_dp * 2.0_dp * radius
      call solve_plain(128, 24, radius, length, c, zero, zero, zero, vx, zero, mu0, p, fx, fy)
      fan = -pi * mu0 * radius * length**3 * vx / c**3
      err = abs(fx - fan) / abs(fan)
      call report('squeeze_zero_speed', 'rel_error_vs_short_bearing', err, 2.0e-2_dp, err < 2.0e-2_dp)
   end subroutine test_squeeze_zero_speed

   subroutine test_velocity_inversion()
      real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 70.0e-6_dp, mu0 = 0.02_dp, omega = 100.0_dp
      real(dp) :: f0x, f0y, fpx, fpy, fmx, fmy, v, asym
      real(dp), allocatable :: p(:,:)
      v = 1.0e-3_dp
      call solve_plain(64, 16, radius, length, c, omega, 0.4_dp*c, -0.3_dp*c, zero, zero, mu0, p, f0x, f0y); deallocate(p)
      call solve_plain(64, 16, radius, length, c, omega, 0.4_dp*c, -0.3_dp*c, v, 0.5_dp*v, mu0, p, fpx, fpy); deallocate(p)
      call solve_plain(64, 16, radius, length, c, omega, 0.4_dp*c, -0.3_dp*c, -v, -0.5_dp*v, mu0, p, fmx, fmy); deallocate(p)
      asym = sqrt(((fpx - f0x) + (fmx - f0x))**2 + ((fpy - f0y) + (fmy - f0y))**2) / &
             sqrt((fpx - f0x)**2 + (fpy - f0y)**2)
      call report('velocity_inversion', 'antisymmetry_defect', asym, 1.0e-7_dp, asym < 1.0e-7_dp)
      ! trabalho da forca de squeeze sobre a velocidade deve ser dissipativo
      call report('velocity_inversion', 'squeeze_power_dFdotv', (fpx - f0x) * v + (fpy - f0y) * 0.5_dp * v, zero, &
                  (fpx - f0x) * v + (fpy - f0y) * 0.5_dp * v < zero)
   end subroutine test_velocity_inversion

   subroutine test_rotation_covariance()
      !! e -> R(alpha) e  implica  F -> R(alpha) F  (alpha multiplo de dtheta, malha toda ativa)
      real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 70.0e-6_dp, mu0 = 0.02_dp, omega = 100.0_dp
      real(dp) :: f0x, f0y, f1x, f1y, alpha, e, rx, ry, defect
      real(dp), allocatable :: p(:,:)
      integer, parameter :: nth = 64
      e = 0.5_dp * c
      alpha = 7.0_dp * twopi / real(nth, dp)
      call solve_plain(nth, 16, radius, length, c, omega, e, zero, zero, zero, mu0, p, f0x, f0y); deallocate(p)
      call solve_plain(nth, 16, radius, length, c, omega, e*cos(alpha), e*sin(alpha), zero, zero, mu0, p, f1x, f1y); deallocate(p)
      rx = cos(alpha) * f0x - sin(alpha) * f0y
      ry = sin(alpha) * f0x + cos(alpha) * f0y
      defect = sqrt((f1x - rx)**2 + (f1y - ry)**2) / sqrt(f0x**2 + f0y**2)
      call report('rotation_covariance', 'force_rotation_defect', defect, 1.0e-8_dp, defect < 1.0e-8_dp)
   end subroutine test_rotation_covariance

   subroutine test_spin_reversal()
      !! Reflexao y -> -y com inversao do giro: Fx(ex,ey,w) = Fx(ex,-ey,-w), Fy(ex,ey,w) = -Fy(ex,-ey,-w)
      real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 70.0e-6_dp, mu0 = 0.02_dp, omega = 100.0_dp
      real(dp) :: fax, fay, fbx, fby, defect
      real(dp), allocatable :: p(:,:)
      call solve_plain(64, 16, radius, length, c, omega, 0.4_dp*c, -0.2_dp*c, zero, zero, mu0, p, fax, fay); deallocate(p)
      call solve_plain(64, 16, radius, length, c, -omega, 0.4_dp*c, 0.2_dp*c, zero, zero, mu0, p, fbx, fby); deallocate(p)
      defect = sqrt((fax - fbx)**2 + (fay + fby)**2) / sqrt(fax**2 + fay**2)
      call report('spin_reversal', 'mirror_defect', defect, 1.0e-8_dp, defect < 1.0e-8_dp)
   end subroutine test_spin_reversal

   subroutine test_discrete_residual()
      !! Residuo algebrico verdadeiro e conservacao: soma dos fluxos de Poiseuille
      !! pelas faces de cada volume = fonte wedge + squeeze (forma dimensional).
      real(dp), parameter :: radius = 0.04_dp, length = 0.06_dp, c = 70.0e-6_dp, mu0 = 0.02_dp, omega = 100.0_dp
      real(dp), allocatable :: p(:,:)
      real(dp) :: fx, fy, ex, ey, vx, vy, gam, hp, he, hw, ge, gw, src, flux, rmax, smax, dth, dz, hloc
      real(dp) :: qin, qsrc
      type(mesh_t) :: mesh
      integer :: i, j, ie, iw
      ex = 0.45_dp * c; ey = -0.25_dp * c; vx = 2.0e-4_dp; vy = -1.0e-4_dp
      call solve_plain(64, 20, radius, length, c, omega, ex, ey, vx, vy, mu0, p, fx, fy, mesh)
      dth = mesh%dtheta; dz = mesh%dz
      rmax = zero; smax = zero; qin = zero; qsrc = zero
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1) iw = mesh%ntheta
            hp = c - ex * cos(mesh%theta(i)) - ey * sin(mesh%theta(i))
            he = c - ex * cos(mesh%theta(ie)) - ey * sin(mesh%theta(ie))
            hw = c - ex * cos(mesh%theta(iw)) - ey * sin(mesh%theta(iw))
            gam = hp**3 / (12.0_dp * mu0)
            ge = 2.0_dp * gam * (he**3 / (12.0_dp * mu0)) / (gam + he**3 / (12.0_dp * mu0))
            gw = 2.0_dp * gam * (hw**3 / (12.0_dp * mu0)) / (gam + hw**3 / (12.0_dp * mu0))
            ! fluxo liquido de Poiseuille que ENTRA no volume  = int div(Gamma grad p) dV
            flux = ge * (p(ie,j) - p(i,j)) / (radius * dth) * dz + gw * (p(iw,j) - p(i,j)) / (radius * dth) * dz
            if (j < mesh%nz) then
               flux = flux + gam * (p(i,j+1) - p(i,j)) / dz * radius * dth
            else
               flux = flux + 2.0_dp * gam * (zero - p(i,j)) / dz * radius * dth
            end if
            if (j > 1) then
               flux = flux + gam * (p(i,j-1) - p(i,j)) / dz * radius * dth
            else
               flux = flux + 2.0_dp * gam * (zero - p(i,j)) / dz * radius * dth
            end if
            hloc = ex * sin(mesh%theta(i)) - ey * cos(mesh%theta(i))      ! dh/dtheta
            src = (0.5_dp * omega * hloc - vx * cos(mesh%theta(i)) - vy * sin(mesh%theta(i))) * radius * dth * dz
            rmax = max(rmax, abs(flux - src))
            smax = max(smax, abs(src))
            qin = qin + flux
            qsrc = qsrc + src
         end do
      end do
      call report('discrete_residual', 'max_cell_residual_over_max_source', rmax / smax, 1.0e-8_dp, rmax / smax < 1.0e-8_dp)
      call report('discrete_residual', 'global_mass_defect_over_max_source', abs(qin - qsrc) / smax, 1.0e-8_dp, &
                  abs(qin - qsrc) / smax < 1.0e-8_dp)
   end subroutine test_discrete_residual

   function itoa(i) result(s)
      integer, intent(in) :: i
      character(len=12) :: s
      write(s,'(i0)') i
   end function itoa

   function ftoa(x) result(s)
      real(dp), intent(in) :: x
      character(len=12) :: s
      write(s,'(f4.2)') x
   end function ftoa

end program test_reynolds_verification
