program diag_linearization
   !! P1.8 - Validade da linearizacao K/C ao longo de orbitas prescritas.
   !!
   !! Mancal do benchmark rotodinamico: D = 50 mm, B = 25 mm, CD = 100 um, 360 graus,
   !! isoviscoso 0.020 Pa.s, obstaculo de pressao (mesmo modelo que gerou K/C).
   !!
   !! Entrada (linearization_cases.txt): por caso
   !!    rpm  x0  y0  Kxx Kxy Kyx Kyy  Cxx Cxy Cyx Cyy  |X| phiX[deg] |Y| phiY[deg]
   !! (posicao de equilibrio, matrizes congeladas e orbita sincrona de referencia no mancal).
   !! Para cada razao a/c (semi-eixo maior / folga radial), a orbita de referencia e
   !! escalada e a forca NAO LINEAR quase-estatica
   !!    dF_NL = F(q0 + dq, dqdot) - F(q0, 0)
   !! e comparada, em 24 fases, com  dF_lin = -K dq - C dqdot.
   !! Saida: linearization.csv
   use mod_kinds,     only : dp, i4
   use mod_constants, only : zero, one, half, twopi
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, solver_control_t
   use mod_mesh,      only : initialize_mesh
   use mod_geometry,  only : compute_film_geometry
   use mod_reynolds,  only : solve_reynolds_2d_sor
   use mod_integrals, only : compute_hydrodynamic_forces
   implicit none
   real(dp), parameter :: pi = 3.14159265358979323846_dp
   real(dp), parameter :: radius = 0.025_dp, length = 0.025_dp, c = 50.0e-6_dp, mu0 = 0.020_dp, p_amb = 101325.0_dp
   integer, parameter :: nphase = 24
   real(dp), parameter :: ratios(10) = [0.005_dp, 0.01_dp, 0.02_dp, 0.05_dp, 0.10_dp, 0.20_dp, 0.30_dp, 0.50_dp, 0.70_dp, 0.90_dp]
   type(bearing_geom_t) :: geom
   type(mesh_t) :: mesh
   type(operating_cond_t) :: op
   type(solver_control_t) :: ctrl
   integer :: u_in, u_out, ios, k, ip, ncase
   real(dp) :: rpm, x0, y0, kk(4), cc(4), xa, xph, ya, yph, omega
   real(dp) :: f0x, f0y, fx, fy, major, s, t, dx, dy, vx, vy, dlx, dly, e_max, e_rms, lin_max, hmin, vmax, nl
   complex(dp) :: xc, yc, fwd, bwd
   logical :: conv, contact, allconv

   geom%radius = radius; geom%diameter = 2*radius; geom%length = length
   geom%clearance_rad = c; geom%clearance_cold_rad = c
   geom%n_pads = 1; geom%pad_arc_deg = 360.0_dp
   mesh%ntheta = 96; mesh%nz = 24
   call initialize_mesh(geom, mesh)
   op%p_inlet = p_amb; op%p_outlet = p_amb
   ctrl%max_iter_reynolds = 200000
   ctrl%tol_reynolds = 1.0e-11_dp
   ctrl%omega_sor = 1.7_dp
   ctrl%sor_log_screen = .false.; ctrl%verbose = .false.
   ctrl%p_cav = p_amb; ctrl%enforce_cavitation = .true.; ctrl%cavitation_model = 'reynolds'

   open(newunit=u_in, file='linearization_cases.txt', status='old', action='read')
   open(newunit=u_out, file='linearization.csv', status='replace', action='write')
   write(u_out,'(a)') 'rpm,orbit_major_over_c,orbit_major_over_hmin_static,max_rel_error,rms_rel_error,' // &
                      'hmin_min_over_c,vmax_over_omega_c,dF_lin_max_N,all_converged,contact'
   ncase = 0
   do
      read(u_in, *, iostat=ios) rpm, x0, y0, kk, cc, xa, xph, ya, yph
      if (ios /= 0) exit
      ncase = ncase + 1
      omega = rpm * twopi / 60.0_dp
      op%omega = omega; op%speed_rpm = rpm
      call force(x0, y0, zero, zero, f0x, f0y, conv)
      xc = xa * exp(cmplx(zero, xph * pi / 180.0_dp, dp))
      yc = ya * exp(cmplx(zero, yph * pi / 180.0_dp, dp))
      fwd = (xc + cmplx(zero, one, dp) * yc) / 2.0_dp
      bwd = (xc - cmplx(zero, one, dp) * yc) / 2.0_dp
      major = abs(fwd) + abs(bwd)
      do k = 1, size(ratios)
         s = ratios(k) * c / major
         e_max = zero; e_rms = zero; lin_max = zero; hmin = huge(one); vmax = zero
         contact = .false.; allconv = .true.
         do ip = 0, nphase - 1
            t = twopi * real(ip, dp) / real(nphase, dp)
            dx = s * real(xc * exp(cmplx(zero, t, dp)), dp)
            dy = s * real(yc * exp(cmplx(zero, t, dp)), dp)
            vx = s * real(cmplx(zero, omega, dp) * xc * exp(cmplx(zero, t, dp)), dp)
            vy = s * real(cmplx(zero, omega, dp) * yc * exp(cmplx(zero, t, dp)), dp)
            hmin = min(hmin, c - sqrt((x0 + dx)**2 + (y0 + dy)**2))
            vmax = max(vmax, sqrt(vx*vx + vy*vy))
            if (sqrt((x0 + dx)**2 + (y0 + dy)**2) >= 0.995_dp * c) then
               contact = .true.
               cycle
            end if
            call force(x0 + dx, y0 + dy, vx, vy, fx, fy, conv)
            allconv = allconv .and. conv
            dlx = -(kk(1) * dx + kk(2) * dy) - (cc(1) * vx + cc(2) * vy)
            dly = -(kk(3) * dx + kk(4) * dy) - (cc(3) * vx + cc(4) * vy)
            nl = sqrt(((fx - f0x) - dlx)**2 + ((fy - f0y) - dly)**2)
            e_max = max(e_max, nl)
            e_rms = e_rms + nl * nl
            lin_max = max(lin_max, sqrt(dlx*dlx + dly*dly))
         end do
         e_rms = sqrt(e_rms / real(nphase, dp))
         write(u_out,'(f9.1,",",es12.5,",",es12.5,",",es12.5,",",es12.5,",",es12.5,",",es12.5,",",es12.5,",",l1,",",l1)') &
            rpm, ratios(k), ratios(k) * c / (c - sqrt(x0*x0 + y0*y0)), e_max / max(lin_max, 1.0e-300_dp), &
            e_rms / max(lin_max, 1.0e-300_dp), hmin / c, vmax / (omega * c), lin_max, allconv, contact
      end do
   end do
   close(u_in); close(u_out)
   write(*,'(a,i0)') 'cases=', ncase

contains

   subroutine force(x, y, vx_in, vy_in, fxo, fyo, cv)
      real(dp), intent(in)  :: x, y, vx_in, vy_in
      real(dp), intent(out) :: fxo, fyo
      logical,  intent(out) :: cv
      type(bearing_geom_t) :: g
      type(operating_cond_t) :: o
      real(dp) :: h(mesh%ntheta, mesh%nz), dh(mesh%ntheta, mesh%nz), mu(mesh%ntheta, mesh%nz), p(mesh%ntheta, mesh%nz)
      integer(i4) :: it
      real(dp) :: res
      g = geom; g%eccentricity_x = x; g%eccentricity_y = y
      o = op; o%ecc_dot_x = vx_in; o%ecc_dot_y = vy_in
      call compute_film_geometry(g, mesh, h, dh)
      mu = mu0
      p = p_amb
      call solve_reynolds_2d_sor(g, mesh, o, ctrl, h, dh, mu, p, cv, it, res)
      p = p - p_amb
      call compute_hydrodynamic_forces(g, mesh, p, fxo, fyo)
   end subroutine force

end program diag_linearization
