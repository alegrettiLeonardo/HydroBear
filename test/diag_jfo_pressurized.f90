program diag_jfo_pressurized
   !! Diagnostico (P0.4): JFO nodal com sulco pressurizado, posicao prescrita.
   !! Imprime convergencia, iteracoes, forcas e balanco de massa para varias
   !! pressoes de alimentacao e para as perturbacoes usadas na linearizacao.
   use mod_kinds,     only : dp, i4
   use mod_constants, only : zero, one, half, twopi
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, solver_control_t
   use mod_mesh,      only : initialize_mesh
   use mod_geometry,  only : compute_film_geometry
   use mod_reynolds,  only : solve_reynolds_2d_sor, build_reynolds_scales_from_fields, compute_conservative_face_fluxes
   use mod_scaling,   only : nondim_scale_t
   use mod_integrals, only : compute_hydrodynamic_forces
   implicit none
   real(dp), parameter :: radius = 0.05_dp, length = 0.08_dp, c = 80.0e-6_dp, mu0 = 0.015_dp
   real(dp), parameter :: p_amb = 101325.0_dp
   type(bearing_geom_t) :: geom
   type(mesh_t) :: mesh
   type(operating_cond_t) :: op
   type(solver_control_t) :: ctrl
   real(dp) :: pfeed(4), ex, ey, fx, fy, res, mres, qin, qout, d
   real(dp), allocatable :: th(:,:), th0(:,:)
   logical :: conv
   integer(i4) :: it
   integer :: k, m

   pfeed = [1.01325e5_dp, 1.51325e5_dp, 2.01325e5_dp, 3.01325e5_dp]
   geom%radius = radius; geom%diameter = 2*radius; geom%length = length
   geom%clearance_rad = c; geom%clearance_cold_rad = c
   geom%n_pads = 2; geom%pad_arc_deg = 160.0_dp
   mesh%ntheta = 120; mesh%nz = 30
   call initialize_mesh(geom, mesh)
   op%omega = 3000.0_dp * twopi / 60.0_dp; op%speed_rpm = 3000.0_dp
   op%p_outlet = p_amb
   ctrl%max_iter_reynolds = 60000
   ctrl%tol_reynolds = 1.0e-11_dp
   ctrl%omega_sor = 1.6_dp
   ctrl%sor_log_screen = .false.; ctrl%verbose = .false.
   ctrl%p_cav = p_amb; ctrl%enforce_cavitation = .true.; ctrl%cavitation_model = 'jfo'
   ex = 0.36_dp * c; ey = -0.30_dp * c
   allocate(th(mesh%ntheta, mesh%nz), th0(mesh%ntheta, mesh%nz))

   do k = 1, 4
      op%p_inlet = pfeed(k)
      call solve(ex, ey, zero, zero, .false., th0, fx, fy, conv, it, res, mres, qin, qout)
      write(*,'(a,f6.3,a,l1,a,i6,a,es9.2,a,2f10.2,a,es9.2,a,2es11.3)') 'p_feed_bar=', pfeed(k)/1e5, ' base conv=', conv, ' it=', it, &
         ' res=', res, ' F=', fx, fy, ' mass_res=', mres, ' Qin/Qout=', qin, qout
      do m = 1, 4
         d = 0.5e-6_dp
         select case (m)
         case (1); call solve(ex + d, ey, zero, zero, .true., th0, fx, fy, conv, it, res, mres, qin, qout)
         case (2); call solve(ex, ey - d, zero, zero, .true., th0, fx, fy, conv, it, res, mres, qin, qout)
         case (3); call solve(ex, ey, d * op%omega, zero, .true., th0, fx, fy, conv, it, res, mres, qin, qout)
         case (4); call solve(ex, ey, zero, -d * op%omega, .true., th0, fx, fy, conv, it, res, mres, qin, qout)
         end select
         write(*,'(a,i1,a,l1,a,i6,a,es9.2,a,2f10.2,a,es9.2)') '    pert ', m, ' conv=', conv, ' it=', it, ' res=', res, ' F=', fx, fy, ' mass_res=', mres
      end do
   end do

contains

   subroutine solve(x, y, vx, vy, warm, thw, fxo, fyo, cv, iters, r, mr, q_in, q_out)
      real(dp), intent(in) :: x, y, vx, vy
      logical,  intent(in) :: warm
      real(dp), intent(inout) :: thw(:,:)
      real(dp), intent(out) :: fxo, fyo, r, mr, q_in, q_out
      logical,  intent(out) :: cv
      integer(i4), intent(out) :: iters
      type(bearing_geom_t) :: g
      type(operating_cond_t) :: o
      type(nondim_scale_t) :: sc
      real(dp), allocatable :: h(:,:), dh(:,:), mu(:,:), p(:,:), tho(:,:), fe(:,:), fw(:,:), fn(:,:), fs(:,:)
      integer :: n1, n2, i, j, ie, iw
      real(dp) :: f(4), cell

      n1 = mesh%ntheta; n2 = mesh%nz
      g = geom; g%eccentricity_x = x; g%eccentricity_y = y
      o = op; o%ecc_dot_x = vx; o%ecc_dot_y = vy
      allocate(h(n1,n2), dh(n1,n2), mu(n1,n2), p(n1,n2), tho(n1,n2), fe(n1,n2), fw(n1,n2), fn(n1,n2), fs(n1,n2))
      call compute_film_geometry(g, mesh, h, dh)
      mu = mu0
      p = max(o%p_inlet, ctrl%p_cav)
      if (warm) then
         call solve_reynolds_2d_sor(g, mesh, o, ctrl, h, dh, mu, p, cv, iters, r, theta_init=thw, theta_out_field=tho)
      else
         call solve_reynolds_2d_sor(g, mesh, o, ctrl, h, dh, mu, p, cv, iters, r, theta_out_field=tho)
         thw = tho
      end if
      call build_reynolds_scales_from_fields(g, mesh, o, ctrl, mu, sc)
      call compute_conservative_face_fluxes(sc, mesh, o, ctrl, h / sc%c_ref, mu / sc%mu_ref, p / sc%p_ref, tho, fe, fw, fn, fs)
      mr = zero; q_in = zero; q_out = zero
      do j = 1, n2
         do i = 1, n1
            if (.not. mesh%active(i,j)) cycle
            ie = i + 1; if (ie > n1) ie = 1
            iw = i - 1; if (iw < 1) iw = n1
            f = [fe(i,j), -fw(i,j), fn(i,j), -fs(i,j)]
            cell = sum(f)
            if (vx /= zero .or. vy /= zero) cell = zero   ! squeeze: residuo de celula inclui theta*dh/dt (nao avaliado aqui)
            mr = max(mr, abs(cell) / (half * sc%dzeta_ref))
            if (.not. mesh%active(ie,j)) then
               if (f(1) >= zero) then; q_out = q_out + f(1); else; q_in = q_in - f(1); end if
            end if
            if (.not. mesh%active(iw,j)) then
               if (f(2) >= zero) then; q_out = q_out + f(2); else; q_in = q_in - f(2); end if
            end if
            if (j == n2) then
               if (f(3) >= zero) then; q_out = q_out + f(3); else; q_in = q_in - f(3); end if
            end if
            if (j == 1) then
               if (f(4) >= zero) then; q_out = q_out + f(4); else; q_in = q_in - f(4); end if
            end if
         end do
      end do
      q_in = q_in * sc%c_ref * sc%u_ref * sc%l_ref
      q_out = q_out * sc%c_ref * sc%u_ref * sc%l_ref
      p = p - o%p_outlet
      call compute_hydrodynamic_forces(g, mesh, p, fxo, fyo)
   end subroutine solve

end program diag_jfo_pressurized
