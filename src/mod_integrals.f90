module mod_integrals
   !! ========================================================================
   !! WEG_jb - Global integrals and performance metrics
   !!
   !! OpenMP optimization:
   !!   Expensive mesh sweeps are parallelized with DO reductions.
   !!   All reductions are thread-safe and preserve the validated math.
   !! ========================================================================
   use mod_kinds,     only : dp
   use mod_constants, only : zero, half, twopi, tiny_real
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, performance_results_t
   implicit none
   private

   public :: compute_hydrodynamic_forces
   public :: compute_lateral_leakage
   public :: compute_inlet_feed_flow
   public :: compute_friction_power
   public :: extract_scalar_metrics
   public :: compute_global_performance

contains

   pure function shaft_surface_speed(geom, op) result(u_surf)
      type(bearing_geom_t),   intent(in) :: geom
      type(operating_cond_t), intent(in) :: op
      real(dp) :: u_surf
      real(dp) :: omega_local

      omega_local = op%omega
      if (omega_local <= zero) omega_local = op%speed_rpm * twopi / 60.0_dp
      u_surf = geom%radius * omega_local
   end function shaft_surface_speed


   subroutine compute_pressure_gradients(geom, mesh, p, dpdx, dpdz)
      type(bearing_geom_t), intent(in)  :: geom
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: p(:,:)
      real(dp),             intent(out) :: dpdx(:,:), dpdz(:,:)

      integer :: i, j, ie, iw, jp, jm
      real(dp) :: dx, dz

      dx = geom%radius * mesh%dtheta
      dz = mesh%dz

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx(i,j) = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)
            if (mesh%nz <= 1) then
               dpdz(i,j) = zero
            else if (j == 1) then
               jp = 2
               dpdz(i,j) = (p(i,jp) - p(i,1)) / dz
            else if (j == mesh%nz) then
               jm = mesh%nz - 1
               dpdz(i,j) = (p(i,mesh%nz) - p(i,jm)) / dz
            else
               jp = j + 1
               jm = j - 1
               dpdz(i,j) = (p(i,jp) - p(i,jm)) / (2.0_dp * dz)
            end if
         end do
      end do
   end subroutine compute_pressure_gradients


   subroutine compute_mean_velocities(geom, mesh, op, h, mu, p, ubar, wbar, k_theta, k_z)
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),               intent(out) :: ubar(:,:), wbar(:,:)
      real(dp), optional,     intent(in)  :: k_theta(:,:), k_z(:,:)

      integer :: i, j, ie, iw, jm
      real(dp) :: u_surf, dx, dz, dpdx, dpdz, inv_kth_mu, inv_kz_mu, h2, kth_loc, kz_loc

      u_surf = shaft_surface_speed(geom, op)
      dx = geom%radius * mesh%dtheta
      dz = mesh%dz

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta
            dpdx = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)

            if (mesh%nz <= 1) then
               dpdz = zero
            else if (j == 1) then
               dpdz = (p(i,2) - p(i,1)) / dz
            else if (j == mesh%nz) then
               dpdz = (p(i,mesh%nz) - p(i,mesh%nz-1)) / dz
            else
               jm = j - 1
               dpdz = (p(i,j+1) - p(i,jm)) / (2.0_dp * dz)
            end if

            h2 = h(i,j) * h(i,j)
            kth_loc = 12.0_dp; if (present(k_theta)) kth_loc = max(k_theta(i,j), 12.0_dp)
            kz_loc  = 12.0_dp; if (present(k_z))     kz_loc  = max(k_z(i,j),     12.0_dp)
            inv_kth_mu = 1.0_dp / (kth_loc * max(mu(i,j), tiny_real))
            inv_kz_mu  = 1.0_dp / (kz_loc  * max(mu(i,j), tiny_real))
            ubar(i,j) = half * u_surf - h2 * inv_kth_mu * dpdx
            wbar(i,j) =              - h2 * inv_kz_mu  * dpdz
         end do
      end do
   end subroutine compute_mean_velocities


   subroutine compute_hydrodynamic_forces(geom, mesh, p, fx, fy, p_ref)
      !! ---------------------------------------------------------------------
      !! Pressure-resultant force on the journal.
      !! Sign convention used here:
      !!   Fx = -∫ p cos(theta) dA
      !!   Fy = -∫ p sin(theta) dA
      !! with dA = R dtheta dz.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t), intent(in)  :: geom
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: p(:,:)
      real(dp),             intent(out) :: fx, fy
      !! Rodada 4 / P0.6: pressao de referencia (sulco) subtraida antes da integracao, de modo que uma
      !! pressao uniforme nao produza forca em conjuntos discretos de sapatas nao simetricos.
      real(dp), optional,   intent(in)  :: p_ref

      integer :: i, j
      real(dp) :: darea, pr

      fx = zero
      fy = zero
      pr = zero
      if (present(p_ref)) pr = p_ref
      darea = geom%radius * mesh%dtheta * mesh%dz

      !$omp parallel do collapse(2) default(shared) private(i,j) reduction(-:fx,fy)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle
            fx = fx - (p(i,j) - pr) * mesh%cos_theta(i) * darea
            fy = fy - (p(i,j) - pr) * mesh%sin_theta(i) * darea
         end do
      end do
      !$omp end parallel do
   end subroutine compute_hydrodynamic_forces


   subroutine compute_lateral_leakage(geom, mesh, h, mu, p, q_leak_total, q_leak_north, q_leak_south, k_z)
      !! ---------------------------------------------------------------------
      !! Lateral leakage through the axial ends.
      !!
      !! Depth-averaged axial flux per unit circumferential length:
      !!   q_z = - h^3/(k_z * mu) * dp/dz
      !! with k_z = 12 in laminar and k_z(theta,z) >= 12 in turbulent flow.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t), intent(in)  :: geom
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),             intent(out) :: q_leak_total, q_leak_north, q_leak_south
      real(dp), optional,   intent(in)  :: k_z(:,:)

      integer :: i
      real(dp) :: dsz, grad_n, grad_s, qn, qs, kz_n, kz_s

      q_leak_north = zero
      q_leak_south = zero
      dsz = geom%radius * mesh%dtheta

      !$omp parallel do default(shared) private(i,grad_n,grad_s,qn,qs,kz_n,kz_s) reduction(+:q_leak_north,q_leak_south)
      do i = 1, mesh%ntheta
         if (mesh%active(i,mesh%nz)) then
            grad_n = (p(i,mesh%nz) - p(i,mesh%nz-1)) / mesh%dz
            kz_n = 12.0_dp
            if (present(k_z)) kz_n = max(k_z(i,mesh%nz), 12.0_dp)
            qn = -(h(i,mesh%nz)**3) / (kz_n * max(mu(i,mesh%nz), tiny_real)) * grad_n
            if (qn > zero) q_leak_north = q_leak_north + qn * dsz
         end if

         if (mesh%active(i,1)) then
            grad_s = (p(i,2) - p(i,1)) / mesh%dz
            kz_s = 12.0_dp
            if (present(k_z)) kz_s = max(k_z(i,1), 12.0_dp)
            qs = -(h(i,1)**3) / (kz_s * max(mu(i,1), tiny_real)) * grad_s
            if (qs < zero) q_leak_south = q_leak_south + abs(qs) * dsz
         end if
      end do
      !$omp end parallel do

      q_leak_total = q_leak_north + q_leak_south
   end subroutine compute_lateral_leakage


   subroutine compute_inlet_feed_flow(geom, mesh, op, h, mu, p, q_inlet, k_theta, k_z)
      !! ---------------------------------------------------------------------
      !! Compute the volumetric inflow entering the active pads from the feed
      !! grooves / inactive circumferential regions and from any reverse axial
      !! inflow at the open ends.
      !!
      !! For a steady incompressible solution without storage, this inflow
      !! should balance the lateral leakage.
      !!
      !! Performance note:
      !!   this diagnostic only needs face fluxes at interfaces touching
      !!   inactive regions and at the axial ends.  Recompute those local
      !!   fluxes directly instead of allocating full-domain ubar/wbar fields.
      !!
      !! Optional turbulence coefficient fields k_theta (circumferential) and
      !! k_z (axial) replace the laminar factor 12 in the Poiseuille mobility.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),               intent(out) :: q_inlet
      real(dp), optional,     intent(in)  :: k_theta(:,:), k_z(:,:)

      integer :: i, j, ie, iw
      real(dp) :: qx, qz, area_x, area_z
      real(dp) :: u_surf, dx, dz, dpdx, dpdz, inv_k_mu, h2, k_loc

      u_surf = shaft_surface_speed(geom, op)
      dx     = geom%radius * mesh%dtheta
      dz     = mesh%dz
      area_x = mesh%dz
      area_z = geom%radius * mesh%dtheta
      q_inlet = zero

      !$omp parallel do collapse(2) default(shared) private(i,j,ie,iw,dpdx,inv_k_mu,h2,qx,k_loc) reduction(+:q_inlet)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle

            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta

            if ((.not. mesh%active(ie,j)) .or. (.not. mesh%active(iw,j))) then
               dpdx = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)
               h2 = h(i,j) * h(i,j)
               k_loc = 12.0_dp
               if (present(k_theta)) k_loc = max(k_theta(i,j), 12.0_dp)
               inv_k_mu = 1.0_dp / (k_loc * max(mu(i,j), tiny_real))
               qx = h(i,j) * (half * u_surf - h2 * inv_k_mu * dpdx)

               ! East inactive neighbor: inflow only if qx < 0 (from east to west).
               if (.not. mesh%active(ie,j)) then
                  if (qx < zero) q_inlet = q_inlet + abs(qx) * area_x
               end if

               ! West inactive neighbor: inflow only if qx > 0 (from west to east).
               if (.not. mesh%active(iw,j)) then
                  if (qx > zero) q_inlet = q_inlet + qx * area_x
               end if
            end if
         end do
      end do
      !$omp end parallel do

      if (mesh%nz > 1) then
         !$omp parallel do default(shared) private(i,dpdz,inv_k_mu,h2,qz,k_loc) reduction(+:q_inlet)
         do i = 1, mesh%ntheta
            if (mesh%active(i,mesh%nz)) then
               dpdz = (p(i,mesh%nz) - p(i,mesh%nz-1)) / dz
               h2 = h(i,mesh%nz) * h(i,mesh%nz)
               k_loc = 12.0_dp
               if (present(k_z)) k_loc = max(k_z(i,mesh%nz), 12.0_dp)
               inv_k_mu = 1.0_dp / (k_loc * max(mu(i,mesh%nz), tiny_real))
               qz = h(i,mesh%nz) * (-h2 * inv_k_mu * dpdz)
               if (qz < zero) q_inlet = q_inlet + abs(qz) * area_z
            end if
            if (mesh%active(i,1)) then
               dpdz = (p(i,2) - p(i,1)) / dz
               h2 = h(i,1) * h(i,1)
               k_loc = 12.0_dp
               if (present(k_z)) k_loc = max(k_z(i,1), 12.0_dp)
               inv_k_mu = 1.0_dp / (k_loc * max(mu(i,1), tiny_real))
               qz = h(i,1) * (-h2 * inv_k_mu * dpdz)
               if (qz > zero) q_inlet = q_inlet + qz * area_z
            end if
         end do
         !$omp end parallel do
      end if
   end subroutine compute_inlet_feed_flow


   subroutine compute_friction_power(geom, mesh, op, h, mu, p, torque, power_loss)
      !! ---------------------------------------------------------------------
      !! Journal torque and friction power.
      !!
      !! Base journal-wall shear stress model:
      !!   tau_j = mu*U/h + (h/2) * dp/dx
      !!
      !! Robustness improvements applied here:
      !!   1) circumferential pressure gradient uses one-sided differences
      !!      near inactive neighbors (grooves / recesses), avoiding jumps;
      !!   2) near the cavitation pressure floor, only the Poiseuille
      !!      contribution is regularized; the Couette term is preserved.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t),   intent(in)  :: geom
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op
      real(dp),               intent(in)  :: h(:,:), mu(:,:), p(:,:)
      real(dp),               intent(out) :: torque, power_loss

      integer :: i, j, ie, iw, jp, jm
      real(dp) :: tau_j, tau_couette, tau_poiseuille, u_surf, domega
      real(dp) :: dpdx_loc, dx, p_cav_eff, p_tol, p_scale, cav_ratio

      u_surf = shaft_surface_speed(geom, op)
      dx = geom%radius * mesh%dtheta
      torque = zero

      p_cav_eff = huge(1.0_dp)
      p_scale   = 1.0_dp
      !$omp parallel do collapse(2) default(shared) private(i,j) reduction(min:p_cav_eff) reduction(max:p_scale)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle
            p_cav_eff = min(p_cav_eff, p(i,j))
            p_scale   = max(p_scale, abs(p(i,j)))
         end do
      end do
      !$omp end parallel do
      if (p_cav_eff == huge(1.0_dp)) p_cav_eff = zero
      p_tol = max(1.0e-4_dp * p_scale, 100.0_dp)

      !$omp parallel do collapse(2) default(shared) private(i,j,ie,iw,dpdx_loc,tau_couette,tau_poiseuille,tau_j,cav_ratio) reduction(+:torque)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle

            ie = i + 1; if (ie > mesh%ntheta) ie = 1
            iw = i - 1; if (iw < 1)           iw = mesh%ntheta

            if (mesh%active(ie,j) .and. mesh%active(iw,j)) then
               dpdx_loc = (p(ie,j) - p(iw,j)) / (2.0_dp * dx)
            else if (mesh%active(ie,j) .and. .not. mesh%active(iw,j)) then
               dpdx_loc = (p(ie,j) - p(i,j)) / dx
            else if (.not. mesh%active(ie,j) .and. mesh%active(iw,j)) then
               dpdx_loc = (p(i,j) - p(iw,j)) / dx
            else
               dpdx_loc = zero
            end if

            tau_couette = mu(i,j) * u_surf / max(h(i,j), tiny_real)
            if (p(i,j) <= p_cav_eff + p_tol) then
               cav_ratio = zero
               tau_poiseuille = zero
            else if (p(i,j) < p_cav_eff + 5.0_dp*p_tol) then
               cav_ratio = (p(i,j) - (p_cav_eff + p_tol)) / max(4.0_dp*p_tol, tiny_real)
               cav_ratio = max(zero, min(1.0_dp, cav_ratio))
               tau_poiseuille = cav_ratio * half * h(i,j) * dpdx_loc
            else
               tau_poiseuille = half * h(i,j) * dpdx_loc
            end if

            tau_j = tau_couette + tau_poiseuille
            torque = torque + tau_j * geom%radius * geom%radius * mesh%dtheta * mesh%dz
         end do
      end do
      !$omp end parallel do

      domega = op%omega
      if (domega <= zero) domega = op%speed_rpm * twopi / 60.0_dp
      power_loss = torque * domega
   end subroutine compute_friction_power


   subroutine extract_scalar_metrics(mesh, h, p, t_film, t_wall, perf)
      type(mesh_t),                intent(in)    :: mesh
      real(dp),                    intent(in)    :: h(:,:), p(:,:), t_film(:,:), t_wall(:,:)
      type(performance_results_t), intent(inout) :: perf

      integer :: i, j, n_active
      real(dp) :: hmin_loc, pmax_loc, tmax_film_loc, tmax_wall_loc
      real(dp) :: tsum_film_loc, tsum_wall_loc

      hmin_loc      = huge(1.0_dp)
      pmax_loc      = zero
      tmax_film_loc = zero
      tmax_wall_loc = zero
      tsum_film_loc = zero
      tsum_wall_loc = zero
      n_active      = 0

      !$omp parallel do collapse(2) default(shared) private(i,j) reduction(min:hmin_loc) reduction(max:pmax_loc,tmax_film_loc,tmax_wall_loc) reduction(+:tsum_film_loc,tsum_wall_loc,n_active)
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            if (.not. mesh%active(i,j)) cycle
            hmin_loc      = min(hmin_loc, h(i,j))
            pmax_loc      = max(pmax_loc, p(i,j))
            tmax_film_loc = max(tmax_film_loc, t_film(i,j))
            tmax_wall_loc = max(tmax_wall_loc, t_wall(i,j))
            tsum_film_loc = tsum_film_loc + t_film(i,j)
            tsum_wall_loc = tsum_wall_loc + t_wall(i,j)
            n_active      = n_active + 1
         end do
      end do
      !$omp end parallel do

      if (n_active > 0) then
         perf%hmin       = hmin_loc
         perf%pmax       = pmax_loc
         perf%tmax_film  = tmax_film_loc
         perf%tmax_wall  = tmax_wall_loc
         perf%tmean_film = tsum_film_loc / real(n_active, dp)
         perf%tmean_wall = tsum_wall_loc / real(n_active, dp)
      else
         perf%hmin       = zero
         perf%pmax       = zero
         perf%tmax_film  = zero
         perf%tmax_wall  = zero
         perf%tmean_film = zero
         perf%tmean_wall = zero
      end if
   end subroutine extract_scalar_metrics


   subroutine compute_global_performance(geom, mesh, op, h, mu, p, t_film, t_wall, perf, fx, fy, torque, k_theta, k_z)
      type(bearing_geom_t),         intent(in)    :: geom
      type(mesh_t),                 intent(in)    :: mesh
      type(operating_cond_t),       intent(in)    :: op
      real(dp),                     intent(in)    :: h(:,:), mu(:,:), p(:,:), t_film(:,:), t_wall(:,:)
      type(performance_results_t),  intent(inout) :: perf
      real(dp),                     intent(out)   :: fx, fy, torque
      !! Optional anisotropic turbulence Poiseuille coefficients. Forwarded
      !! to compute_lateral_leakage so the reported flow is consistent with
      !! the Reynolds mobility. compute_friction_power is intentionally left
      !! laminar in Phase 1 (Couette wall shear unchanged).
      real(dp), optional,           intent(in)    :: k_theta(:,:), k_z(:,:)

      real(dp) :: q_n, q_s, p_groove

      ! Rodada 4 / P0.6: as celulas inativas (sulcos) carregam a pressao do sulco imposta pelo solver;
      ! sem celulas inativas (360 graus) a referencia e irrelevante e mantida nula (bit a bit).
      p_groove = zero
      if (any(.not. mesh%active)) p_groove = minval(p, mask=.not. mesh%active)
      call compute_hydrodynamic_forces(geom, mesh, p, fx, fy, p_ref=p_groove)
      call compute_lateral_leakage(geom, mesh, h, mu, p, perf%flow_lateral, q_n, q_s, k_z=k_z)
      call compute_friction_power(geom, mesh, op, h, mu, p, torque, perf%power_loss)
      call extract_scalar_metrics(mesh, h, p, t_film, t_wall, perf)

      if (op%supply_flow > tiny_real) then
         perf%flow_inlet = op%supply_flow
      else
         perf%flow_inlet = perf%flow_lateral
      end if

      perf%ecc_x = geom%eccentricity_x
      perf%ecc_y = geom%eccentricity_y
   end subroutine compute_global_performance

end module mod_integrals

