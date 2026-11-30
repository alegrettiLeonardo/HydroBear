module mod_dynamics
   !! ========================================================================
   !! WEG_jb - Dynamic coefficients by finite differences around equilibrium
   !!
   !! Stiffness matrix:
   !!   F = -K X  =>  K_ij = - dF_i / dX_j
   !!
   !! Damping matrix:
   !!   F = -C Xdot  =>  C_ij = - dF_i / dXdot_j
   !!
   !! The damping coefficients are evaluated by perturbing the journal-center
   !! velocities directly and using the squeeze term in the Reynolds equation.
   !! The thermal field is frozen at the static equilibrium state, so only the
   !! Reynolds problem is re-solved for the perturbed dynamic cases.
   !!
   !! Refactoring highlights:
   !!   1) Adaptive displacement steps based on the minimum equilibrium film
   !!      thickness (local linear regime protection for high eccentricity).
   !!   2) Richardson extrapolation on top of central finite differences.
   !!   3) Dynamic-specific tighter Reynolds tolerance for perturbed solves.
   !!   4) Synchronous velocity perturbations tied to |omega| * delta_x/y.
   !!
   !! AUDIT FIX (rigidity branch refinement):
   !!   Stiffness perturbations (position-only, ecc_dot = 0) now use
   !!   is_dynamic_perturbation = .false., but with a stiffness-specific
   !!   intermediate JFO smoothing (between equilibrium and dynamic values).
   !!   This keeps the cavitation topology close to equilibrium while
   !!   regularizing the finite-difference perturbation solves, especially
   !!   for the y-column (Kxy, Kyy).
   !!   Damping perturbations (velocity, squeeze-active) retain
   !!   is_dynamic_perturbation = .true. and epsilon_smooth_dyn.
   !!
   !! OpenMP optimization:
   !!   The 16 independent perturbation solves (+/-h, +/-h/2 for x, y, vx, vy)
   !!   are executed in parallel using PARALLEL SECTIONS. Each section writes
   !!   to its own force slot, keeping the implementation thread-safe.
   !! ========================================================================
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_kinds,      only : dp, i4, stdout
   use mod_constants,  only : zero, tiny_real
   use mod_types,      only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, &
                              solid_thermal_t, solver_control_t, film_state_t, dynamic_coeffs_t
   use mod_geometry,   only : compute_film_geometry
   use mod_reynolds,   only : solve_reynolds_2d_sor, build_reynolds_scales_from_fields
   use mod_scaling,    only : nondim_scale_t
   use mod_integrals,  only : compute_hydrodynamic_forces
   implicit none
   private

   public :: compute_dynamic_coefficients_fd

contains

   subroutine ensure_field_like(ref, out)
      real(dp), intent(in) :: ref(:,:)
      real(dp), allocatable, intent(inout) :: out(:,:)

      if (.not. allocated(out)) allocate(out(size(ref,1), size(ref,2)))
   end subroutine ensure_field_like


   real(dp) function central_derivative(fp, fm, step) result(df)
      real(dp), intent(in) :: fp, fm, step
      df = (fp - fm) / (2.0_dp * step)
   end function central_derivative


   real(dp) function richardson_symmetric_derivative(fp_h, fm_h, h, fp_h2, fm_h2, h2) result(df_r)
      real(dp), intent(in) :: fp_h, fm_h, h
      real(dp), intent(in) :: fp_h2, fm_h2, h2
      real(dp) :: df_h, df_h2

      df_h  = central_derivative(fp_h,  fm_h,  h)
      df_h2 = central_derivative(fp_h2, fm_h2, h2)

      ! Richardson extrapolation for the symmetric O(h^2) truncation error:
      !   dF/dq ≈ [4*D(h/2) - D(h)] / 3
      df_r = (4.0_dp * df_h2 - df_h) / 3.0_dp
   end function richardson_symmetric_derivative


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


   subroutine compute_adaptive_fd_steps(geom_eq, op, state_eq, dxp, dyp, dxp2, dyp2, dvx, dvy, dvx2, dvy2, hmin_eq, &
                                        step_fraction)
      type(bearing_geom_t),   intent(in)  :: geom_eq
      type(operating_cond_t), intent(in)  :: op
      type(film_state_t),     intent(in)  :: state_eq
      real(dp),               intent(out) :: dxp, dyp, dxp2, dyp2
      real(dp),               intent(out) :: dvx, dvy, dvx2, dvy2
      real(dp),               intent(out) :: hmin_eq
      real(dp),               intent(in)  :: step_fraction

      real(dp) :: h_pos_min
      real(dp) :: h_floor_num
      real(dp) :: h_step_base
      real(dp) :: omega_sync

      ! Numerical safeguard for pathological/near-contact states. The adaptive
      ! step is still anchored to hmin, but we avoid collapsing the FD step to
      ! pure round-off levels if hmin reaches the film floor.
      h_floor_num = max(1.0e-12_dp, 1.0e-9_dp * max(geom_eq%clearance_rad, 1.0e-9_dp))

      if (any(state_eq%h > zero)) then
         h_pos_min = minval(state_eq%h, mask=state_eq%h > zero)
      else
         h_pos_min = minval(state_eq%h)
      end if

      hmin_eq = max(h_floor_num, h_pos_min)

      ! Base adaptive perturbation: 1% of the minimum equilibrium film.
      ! This bounds the local film-thickness variation and helps keep the
      ! perturbed Reynolds problem inside the linear neighborhood.
      h_step_base = step_fraction * hmin_eq

      ! Additional floor against catastrophic cancellation. The floor is small
      ! enough to remain local, but avoids derivative noise when hmin_eq is
      ! itself limited by numerical clipping.
      dxp  = max(h_step_base, 1.0e-8_dp * max(geom_eq%clearance_rad, 1.0e-9_dp))
      dyp  = dxp
      dxp2 = 0.5_dp * dxp
      dyp2 = 0.5_dp * dyp

      ! Synchronous dynamic perturbations: dv = |omega_eq| * dx.
      omega_sync = abs(op%omega)
      dvx  = max(1.0e-14_dp, omega_sync * dxp)
      dvy  = max(1.0e-14_dp, omega_sync * dyp)
      dvx2 = 0.5_dp * dvx
      dvy2 = 0.5_dp * dvy
   end subroutine compute_adaptive_fd_steps


   subroutine eval_force_reynolds_frozen(geom_base, ex, ey, edotx, edoty, &
                                         mesh, op_base, ctrl, state_eq,  &
                                         scale_eq, mu_bar_eq, p_bar_eq, fx, fy, oil, &
                                         conv_out, iters_out, res_out, hmin_out)
      !! ---------------------------------------------------------------
      !! Uses the NONDIMENSIONAL Reynolds interface with the equilibrium
      !! scale passed from the parent, while also reusing the already
      !! scaled equilibrium viscosity/pressure fields to avoid repeated
      !! allocations and redundant nondimensionalization in the 16 FD
      !! perturbation solves.
      !! ---------------------------------------------------------------
      type(bearing_geom_t),   intent(in)  :: geom_base
      real(dp),               intent(in)  :: ex, ey, edotx, edoty
      type(mesh_t),           intent(in)  :: mesh
      type(operating_cond_t), intent(in)  :: op_base
      type(solver_control_t), intent(in)  :: ctrl
      type(film_state_t),     intent(in)  :: state_eq
      type(nondim_scale_t),   intent(in)  :: scale_eq
      real(dp),               intent(in)  :: mu_bar_eq(:,:), p_bar_eq(:,:)
      real(dp),               intent(out) :: fx, fy
      type(oil_prop_t), optional, intent(in) :: oil
      logical,     optional,  intent(out) :: conv_out
      integer(i4), optional,  intent(out) :: iters_out
      real(dp),    optional,  intent(out) :: res_out, hmin_out

      type(bearing_geom_t)   :: geom_loc
      type(operating_cond_t) :: op_loc
      real(dp) :: h(mesh%ntheta, mesh%nz)
      real(dp) :: dh_dtheta(mesh%ntheta, mesh%nz)
      real(dp) :: dh_dz(mesh%ntheta, mesh%nz)
      real(dp) :: p_bar(mesh%ntheta, mesh%nz)
      real(dp) :: h_floor_loc
      logical  :: conv
      integer  :: it
      real(dp) :: res

      geom_loc = geom_base
      geom_loc%eccentricity_x = ex
      geom_loc%eccentricity_y = ey

      op_loc = op_base
      op_loc%ecc_dot_x = edotx
      op_loc%ecc_dot_y = edoty

      h_floor_loc = max(1.0e-9_dp, 1.0e-3_dp * geom_loc%clearance_rad)
      call compute_film_geometry(geom_loc, mesh, h, dh_dtheta, dh_dz, h_floor=h_floor_loc)
      if (present(hmin_out)) hmin_out = minval(h)

      ! Nondimensionalize in place using the SAME equilibrium scale.
      h          = h         / scale_eq%c_ref
      dh_dtheta  = dh_dtheta / scale_eq%c_ref
      p_bar      = p_bar_eq

      ! Solve Reynolds in nondimensional form with equilibrium scale.
      ! Reuse equilibrium cavitation state (Patch #2):
      ! Always propagate theta_jfo as theta_init so that ALL perturbation
      ! solves (stiffness and damping) start from the converged cavitation
      ! pattern. This eliminates path-dependence from theta=1 re-init.
      if (is_cavitation_active(ctrl) .and. allocated(state_eq%theta_jfo)) then
         if (present(oil)) then
            call solve_reynolds_2d_sor(scale_eq, mesh, op_loc, ctrl, &
                                       h, dh_dtheta, mu_bar_eq, p_bar, conv, it, res, &
                                       theta_init=state_eq%theta_jfo, oil=oil)
         else
            call solve_reynolds_2d_sor(scale_eq, mesh, op_loc, ctrl, &
                                       h, dh_dtheta, mu_bar_eq, p_bar, conv, it, res, &
                                       theta_init=state_eq%theta_jfo)
         end if
      else
         if (present(oil)) then
            call solve_reynolds_2d_sor(scale_eq, mesh, op_loc, ctrl, &
                                       h, dh_dtheta, mu_bar_eq, p_bar, conv, it, res, oil=oil)
         else
            call solve_reynolds_2d_sor(scale_eq, mesh, op_loc, ctrl, &
                                       h, dh_dtheta, mu_bar_eq, p_bar, conv, it, res)
         end if
      end if

      ! Redimensionalize pressure in place for force integration.
      p_bar = p_bar * scale_eq%p_ref
      call compute_hydrodynamic_forces(geom_loc, mesh, p_bar, fx, fy)

      ! P0.5: a convergencia de cada solucao perturbada e propagada ao chamador.
      if (present(conv_out))  conv_out  = conv
      if (present(iters_out)) iters_out = int(it, i4)
      if (present(res_out))   res_out   = res
   end subroutine eval_force_reynolds_frozen


   subroutine compute_dynamic_coefficients_fd(geom_eq, mesh, op, oil, solid, ctrl, state_eq, dyn)
      type(bearing_geom_t),   intent(in)    :: geom_eq
      type(mesh_t),           intent(in)    :: mesh
      type(operating_cond_t), intent(in)    :: op
      type(oil_prop_t),       intent(in)    :: oil
      type(solid_thermal_t),  intent(in)    :: solid
      type(solver_control_t), intent(in)    :: ctrl
      type(film_state_t),     intent(in)    :: state_eq
      type(dynamic_coeffs_t), intent(inout) :: dyn

      integer, parameter :: ip_h  = 1
      integer, parameter :: im_h  = 2
      integer, parameter :: ip_h2 = 3
      integer, parameter :: im_h2 = 4
      integer, parameter :: n_solves = 16

      real(dp) :: force_x(2,4), force_y(2,4)
      real(dp) :: force_vx(2,4), force_vy(2,4)
      real(dp) :: dxp, dyp, dxp2, dyp2
      real(dp) :: dvx, dvy, dvx2, dvy2
      real(dp) :: hmin_eq
      type(solver_control_t) :: ctrl_dyn, ctrl_stiff, ctrl_damp
      type(nondim_scale_t) :: scale_eq
      real(dp), allocatable :: mu_bar_eq(:,:), p_bar_eq(:,:)

      ! Tabela das 16 solucoes perturbadas: grupo g (1=x, 2=y, 3=vx, 4=vy),
      ! membro m (1=+h, 2=-h, 3=+h/2, 4=-h/2), indice k = 4*(g-1)+m.
      real(dp)    :: pex(n_solves), pey(n_solves), pvx(n_solves), pvy(n_solves)
      real(dp)    :: pfx(n_solves), pfy(n_solves), pres(n_solves), phmin(n_solves)
      logical     :: pconv(n_solves), pok(n_solves)
      integer(i4) :: pit(n_solves)
      integer     :: k, g, m
      real(dp)    :: sgn(4), fac(4), steps(4), h_floor_loc, knorm, cnorm, gap

      ! Silence per-thread logs during the parallel dynamic perturbations.
      ctrl_dyn = ctrl
      ctrl_dyn%sor_log_screen = .false.
      ctrl_dyn%verbose = .false.

      ! ================================================================
      ! Lei de cavitacao das perturbacoes (P0.2 / P0.5)
      !
      ! jfo_consistent_linearization = .true. (padrao):
      !   rigidez e amortecimento usam o MESMO eps do equilibrio; K e C sao
      !   entao a linearizacao (quase-estatica) do modelo de forcas cujo zero
      !   define a posicao de equilibrio.
      !
      ! jfo_consistent_linearization = .false. (comportamento original):
      !   rigidez -> eps = sqrt(eps_eq*eps_dyn); amortecimento -> eps_dyn.
      !   As tres leis produzem forcas diferentes na MESMA posicao; os
      !   coeficientes resultantes nao sao derivadas da forca de equilibrio.
      !
      ! Aproximacao explicitamente identificada: o termo transiente
      ! h*d(theta)/dt do JFO nao e resolvido; a perturbacao de velocidade usa
      ! theta*dh/dt (JFO perturbado quase-estatico).
      ! ================================================================
      ctrl_stiff = ctrl_dyn
      ctrl_stiff%include_thermal_expansion = .false.
      ctrl_stiff%tol_reynolds = max(1.0e-14_dp, ctrl%tol_reynolds / 100.0_dp)
      ctrl_stiff%is_dynamic_perturbation = .false.

      ctrl_damp = ctrl_dyn
      ctrl_damp%include_thermal_expansion = .false.
      ctrl_damp%tol_reynolds = max(1.0e-14_dp, ctrl%tol_reynolds / 100.0_dp)

      if (ctrl%jfo_consistent_linearization) then
         ctrl_stiff%epsilon_smooth_eq = ctrl%epsilon_smooth_eq
         ctrl_damp%epsilon_smooth_eq  = ctrl%epsilon_smooth_eq
         ctrl_damp%is_dynamic_perturbation = .false.
         dyn%eps_smooth_k = ctrl%epsilon_smooth_eq
         dyn%eps_smooth_c = ctrl%epsilon_smooth_eq
      else
         ctrl_stiff%epsilon_smooth_eq = sqrt( max(ctrl%epsilon_smooth_eq, tiny_real) * &
                                              max(ctrl%epsilon_smooth_dyn, tiny_real) )
         ctrl_damp%is_dynamic_perturbation = .true.     ! usa epsilon_smooth_dyn
         dyn%eps_smooth_k = ctrl_stiff%epsilon_smooth_eq
         dyn%eps_smooth_c = ctrl%epsilon_smooth_dyn
      end if
      dyn%eps_smooth_eq  = ctrl%epsilon_smooth_eq
      dyn%thermal_frozen = .true.

      ! Escala de Reynolds do equilibrio, calculada uma unica vez.
      call build_reynolds_scales_from_fields(geom_eq, mesh, op, ctrl_stiff, state_eq%mu, scale_eq)
      scale_eq%t_ref = max(oil%t_ref, 1.0_dp)
      if (scale_eq%t_ref <= tiny_real) scale_eq%t_ref = max(op%t_inlet, 1.0_dp)

      allocate(mu_bar_eq(mesh%ntheta, mesh%nz), p_bar_eq(mesh%ntheta, mesh%nz))
      mu_bar_eq = state_eq%mu / scale_eq%mu_ref
      p_bar_eq  = state_eq%p  / scale_eq%p_ref

      call compute_adaptive_fd_steps(geom_eq, op, state_eq, dxp, dyp, dxp2, dyp2, dvx, dvy, dvx2, dvy2, hmin_eq, &
                                     ctrl%fd_step_fraction)

      sgn   = [1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp]
      fac   = [1.0_dp,  1.0_dp, 0.5_dp,  0.5_dp]
      steps = [dxp, dyp, dvx, dvy]
      do g = 1, 4
         do m = 1, 4
            k = 4 * (g - 1) + m
            pex(k) = geom_eq%eccentricity_x
            pey(k) = geom_eq%eccentricity_y
            pvx(k) = zero
            pvy(k) = zero
            select case (g)
            case (1); pex(k) = pex(k) + sgn(m) * fac(m) * steps(1)
            case (2); pey(k) = pey(k) + sgn(m) * fac(m) * steps(2)
            case (3); pvx(k) = sgn(m) * fac(m) * steps(3)
            case (4); pvy(k) = sgn(m) * fac(m) * steps(4)
            end select
         end do
      end do

      pfx = zero; pfy = zero; pres = huge(1.0_dp); phmin = zero
      pconv = .false.; pit = 0_i4

      !$omp parallel do default(shared) private(k) schedule(dynamic,1)
      do k = 1, n_solves
         if (k <= 8) then
            call eval_force_reynolds_frozen(geom_eq, pex(k), pey(k), pvx(k), pvy(k), mesh, op, ctrl_stiff, state_eq, &
                                            scale_eq, mu_bar_eq, p_bar_eq, pfx(k), pfy(k), oil=oil, &
                                            conv_out=pconv(k), iters_out=pit(k), res_out=pres(k), hmin_out=phmin(k))
         else
            call eval_force_reynolds_frozen(geom_eq, pex(k), pey(k), pvx(k), pvy(k), mesh, op, ctrl_damp, state_eq, &
                                            scale_eq, mu_bar_eq, p_bar_eq, pfx(k), pfy(k), oil=oil, &
                                            conv_out=pconv(k), iters_out=pit(k), res_out=pres(k), hmin_out=phmin(k))
         end if
      end do
      !$omp end parallel do

      ! Validade individual: Reynolds convergido, forca finita e filme acima do piso numerico.
      h_floor_loc = max(1.0e-9_dp, 1.0e-3_dp * geom_eq%clearance_rad)
      do k = 1, n_solves
         pok(k) = pconv(k) .and. ieee_is_finite(pfx(k)) .and. ieee_is_finite(pfy(k)) &
                  .and. (phmin(k) > h_floor_loc)
      end do

      force_x(1,:)  = pfx(1:4);   force_x(2,:)  = pfy(1:4)
      force_y(1,:)  = pfx(5:8);   force_y(2,:)  = pfy(5:8)
      force_vx(1,:) = pfx(9:12);  force_vx(2,:) = pfy(9:12)
      force_vy(1,:) = pfx(13:16); force_vy(2,:) = pfy(13:16)

      ! -----------------------------------------------------------------------
      ! Richardson-extrapolated stiffness matrix:
      !   K_ij = - dF_i / dX_j
      ! -----------------------------------------------------------------------
      dyn%kxx = -richardson_symmetric_derivative(force_x(1,ip_h),  force_x(1,im_h),  dxp,  &
                                                 force_x(1,ip_h2), force_x(1,im_h2), dxp2)
      dyn%kyx = -richardson_symmetric_derivative(force_x(2,ip_h),  force_x(2,im_h),  dxp,  &
                                                 force_x(2,ip_h2), force_x(2,im_h2), dxp2)

      dyn%kxy = -richardson_symmetric_derivative(force_y(1,ip_h),  force_y(1,im_h),  dyp,  &
                                                 force_y(1,ip_h2), force_y(1,im_h2), dyp2)
      dyn%kyy = -richardson_symmetric_derivative(force_y(2,ip_h),  force_y(2,im_h),  dyp,  &
                                                 force_y(2,ip_h2), force_y(2,im_h2), dyp2)

      ! -----------------------------------------------------------------------
      ! Richardson-extrapolated damping matrix:
      !   C_ij = - dF_i / dXdot_j
      ! -----------------------------------------------------------------------
      dyn%cxx = -richardson_symmetric_derivative(force_vx(1,ip_h),  force_vx(1,im_h),  dvx,  &
                                                 force_vx(1,ip_h2), force_vx(1,im_h2), dvx2)
      dyn%cyx = -richardson_symmetric_derivative(force_vx(2,ip_h),  force_vx(2,im_h),  dvx,  &
                                                 force_vx(2,ip_h2), force_vx(2,im_h2), dvx2)

      dyn%cxy = -richardson_symmetric_derivative(force_vy(1,ip_h),  force_vy(1,im_h),  dvy,  &
                                                 force_vy(1,ip_h2), force_vy(1,im_h2), dvy2)
      dyn%cyy = -richardson_symmetric_derivative(force_vy(2,ip_h),  force_vy(2,im_h),  dvy,  &
                                                 force_vy(2,ip_h2), force_vy(2,im_h2), dvy2)

      dyn%fd_dx = dxp
      dyn%fd_dy = dyp
      dyn%fd_dv = max(dvx, dvy)   ! legacy scalar field kept for interface compatibility

      ! -----------------------------------------------------------------------
      ! P0.5: validade por coluna e diagnosticos. Uma coluna e invalida se
      ! qualquer uma das suas 4 solucoes falhar; a matriz so e "valid" se as
      ! quatro colunas forem validas.  Os consumidores (relatorios, JSON,
      ! adaptadores) NAO devem publicar componentes de colunas invalidas.
      ! -----------------------------------------------------------------------
      dyn%evaluated      = .true.
      dyn%k_col_valid(1) = all(pok(1:4))
      dyn%k_col_valid(2) = all(pok(5:8))
      dyn%c_col_valid(1) = all(pok(9:12))
      dyn%c_col_valid(2) = all(pok(13:16))
      dyn%valid          = all(pok)
      dyn%n_pert_solves  = int(n_solves, i4)
      dyn%n_pert_failed  = int(count(.not. pok), i4)
      dyn%max_pert_iters = maxval(pit)
      dyn%max_pert_residual = maxval(pres)
      dyn%min_pert_film  = minval(phmin)

      ! Componentes de colunas invalidas nao carregam valor numerico utilizavel.
      if (.not. dyn%k_col_valid(1)) then
         dyn%kxx = zero; dyn%kyx = zero
      end if
      if (.not. dyn%k_col_valid(2)) then
         dyn%kxy = zero; dyn%kyy = zero
      end if
      if (.not. dyn%c_col_valid(1)) then
         dyn%cxx = zero; dyn%cyx = zero
      end if
      if (.not. dyn%c_col_valid(2)) then
         dyn%cxy = zero; dyn%cyy = zero
      end if

      dyn%richardson_gap_k = zero
      dyn%richardson_gap_c = zero
      if (dyn%valid) then
         knorm = sqrt(dyn%kxx**2 + dyn%kxy**2 + dyn%kyx**2 + dyn%kyy**2)
         cnorm = sqrt(dyn%cxx**2 + dyn%cxy**2 + dyn%cyx**2 + dyn%cyy**2)
         gap = zero
         do k = 1, 2
            gap = max(gap, abs(central_derivative(force_x(k,ip_h2), force_x(k,im_h2), dxp2) - &
                               central_derivative(force_x(k,ip_h),  force_x(k,im_h),  dxp)))
            gap = max(gap, abs(central_derivative(force_y(k,ip_h2), force_y(k,im_h2), dyp2) - &
                               central_derivative(force_y(k,ip_h),  force_y(k,im_h),  dyp)))
         end do
         dyn%richardson_gap_k = gap / max(knorm, tiny_real)
         gap = zero
         do k = 1, 2
            gap = max(gap, abs(central_derivative(force_vx(k,ip_h2), force_vx(k,im_h2), dvx2) - &
                               central_derivative(force_vx(k,ip_h),  force_vx(k,im_h),  dvx)))
            gap = max(gap, abs(central_derivative(force_vy(k,ip_h2), force_vy(k,im_h2), dvy2) - &
                               central_derivative(force_vy(k,ip_h),  force_vy(k,im_h),  dvy)))
         end do
         dyn%richardson_gap_c = gap / max(cnorm, tiny_real)
         dyn%message = 'OK'
      else
         write(dyn%message,'(a,i0,a,i0,a)') 'INVALID: ', dyn%n_pert_failed, ' of ', n_solves, &
                                            ' perturbed Reynolds solutions failed'
         write(stdout,'(a,a)') '[ERROR] Dynamic coefficients ', trim(dyn%message)
         write(stdout,'(a,16(1x,l1))') '        per-solve status (x,y,vx,vy ; +h,-h,+h/2,-h/2):', pok
         write(stdout,'(a,es12.4,a,i0)') '        max update residual = ', dyn%max_pert_residual, &
                                         '   max iterations = ', dyn%max_pert_iters
      end if

      if (ctrl%verbose) then
         write(stdout,'(a)') 'Dynamic coefficients evaluated with frozen thermal field, unified ND scales,'
         write(stdout,'(a)') '  adaptive hmin-based FD steps, synchronous velocity perturbations,'
         write(stdout,'(a)') '  and Richardson-extrapolated central finite differences.'
         if (is_cavitation_active(ctrl)) then
            write(stdout,'(a)') '  theta_jfo warm-start propagated to ALL perturbations.'
         else
            write(stdout,'(a)') '  full-film mode: theta_jfo warm-start bypassed.'
         end if
         write(stdout,'(a,1x,es11.3E3)')   '  Equilibrium minimum film hmin_eq =', hmin_eq
         write(stdout,'(a,2(1x,es11.3E3))') '  Adaptive FD base steps      [dx dy]      =', dxp, dyp
         write(stdout,'(a,2(1x,es11.3E3))') '  Adaptive FD half-steps      [dx/2 dy/2]  =', dxp2, dyp2
         write(stdout,'(a,2(1x,es11.3E3))') '  Normalized steps [dx/c dv/(Omega c)]     =', &
               dxp / max(geom_eq%clearance_rad, tiny_real), &
               dvx / max(abs(op%omega) * geom_eq%clearance_rad, tiny_real)
         write(stdout,'(a,2(1x,es11.3E3))') '  Synchronous velocity steps  [dvx dvy]    =', dvx, dvy
         write(stdout,'(a,1x,es11.3E3)')   '  Stiffness Reynolds tolerance  =', ctrl_stiff%tol_reynolds
         write(stdout,'(a,1x,es11.3E3)')   '  Damping   Reynolds tolerance  =', ctrl_damp%tol_reynolds
         write(stdout,'(a,1x,es11.3E3)')   '  Stiffness eps_smooth          =', dyn%eps_smooth_k
         write(stdout,'(a,1x,es11.3E3)')   '  Damping   eps_smooth          =', dyn%eps_smooth_c
         write(stdout,'(a,1x,es11.3E3)')   '  Equilibrium eps_smooth        =', dyn%eps_smooth_eq
         write(stdout,'(a,2(1x,es11.3E3))') '  Richardson gap [K C] (rel.)   =', dyn%richardson_gap_k, dyn%richardson_gap_c
         write(stdout,'(a,1x,es11.3E3)')   '  Unified scale: p_ref          =', scale_eq%p_ref
         write(stdout,'(a,1x,es11.3E3)')   '  Unified scale: c_ref          =', scale_eq%c_ref
         write(stdout,'(a,1x,es11.3E3)')   '  Unified scale: mu_ref         =', scale_eq%mu_ref
      end if

      ! Silence unused dummy warnings without changing interface.
      if (.false.) then
         write(stdout,*) oil%mu_ref, solid%h_ext
      end if

      deallocate(mu_bar_eq, p_bar_eq)
   end subroutine compute_dynamic_coefficients_fd

end module mod_dynamics
