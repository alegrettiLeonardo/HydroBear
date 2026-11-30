module mod_equilibrium
   !! ========================================================================
   !! WEG_jb - Static equilibrium search by 2D Newton-Raphson / LM
   !!
   !! Unknowns: journal center coordinates (e_x, e_y).
   !! Residuals:
   !!   R1 = F_x(e_x,e_y) - W_x
   !!   R2 = F_y(e_x,e_y) - W_y
   !!
   !! Strict / robust version with quasi-Newton acceleration:
   !!   - normalized force residuals
   !!   - exact central-difference Jacobian on iteration 1 and after reset
   !!   - Broyden rank-1 update on subsequent iterations
   !!   - parallel OpenMP sections for the 4 perturbation solves
   !!   - damped Gauss-Newton / Levenberg-Marquardt step
   !!   - backtracking line search on phi = 0.5*||r||^2
   !!   - convergence check on both force residual and position step
   !!
   !! No Inexact Newton tolerance relaxation.
   !! ========================================================================
   use mod_kinds,     only : dp, i4, stdout
   use mod_constants, only : zero, one, two, half, tiny_real
   use mod_types,     only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                             film_state_t, performance_results_t
   use mod_solver,    only : solve_thd_equilibrium_loop, case_budget_exhausted
   use mod_geometry,  only : sanitize_initial_eccentricity
   implicit none
   private

   public :: find_static_equilibrium
   public :: reset_equilibrium_jacobian_cache
   public :: did_equilibrium_stagnate
   public :: detected_load_sign_inconsistency

   logical, save :: eq_jac_cache_valid = .false.
   real(dp), save :: eq_j11_cache = zero, eq_j12_cache = zero
   real(dp), save :: eq_j21_cache = zero, eq_j22_cache = zero
   real(dp), save :: eq_force_scale_cache = one
   logical, save :: eq_last_stagnated = .false.
   logical, save :: eq_last_sign_inconsistency = .false.
   real(dp), save :: eq_rx_loop = 0.0_dp, eq_ry_loop = 0.0_dp   ! rodada 4: residuo da ultima iteracao do laco

contains

   subroutine reset_equilibrium_jacobian_cache()
      eq_jac_cache_valid = .false.
   end subroutine reset_equilibrium_jacobian_cache

   logical function did_equilibrium_stagnate()
      did_equilibrium_stagnate = eq_last_stagnated
   end function did_equilibrium_stagnate

   logical function detected_load_sign_inconsistency()
      detected_load_sign_inconsistency = eq_last_sign_inconsistency
   end function detected_load_sign_inconsistency

   subroutine clone_state(src, dst)
      type(film_state_t), intent(in)    :: src
      type(film_state_t), intent(inout) :: dst
      ! Rodada 5 / P0.1 (portado de 0f27e87, generalizado): o estado copiado inclui o
      ! preenchimento JFO correspondente a pressao e a temperatura copiadas.
      if (allocated(src%theta_jfo)) then
         if (allocated(dst%theta_jfo)) then
            if (any(shape(dst%theta_jfo) /= shape(src%theta_jfo))) deallocate(dst%theta_jfo)
         end if
         if (.not. allocated(dst%theta_jfo)) allocate(dst%theta_jfo(size(src%theta_jfo,1), size(src%theta_jfo,2)))
         dst%theta_jfo = src%theta_jfo
      end if
      if (allocated(src%t_mix_pad)) then
         dst%t_mix_pad = src%t_mix_pad
      else if (allocated(dst%t_mix_pad)) then
         deallocate(dst%t_mix_pad)
      end if

      if (allocated(src%p)) then
         if (.not. allocated(dst%p)) allocate(dst%p(size(src%p,1), size(src%p,2)))
         dst%p = src%p
      end if
      if (allocated(src%t_film)) then
         if (.not. allocated(dst%t_film)) allocate(dst%t_film(size(src%t_film,1), size(src%t_film,2)))
         dst%t_film = src%t_film
      end if
      if (allocated(src%t_wall)) then
         if (.not. allocated(dst%t_wall)) allocate(dst%t_wall(size(src%t_wall,1), size(src%t_wall,2)))
         dst%t_wall = src%t_wall
      end if
      if (allocated(src%t_outer)) then
         if (.not. allocated(dst%t_outer)) allocate(dst%t_outer(size(src%t_outer,1), size(src%t_outer,2)))
         dst%t_outer = src%t_outer
      end if
   end subroutine clone_state


   subroutine normalize_force_residuals(rx, ry, op, ctrl, rxn, ryn, force_scale)
      real(dp),               intent(in)  :: rx, ry
      type(operating_cond_t), intent(in)  :: op
      type(solver_control_t), intent(in)  :: ctrl
      real(dp),               intent(out) :: rxn, ryn, force_scale
      real(dp) :: load_norm, floor_N

      load_norm = sqrt(op%load_x*op%load_x + op%load_y*op%load_y)
      floor_N   = max(one, ctrl%force_scale_floor_N)
      !! Gate R1: residual scale is bounded below by force_scale_floor_N so
      !! that in low-load regimes the normalised residual does not blow up
      !! and a meaningful absolute tolerance is preserved.
      force_scale = max(load_norm, floor_N)
      rxn = rx / force_scale
      ryn = ry / force_scale
   end subroutine normalize_force_residuals


   subroutine project_to_ecc_limit(ex_in, ey_in, ecc_lim, ex_out, ey_out)
      real(dp), intent(in)  :: ex_in, ey_in, ecc_lim
      real(dp), intent(out) :: ex_out, ey_out
      real(dp) :: ecc

      ex_out = ex_in
      ey_out = ey_in
      ecc = sqrt(ex_out*ex_out + ey_out*ey_out)
      if (ecc > ecc_lim .and. ecc > tiny_real) then
         ex_out = ex_out * (ecc_lim / ecc)
         ey_out = ey_out * (ecc_lim / ecc)
      end if
   end subroutine project_to_ecc_limit


   subroutine evaluate_residual(ex, ey, geom_base, mesh, op, oil, solid_in, ctrl, state_seed, fx, fy, resx, resy, conv, state_out, perf_out)
      real(dp),                   intent(in)    :: ex, ey
      type(bearing_geom_t),       intent(in)    :: geom_base
      type(mesh_t),               intent(inout) :: mesh
      type(operating_cond_t),     intent(in)    :: op
      type(oil_prop_t),           intent(in)    :: oil
      type(solid_thermal_t),      intent(in)    :: solid_in
      type(solver_control_t),     intent(in)    :: ctrl
      type(film_state_t),         intent(in)    :: state_seed
      real(dp),                   intent(out)   :: fx, fy, resx, resy
      logical,                    intent(out)   :: conv
      type(film_state_t),         intent(inout) :: state_out
      type(performance_results_t),intent(inout) :: perf_out

      type(bearing_geom_t)  :: geom_loc
      type(solid_thermal_t) :: solid_loc

      geom_loc = geom_base
      geom_loc%eccentricity_x = ex
      geom_loc%eccentricity_y = ey
      solid_loc = solid_in

      call clone_state(state_seed, state_out)
      call solve_thd_equilibrium_loop(geom_loc, mesh, op, oil, solid_loc, ctrl, state_out, perf_out, fx, fy, conv)

      resx = fx - op%load_x
      resy = fy - op%load_y
   end subroutine evaluate_residual


   subroutine find_static_equilibrium(geom, mesh, op, oil, solid, ctrl, state, perf, fx_eq, fy_eq, converged, niter)
      !! D-27 (rodada 3) - equilibrio com precisao interna adaptativa.
      !!
      !! O nucleo (Levenberg-Marquardt/Broyden) e executado com as tolerancias do usuario.  Se ele
      !! NAO convergir, mede-se o erro de forca do solver interno na posicao final,
      !!      dF = || F(tol_reynolds) - F(tol_reynolds/10) ||,
      !! e compara-se com a precisao exigida pelo criterio externo, force_tol = max(abs, rel*escala).
      !! Se dF > 0,1 force_tol, o ruido da forca impede a convergencia: a tolerancia interna e
      !! apertada uma decada (piso 1e-13, no maximo 3 decadas) e o nucleo e retomado da posicao atual.
      !! Se dF <= 0,1 force_tol, a causa e outra e o caso permanece NAO convergido.
      !! O criterio de aceite (residuo de forca <= force_tol) nao e relaxado em nenhum caminho.
      type(bearing_geom_t),         intent(inout) :: geom
      type(mesh_t),                 intent(inout) :: mesh
      type(operating_cond_t),       intent(in)    :: op
      type(oil_prop_t),             intent(in)    :: oil
      type(solid_thermal_t),        intent(in)    :: solid
      type(solver_control_t),       intent(in)    :: ctrl
      type(film_state_t),           intent(inout) :: state
      type(performance_results_t),  intent(inout) :: perf
      real(dp),                     intent(out)   :: fx_eq, fy_eq
      logical,                      intent(out)   :: converged
      integer(i4),                  intent(out)   :: niter

      type(solver_control_t) :: ctrl_loc, ctrl_fine
      type(film_state_t) :: st_a, st_b
      type(performance_results_t) :: pf_a, pf_b
      real(dp) :: fa_x, fa_y, fb_x, fb_y, rx, ry, noise, noise_max, force_tol, force_scale, load_norm
      logical  :: ca, cb, was_stagnated
      integer(i4) :: level, nit_add, levels_used
      real(dp), parameter :: tol_floor = 1.0e-13_dp, noise_fraction = 0.1_dp
      integer(i4), parameter :: max_levels_iso = 3_i4, max_levels_thd = 2_i4
      integer(i4) :: max_levels
      logical :: thd

      levels_used = 0_i4
      noise_max = zero
      ctrl_loc = ctrl
      thd = trim(ctrl%thermal_model) /= 'isothermal'
      max_levels = merge(max_levels_thd, max_levels_iso, thd)
      call find_static_equilibrium_core(geom, mesh, op, oil, solid, ctrl, state, perf, fx_eq, fy_eq, converged, niter)

      if (.not. converged .and. ctrl%adaptive_inner_tolerance) then
         load_norm = sqrt(op%load_x*op%load_x + op%load_y*op%load_y)
         force_scale = max(load_norm, max(one, ctrl%force_scale_floor_N))
         force_tol = max(ctrl%force_abs_tol_N, ctrl%force_rel_tol * force_scale)
         do level = 1, max_levels
            if (ctrl_loc%tol_reynolds <= tol_floor) exit
            if (case_budget_exhausted(ctrl)) exit
            ctrl_fine = ctrl_loc
            ctrl_fine%tol_reynolds = max(tol_floor, ctrl_loc%tol_reynolds / 10.0_dp)
            if (thd) then   ! no THD o solver interno inclui os lacos de energia e externo
               ctrl_fine%tol_energy    = max(1.0e-12_dp, ctrl_loc%tol_energy / 10.0_dp)
               ctrl_fine%tol_outer_thd = max(1.0e-12_dp, ctrl_loc%tol_outer_thd / 10.0_dp)
            end if
            was_stagnated = eq_last_stagnated
            call evaluate_residual(geom%eccentricity_x, geom%eccentricity_y, geom, mesh, op, oil, solid, ctrl_loc, state, &
                                   fa_x, fa_y, rx, ry, ca, st_a, pf_a)
            call evaluate_residual(geom%eccentricity_x, geom%eccentricity_y, geom, mesh, op, oil, solid, ctrl_fine, state, &
                                   fb_x, fb_y, rx, ry, cb, st_b, pf_b)
            noise = sqrt((fa_x - fb_x)**2 + (fa_y - fb_y)**2)
            noise_max = max(noise_max, noise)
            write(stdout,'(a,i0,a,es9.2,a,es10.3,a,es10.3,a,es10.3,a,l1)') ' [D27] level=', level, ' tol_reynolds=', &
               ctrl_loc%tol_reynolds, ' inner_force_error_N=', noise, ' force_tol_N=', force_tol, &
               ' residual_N=', sqrt(rx*rx + ry*ry), ' stagnated=', was_stagnated
            if (noise <= noise_fraction * force_tol) then
               write(stdout,'(a)') ' [D27] inner precision is sufficient: non-convergence has another cause; no retry.'
               exit
            end if
            ctrl_loc = ctrl_fine
            levels_used = level
            call reset_equilibrium_jacobian_cache()
            call find_static_equilibrium_core(geom, mesh, op, oil, solid, ctrl_loc, state, perf, fx_eq, fy_eq, converged, nit_add)
            niter = niter + nit_add
            write(stdout,'(a,es9.2,a,l1)') ' [D27] retry with tol_reynolds=', ctrl_loc%tol_reynolds, ' converged=', converged
            if (converged) exit
         end do
      end if
      perf%eq_inner_levels = levels_used
      perf%eq_inner_tol_used = ctrl_loc%tol_reynolds
      perf%eq_inner_force_noise = noise_max
   end subroutine find_static_equilibrium


   subroutine find_static_equilibrium_core(geom, mesh, op, oil, solid, ctrl, state, perf, fx_eq, fy_eq, converged, niter)
      type(bearing_geom_t),         intent(inout) :: geom
      type(mesh_t),                 intent(inout) :: mesh
      type(operating_cond_t),       intent(in)    :: op
      type(oil_prop_t),             intent(in)    :: oil
      type(solid_thermal_t),        intent(in)    :: solid
      type(solver_control_t),       intent(in)    :: ctrl
      type(film_state_t),           intent(inout) :: state
      type(performance_results_t),  intent(inout) :: perf
      real(dp),                     intent(out)   :: fx_eq, fy_eq
      logical,                      intent(out)   :: converged
      integer(i4),                  intent(out)   :: niter

      type(film_state_t) :: state_base, state_px, state_mx, state_py, state_my, state_try
      type(performance_results_t) :: perf_base, perf_px, perf_mx, perf_py, perf_my, perf_try
      type(solver_control_t) :: ctrl_pert

      real(dp) :: ex, ey, rx, ry, fx, fy, rxn, ryn, force_scale, phi
      real(dp) :: fx_px, fy_px, rx_px, ry_px, fx_mx, fy_mx, rx_mx, ry_mx
      real(dp) :: fx_py, fy_py, rx_py, ry_py, fx_my, fy_my, rx_my, ry_my
      real(dp) :: rxn_px, ryn_px, rxn_mx, ryn_mx, rxn_py, ryn_py, rxn_my, ryn_my
      real(dp) :: fx_try, fy_try, rx_try, ry_try, rxn_try, ryn_try, phi_try
      real(dp) :: hx, hy, ecc_lim, c_ref, prev_step_rel
      real(dp) :: prev_phi, prev_ex, prev_ey, phi_rel_change, ex_rel_change, ey_rel_change
      real(dp) :: j11, j12, j21, j22
      real(dp) :: j11_old, j12_old, j21_old, j22_old
      real(dp) :: a11, a12, a22, g1, g2, detj, dex, dey
      real(dp) :: lambda_lm, lambda_trial, diag1, diag2, alpha
      real(dp) :: lambda_max
      real(dp) :: resn, force_tol_abs, ex_nd, ey_nd, fx_legacy, fy_legacy, errx_legacy, erry_legacy
      real(dp) :: kxx_log, kxy_log, kyx_log, kyy_log
      real(dp) :: ex_try_limited, ey_try_limited
      real(dp) :: ex_prev_acc, ey_prev_acc, rxn_prev_acc, ryn_prev_acc
      real(dp) :: ex_curr, ey_curr, rxn_curr, ryn_curr
      real(dp) :: dx_b, dy_b, df1, df2, denom_b, corr1, corr2
      real(dp) :: reset_ref_ex, reset_ref_ey
      ! Gate R1 locals
      real(dp) :: load_norm, force_tol, force_norm, max_delta_ecc, step_norm_eps, eps_now
      real(dp) :: scl_step
      real(dp) :: phi_final_log, dummy_rxn, dummy_ryn, dummy_scale
      integer(i4) :: broyden_resets_count, attempt_max_resets
      logical  :: broyden_disabled, low_load_regime, low_ecc_regime
      character(len=64) :: jacobian_mode_log, likely_cause, recovery_suggestion
      integer(i4) :: ils, reject_streak, broyden_age
      integer(i4) :: stagnation_count, no_improve_count, lambda_cap_hits, reset_repeat_count
      logical  :: conv_base, conv_px, conv_mx, conv_py, conv_my, conv_try, accepted
      logical  :: need_exact_jac, have_prev_step, used_exact_jac, used_cached_jac, stagnated_now

      real(dp), parameter :: eq_fd_scale      = 1.0e-3_dp
      real(dp), parameter :: eq_fd_floor_rel  = 1.0e-4_dp
      real(dp), parameter :: eq_lm_lambda0    = 1.0e-3_dp
      real(dp), parameter :: eq_lm_lambda_min = 1.0e-10_dp
      real(dp), parameter :: eq_lm_lambda_max = 1.0e+6_dp
      real(dp), parameter :: eq_step_tol_rel  = 1.0e-8_dp
      real(dp), parameter :: eq_stagn_phi_rel = 1.0e-3_dp
      real(dp), parameter :: eq_stagn_pos_rel = 1.0e-4_dp
      real(dp), parameter :: eq_no_improve_rel = 1.0e-3_dp
      real(dp), parameter :: eq_reset_repeat_pos_rel = 1.0e-5_dp
      integer(i4), parameter :: eq_stagn_iters = 7_i4
      integer(i4), parameter :: eq_no_improve_iters = 4_i4
      integer(i4), parameter :: max_line_search = 12_i4

      converged = .false.
      niter = 0
      eq_last_stagnated = .false.
      eq_last_sign_inconsistency = .false.
      ex = geom%eccentricity_x
      ey = geom%eccentricity_y
      c_ref = max(geom%clearance_rad, tiny_real)

      ! Defensive gate: sanitize initial seed before equilibrium search
      block
         logical :: seed_clamped
         real(dp) :: eps_b, eps_a, hmin_b, hmin_a
         call sanitize_initial_eccentricity(geom, eps_seed_max=0.80_dp, &
                                            eps_before=eps_b, eps_after=eps_a, &
                                            hmin_before=hmin_b, hmin_after=hmin_a, &
                                            was_clamped=seed_clamped)
         if (seed_clamped) then
            write(stdout, '(a)') &
               ' [WARN] Initial eccentricity seed was clamped before equilibrium.'
            write(stdout, '(a,f8.3,a,f8.3)') &
               '        eps_seed: ', eps_b, ' -> ', eps_a
            write(stdout, '(a,f10.1,a,f10.1)') &
               '        hmin_seed_um: ', hmin_b*1.0e6_dp, ' -> ', hmin_a*1.0e6_dp
            write(stdout, '(a,f10.4,a,f10.4)') &
               '        ex_um/ey_um corrected: ', geom%eccentricity_x*1.0e6_dp, &
               ' ', geom%eccentricity_y*1.0e6_dp
         end if
         ex = geom%eccentricity_x
         ey = geom%eccentricity_y
      end block

      ecc_lim = max(0.50_dp, min(0.999_dp, ctrl%ecc_max_fraction)) * c_ref
      ! Gate R1: residual tolerance combines absolute floor (force_abs_tol_N) and
      ! relative tolerance (force_rel_tol * force_scale). In low-load regimes,
      ! force_scale is clamped from below by force_scale_floor_N so that the
      ! relative term cannot vanish.
      load_norm = sqrt(op%load_x*op%load_x + op%load_y*op%load_y)
      force_scale = max(load_norm, max(one, ctrl%force_scale_floor_N))
      force_tol = max(ctrl%force_abs_tol_N, ctrl%force_rel_tol * force_scale)
      force_tol_abs = force_tol   ! legacy alias for existing convergence path
      max_delta_ecc = max(1.0e-4_dp, min(0.5_dp, ctrl%max_delta_eps)) * c_ref
      low_load_regime = load_norm < max(ctrl%low_load_threshold_N, tiny_real)
      low_ecc_regime  = .false.
      broyden_resets_count = 0_i4
      broyden_disabled     = .false.
      attempt_max_resets   = max(0_i4, ctrl%max_broyden_resets)
      jacobian_mode_log    = 'BROYDEN'
      likely_cause         = 'unknown'
      recovery_suggestion  = 'none'
      phi_final_log        = zero
      prev_step_rel = huge(one)
      lambda_max = max(1.0e-8_dp, ctrl%lambda_max)
      lambda_lm = min(eq_lm_lambda0, lambda_max)
      prev_phi = huge(one)
      prev_ex = ex
      prev_ey = ey
      stagnation_count = 0_i4
      no_improve_count = 0_i4
      lambda_cap_hits = 0_i4
      reset_repeat_count = 0_i4
      reset_ref_ex = ex
      reset_ref_ey = ey
      stagnated_now = .false.

      j11 = zero; j12 = zero; j21 = zero; j22 = zero
      j11_old = zero; j12_old = zero; j21_old = zero; j22_old = zero
      ex_prev_acc = zero; ey_prev_acc = zero
      rxn_prev_acc = zero; ryn_prev_acc = zero
      reject_streak = 0_i4
      broyden_age = 0_i4
      if (eq_jac_cache_valid) then
         j11 = eq_j11_cache; j12 = eq_j12_cache
         j21 = eq_j21_cache; j22 = eq_j22_cache
         need_exact_jac = .false.
      else
         need_exact_jac = .true.
      end if
      have_prev_step = .false.

      ctrl_pert = ctrl
      ctrl_pert%sor_log_screen = .false.
      ctrl_pert%verbose        = .false.

      write(stdout, '(" ...............................................................................")')
      write(stdout, '("   SPECIFIED LOAD: WX=", ES12.5E3, " N  WY=", ES12.5E3, " N")') op%load_x, op%load_y
      write(stdout, '("   force_tol(N)=", ES10.3E2, "  force_abs_tol_N=", ES10.3E2, &
                     &"  force_rel_tol=", ES10.3E2, "  force_scale=", ES10.3E2)') &
         force_tol, ctrl%force_abs_tol_N, ctrl%force_rel_tol, force_scale
      if (low_load_regime) then
         write(stdout, '("   [INFO] Low-load regime: load_norm=", ES10.3E2, " < low_load_threshold_N=", ES10.3E2)') &
            load_norm, ctrl%low_load_threshold_N
      end if
      write(stdout, '(" ...............................................................................")')
      write(stdout, '()')

      do niter = 1, max(20_i4, ctrl%max_outer_thd)
         ! Rodada 7 / P0.11: orcamento de tempo do caso esgotado -> encerra o Newton como NAO convergido.
         if (case_budget_exhausted(ctrl)) then
            write(stdout,'(a)') '[WARN] WALL_TIME_BUDGET: equilibrium iteration stopped (case wall-time budget exhausted).'
            exit
         end if
         if (niter > 1) then
            ex_nd = ex / c_ref
            ey_nd = ey / c_ref
            write(stdout, '(/, " LOAD: Iter=", I3, " NEW EXo:", F8.5, "  EYo:", F8.5)') niter, ex_nd, ey_nd
         end if

         ! Base residual at current iterate - STRICT original tolerances
         call evaluate_residual(ex, ey, geom, mesh, op, oil, solid, ctrl, state, &
                                fx, fy, rx, ry, conv_base, state_base, perf_base)

         resn = sqrt(rx*rx + ry*ry)
         call normalize_force_residuals(rx, ry, op, ctrl, rxn, ryn, force_scale)
         phi = half * (rxn*rxn + ryn*ryn)
         phi_final_log = phi

         ! Gate R1: refresh absolute/relative tolerance using current force_scale
         force_tol = max(ctrl%force_abs_tol_N, ctrl%force_rel_tol * force_scale)
         force_tol_abs = force_tol
         force_norm = sqrt(rx*rx + ry*ry)

         ! Low-eccentricity regime detection (informational; downstream uses trust-region)
         eps_now = sqrt(ex*ex + ey*ey) / c_ref
         if (eps_now < ctrl%eps_small_equilibrium .and. .not. low_ecc_regime) then
            low_ecc_regime = .true.
            write(stdout,'(a,es10.3e2,a,es10.3e2)') &
               '   [INFO] Low-eccentricity equilibrium regime detected: eps=', &
               eps_now, ' < eps_small_equilibrium=', ctrl%eps_small_equilibrium
         end if

         if (eq_jac_cache_valid) then
            if (abs(force_scale - eq_force_scale_cache) > 0.10_dp * max(eq_force_scale_cache, one)) then
               need_exact_jac = .true.
            end if
         end if

         ex_curr = ex
         ey_curr = ey
         rxn_curr = rxn
         ryn_curr = ryn

         ex_nd = ex / c_ref
         ey_nd = ey / c_ref
         fx_legacy   = -fx
         fy_legacy   = -fy
         errx_legacy = op%load_x + fx_legacy
         erry_legacy = op%load_y + fy_legacy

         if (op%load_y * fy_legacy > zero .and. abs(erry_legacy) > 0.25_dp * max(abs(op%load_y), one)) then
            eq_last_sign_inconsistency = .true.
         end if

         if (niter > 1) then
            phi_rel_change = abs(phi - prev_phi) / max(prev_phi, tiny_real)
            ex_rel_change = abs(ex - prev_ex) / c_ref
            ey_rel_change = abs(ey - prev_ey) / c_ref
            if (phi_rel_change < eq_stagn_phi_rel .and. max(ex_rel_change, ey_rel_change) < eq_stagn_pos_rel .and. &
                lambda_lm >= 0.10_dp * lambda_max) then
               stagnation_count = stagnation_count + 1_i4
            else
               stagnation_count = 0_i4
            end if
            if (stagnation_count >= eq_stagn_iters) then
               stagnated_now = .true.
            end if
         end if
         prev_phi = phi
         prev_ex = ex
         prev_ey = ey

         if (stagnated_now) then
            eq_last_stagnated = .true.
            write(stdout,'(a)') '[WARN] EQUILIBRIUM_STAGNATED: phi and EX/EY stalled under high lambda.'
            exit
         end if

         ! Gate R1: absolute+relative tolerance pre-check (no step-size gate).
         ! Accepts the current iterate as long as the THD inner loop converged
         ! and the residual is below the combined floor. Critical for low-load
         ! and low-eccentricity regimes.
         if (force_norm <= force_tol .and. conv_base) then
            converged = .true.
            state = state_base
            perf  = perf_base
            eq_j11_cache = j11; eq_j12_cache = j12
            eq_j21_cache = j21; eq_j22_cache = j22
            eq_force_scale_cache = force_scale
            eq_jac_cache_valid = .true.
            write(stdout,'(a)') ' ==============================================================================='
            write(stdout,'(3X,"LOAD Convergence in",I4," iterations (abs+rel tol)")') niter
            write(stdout,'(3X,"force_norm=",ES12.4E3," N  force_tol=",ES12.4E3," N")') force_norm, force_tol
            write(stdout,'(3X,"Journal EXo:",F8.5,2X,"EYo:",F8.5,2X,"for Load WX:",ES12.4E3,2X,"WY:",ES12.4E3)') &
               ex/c_ref, ey/c_ref, op%load_x, op%load_y
            write(stdout,'(a)') ' ==============================================================================='
            exit
         end if

         if (resn <= force_tol_abs .and. conv_base .and. prev_step_rel <= eq_step_tol_rel) then
            converged = .true.
            state = state_base
            perf  = perf_base
            eq_j11_cache = j11; eq_j12_cache = j12
            eq_j21_cache = j21; eq_j22_cache = j22
            eq_force_scale_cache = force_scale
            eq_jac_cache_valid = .true.
            write(stdout,'(a)') ' ==============================================================================='
            write(stdout,'(3X,"LOAD Convergence in",I4," iterations")') niter
            write(stdout,'(3X,"Journal EXo:",F8.5,2X,"EYo:",F8.5,2X,"for Load WX:",ES12.4E3,2X,"WY:",ES12.4E3)') &
               ex_nd, ey_nd, op%load_x, op%load_y
            write(stdout,'(a)') ' ==============================================================================='
            exit
         end if

         used_exact_jac = .false.
         used_cached_jac = .false.
         if (broyden_disabled) need_exact_jac = .true.
         if (need_exact_jac) then
            ! Exact Jacobian by central finite differences.
            hx = max(eq_fd_floor_rel * c_ref, eq_fd_scale * max(abs(ex), 0.10_dp*c_ref, tiny_real))
            hy = max(eq_fd_floor_rel * c_ref, eq_fd_scale * max(abs(ey), 0.10_dp*c_ref, tiny_real))

            perf_px = perf_base
            perf_mx = perf_base
            perf_py = perf_base
            perf_my = perf_base

            !$omp parallel sections default(shared)
            !$omp section
            call evaluate_residual(ex + hx, ey, geom, mesh, op, oil, solid, ctrl_pert, state_base, &
                                   fx_px, fy_px, rx_px, ry_px, conv_px, state_px, perf_px)

            !$omp section
            call evaluate_residual(ex - hx, ey, geom, mesh, op, oil, solid, ctrl_pert, state_base, &
                                   fx_mx, fy_mx, rx_mx, ry_mx, conv_mx, state_mx, perf_mx)

            !$omp section
            call evaluate_residual(ex, ey + hy, geom, mesh, op, oil, solid, ctrl_pert, state_base, &
                                   fx_py, fy_py, rx_py, ry_py, conv_py, state_py, perf_py)

            !$omp section
            call evaluate_residual(ex, ey - hy, geom, mesh, op, oil, solid, ctrl_pert, state_base, &
                                   fx_my, fy_my, rx_my, ry_my, conv_my, state_my, perf_my)
            !$omp end parallel sections

            call normalize_force_residuals(rx_px, ry_px, op, ctrl, rxn_px, ryn_px, force_scale)
            call normalize_force_residuals(rx_mx, ry_mx, op, ctrl, rxn_mx, ryn_mx, force_scale)
            call normalize_force_residuals(rx_py, ry_py, op, ctrl, rxn_py, ryn_py, force_scale)
            call normalize_force_residuals(rx_my, ry_my, op, ctrl, rxn_my, ryn_my, force_scale)

            j11 = (rxn_px - rxn_mx) / (two*hx)
            j21 = (ryn_px - ryn_mx) / (two*hx)
            j12 = (rxn_py - rxn_my) / (two*hy)
            j22 = (ryn_py - ryn_my) / (two*hy)

            need_exact_jac = .false.
            broyden_age = 0_i4
            used_exact_jac = .true.
            ! Gate R1: count this as a Broyden reset only if we were already
            ! mid-solve (i.e. previously took at least one accepted step).
            if (have_prev_step) then
               broyden_resets_count = broyden_resets_count + 1_i4
               if (broyden_resets_count > attempt_max_resets) then
                  broyden_disabled = .true.
                  write(stdout,'(a,i0,a)') &
                     '[WARN] Broyden disabled after ', broyden_resets_count, &
                     ' resets at the same equilibrium solve; staying on EXACT FD.'
               end if
            end if
         else if (.not. have_prev_step) then
            used_cached_jac = .true.
            broyden_age = 0_i4
         else
            j11_old = j11; j12_old = j12
            j21_old = j21; j22_old = j22

            dx_b = ex_curr - ex_prev_acc
            dy_b = ey_curr - ey_prev_acc
            df1  = rxn_curr - rxn_prev_acc
            df2  = ryn_curr - ryn_prev_acc
            denom_b = dx_b*dx_b + dy_b*dy_b

            if (denom_b <= tiny_real) then
               need_exact_jac = .true.
               cycle
            end if

            corr1 = df1 - (j11_old*dx_b + j12_old*dy_b)
            corr2 = df2 - (j21_old*dx_b + j22_old*dy_b)

            j11 = j11_old + (corr1 * dx_b) / denom_b
            j12 = j12_old + (corr1 * dy_b) / denom_b
            j21 = j21_old + (corr2 * dx_b) / denom_b
            j22 = j22_old + (corr2 * dy_b) / denom_b
            broyden_age = broyden_age + 1_i4
         end if

         kxx_log = j11 * force_scale
         kxy_log = j12 * force_scale
         kyx_log = j21 * force_scale
         kyy_log = j22 * force_scale

         write(stdout, '(" ...............................................................................")')
         write(stdout, '("   EX=", F7.4, 3X, "WX=", ES14.5E3, "+FXT=", ES14.5E3, 3X, "errorX=", ES14.5E3)') &
            ex_nd, op%load_x, fx_legacy, errx_legacy
         write(stdout, '("   EY=", F7.4, 3X, "WY=", ES14.5E3, "+FYT=", ES14.5E3, 3X, "errorY=", ES14.5E3)') &
            ey_nd, op%load_y, fy_legacy, erry_legacy
         write(stdout, '("   KXX=", ES13.5E3, "  KYY=", ES13.5E3, "  KYX=", ES13.5E3, "  KXY=", ES13.5E3, "  [N/m]")') &
            kxx_log, kyy_log, kyx_log, kxy_log
         if (used_exact_jac) then
            if (broyden_disabled) then
               write(stdout, '("   Jacobian: EXACT FD (Broyden disabled, resets=", I0, ")")') broyden_resets_count
               jacobian_mode_log = 'BROYDEN_DISABLED'
            else
               write(stdout, '("   Jacobian: EXACT FD (parallel, strict, resets=", I0, ")")') broyden_resets_count
               jacobian_mode_log = 'EXACT_FD'
            end if
         else if (used_cached_jac) then
            write(stdout, '("   Jacobian: WARM START cache")')
            jacobian_mode_log = 'WARM_CACHE'
         else
            write(stdout, '("   Jacobian: BROYDEN update  (age=", I3, ")")') broyden_age
            jacobian_mode_log = 'BROYDEN'
         end if
         write(stdout, '("   force_norm=",ES10.3E2," N  force_tol=",ES10.3E2," N  phi=",ES10.3E2,"  lambda=",ES10.3E2)') &
            force_norm, force_tol, phi, lambda_lm
         write(stdout, '(" ...............................................................................")')

         ! Damped Gauss-Newton / Levenberg-Marquardt step.
         a11 = j11*j11 + j21*j21
         a12 = j11*j12 + j21*j22
         a22 = j12*j12 + j22*j22
         g1  = j11*rxn + j21*ryn
         g2  = j12*rxn + j22*ryn

         diag1 = max(a11, one)
         diag2 = max(a22, one)

         lambda_trial = min(lambda_max, min(max(lambda_lm, eq_lm_lambda_min), eq_lm_lambda_max))
         a11 = a11 + lambda_trial * diag1
         a22 = a22 + lambda_trial * diag2

         detj = a11*a22 - a12*a12
         if (abs(detj) <= tiny_real) then
            a11 = a11 + 1.0e-8_dp * diag1
            a22 = a22 + 1.0e-8_dp * diag2
            detj = a11*a22 - a12*a12
         end if
         if (abs(detj) <= tiny_real) then
            write(stdout,'(a)') 'EQ warning: singular damped normal matrix; increasing lambda.'
            lambda_lm = min(lambda_max, min(eq_lm_lambda_max, max(10.0_dp*lambda_lm, 1.0e-4_dp)))
            prev_step_rel = huge(one)
            reject_streak = reject_streak + 1_i4
            if (lambda_lm >= lambda_max) then
               lambda_cap_hits = lambda_cap_hits + 1_i4
            end if
            if (reject_streak >= 3_i4 .or. lambda_lm >= lambda_max) then
               need_exact_jac = .true.
               broyden_age = 0_i4
               if (sqrt((ex - reset_ref_ex)**2 + (ey - reset_ref_ey)**2) / c_ref < eq_reset_repeat_pos_rel) then
                  reset_repeat_count = reset_repeat_count + 1_i4
               else
                  reset_repeat_count = 1_i4
                  reset_ref_ex = ex
                  reset_ref_ey = ey
               end if
               write(stdout,'(a,es12.4)') '[WARN] Lambda reached cap; resetting Broyden at lambda_max=', lambda_max
               if (reset_repeat_count >= 3_i4) then
                  eq_last_stagnated = .true.
                  stagnated_now = .true.
                  write(stdout,'(a)') '[WARN] Repeated exact-Jacobian resets at same point. Marking stagnation.'
                  exit
               end if
            end if
            cycle
         end if

         dex = -( a22*g1 - a12*g2 ) / detj
         dey = -( -a12*g1 + a11*g2 ) / detj

         ! Gate R1: trust-region SAFETY cap. Permissive: only kicks in when the
         ! raw Newton step would overshoot by 2x the clearance (catastrophic
         ! step). Then clamp to max_delta_ecc = ctrl%max_delta_eps * c_ref.
         ! Below that, leave the legacy projection + line-search untouched.
         step_norm_eps = sqrt(dex*dex + dey*dey)
         if (step_norm_eps > 2.0_dp * c_ref .and. step_norm_eps > tiny_real) then
            scl_step = max_delta_ecc / step_norm_eps
            dex = dex * scl_step
            dey = dey * scl_step
         end if

         accepted = .false.
         alpha = one
         do ils = 1, max_line_search
            call project_to_ecc_limit(ex + alpha*dex, ey + alpha*dey, ecc_lim, ex_try_limited, ey_try_limited)
            call evaluate_residual(ex_try_limited, ey_try_limited, geom, mesh, op, oil, solid, ctrl, state_base, &
                                   fx_try, fy_try, rx_try, ry_try, conv_try, state_try, perf_try)
            call normalize_force_residuals(rx_try, ry_try, op, ctrl, rxn_try, ryn_try, force_scale)
            phi_try = half * (rxn_try*rxn_try + ryn_try*ryn_try)

            if (conv_try .and. phi_try < phi) then
               accepted = .true.
               exit
            end if
            alpha = half * alpha
         end do

         if (.not. accepted) then
            lambda_lm = min(lambda_max, min(eq_lm_lambda_max, max(10.0_dp*lambda_lm, 1.0e-4_dp)))
            prev_step_rel = huge(one)
            reject_streak = reject_streak + 1_i4
            if (lambda_lm >= lambda_max) then
               lambda_cap_hits = lambda_cap_hits + 1_i4
            end if
            if (reject_streak >= 3_i4 .or. lambda_lm >= lambda_max) then
               need_exact_jac = .true.
               broyden_age = 0_i4
               if (sqrt((ex - reset_ref_ex)**2 + (ey - reset_ref_ey)**2) / c_ref < eq_reset_repeat_pos_rel) then
                  reset_repeat_count = reset_repeat_count + 1_i4
               else
                  reset_repeat_count = 1_i4
                  reset_ref_ex = ex
                  reset_ref_ey = ey
               end if
               write(stdout,'(a,es12.4)') '[WARN] Line-search stalled at lambda_max; resetting Broyden=', lambda_max
               if (reset_repeat_count >= 3_i4) then
                  eq_last_stagnated = .true.
                  stagnated_now = .true.
                  write(stdout,'(a)') '[WARN] Repeated exact-Jacobian resets at same point. Marking stagnation.'
                  exit
               end if
            end if
            cycle
         end if

         reject_streak = 0_i4
         ex_prev_acc  = ex_curr
         ey_prev_acc  = ey_curr
         rxn_prev_acc = rxn_curr
         ryn_prev_acc = ryn_curr
         have_prev_step = .true.

         ex = ex_try_limited
         ey = ey_try_limited
         state = state_try
         perf  = perf_try
         fx = fx_try
         fy = fy_try
         rx = rx_try
         ry = ry_try
         resn = sqrt(rx*rx + ry*ry)
         prev_step_rel = alpha * sqrt(dex*dex + dey*dey) / c_ref

          if ((phi - phi_try) / max(phi, tiny_real) < eq_no_improve_rel) then
             no_improve_count = no_improve_count + 1_i4
          else
             no_improve_count = 0_i4
          end if

         if (alpha > 0.90_dp) then
            lambda_lm = min(lambda_max, max(eq_lm_lambda_min, 0.30_dp*lambda_lm))
         else
            lambda_lm = min(lambda_max, min(eq_lm_lambda_max, max(2.0_dp*lambda_lm, 1.0e-8_dp)))
         end if

          if (lambda_lm >= lambda_max) then
             lambda_cap_hits = lambda_cap_hits + 1_i4
          end if

          if (no_improve_count >= eq_no_improve_iters) then
             need_exact_jac = .true.
             broyden_age = 0_i4
             no_improve_count = 0_i4
             if (sqrt((ex - reset_ref_ex)**2 + (ey - reset_ref_ey)**2) / c_ref < eq_reset_repeat_pos_rel) then
                reset_repeat_count = reset_repeat_count + 1_i4
             else
                reset_repeat_count = 1_i4
                reset_ref_ex = ex
                reset_ref_ey = ey
             end if
             write(stdout,'(a)') '[WARN] Broyden not improving residual; forcing EXACT FD Jacobian reset.'
             if (reset_repeat_count >= 3_i4) then
                eq_last_stagnated = .true.
                stagnated_now = .true.
                write(stdout,'(a)') '[WARN] Repeated exact-Jacobian resets at same point. Marking stagnation.'
             end if
          end if

         if (lambda_lm >= lambda_max .or. broyden_age >= 10_i4) then
            need_exact_jac = .true.
            broyden_age = 0_i4
         end if

         if (lambda_cap_hits >= 3_i4 .and. stagnation_count >= 3_i4) then
            eq_last_stagnated = .true.
            stagnated_now = .true.
            write(stdout,'(a,es12.4)') '[WARN] Lambda capped repeatedly without residual progress; lambda_max=', lambda_max
         end if

         if (stagnated_now) exit

         if (resn <= force_tol_abs .and. conv_try .and. prev_step_rel <= eq_step_tol_rel) then
            converged = .true.
            eq_j11_cache = j11; eq_j12_cache = j12
            eq_j21_cache = j21; eq_j22_cache = j22
            eq_force_scale_cache = force_scale
            eq_jac_cache_valid = .true.
            write(stdout,'(a)') ' ==============================================================================='
            write(stdout,'(3X,"LOAD Convergence in",I4," iterations")') niter
            write(stdout,'(3X,"Journal EXo:",F8.5,2X,"EYo:",F8.5,2X,"for Load WX:",ES12.4E3,2X,"WY:",ES12.4E3)') &
               ex / c_ref, ey / c_ref, op%load_x, op%load_y
            write(stdout,'(a)') ' ==============================================================================='
            exit
         end if
      end do

      if (.not. converged) then
         eq_jac_cache_valid = .false.
         ex_nd = ex / c_ref
         ey_nd = ey / c_ref

         ! Gate R1: structured failure diagnostic block
         force_norm = sqrt(rx*rx + ry*ry)
         call normalize_force_residuals(rx, ry, op, ctrl, dummy_rxn, dummy_ryn, dummy_scale)

         ! Heuristic root cause selection
         if (low_load_regime .and. force_norm <= 10.0_dp * force_tol) then
            likely_cause = 'low-load scaling'
            recovery_suggestion = 'raise force_abs_tol_N or enable load continuation'
         else if (low_ecc_regime) then
            likely_cause = 'low-eccentricity / ill-posed direction'
            recovery_suggestion = 'enable load continuation; reduce max_delta_eps'
         else if (lambda_cap_hits >= 3_i4) then
            likely_cause = 'ill-conditioned Jacobian (lambda saturated)'
            recovery_suggestion = 'raise lambda_max; review mesh; try centered guess'
         else if (broyden_disabled) then
            likely_cause = 'repeated Broyden resets at same point'
            recovery_suggestion = 'try load/rpm continuation or alternate quadrant'
         else if (eq_last_sign_inconsistency) then
            likely_cause = 'possible load sign convention mismatch'
            recovery_suggestion = 'manual verification of Load Y direction'
         else
            likely_cause = 'line-search failure / unknown'
            recovery_suggestion = 'try centered low-load guess; load continuation'
         end if

         write(stdout,'(a)') ' ==============================================================================='
         write(stdout,'(a)') ' [WARN] EQUILIBRIUM_STAGNATED / NOT CONVERGED'
         write(stdout,'(3X,"RPM                   = ",ES12.4E3)') op%speed_rpm
         write(stdout,'(3X,"Load WX/WY            = ",ES12.4E3,1X,ES12.4E3," N")') op%load_x, op%load_y
         write(stdout,'(3X,"Force FX/FY (-FXT/Y)  = ",ES12.4E3,1X,ES12.4E3," N")') -fx, -fy
         write(stdout,'(3X,"Residual errorX/errorY= ",ES12.4E3,1X,ES12.4E3," N")') rx, ry
         write(stdout,'(3X,"force_norm            = ",ES12.4E3," N")') force_norm
         write(stdout,'(3X,"force_tol             = ",ES12.4E3," N")') force_tol
         write(stdout,'(3X,"force_scale           = ",ES12.4E3," N")') dummy_scale
         write(stdout,'(3X,"EX/EY (nd)            = ",F9.5,1X,F9.5)') ex_nd, ey_nd
         write(stdout,'(3X,"eps                   = ",ES12.4E3)') sqrt(ex*ex + ey*ey)/c_ref
         write(stdout,'(3X,"phi (final)           = ",ES12.4E3)') phi_final_log
         write(stdout,'(3X,"lambda                = ",ES12.4E3)') lambda_lm
         write(stdout,'(3X,"step_norm (rel)       = ",ES12.4E3)') prev_step_rel
         write(stdout,'(3X,"Broyden resets/age    = ",I0,"/",I0)') broyden_resets_count, broyden_age
         write(stdout,'(3X,"Jacobian mode         = ",A)') trim(jacobian_mode_log)
         write(stdout,'(3X,"Low-load regime       = ",L1,"   Low-ecc regime = ",L1)') low_load_regime, low_ecc_regime
         write(stdout,'(3X,"Likely cause          = ",A)') trim(likely_cause)
         write(stdout,'(3X,"Suggested recovery    = ",A)') trim(recovery_suggestion)
         if (eq_last_sign_inconsistency) then
            write(stdout,'(a)') ' [WARN] Possible load/force sign convention issue.'
            write(stdout,'(a)') ' [WARN] Inverted-load retry is diagnostic only and will not be accepted automatically.'
         end if
         write(stdout,'(3X,"LOAD did not converge in",I4," iterations")') niter
         write(stdout,'(a)') ' ==============================================================================='
      end if

      geom%eccentricity_x = ex
      geom%eccentricity_y = ey

      ! Re-evaluate the state that will be exported. A thermal update may
      ! change the reaction at the same position, so an earlier pass cannot
      ! validate the refreshed field. Use distinct input and output states.
      eq_rx_loop = rx
      eq_ry_loop = ry
      state_base = state
      call evaluate_residual(ex, ey, geom, mesh, op, oil, solid, ctrl, state, &
                             fx_eq, fy_eq, rx, ry, conv_base, state_base, perf)
      state = state_base
      resn = norm2([rx, ry])
      if (converged .and. (.not. conv_base .or. resn > force_tol)) then
         write(stdout,'(a,es12.4,a,es12.4)') ' [WARN] EQ_FINAL_FORCE_REJECTED: residual_N=', resn, &
            ' force_tol_N=', force_tol
      end if
      converged = conv_base .and. resn <= force_tol
      if (.not. converged) eq_jac_cache_valid = .false.

      if (ctrl%eq_final_probe > 0) then
         block
            type(film_state_t) :: st_a, st_b
            type(performance_results_t) :: pf_a, pf_b
            type(solver_control_t) :: ctrl_p
            real(dp) :: fpx, fpy, rpx, rpy
            logical :: cp
            integer(i4) :: kp, lv
            write(stdout,'(a,2es14.6,a,es12.4,a,2es14.6)') ' [EQPROBE] position_m=', ex, ey, ' force_tol_N=', force_tol, &
               ' loop_last_residual_N(x,y)=', eq_rx_loop, eq_ry_loop
            call clone_state(state, st_a)
            pf_a = perf
            call probe_line(0_i4, 'accepted', fx_eq, fy_eq, rx, ry, conv_base, perf)
            do kp = 1, ctrl%eq_final_probe
               call evaluate_residual(ex, ey, geom, mesh, op, oil, solid, ctrl, st_a, fpx, fpy, rpx, rpy, cp, st_b, pf_b)
               call probe_line(kp, 'chained', fpx, fpy, rpx, rpy, cp, pf_b)
               call clone_state(st_b, st_a)
            end do
            do lv = 1, 2
               ctrl_p = ctrl
               ctrl_p%tol_outer_thd = ctrl%tol_outer_thd / 10.0_dp**lv
               ctrl_p%tol_energy    = ctrl%tol_energy / 10.0_dp**lv
               call evaluate_residual(ex, ey, geom, mesh, op, oil, solid, ctrl_p, state, fpx, fpy, rpx, rpy, cp, st_b, pf_b)
               call probe_line(lv, 'tighter', fpx, fpy, rpx, rpy, cp, pf_b)
            end do
         end block
      end if

   contains

      subroutine probe_line(k, tag, fxp, fyp, rxp, ryp, cpl, pf)
         integer(i4), intent(in) :: k
         character(len=*), intent(in) :: tag
         real(dp), intent(in) :: fxp, fyp, rxp, ryp
         logical, intent(in) :: cpl
         type(performance_results_t), intent(in) :: pf
         write(stdout,'(a,a,1x,i0,a,2es16.8,a,es12.4,a,l1,a,i0,a,3f12.6,a,es14.6)') ' [EQPROBE] ', tag, k, ' F_N=', fxp, fyp, &
            ' |R|_N=', sqrt(rxp*rxp + ryp*ryp), ' thd_conv=', cpl, ' outer_it=', pf%n_thermal_iters, &
            ' T_base/T_mean/T_in_eff_C=', pf%t_base - 273.15_dp, pf%tmean_film - 273.15_dp, pf%t_in_eff - 273.15_dp, &
            ' c_eff_m=', pf%clearance_eff
      end subroutine probe_line
   end subroutine find_static_equilibrium_core

end module mod_equilibrium
