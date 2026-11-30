program weg_jb
   use mod_kinds,       only : dp, i4, stdout
   use mod_constants,   only : twopi, tiny_real
   use mod_types,       only : bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, solver_control_t, &
                               film_state_t, performance_results_t, dynamic_coeffs_t
   use mod_namelist_io, only : read_case_namelist, read_case_stdin
   use mod_mesh,        only : initialize_mesh
   use mod_equilibrium, only : find_static_equilibrium, reset_equilibrium_jacobian_cache, did_equilibrium_stagnate, &
                               detected_load_sign_inconsistency
   use mod_solver,       only : reset_forced_supply_warning, mark_case_start, case_budget_exhausted, case_elapsed_s, &
                                solve_thd_equilibrium_loop
   use mod_dynamics,    only : compute_dynamic_coefficients_fd
    use mod_report,      only : init_report, append_report_row, finalize_report, write_thermal_diagnostics_csv
   use mod_vtk_out,     only : export_vtk
   use mod_journal_center_io, only : write_journal_center_locus_csv
    use mod_oil_props,   only : normalize_oil_grade, cache_walther_coefficients, set_piezoviscosity
    use mod_traceability, only : traceability_t, collect_traceability, &
                                 write_traceability_csv_header, write_traceability_csv_row, &
                                 traceability_csv_filename
    use mod_geometry,    only : sanitize_initial_eccentricity
   use mod_catalog,     only : normalize_catalog_code
   use mod_validation,  only : validation_reset, validation_fail, validation_finish, validate_geometry_si
   use mod_result_json, only : result_json_open, result_json_case, result_json_close
   implicit none

   type(bearing_geom_t)        :: geom
   type(mesh_t)                :: mesh
   type(operating_cond_t)      :: op
   type(oil_prop_t)            :: oil
   type(solid_thermal_t)       :: solid
   type(solver_control_t)      :: ctrl
   type(film_state_t)          :: state
   type(performance_results_t) :: perf
   type(dynamic_coeffs_t)      :: dyn
   character(len=256)          :: arg1, report_file, vtk_filename, locus_file, warm_start_file
   character(len=64)           :: normalized_catalog_code
   real(dp) :: fx, fy
   real(dp) :: fx_try, fy_try, best_fx, best_fy
   real(dp) :: case_load_y, case_ex_seed, case_ey_seed
   real(dp) :: best_ex, best_ey
   real(dp) :: best_residual, residual_try
   real(dp) :: force_tol_try
   real(dp) :: ws_speed, ws_load_x, ws_load_y
   real(dp) :: last_conv_ex, last_conv_ey
   real(dp) :: last_conv_rpm, last_conv_lx, last_conv_ly
   logical  :: conv, conv_try, best_conv, std_mode, read_from_stdin, warm_start_found
   logical  :: used_quadrant_retry, sign_issue_case, sign_retry_converged
   logical  :: have_last_converged_seed, same_base_quadrant
   integer(i4) :: niter, niter_try, best_niter, istat, icase, iquad, n_locus
   character(len=48) :: best_attempt_label
   real(dp) :: quad_ex(4), quad_ey(4)
   type(operating_cond_t)      :: op_best, op_try
   type(film_state_t)          :: state_seed, state_best
   type(performance_results_t) :: perf_seed, perf_best
    real(dp), allocatable       :: locus_ex(:), locus_ey(:)
    type(traceability_t), allocatable :: trace_data(:)

    arg1 = 'input/case_default.nml'
   call get_command_argument(1, arg1, status=istat)
   if (istat /= 0) arg1 = 'input/case_default.nml'
   std_mode = (trim(adjustl(arg1)) == '-std')
   read_from_stdin = std_mode
   warm_start_file = 'out/warm_start_eq.dat'
   have_last_converged_seed = .false.
   last_conv_ex = 0.0_dp
   last_conv_ey = 0.0_dp
   last_conv_rpm = 0.0_dp
   last_conv_lx = 0.0_dp
   last_conv_ly = 0.0_dp

   if (std_mode) then
      call read_case_stdin(geom, mesh, op, oil, solid, ctrl, report_file)
   else
      call read_case_namelist(trim(arg1), geom, mesh, op, oil, solid, ctrl, report_file)
   end if

   normalized_catalog_code = normalize_catalog_code(geom%catalog_code)

   ! P0.4: verificacao final, em SI, da geometria efetivamente usada pelo nucleo
   ! (apos catalogo e politica de folga), antes de malha e montagem.
   call validation_reset()
   call validate_geometry_si(geom%diameter, geom%length, geom%clearance_cold_rad, &
                             geom%eccentricity_x, geom%eccentricity_y, 'resolved geometry')
   call validation_finish()

   call initialize_mesh(geom, mesh)

   ! Pre-compute Walther viscosity coefficients once for the oil grade
   call cache_walther_coefficients(normalize_oil_grade(oil%name), oil%nu40_cst, oil%nu100_cst)
   call set_piezoviscosity(ctrl%include_piezoviscosity)

   call ensure_output_directory('out')

   ws_speed  = op%speed_rpm
   ws_load_x = op%load_x
   ws_load_y = op%load_y
   if (op%n_cases >= 1) then
      if (abs(op%speed_rpm_vec(1)) > tiny_real) ws_speed = op%speed_rpm_vec(1)
      if (op%n_cases > 1 .or. abs(op%load_x_vec(1)) > tiny_real) ws_load_x = op%load_x_vec(1)
      if (op%n_cases > 1 .or. abs(op%load_y_vec(1)) > tiny_real) ws_load_y = op%load_y_vec(1)
   end if

   warm_start_found = .false.
   if (ctrl%use_persistent_warm_start) then
      call load_persistent_warm_start(trim(warm_start_file), ws_speed, ws_load_x, ws_load_y, &
                                      geom%eccentricity_x, geom%eccentricity_y, warm_start_found)
   end if
   if (warm_start_found) then
      write(stdout,'(a,1x,a,2(a,es12.4,1x))') 'Persistent warm start loaded from', trim(warm_start_file), &
           'ex=', geom%eccentricity_x, 'ey=', geom%eccentricity_y
      have_last_converged_seed = .true.
      last_conv_ex = geom%eccentricity_x
      last_conv_ey = geom%eccentricity_y
      last_conv_rpm = ws_speed
      last_conv_lx = ws_load_x
      last_conv_ly = ws_load_y
   end if

     ! Gate catalog: auto-activate heat exchange area for all RENK families
     ! with a known catalog area (9/9S/11/14/18/22/28).
     if (.not. solid%use_catalog_heat_area) then
        if (index(normalized_catalog_code, '_9S-') > 0 .or. &
            index(normalized_catalog_code, '_11-') > 0 .or. &
            index(normalized_catalog_code, '_14-') > 0 .or. &
            index(normalized_catalog_code, '_18-') > 0 .or. &
            index(normalized_catalog_code, '_22-') > 0 .or. &
            index(normalized_catalog_code, '_28-') > 0) then
           solid%use_catalog_heat_area = .true.
        end if
        ! Must check _9- last so it does not match _9S- tokens
        if (.not. solid%use_catalog_heat_area) then
           if (index(normalized_catalog_code, '_9-') > 0) then
              solid%use_catalog_heat_area = .true.
           end if
        end if
     end if

     ! Gate catalog: compute heat_area_factor BEFORE init_report
     ! so the report header captures the correct factor.
     if (solid%use_catalog_heat_area) then
       block
          real(dp) :: journal_area_m2
          journal_area_m2 = acos(-1.0_dp) * geom%diameter * geom%length
          if (geom%heat_exchange_area_m2 > 0.0_dp) then
             solid%heat_area_factor = geom%heat_exchange_area_m2 / max(journal_area_m2, tiny_real)
          else
             solid%heat_area_factor = 1.0_dp
          end if
       end block
    else
       solid%heat_area_factor = 1.0_dp
    end if

    if (.not. std_mode .and. solid%use_catalog_heat_area) then
       write(stdout,'(a,f8.4,a,f8.4,a,f8.2,a)') &
          '[INFO] Catalog heat area: A_journal=', acos(-1.0_dp)*geom%diameter*geom%length, &
          ' m2  A_catalog=', geom%heat_exchange_area_m2, &
          ' m2  factor=', solid%heat_area_factor
    end if

    call init_report(trim(report_file), geom, op, oil, ctrl, std_mode, solid=solid)

    if (ctrl%write_result_json) call result_json_open(trim(report_file)//'.result.json', geom, mesh, ctrl)

    allocate(locus_ex(op%n_cases), locus_ey(op%n_cases))
   locus_ex = 0.0_dp
   locus_ey = 0.0_dp
   n_locus  = 0

   allocate(trace_data(op%n_cases))

   do icase = 1, op%n_cases
      op%speed_rpm = op%speed_rpm_vec(icase)
      op%omega = op%speed_rpm * twopi / 60.0_dp
      op%load_x = op%load_x_vec(icase)
      op%load_y = op%load_y_vec(icase)
      op%ecc_dot_x = 0.0_dp
      op%ecc_dot_y = 0.0_dp

      ! ================================================================
      ! AUDIT FIX (Achado 6): Reset radial clearance to the cold
      ! (catalogue) value at the start of every sweep case.
      ! This prevents any residual thermal expansion from a previous
      ! case from leaking into the current one.
      ! ================================================================
      geom%clearance_rad = geom%clearance_cold_rad
      call reset_forced_supply_warning()

      if (.not. std_mode) then
         write(stdout,'(/,a,i0,a,f10.2,a,2(1x,es12.4))') 'Running case ', icase, ': RPM=', op%speed_rpm, '  Loads=', op%load_x, op%load_y
         write(stdout,'(a,a)') 'Thermal model = ', trim(ctrl%thermal_model)
         if (trim(ctrl%thermal_model) == 'isothermal') then
            if (ctrl%isothermal_temp > 0.0_dp) then
               write(stdout,'(a,f10.3,a)') 'Isothermal film temperature = ', ctrl%isothermal_temp - 273.15_dp, ' C'
            else
               write(stdout,'(a,f10.3,a)') 'Isothermal film temperature = ', op%t_inlet - 273.15_dp, ' C'
            end if
         end if
      end if

      if (have_last_converged_seed .and. .not. ctrl%prescribed_position) then
         if (same_load_family(op%load_x, op%load_y, last_conv_lx, last_conv_ly)) then
            geom%eccentricity_x = last_conv_ex
            geom%eccentricity_y = last_conv_ey
            write(stdout,'(a,2(es12.4,1x))') '[INFO] Using previous converged equilibrium as warm start ex/ey=', &
               geom%eccentricity_x, geom%eccentricity_y
         end if
      end if

      ! Gate: sanitize initial eccentricity seed before equilibrium
      ! (R8: em posicao prescrita a posicao e o DADO do diagnostico e nao e sanitizada - o sanitizador limita a
      !  semente a eps 0,80; exige-se so 0 <= eps < 0,999 e folga valida.)
      if (ctrl%prescribed_position) then
         if (.not. (geom%clearance_rad > tiny_real) .or. &
             .not. (sqrt(geom%eccentricity_x**2 + geom%eccentricity_y**2) < 0.999_dp * geom%clearance_rad)) then
            call validation_reset()
            call validation_fail('GEOMETRY_CLEARANCE', 'prescribed_position requires 0 <= eps < 0.999 and a valid clearance.')
            call validation_finish()
         end if
      else
      block
         logical :: seed_clamped
         real(dp) :: eps_b, eps_a, hmin_b, hmin_a
         integer :: seed_ierr
         call sanitize_initial_eccentricity(geom, eps_seed_max=0.80_dp, &
                                            eps_before=eps_b, eps_after=eps_a, &
                                            hmin_before=hmin_b, hmin_after=hmin_a, &
                                            was_clamped=seed_clamped, ierr=seed_ierr)
         if (seed_ierr /= 0) then
            call validation_reset()
            call validation_fail('GEOMETRY_CLEARANCE', 'invalid radial clearance or eccentricity seed at case start.')
            call validation_finish()
         end if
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
      end block
      end if

      state_seed = state
      perf_seed = perf
      case_load_y = op%load_y
      case_ex_seed = geom%eccentricity_x
      case_ey_seed = geom%eccentricity_y
      sign_issue_case = .false.
      used_quadrant_retry = .false.
      sign_retry_converged = .false.
      best_attempt_label = 'base'

      call reset_equilibrium_jacobian_cache()
      call mark_case_start()
      if (ctrl%prescribed_position) then
         ! R8 / P0.5: diagnostico em posicao prescrita.  conv = convergencia do solver de filme (e do laco THD);
         ! a forca do filme NAO equilibra a carga.  Recuperacoes de equilibrio sao desativadas (conv ou nao).
         call solve_thd_equilibrium_loop(geom, mesh, op, oil, solid, ctrl, state, perf, fx, fy, conv)
         niter = 0_i4
         write(stdout,'(a,2es14.6,a,2es14.6,a,l1)') '[R8] prescribed position ex/ey [m]=', geom%eccentricity_x, &
            geom%eccentricity_y, ' film force [N]=', fx, fy, ' converged=', conv
      else
         call find_static_equilibrium(geom, mesh, op, oil, solid, ctrl, state, perf, fx, fy, conv, niter)
      end if
      if (detected_load_sign_inconsistency()) sign_issue_case = .true.

      best_conv = conv
      best_niter = niter
      best_fx = fx
      best_fy = fy
      best_ex = geom%eccentricity_x
      best_ey = geom%eccentricity_y
      best_residual = sqrt((fx - op%load_x)**2 + (fy - op%load_y)**2)
      state_best = state
      perf_best = perf
      op_best = op

      if (.not. conv .and. ctrl%auto_convergence_recovery .and. did_equilibrium_stagnate() .and. .not. case_budget_exhausted(ctrl) &
          .and. .not. ctrl%prescribed_position) then
         write(stdout,'(a,es12.4,a,es12.4,a)') '[WARN] Equilibrium stagnated with WY=', op%load_y, ' N and FYT=', -fy, ' N.'

         if (ctrl%auto_retry_load_sign .and. abs(case_load_y) > tiny_real) then
            write(stdout,'(a)') '[WARN] Trying opposite Y load sign for diagnostic recovery.'
            op_try = op
            op_try%load_y = -case_load_y
            geom%eccentricity_x = case_ex_seed
            geom%eccentricity_y = case_ey_seed
            state = state_seed
            perf = perf_seed
            call reset_equilibrium_jacobian_cache()
            call find_static_equilibrium(geom, mesh, op_try, oil, solid, ctrl, state, perf, fx_try, fy_try, conv_try, niter_try)
            if (detected_load_sign_inconsistency()) sign_issue_case = .true.
            sign_retry_converged = conv_try

            ! Restore original-sign baseline before any accepted retries.
            op = op_best
            geom%eccentricity_x = best_ex
            geom%eccentricity_y = best_ey
            state = state_best
            perf = perf_best
         end if

         if (.not. best_conv .and. have_last_converged_seed) then
            if (same_load_family(op%load_x, op%load_y, last_conv_lx, last_conv_ly)) then
               write(stdout,'(a,2(es12.4,1x))') '[INFO] Trying previous converged warm-start seed ex/ey=', &
                  last_conv_ex, last_conv_ey
               op_try = op
               geom%eccentricity_x = last_conv_ex
               geom%eccentricity_y = last_conv_ey
               state = state_seed
               perf = perf_seed
               call reset_equilibrium_jacobian_cache()
               call find_static_equilibrium(geom, mesh, op_try, oil, solid, ctrl, state, perf, fx_try, fy_try, conv_try, niter_try)
               if (detected_load_sign_inconsistency()) sign_issue_case = .true.
               residual_try = sqrt((fx_try - op_try%load_x)**2 + (fy_try - op_try%load_y)**2)

               if ((conv_try .and. .not. best_conv) .or. ((conv_try .eqv. best_conv) .and. residual_try < best_residual)) then
                  best_conv = conv_try
                  best_niter = niter_try
                  best_fx = fx_try
                  best_fy = fy_try
                  best_ex = geom%eccentricity_x
                  best_ey = geom%eccentricity_y
                  best_residual = residual_try
                  state_best = state
                  perf_best = perf
                  op_best = op_try
                  best_attempt_label = 'previous_converged_seed'
               end if
            end if
         end if

         if (.not. best_conv .and. ctrl%auto_retry_initial_quadrants) then
            write(stdout,'(a)') '[WARN] Trying alternate initial eccentricity quadrant.'
            call build_physical_quadrant_order(op%load_x, op%load_y, case_ex_seed, case_ey_seed, &
                                               geom%clearance_cold_rad, quad_ex, quad_ey)

            do iquad = 1, 4
               if (case_budget_exhausted(ctrl)) exit
               same_base_quadrant = same_quadrant(quad_ex(iquad), quad_ey(iquad), case_ex_seed, case_ey_seed)
               if (same_base_quadrant) then
                  write(stdout,'(a,i0,a,2(es12.4,1x))') '[INFO] Skipping already-tested base quadrant ', iquad, &
                     ' ex/ey=', quad_ex(iquad), quad_ey(iquad)
                  cycle
               end if

               write(stdout,'(a,i0,a,2(es12.4,1x))') '[INFO] Trying physical quadrant candidate ', iquad, &
                  ' ex/ey=', quad_ex(iquad), quad_ey(iquad)
               op_try = op
               geom%eccentricity_x = quad_ex(iquad)
               geom%eccentricity_y = quad_ey(iquad)
               state = state_seed
               perf = perf_seed
               call reset_equilibrium_jacobian_cache()
               call find_static_equilibrium(geom, mesh, op_try, oil, solid, ctrl, state, perf, fx_try, fy_try, conv_try, niter_try)
               if (detected_load_sign_inconsistency()) sign_issue_case = .true.
               residual_try = sqrt((fx_try - op_try%load_x)**2 + (fy_try - op_try%load_y)**2)
               force_tol_try = max(ctrl%force_abs_tol_N, &
                                   ctrl%force_rel_tol * max(abs(op_try%load_x), abs(op_try%load_y)))

               if ((conv_try .and. .not. best_conv) .or. ((conv_try .eqv. best_conv) .and. residual_try < best_residual)) then
                  best_conv = conv_try
                  best_niter = niter_try
                  best_fx = fx_try
                  best_fy = fy_try
                  best_ex = geom%eccentricity_x
                  best_ey = geom%eccentricity_y
                  best_residual = residual_try
                  state_best = state
                  perf_best = perf
                  op_best = op_try
                  used_quadrant_retry = .true.
                  write(best_attempt_label,'("quadrant_retry_",i0)') iquad
               end if

               if (conv_try .and. residual_try <= force_tol_try) exit
            end do
         end if

         ! Gate R1: load continuation retry.
         ! Solve 0.25W -> 0.50W -> ... -> 1.00W using the previous converged
         ! sub-solution as warm start. Diagnostic + recovery; never used unless
         ! the primary and quadrant attempts both failed.
         if (.not. best_conv .and. ctrl%use_load_continuation .and. ctrl%n_load_steps >= 1_i4 .and. &
             .not. case_budget_exhausted(ctrl)) then
            call run_load_continuation(geom, mesh, op, oil, solid, ctrl, state, perf, &
                                       state_seed, perf_seed, case_ex_seed, case_ey_seed, &
                                       best_conv, best_niter, best_fx, best_fy, &
                                       best_ex, best_ey, best_residual, state_best, perf_best, op_best, &
                                       best_attempt_label)
         end if
      end if

      conv = best_conv
      niter = best_niter
      perf_best%case_budget_exhausted = case_budget_exhausted(ctrl)
      perf_best%case_wall_s = case_elapsed_s()
      fx = best_fx
      fy = best_fy
      geom%eccentricity_x = best_ex
      geom%eccentricity_y = best_ey
      state = state_best
      perf = perf_best
      op%load_x = op_best%load_x
      op%load_y = op_best%load_y

      if (.not. conv .and. sign_retry_converged) then
         write(stdout,'(a)') 'Possivel inconsistencia de convencao de sinal da carga Y.'
         write(stdout,'(a)') 'O caso original nao convergiu, mas o caso com Load Y invertido convergiu.'
         write(stdout,'(a)') 'Verifique a direcao da carga antes de aceitar o resultado.'
      end if
      if (used_quadrant_retry .and. conv) then
         write(stdout,'(a,1x,a)') '[WARN] Convergence recovered with alternate initial quadrant:', trim(best_attempt_label)
      end if
      if (.not. conv .and. sign_issue_case) then
         write(stdout,'(a)') '[WARN] Persistent Y-load sign inconsistency detected across recovery attempts.'
      end if

      if (conv) then
         n_locus = n_locus + 1
         locus_ex(n_locus) = geom%eccentricity_x
         locus_ey(n_locus) = geom%eccentricity_y
         have_last_converged_seed = .true.
         last_conv_ex = geom%eccentricity_x
         last_conv_ey = geom%eccentricity_y
         last_conv_rpm = op%speed_rpm
         last_conv_lx = op%load_x
         last_conv_ly = op%load_y
         if (ctrl%use_persistent_warm_start) then
            call save_persistent_warm_start(trim(warm_start_file), op%speed_rpm, op%load_x, op%load_y, &
                                            geom%eccentricity_x, geom%eccentricity_y)
         end if
      end if

      ! Reinicializacao integral (inclui flags de validade): sem equilibrio
      ! convergido os coeficientes permanecem NAO AVALIADOS, nunca "zero valido".
      dyn = dynamic_coeffs_t()
      dyn%message = 'not evaluated: static equilibrium did not converge'

      ! ================================================================
      ! AUDIT FIX (Achado 7 / bug real): Propagate the converged
      ! effective clearance from the THD equilibrium into geom BEFORE
      ! computing dynamic coefficients.
      !
      ! The THD loop converges a thermally expanded clearance internally
      ! (stored in perf%clearance_eff). The dynamic perturbations must
      ! use this effective clearance so that the film thickness h(theta)
      ! is linearised around the correct equilibrium geometry.
      !
      ! Without this, the 16 perturbation solves would use the cold
      ! clearance, producing incorrect derivative values.
      ! ================================================================
      if (conv .and. ctrl%include_thermal_expansion &
          .and. perf%clearance_eff > tiny_real) then
         geom%clearance_rad = perf%clearance_eff
      end if

      if (conv) then
         call compute_dynamic_coefficients_fd(geom, mesh, op, oil, solid, ctrl, state, dyn)
      else if (.not. std_mode) then
         write(stdout,'(a)') 'Dynamic coefficients skipped because static equilibrium did not converge.'
      end if

      if (conv .and. .not. read_from_stdin) then
         write(vtk_filename, '("out/hydroWEG_case_",I3.3,".vtk")') icase
         call export_vtk(trim(vtk_filename), geom, mesh, state)
      end if

      call append_report_row(trim(report_file), geom, mesh, op, oil, solid, ctrl, state, perf, dyn, fx, fy, std_mode)

      ! Traceability audit: collect non-invasive diagnostic data after each case
      block
         character(len=16) :: cid
         write(cid, '(i0)') icase
         call collect_traceability(trace_data(icase), geom, mesh, op, oil, solid, ctrl, state, perf, dyn, &
                                   fx, fy, conv, niter, trim(cid))
         if (ctrl%write_result_json) call result_json_case(icase, geom, op, perf, dyn, trace_data(icase), fx, fy, conv, niter)
      end block

      if (.not. std_mode) then
         write(stdout,'(a,l1,2x,a,i0,2x,a,2(es12.4,1x))') 'Converged=', conv, 'Newton iters=', niter, 'Eq. pos=', geom%eccentricity_x, geom%eccentricity_y
      end if
   end do

   if (.not. read_from_stdin .and. n_locus > 0) then
      locus_file = 'out/journal_center_locus.csv'
      call write_journal_center_locus_csv(trim(locus_file), locus_ex(1:n_locus), locus_ey(1:n_locus), geom%clearance_rad)
      if (.not. std_mode) then
         write(stdout,'(a,1x,a)') 'Journal center locus written to:', trim(locus_file)
      end if
   end if

   if (allocated(locus_ex)) deallocate(locus_ex)
   if (allocated(locus_ey)) deallocate(locus_ey)

    ! Write thermal diagnostics CSV
    call write_thermal_diagnostics_csv('out/thermal_diagnostics.csv')

    if (ctrl%write_result_json) call result_json_close()

    call finalize_report(trim(report_file), std_mode)
    if (.not. std_mode) then
       write(stdout,'(/,a,1x,a)') 'Sweep report written to:', trim(report_file)
    end if

    ! Write traceability audit CSV
    block
       integer(i4) :: iu_csv, itrc
       iu_csv = 22
       open(unit=iu_csv, file=trim(traceability_csv_filename()), action='write', status='replace')
       call write_traceability_csv_header(iu_csv)
       do itrc = 1, min(op%n_cases, size(trace_data))
          call write_traceability_csv_row(iu_csv, trace_data(itrc))
       end do
       close(iu_csv)
       if (.not. std_mode) then
          write(stdout,'(a,1x,a)') 'Traceability audit written to:', trim(traceability_csv_filename())
       end if
    end block

contains

   subroutine ensure_output_directory(dirname)
      !! Criacao portavel do diretorio de saida. O comando original
      !! ('mkdir -p out') cria, no cmd.exe do Windows, um diretorio chamado
      !! "-p" alem de "out".
      character(len=*), intent(in) :: dirname
      logical :: exists
      integer :: iu_probe, ios_probe, estat
      character(len=32) :: os_name

      open(newunit=iu_probe, file=trim(dirname)//'/.hb_probe', status='replace', action='write', iostat=ios_probe)
      exists = (ios_probe == 0)
      if (exists) then
         close(iu_probe, status='delete')
         return
      end if
      os_name = ''
      call get_environment_variable('OS', os_name)
      if (index(os_name, 'Windows') > 0) then
         call execute_command_line('mkdir "'//trim(dirname)//'"', wait=.true., exitstat=estat)
      else
         call execute_command_line('mkdir -p "'//trim(dirname)//'"', wait=.true., exitstat=estat)
      end if
   end subroutine ensure_output_directory

   subroutine build_physical_quadrant_order(load_x, load_y, ex_seed, ey_seed, clearance, quad_ex, quad_ey)
      real(dp), intent(in)  :: load_x, load_y, ex_seed, ey_seed, clearance
      real(dp), intent(out) :: quad_ex(4), quad_ey(4)

      real(dp) :: abs_ex_seed, abs_ey_seed, sy

      abs_ex_seed = max(abs(ex_seed), 0.10_dp*clearance)
      abs_ey_seed = max(abs(ey_seed), 0.10_dp*clearance)

      if (abs(load_y) > tiny_real) then
         sy = sign(1.0_dp, load_y)
      else
         sy = sign(1.0_dp, ey_seed + 1.0e-12_dp)
      end if

      write(stdout,'(a)') '[INFO] Building physical quadrant retry order from load sign.'
      write(stdout,'(a,i0,a,2(es12.4,1x))') '[INFO] Preferred EY sign from WY = ', nint(sy), ' (WX/WY)=', load_x, load_y

      quad_ex = (/ -abs_ex_seed, abs_ex_seed, -abs_ex_seed, abs_ex_seed /)
      quad_ey = (/ sy*abs_ey_seed, sy*abs_ey_seed, -sy*abs_ey_seed, -sy*abs_ey_seed /)

      ! Gate: clamp quadrant candidates to eps_seed_max = 0.80
      block
         real(dp) :: e_quad, e_lim, tiny_eps
         integer(i4) :: iq
         tiny_eps = epsilon(1.0_dp)
         e_lim = 0.80_dp * clearance
         do iq = 1, 4
            e_quad = sqrt(quad_ex(iq)**2 + quad_ey(iq)**2)
            if (e_quad > e_lim .and. e_quad > tiny_eps) then
               quad_ex(iq) = quad_ex(iq) * (e_lim / e_quad)
               quad_ey(iq) = quad_ey(iq) * (e_lim / e_quad)
            end if
         end do
      end block
   end subroutine build_physical_quadrant_order

   logical function same_sign_or_zero(a, b)
      real(dp), intent(in) :: a, b

      same_sign_or_zero = .false.
      if (abs(a) <= tiny_real .or. abs(b) <= tiny_real) return
      same_sign_or_zero = (a*b > 0.0_dp)
   end function same_sign_or_zero

   logical function same_quadrant(ex1, ey1, ex2, ey2)
      real(dp), intent(in) :: ex1, ey1, ex2, ey2

      same_quadrant = same_sign_or_zero(ex1, ex2) .and. same_sign_or_zero(ey1, ey2)
   end function same_quadrant

   logical function same_load_family(load_x, load_y, ref_load_x, ref_load_y)
      real(dp), intent(in) :: load_x, load_y, ref_load_x, ref_load_y

      real(dp) :: scale_x, scale_y, rel_x, rel_y
      logical  :: same_y_sign

      scale_y = max(max(abs(load_y), abs(ref_load_y)), 1.0_dp)
      rel_y = abs(abs(load_y) - abs(ref_load_y)) / scale_y
      if (abs(load_y) <= tiny_real .and. abs(ref_load_y) <= tiny_real) then
         same_y_sign = .true.
      else
         same_y_sign = same_sign_or_zero(load_y, ref_load_y)
      end if

      scale_x = max(max(abs(load_x), abs(ref_load_x)), 1.0_dp)
      rel_x = abs(load_x - ref_load_x) / scale_x

      same_load_family = same_y_sign .and. (rel_y <= 0.35_dp) .and. (rel_x <= 0.50_dp)
   end function same_load_family

   subroutine load_persistent_warm_start(filename, speed_rpm, load_x, load_y, ex, ey, found)
      character(len=*), intent(in) :: filename
      real(dp),         intent(in) :: speed_rpm, load_x, load_y
      real(dp),         intent(inout) :: ex, ey
      logical,          intent(out) :: found

      integer(i4) :: unit, ios
      real(dp) :: spd_i, lx_i, ly_i, ex_i, ey_i
      real(dp), parameter :: tol_speed = 1.0e-9_dp
      real(dp), parameter :: tol_load  = 1.0e-6_dp

      found = .false.

      open(newunit=unit, file=trim(filename), status='old', action='read', iostat=ios)
      if (ios /= 0) return

      do
         read(unit, *, iostat=ios) spd_i, lx_i, ly_i, ex_i, ey_i
         if (ios /= 0) exit
         if (abs(spd_i - speed_rpm) <= tol_speed .and. abs(lx_i - load_x) <= tol_load .and. abs(ly_i - load_y) <= tol_load) then
            ex = ex_i
            ey = ey_i
            found = .true.
            exit
         end if
      end do

      close(unit)
   end subroutine load_persistent_warm_start

   subroutine save_persistent_warm_start(filename, speed_rpm, load_x, load_y, ex, ey)
      character(len=*), intent(in) :: filename
      real(dp),         intent(in) :: speed_rpm, load_x, load_y, ex, ey

      integer(i4) :: unit, ios, nrec, i, match_idx
      real(dp), allocatable :: spd(:), lx(:), ly(:), exv(:), eyv(:)
      real(dp) :: spd_i, lx_i, ly_i, ex_i, ey_i
      real(dp), parameter :: tol_speed = 1.0e-9_dp
      real(dp), parameter :: tol_load  = 1.0e-6_dp

      nrec = 0
      match_idx = 0
      allocate(spd(0), lx(0), ly(0), exv(0), eyv(0))

      open(newunit=unit, file=trim(filename), status='old', action='read', iostat=ios)
      if (ios == 0) then
         do
            read(unit, *, iostat=ios) spd_i, lx_i, ly_i, ex_i, ey_i
            if (ios /= 0) exit
            call append_record(spd, lx, ly, exv, eyv, nrec, spd_i, lx_i, ly_i, ex_i, ey_i)
         end do
         close(unit)
      end if

      do i = 1, nrec
         if (abs(spd(i) - speed_rpm) <= tol_speed .and. abs(lx(i) - load_x) <= tol_load .and. abs(ly(i) - load_y) <= tol_load) then
            match_idx = i
            exit
         end if
      end do

      if (match_idx > 0) then
         exv(match_idx) = ex
         eyv(match_idx) = ey
      else
         call append_record(spd, lx, ly, exv, eyv, nrec, speed_rpm, load_x, load_y, ex, ey)
      end if

      open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
      if (ios == 0) then
         do i = 1, nrec
            write(unit,'(5(es24.16,1x))') spd(i), lx(i), ly(i), exv(i), eyv(i)
         end do
         close(unit)
      end if

      if (allocated(spd)) deallocate(spd)
      if (allocated(lx))  deallocate(lx)
      if (allocated(ly))  deallocate(ly)
      if (allocated(exv)) deallocate(exv)
      if (allocated(eyv)) deallocate(eyv)
   end subroutine save_persistent_warm_start

   subroutine append_record(spd, lx, ly, exv, eyv, nrec, spd_i, lx_i, ly_i, ex_i, ey_i)
      real(dp), allocatable, intent(inout) :: spd(:), lx(:), ly(:), exv(:), eyv(:)
      integer(i4),           intent(inout) :: nrec
      real(dp),              intent(in)    :: spd_i, lx_i, ly_i, ex_i, ey_i

      call grow_vector(spd, nrec + 1)
      call grow_vector(lx,  nrec + 1)
      call grow_vector(ly,  nrec + 1)
      call grow_vector(exv, nrec + 1)
      call grow_vector(eyv, nrec + 1)

      nrec = nrec + 1
      spd(nrec) = spd_i
      lx(nrec)  = lx_i
      ly(nrec)  = ly_i
      exv(nrec) = ex_i
      eyv(nrec) = ey_i
   end subroutine append_record

   subroutine grow_vector(vec, new_size)
      real(dp), allocatable, intent(inout) :: vec(:)
      integer(i4),           intent(in)    :: new_size

      real(dp), allocatable :: tmp(:)
      integer(i4) :: old_size

      old_size = size(vec)
      if (new_size <= old_size) return

      allocate(tmp(new_size))
      if (old_size > 0) tmp(1:old_size) = vec
      if (new_size > old_size) tmp(old_size+1:new_size) = 0.0_dp
      call move_alloc(tmp, vec)
   end subroutine grow_vector

   subroutine run_load_continuation(geom, mesh, op, oil, solid, ctrl, state, perf, &
                                    state_seed_in, perf_seed_in, ex_seed_in, ey_seed_in, &
                                    best_conv, best_niter, best_fx, best_fy, &
                                    best_ex, best_ey, best_residual, state_best, perf_best, op_best, &
                                    best_attempt_label)
      type(bearing_geom_t),        intent(inout) :: geom
      type(mesh_t),                intent(inout) :: mesh
      type(operating_cond_t),      intent(inout) :: op
      type(oil_prop_t),            intent(in)    :: oil
      type(solid_thermal_t),       intent(in)    :: solid
      type(solver_control_t),      intent(in)    :: ctrl
      type(film_state_t),          intent(inout) :: state
      type(performance_results_t), intent(inout) :: perf
      type(film_state_t),          intent(in)    :: state_seed_in
      type(performance_results_t), intent(in)    :: perf_seed_in
      real(dp),                    intent(in)    :: ex_seed_in, ey_seed_in
      logical,                     intent(inout) :: best_conv
      integer(i4),                 intent(inout) :: best_niter
      real(dp),                    intent(inout) :: best_fx, best_fy
      real(dp),                    intent(inout) :: best_ex, best_ey, best_residual
      type(film_state_t),          intent(inout) :: state_best
      type(performance_results_t), intent(inout) :: perf_best
      type(operating_cond_t),      intent(inout) :: op_best
      character(len=*),            intent(inout) :: best_attempt_label

      type(operating_cond_t)      :: op_lc
      real(dp)                    :: lc_fx, lc_fy, lc_residual, frac, target_lx, target_ly
      logical                     :: lc_conv
      integer(i4)                 :: ilc, n_steps, lc_niter

      n_steps = max(1_i4, ctrl%n_load_steps)
      target_lx = op%load_x
      target_ly = op%load_y

      write(stdout,'(/,a)') '[INFO] Gate R1: starting load continuation retry.'
      write(stdout,'(a,i0,a,2(es12.4,1x))') '   n_load_steps=', n_steps, &
         '   target load WX/WY =', target_lx, target_ly

      ! Centred guess for the lightest sub-load.
      geom%eccentricity_x = 0.05_dp * geom%clearance_cold_rad * sign(1.0_dp, ex_seed_in + 1.0e-12_dp)
      geom%eccentricity_y = 0.05_dp * geom%clearance_cold_rad * sign(1.0_dp, ey_seed_in + 1.0e-12_dp)
      state = state_seed_in
      perf  = perf_seed_in
      call reset_equilibrium_jacobian_cache()

      do ilc = 1, n_steps
         frac = real(ilc, dp) / real(n_steps, dp)
         op_lc = op
         op_lc%load_x = frac * target_lx
         op_lc%load_y = frac * target_ly

         write(stdout,'(a,i0,a,i0,a,f6.3,a,2(es12.4,1x))') &
            '   [LC] step ', ilc, '/', n_steps, ' load_factor=', frac, &
            ' sub WX/WY=', op_lc%load_x, op_lc%load_y

         call find_static_equilibrium(geom, mesh, op_lc, oil, solid, ctrl, &
                                      state, perf, lc_fx, lc_fy, lc_conv, lc_niter)
         if (.not. lc_conv) then
            write(stdout,'(a,i0,a)') '   [LC] step ', ilc, ' failed; aborting continuation.'
            exit
         end if
      end do

      lc_residual = sqrt((lc_fx - target_lx)**2 + (lc_fy - target_ly)**2)

      if (lc_conv .and. abs(frac - 1.0_dp) < 1.0e-9_dp) then
         if ((lc_conv .and. .not. best_conv) .or. &
             ((lc_conv .eqv. best_conv) .and. lc_residual < best_residual)) then
            best_conv      = lc_conv
            best_niter     = lc_niter
            best_fx        = lc_fx
            best_fy        = lc_fy
            best_ex        = geom%eccentricity_x
            best_ey        = geom%eccentricity_y
            best_residual  = lc_residual
            state_best     = state
            perf_best      = perf
            op_best        = op_lc
            best_attempt_label = 'load_continuation'
            write(stdout,'(a)') '[INFO] Load continuation succeeded.'
         end if
      else
         write(stdout,'(a)') '[INFO] Load continuation did not complete.'
      end if
   end subroutine run_load_continuation

end program weg_jb
