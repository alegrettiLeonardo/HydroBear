program qualification_fixed_state
   use mod_kinds, only: dp
   use mod_types, only: bearing_geom_t, mesh_t, operating_cond_t, oil_prop_t, solid_thermal_t, &
                        solver_control_t, film_state_t, performance_results_t, dynamic_coeffs_t
   use mod_namelist_io, only: read_case_namelist
   use mod_mesh, only: initialize_mesh
   use mod_oil_props, only: cache_walther_coefficients, normalize_oil_grade, set_piezoviscosity
   use mod_solver, only: solve_thd_equilibrium_loop
   use mod_dynamics, only: compute_dynamic_coefficients_fd
   implicit none
   type(bearing_geom_t) :: geom
   type(mesh_t) :: mesh
   type(operating_cond_t) :: op
   type(oil_prop_t) :: oil
   type(solid_thermal_t) :: solid
   type(solver_control_t) :: ctrl
   type(film_state_t) :: state
   type(performance_results_t) :: perf
   type(dynamic_coeffs_t) :: dyn
   character(len=1024) :: input, report_file
   real(dp) :: fx, fy, theta, pmax, beta, eo(2), force(2), load(2)
   logical :: converged
   integer :: i, passes
   character(len=16) :: count_arg
   call get_command_argument(1,input)
   call get_command_argument(2,count_arg)
   read(count_arg,*) passes
   call read_case_namelist(trim(input), geom, mesh, op, oil, solid, ctrl, report_file)
   if (solid%use_catalog_heat_area .and. geom%heat_exchange_area_m2 > 0.0_dp) then
      solid%heat_area_factor = geom%heat_exchange_area_m2 / (acos(-1.0_dp)*geom%diameter*geom%length)
   end if
   call initialize_mesh(geom, mesh)
   call cache_walther_coefficients(normalize_oil_grade(oil%name))
   call set_piezoviscosity(ctrl%include_piezoviscosity)
   op%speed_rpm = op%speed_rpm_vec(1)
   op%load_x = op%load_x_vec(1)
   op%load_y = op%load_y_vec(1)
   op%omega = acos(-1.0_dp)*op%speed_rpm/30.0_dp
   eo = [geom%eccentricity_x,geom%eccentricity_y]
   eo = eo / norm2(eo)
   load = [op%load_x,op%load_y]
   do i=1,passes
      call solve_thd_equilibrium_loop(geom,mesh,op,oil,solid,ctrl,state,perf,fx,fy,converged)
      force = [fx,fy]
      theta = sum(state%theta_jfo, mask=mesh%active)/real(count(mesh%active),dp)
      pmax = maxval(state%p,mask=mesh%active)
      beta = atan2(eo(1)*fy-eo(2)*fx,dot_product(eo,force))*180/acos(-1.0_dp)
      write(*,'(a,i0,1x,l1,1x,i0,14(1x,es23.15))') 'R4_STATE ',i,converged,perf%n_thermal_iters, &
         fx,fy,dot_product(eo,force),eo(1)*fy-eo(2)*fx,beta,pmax,theta, &
         perf%t_in_eff,perf%tmean_film,perf%eb%m_cell_residual_max,perf%eb%m_residual_rel, &
         perf%eb%residual_rel,perf%clearance_eff,norm2(force-load)
      if (converged .and. passes == 1) then
         call compute_dynamic_coefficients_fd(geom,mesh,op,oil,solid,ctrl,state,dyn)
         write(*,'(a,l1,8(1x,es23.15))') 'R4_KC ',dyn%valid, &
            dyn%kxx,dyn%kxy,dyn%kyx,dyn%kyy,dyn%cxx,dyn%cxy,dyn%cyx,dyn%cyy
      end if
   end do
end program
