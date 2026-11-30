program test_sanitize_eccentricity
   !! ========================================================================
   !! Test suite for sanitize_initial_eccentricity
   !!
   !! Compile:
   !!   gfortran -std=f2008 -J. -I../src -I. \
   !!       ../src/mod_kinds.f90 ../src/mod_constants.f90 ../src/mod_types.f90 \
   !!       ../src/mod_geometry.f90 test_sanitize_eccentricity.f90 \
   !!       -o test_sanitize_eccentricity.x
   !!
   !! Run:
   !!   ./test_sanitize_eccentricity.x
   !! ========================================================================
   use mod_kinds,     only : dp, i4, stdout
   use mod_constants, only : tiny_real
   use mod_types,     only : bearing_geom_t
   use mod_geometry,  only : sanitize_initial_eccentricity
   implicit none

   integer(i4) :: n_pass, n_fail

   n_pass = 0
   n_fail = 0

   write(stdout, '(a)') '==========================================='
   write(stdout, '(a)') '  Test: sanitize_initial_eccentricity'
   write(stdout, '(a)') '==========================================='
   write(stdout, '()')

   ! ------------------------------------------------------------------
   ! Test 1: Caso crítico 9-80 (eps > 1, must clamp)
   ! ------------------------------------------------------------------
   block
      type(bearing_geom_t) :: geom
      real(dp) :: eps_b, eps_a, hmin_b, hmin_a
      logical  :: clamped
      real(dp) :: c_rad, cd

      cd = 0.100e-3_dp   ! 0.100 mm diametral
      c_rad = cd / 2.0_dp  ! 50 um radial

      geom%clearance_rad = c_rad
      geom%eccentricity_x =  30.0e-6_dp   ! 30 um
      geom%eccentricity_y = -46.0e-6_dp   ! -46 um

      call sanitize_initial_eccentricity(geom, eps_seed_max=0.80_dp, &
                                         eps_before=eps_b, eps_after=eps_a, &
                                         hmin_before=hmin_b, hmin_after=hmin_a, &
                                         was_clamped=clamped)

      write(stdout, '(a)') '--- Test 1: Caso crítico 9-80 (eps_seed > 1) ---'
      write(stdout, '(a,es12.4)') '  clearance_rad [m]: ', c_rad
      write(stdout, '(a,f8.3)')   '  eps_before: ', eps_b
      write(stdout, '(a,f8.3)')   '  eps_after:  ', eps_a
      write(stdout, '(a,f10.3)')  '  hmin_before [um]: ', hmin_b*1.0e6_dp
      write(stdout, '(a,f10.3)')  '  hmin_after  [um]: ', hmin_a*1.0e6_dp
      write(stdout, '(a,l1)')     '  was_clamped: ', clamped
      write(stdout, '(a,2(es12.4,1x))') '  corrected ex/ey [m]: ', geom%eccentricity_x, geom%eccentricity_y

      if (eps_b > 1.0_dp .and. &
          clamped .and. &
          eps_a <= 0.801_dp .and. &
          hmin_a > 0.0_dp) then
         write(stdout, '(a)') '  >> PASS'
         n_pass = n_pass + 1
      else
         write(stdout, '(a)') '  >> FAIL'
         n_fail = n_fail + 1
      end if
      write(stdout, '()')
   end block

   ! ------------------------------------------------------------------
   ! Test 2: Caso já válido (eps < 0.80, no clamp)
   ! ------------------------------------------------------------------
   block
      type(bearing_geom_t) :: geom
      real(dp) :: eps_b, eps_a, hmin_b, hmin_a
      logical  :: clamped
      real(dp) :: ex_orig, ey_orig

      geom%clearance_rad = 50.0e-6_dp
      geom%eccentricity_x =  10.0e-6_dp
      geom%eccentricity_y = -10.0e-6_dp
      ex_orig = geom%eccentricity_x
      ey_orig = geom%eccentricity_y

      call sanitize_initial_eccentricity(geom, eps_seed_max=0.80_dp, &
                                         eps_before=eps_b, eps_after=eps_a, &
                                         hmin_before=hmin_b, hmin_after=hmin_a, &
                                         was_clamped=clamped)

      write(stdout, '(a)') '--- Test 2: Caso já válido (eps < 0.80) ---'
      write(stdout, '(a,f8.4)')  '  eps: ', sqrt(10.0_dp**2 + 10.0_dp**2) / 50.0_dp
      write(stdout, '(a,l1)')    '  was_clamped: ', clamped
      write(stdout, '(a,2(es12.4,1x))') '  ex/ey: ', geom%eccentricity_x, geom%eccentricity_y

      if (.not. clamped .and. &
          abs(geom%eccentricity_x - ex_orig) < 1.0e-15_dp .and. &
          abs(geom%eccentricity_y - ey_orig) < 1.0e-15_dp) then
         write(stdout, '(a)') '  >> PASS'
         n_pass = n_pass + 1
      else
         write(stdout, '(a)') '  >> FAIL'
         n_fail = n_fail + 1
      end if
      write(stdout, '()')
   end block

   ! ------------------------------------------------------------------
   ! Test 3: Semente nula (ex=0, ey=0, no clamp)
   ! ------------------------------------------------------------------
   block
      type(bearing_geom_t) :: geom
      logical  :: clamped

      geom%clearance_rad = 50.0e-6_dp
      geom%eccentricity_x = 0.0_dp
      geom%eccentricity_y = 0.0_dp

      call sanitize_initial_eccentricity(geom, was_clamped=clamped)

      write(stdout, '(a)') '--- Test 3: Semente nula (ex=ey=0) ---'
      write(stdout, '(a,l1)') '  was_clamped: ', clamped
      write(stdout, '(a,2(es12.4,1x))') '  ex/ey: ', geom%eccentricity_x, geom%eccentricity_y

      if (.not. clamped .and. &
          abs(geom%eccentricity_x) < 1.0e-15_dp .and. &
          abs(geom%eccentricity_y) < 1.0e-15_dp) then
         write(stdout, '(a)') '  >> PASS'
         n_pass = n_pass + 1
      else
         write(stdout, '(a)') '  >> FAIL'
         n_fail = n_fail + 1
      end if
      write(stdout, '()')
   end block

   ! ------------------------------------------------------------------
   ! Test 4: Folga inválida (clearance_rad <= 0)
   ! ------------------------------------------------------------------
   block
      type(bearing_geom_t) :: geom
      logical  :: clamped

      geom%clearance_rad = 0.0_dp
      geom%eccentricity_x = 100.0e-6_dp
      geom%eccentricity_y = 0.0_dp

      call sanitize_initial_eccentricity(geom, was_clamped=clamped)

      write(stdout, '(a)') '--- Test 4: Folga inválida (clearance_rad = 0) ---'
      write(stdout, '(a,l1)') '  was_clamped: ', clamped

      if (clamped) then
         write(stdout, '(a)') '  >> PASS'
         n_pass = n_pass + 1
      else
         write(stdout, '(a)') '  >> FAIL'
         n_fail = n_fail + 1
      end if
      write(stdout, '()')
   end block

   ! ------------------------------------------------------------------
   ! Test 5: Direção preservada após clamp
   ! ------------------------------------------------------------------
   block
      type(bearing_geom_t) :: geom
      logical  :: clamped
      real(dp) :: ex_orig, ey_orig, angle_orig, angle_after

      geom%clearance_rad = 50.0e-6_dp
      geom%eccentricity_x =  30.0e-6_dp
      geom%eccentricity_y = -46.0e-6_dp
      ex_orig = geom%eccentricity_x
      ey_orig = geom%eccentricity_y
      angle_orig = atan2(ey_orig, ex_orig)

      call sanitize_initial_eccentricity(geom, was_clamped=clamped)
      angle_after = atan2(geom%eccentricity_y, geom%eccentricity_x)

      write(stdout, '(a)') '--- Test 5: Direção preservada após clamp ---'
      write(stdout, '(a,f10.6)') '  angle_orig [rad]: ', angle_orig
      write(stdout, '(a,f10.6)') '  angle_after [rad]: ', angle_after
      write(stdout, '(a,l1)')    '  was_clamped: ', clamped

      if (clamped .and. abs(angle_after - angle_orig) < 1.0e-12_dp) then
         write(stdout, '(a)') '  >> PASS'
         n_pass = n_pass + 1
      else
         write(stdout, '(a)') '  >> FAIL'
         n_fail = n_fail + 1
      end if
      write(stdout, '()')
   end block

   ! ------------------------------------------------------------------
   ! Test 6: eps_seed_max customizado
   ! ------------------------------------------------------------------
   block
      type(bearing_geom_t) :: geom
      real(dp) :: eps_a
      logical  :: clamped

      geom%clearance_rad = 50.0e-6_dp
      geom%eccentricity_x =  30.0e-6_dp
      geom%eccentricity_y = -30.0e-6_dp   ! eps = 0.849

      call sanitize_initial_eccentricity(geom, eps_seed_max=0.50_dp, &
                                         eps_after=eps_a, was_clamped=clamped)

      write(stdout, '(a)') '--- Test 6: eps_seed_max = 0.50 ---'
      write(stdout, '(a,f8.4)')  '  eps_after: ', eps_a
      write(stdout, '(a,l1)')    '  was_clamped: ', clamped

      if (clamped .and. eps_a <= 0.501_dp) then
         write(stdout, '(a)') '  >> PASS'
         n_pass = n_pass + 1
      else
         write(stdout, '(a)') '  >> FAIL'
         n_fail = n_fail + 1
      end if
      write(stdout, '()')
   end block

   ! ------------------------------------------------------------------
   ! Summary
   ! ------------------------------------------------------------------
   write(stdout, '(a)') '==========================================='
   write(stdout, '(a,i0,a,i0)') '  Passed: ', n_pass, '  Failed: ', n_fail
   write(stdout, '(a)') '==========================================='

   if (n_fail > 0) then
      error stop 1
   end if
end program test_sanitize_eccentricity
