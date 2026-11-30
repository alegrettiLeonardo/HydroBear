module mod_clearance_din
   !! ======================================================================
   !! DIN 31698 clearance reference helpers
   !!
   !! Phase 1 goals:
   !!   - look up reference psim by bore shape, nominal diameter and
   !!     reference circumferential speed
   !!   - look up admissible diametral clearance band (CDmin/CDmax)
   !!   - phase 2: optionally adopt the cold diametral clearance from DIN
   !!     using an explicit clearance policy
   !! ======================================================================
   use mod_kinds, only : dp, i4
   use mod_types, only : bearing_geom_t, BORE_UNKNOWN, BORE_PLAIN_CYLINDRICAL, BORE_TWO_LOBE, &
                         BORE_FOUR_LOBE, BORE_TILTING_PAD_ADJUSTABLE, BORE_TILTING_PAD_FIXED
   implicit none
   private

   integer(i4), parameter :: n_psim_cols = 8_i4
   integer(i4), parameter :: n_cd_rows = 16_i4

   real(dp), parameter :: psim_allowed(n_psim_cols) = [ &
      0.56e-3_dp, 0.80e-3_dp, 1.12e-3_dp, 1.32e-3_dp, &
      1.60e-3_dp, 1.90e-3_dp, 2.24e-3_dp, 3.15e-3_dp ]

   real(dp), parameter :: speed_breaks(5) = [ 3.0_dp, 10.0_dp, 25.0_dp, 50.0_dp, 125.0_dp ]

   real(dp), parameter :: cd_over_mm(n_cd_rows) = [ &
      25.0_dp, 30.0_dp, 35.0_dp, 40.0_dp, 45.0_dp, 50.0_dp, 55.0_dp, 60.0_dp, &
      70.0_dp, 80.0_dp, 90.0_dp, 100.0_dp, 110.0_dp, 120.0_dp, 140.0_dp, 160.0_dp ]

   real(dp), parameter :: cd_upto_mm(n_cd_rows) = [ &
      30.0_dp, 35.0_dp, 40.0_dp, 45.0_dp, 50.0_dp, 55.0_dp, 60.0_dp, 70.0_dp, &
      80.0_dp, 90.0_dp, 100.0_dp, 110.0_dp, 120.0_dp, 140.0_dp, 160.0_dp, 180.0_dp ]

   integer(i4), parameter :: cd_max_um(n_cd_rows, n_psim_cols) = transpose(reshape([ &
      -1, 30, 38, 44, 52, 60, 73, 98, &
      -1, 35, 45, 52, 61, 75, 86, 116, &
      30, 39, 51, 63, 74, 85, 98, 132, &
      31, 43, 61, 70, 82, 94, 109, 147, &
      36, 52, 67, 76, 90, 104, 120, 163, &
      40, 58, 75, 85, 100, 116, 144, 181, &
      43, 62, 80, 92, 108, 125, 145, 197, &
      53, 68, 90, 102, 129, 148, 170, 229, &
      58, 76, 109, 124, 145, 167, 193, 261, &
      66, 87, 124, 141, 165, 190, 219, 296, &
      72, 95, 135, 154, 181, 209, 241, 328, &
      77, 113, 146, 167, 197, 228, 264, 359, &
      93, 121, 157, 180, 213, 247, 286, 391, &
      105, 137, 178, 204, 241, 280, 324, 442, &
      117, 153, 201, 231, 273, 318, 369, 505, &
      128, 179, 223, 257, 305, 356, 413, 568 ], [n_psim_cols, n_cd_rows]))

   integer(i4), parameter :: cd_min_um(n_cd_rows, n_psim_cols) = transpose(reshape([ &
      -1, 15, 23, 29, 37, 45, 51, 76, &
      -1, 17, 27, 34, 43, 48, 59, 89, &
      12, 21, 33, 36, 47, 58, 71, 105, &
      14, 25, 34, 43, 55, 67, 82, 120, &
      18, 25, 40, 50, 63, 77, 93, 136, &
      19, 26, 43, 53, 68, 84, 102, 149, &
      22, 30, 48, 60, 76, 93, 113, 165, &
      20, 36, 57, 70, 80, 99, 121, 180, &
      26, 44, 60, 75, 96, 118, 144, 212, &
      29, 50, 67, 84, 108, 133, 162, 239, &
      35, 58, 78, 97, 124, 152, 184, 271, &
      40, 56, 89, 110, 140, 171, 207, 302, &
      36, 64, 100, 122, 156, 190, 229, 334, &
      40, 72, 113, 139, 176, 215, 259, 377, &
      52, 88, 136, 166, 208, 253, 304, 440, &
      63, 104, 158, 192, 240, 291, 348, 503 ], [n_psim_cols, n_cd_rows]))

   public :: lookup_psim_din
   public :: lookup_cd_range_din
   public :: bore_shape_label
   public :: speed_band_label
   public :: nearest_allowed_psim
   public :: apply_din_clearance_policy

contains

   pure function bore_shape_label(bore_shape_class) result(label)
      integer(i4), intent(in) :: bore_shape_class
      character(len=48) :: label

      select case (bore_shape_class)
      case (BORE_PLAIN_CYLINDRICAL)
         label = 'plain cylindrical bore'
      case (BORE_TWO_LOBE)
         label = 'two-lobe bore'
      case (BORE_FOUR_LOBE)
         label = 'four-lobe bore'
      case (BORE_TILTING_PAD_ADJUSTABLE)
         label = 'journal tilting pads (EV)'
      case (BORE_TILTING_PAD_FIXED)
         label = 'journal tilting pads (fixed)'
      case default
         label = 'unknown'
      end select
   end function bore_shape_label

   pure function speed_band_label(surface_speed_ms) result(label)
      real(dp), intent(in) :: surface_speed_ms
      character(len=16) :: label

      select case (speed_band_index(surface_speed_ms))
      case (1)
         label = '... 3'
      case (2)
         label = '> 3 ... 10'
      case (3)
         label = '> 10 ... 25'
      case (4)
         label = '> 25 ... 50'
      case default
         label = '> 50 ... 125'
      end select
   end function speed_band_label

   pure integer(i4) function nearest_allowed_psim(psim_ref) result(idx)
      real(dp), intent(in) :: psim_ref
      integer(i4) :: j
      real(dp) :: best_err, err

      idx = 1_i4
      best_err = huge(1.0_dp)
      do j = 1, n_psim_cols
         err = abs(psim_ref - psim_allowed(j))
         if (err < best_err) then
            best_err = err
            idx = j
         end if
      end do
   end function nearest_allowed_psim


   pure function normalized_policy_name(name_in) result(name_out)
      character(len=*), intent(in) :: name_in
      character(len=32) :: name_out
      integer :: i, c

      name_out = adjustl(trim(name_in))
      do i = 1, len_trim(name_out)
         c = iachar(name_out(i:i))
         if (c >= iachar('A') .and. c <= iachar('Z')) name_out(i:i) = achar(c + 32)
      end do
   end function normalized_policy_name

   subroutine apply_din_clearance_policy(geom, ref_speed_rpm)
      type(bearing_geom_t), intent(inout) :: geom
      real(dp),             intent(in)    :: ref_speed_rpm

      real(dp), parameter :: tol_mm = 1.0e-12_dp
      real(dp), parameter :: pi_dp = acos(-1.0_dp)
      real(dp) :: catalog_cd_mm, adopted_cd_mm, ref_surface_speed
      character(len=32) :: policy
      logical :: found_psim, found_cd

      catalog_cd_mm = 2.0_dp * max(geom%clearance_catalog_cold_rad, 0.0_dp) * 1000.0_dp
      if (catalog_cd_mm <= 0.0_dp) catalog_cd_mm = 2.0_dp * max(geom%clearance_cold_rad, 0.0_dp) * 1000.0_dp
      adopted_cd_mm = catalog_cd_mm

      geom%psim_ref_din           = -1.0_dp
      geom%cd_min_din_mm          = -1.0_dp
      geom%cd_max_din_mm          = -1.0_dp
      geom%din_reference_found    = .false.
      geom%din_cd_range_found     = .false.
      geom%din_clearance_in_range = .false.
      geom%din_ref_speed_rpm      = ref_speed_rpm
      geom%din_ref_surface_speed  = -1.0_dp

      if (.not. geom%use_din_clearance) then
         geom%clearance_cold_rad = 0.5_dp * catalog_cd_mm / 1000.0_dp
         geom%clearance_rad      = geom%clearance_cold_rad
         return
      end if

      if (geom%diameter <= 0.0_dp .or. ref_speed_rpm <= 0.0_dp .or. geom%bore_shape_class <= 0) then
         geom%clearance_cold_rad = 0.5_dp * catalog_cd_mm / 1000.0_dp
         geom%clearance_rad      = geom%clearance_cold_rad
         return
      end if

      ref_surface_speed = geom%radius * (ref_speed_rpm * 2.0_dp * pi_dp / 60.0_dp)
      geom%din_ref_surface_speed = ref_surface_speed

      call lookup_psim_din(geom%bore_shape_class, geom%diameter*1000.0_dp, ref_surface_speed, geom%psim_ref_din, found_psim)
      geom%din_reference_found = found_psim

      if (found_psim) then
         call lookup_cd_range_din(geom%diameter*1000.0_dp, geom%psim_ref_din, geom%cd_min_din_mm, geom%cd_max_din_mm, found_cd)
      else
         found_cd = .false.
      end if
      geom%din_cd_range_found = found_cd

      policy = normalized_policy_name(geom%clearance_policy)
      select case (trim(policy))
      case ('catalog_cd_validate')
         adopted_cd_mm = catalog_cd_mm
      case ('din_midband')
         if (found_cd) adopted_cd_mm = 0.5_dp * (geom%cd_min_din_mm + geom%cd_max_din_mm)
      case ('din_min')
         if (found_cd) adopted_cd_mm = geom%cd_min_din_mm
      case ('din_max')
         if (found_cd) adopted_cd_mm = geom%cd_max_din_mm
      case ('psim_times_d')
         if (found_psim) adopted_cd_mm = geom%psim_ref_din * geom%diameter * 1000.0_dp
      case default
         adopted_cd_mm = catalog_cd_mm
         geom%clearance_policy = 'catalog_cd_validate'
      end select

      if (adopted_cd_mm > 0.0_dp) then
         geom%clearance_cold_rad = 0.5_dp * adopted_cd_mm / 1000.0_dp
      else
         geom%clearance_cold_rad = 0.5_dp * catalog_cd_mm / 1000.0_dp
      end if
      geom%clearance_rad = geom%clearance_cold_rad

      if (found_cd) then
         geom%din_clearance_in_range = (adopted_cd_mm >= geom%cd_min_din_mm - tol_mm) .and. &
                                       (adopted_cd_mm <= geom%cd_max_din_mm + tol_mm)
      else
         geom%din_clearance_in_range = .false.
      end if
   end subroutine apply_din_clearance_policy

   pure subroutine lookup_psim_din(bore_shape_class, diameter_mm, surface_speed_ms, psim_ref_din, found)
      integer(i4), intent(in) :: bore_shape_class
      real(dp),    intent(in) :: diameter_mm, surface_speed_ms
      real(dp),    intent(out) :: psim_ref_din
      logical,     intent(out) :: found

      integer(i4) :: dgrp, vgrp
      real(dp) :: val_pm

      psim_ref_din = -1.0_dp
      found = .false.
      if (diameter_mm <= 0.0_dp .or. surface_speed_ms <= 0.0_dp) return

      dgrp = diameter_group_index(bore_shape_class, diameter_mm)
      vgrp = speed_band_index(surface_speed_ms)
      if (dgrp <= 0 .or. vgrp <= 0) return

      val_pm = lookup_psim_pm(bore_shape_class, dgrp, vgrp)
      if (val_pm <= 0.0_dp) return

      psim_ref_din = val_pm * 1.0e-3_dp
      found = .true.
   end subroutine lookup_psim_din

   pure subroutine lookup_cd_range_din(diameter_mm, psim_ref_din, cd_min_mm, cd_max_mm, found)
      real(dp), intent(in)  :: diameter_mm, psim_ref_din
      real(dp), intent(out) :: cd_min_mm, cd_max_mm
      logical,  intent(out) :: found

      integer(i4) :: irow, icol

      cd_min_mm = -1.0_dp
      cd_max_mm = -1.0_dp
      found = .false.
      if (diameter_mm <= 0.0_dp .or. psim_ref_din <= 0.0_dp) return

      irow = cd_row_index(diameter_mm)
      if (irow <= 0) return

      icol = nearest_allowed_psim(psim_ref_din)
      if (cd_min_um(irow, icol) < 0 .or. cd_max_um(irow, icol) < 0) return

      cd_min_mm = real(cd_min_um(irow, icol), dp) / 1000.0_dp
      cd_max_mm = real(cd_max_um(irow, icol), dp) / 1000.0_dp
      found = .true.
   end subroutine lookup_cd_range_din

   pure integer(i4) function speed_band_index(surface_speed_ms) result(idx)
      real(dp), intent(in) :: surface_speed_ms

      if (surface_speed_ms <= speed_breaks(1)) then
         idx = 1_i4
      else if (surface_speed_ms <= speed_breaks(2)) then
         idx = 2_i4
      else if (surface_speed_ms <= speed_breaks(3)) then
         idx = 3_i4
      else if (surface_speed_ms <= speed_breaks(4)) then
         idx = 4_i4
      else
         idx = 5_i4
      end if
   end function speed_band_index

   pure integer(i4) function diameter_group_index(bore_shape_class, diameter_mm) result(idx)
      integer(i4), intent(in) :: bore_shape_class
      real(dp),    intent(in) :: diameter_mm

      idx = 0_i4
      select case (bore_shape_class)
      case (BORE_PLAIN_CYLINDRICAL, BORE_TILTING_PAD_ADJUSTABLE, BORE_TILTING_PAD_FIXED)
         if (diameter_mm <= 100.0_dp) then
            idx = 1_i4
         else if (diameter_mm <= 250.0_dp) then
            idx = 2_i4
         else if (diameter_mm <= 500.0_dp) then
            idx = 3_i4
         else
            idx = 4_i4
         end if
      case (BORE_TWO_LOBE)
         if (diameter_mm <= 100.0_dp) then
            idx = 1_i4
         else if (diameter_mm <= 250.0_dp) then
            idx = 2_i4
         else
            idx = 3_i4
         end if
      case (BORE_FOUR_LOBE)
         idx = 1_i4
      case default
         idx = 0_i4
      end select
   end function diameter_group_index

   pure real(dp) function lookup_psim_pm(bore_shape_class, dgrp, vgrp) result(val_pm)
      integer(i4), intent(in) :: bore_shape_class, dgrp, vgrp

      real(dp), parameter :: missing = -1.0_dp
      real(dp), parameter :: plain_table(4,5) = transpose(reshape([ &
         1.32_dp, 1.60_dp, 1.90_dp, 2.24_dp, missing, &
         1.12_dp, 1.32_dp, 1.60_dp, 1.90_dp, missing, &
         1.12_dp, 1.12_dp, 1.32_dp, 1.60_dp, missing, &
         0.80_dp, 1.12_dp, 1.32_dp, 1.32_dp, missing ], [5,4]))
      real(dp), parameter :: two_lobe_table(3,5) = transpose(reshape([ &
         missing, missing, 1.60_dp, 1.90_dp, 1.90_dp, &
         missing, missing, 1.32_dp, 1.60_dp, 1.90_dp, &
         missing, missing, 1.12_dp, 1.32_dp, 1.60_dp ], [5,3]))
      real(dp), parameter :: four_lobe_table(1,5) = transpose(reshape([ &
         missing, missing, 1.32_dp, 1.60_dp, 1.90_dp ], [5,1]))
      real(dp), parameter :: tp_adjust_table(4,5) = transpose(reshape([ &
         missing, 0.80_dp, 1.12_dp, 1.12_dp, 1.32_dp, &
         missing, 0.80_dp, 0.80_dp, 1.12_dp, 1.12_dp, &
         missing, 0.56_dp, 0.80_dp, 0.80_dp, 1.12_dp, &
         missing, 0.56_dp, 0.56_dp, 0.80_dp, 0.80_dp ], [5,4]))
      real(dp), parameter :: tp_fixed_table(4,5) = transpose(reshape([ &
         missing, 1.32_dp, 1.60_dp, 1.90_dp, 1.90_dp, &
         missing, 1.32_dp, 1.60_dp, 1.60_dp, 1.90_dp, &
         missing, 1.12_dp, 1.32_dp, 1.60_dp, 1.90_dp, &
         missing, 1.12_dp, 1.32_dp, 1.60_dp, 1.60_dp ], [5,4]))

      val_pm = missing
      select case (bore_shape_class)
      case (BORE_PLAIN_CYLINDRICAL)
         if (dgrp>=1 .and. dgrp<=4 .and. vgrp>=1 .and. vgrp<=5) val_pm = plain_table(dgrp, vgrp)
      case (BORE_TWO_LOBE)
         if (dgrp>=1 .and. dgrp<=3 .and. vgrp>=1 .and. vgrp<=5) val_pm = two_lobe_table(dgrp, vgrp)
      case (BORE_FOUR_LOBE)
         if (dgrp==1 .and. vgrp>=1 .and. vgrp<=5) val_pm = four_lobe_table(1, vgrp)
      case (BORE_TILTING_PAD_ADJUSTABLE)
         if (dgrp>=1 .and. dgrp<=4 .and. vgrp>=1 .and. vgrp<=5) val_pm = tp_adjust_table(dgrp, vgrp)
      case (BORE_TILTING_PAD_FIXED)
         if (dgrp>=1 .and. dgrp<=4 .and. vgrp>=1 .and. vgrp<=5) val_pm = tp_fixed_table(dgrp, vgrp)
      case default
         val_pm = missing
      end select
   end function lookup_psim_pm

   pure integer(i4) function cd_row_index(diameter_mm) result(idx)
      real(dp), intent(in) :: diameter_mm
      integer(i4) :: i

      idx = 0_i4
      do i = 1, n_cd_rows
         if (diameter_mm > cd_over_mm(i) .and. diameter_mm <= cd_upto_mm(i)) then
            idx = i
            return
         end if
      end do

      ! Graceful fallback on the nearest upper range edge.
      if (diameter_mm <= cd_upto_mm(1)) then
         idx = 1_i4
      else if (diameter_mm > cd_upto_mm(n_cd_rows)) then
         idx = n_cd_rows
      end if
   end function cd_row_index

end module mod_clearance_din
