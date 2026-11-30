program test_catalog_code
   use mod_kinds,   only : dp
   use mod_types,   only : bearing_geom_t, solver_control_t
   use mod_catalog, only : catalog_entry_t, n_catalog_codes, normalize_catalog_code, get_all_catalog_codes, &
                           get_catalog_entry, apply_catalog_geometry
   implicit none

   type(catalog_entry_t) :: reference, candidate
   type(bearing_geom_t) :: geom
   type(solver_control_t) :: ctrl
   character(len=64) :: all_codes(n_catalog_codes)
   logical :: found
   integer :: i

   call get_catalog_entry('RENK_EMNLB_9S-90', reference, found)
   call require(found, 'exact catalog code was not found')
   call require(trim(reference%code) == 'RENK_EMNLB_9S-90', 'exact code did not resolve to canonical entry')
   call require(reference%model%lubrication_model == 2, '9S-90 catalog lubrication model must be sump (2)')

   call assert_same_entry('RENK_EMNLB_9s-90', reference, 'mixed case')
   call assert_same_entry('renk_emnlb_9s-90', reference, 'lower case')
   call assert_same_entry('  RENK_EMNLB_9s-90   ', reference, 'surrounding spaces')
   call assert_same_entry('EMNLB_9s-90', reference, 'legacy RENK shorthand')

   call get_all_catalog_codes(all_codes)
   do i = 1, n_catalog_codes
      call get_catalog_entry(lower_ascii_for_test(all_codes(i)), candidate, found)
      call require(found, 'lower-case form failed for catalog entry ' // trim(all_codes(i)))
      call require(trim(candidate%code) == trim(all_codes(i)), &
                   'lower-case form resolved to the wrong entry for ' // trim(all_codes(i)))
   end do

   call require(trim(normalize_catalog_code('  renk_EmNlB_9s-90   ')) == 'RENK_EMNLB_9S-90', &
                'normalization did not trim and uppercase ASCII')

   call get_catalog_entry('RENK_MODELO_INEXISTENTE', candidate, found)
   call require(.not. found, 'unknown catalog code unexpectedly resolved')

   geom%catalog_code = '   '
   ctrl%lubrication_model = 1
   call apply_catalog_geometry(geom, ctrl)
   call require(trim(geom%catalog_code) == 'NONE', 'blank catalog code was not classified as absent')
   call require(ctrl%lubrication_model == 1, 'absent catalog code did not retain explicit/default lubrication model')

   geom%catalog_code = '  RENK_EMNLB_9s-90   '
   ctrl%lubrication_model = 1
   call apply_catalog_geometry(geom, ctrl)
   call require(trim(geom%catalog_code) == 'RENK_EMNLB_9S-90', 'applied geometry did not store canonical code')
   call require(ctrl%lubrication_model == 2, 'catalog did not replace incompatible default lubrication model')
   call require(abs(geom%diameter - 0.090_dp) <= epsilon(geom%diameter), 'catalog diameter mismatch')
   call require(abs(geom%length - 0.0614_dp) <= epsilon(geom%length), 'catalog length mismatch')
   call require(geom%heat_exchange_area_m2 > 0.0_dp, 'catalog heat area was not loaded')

   write(*,'(a)') 'PASS: catalog normalization, lookup, legacy alias, and lubrication mapping'

contains

   subroutine assert_same_entry(code, expected, label)
      character(len=*), intent(in) :: code, label
      type(catalog_entry_t), intent(in) :: expected
      type(catalog_entry_t) :: actual
      logical :: actual_found

      call get_catalog_entry(code, actual, actual_found)
      call require(actual_found, trim(label) // ': catalog code was not found')
      call require(trim(actual%code) == trim(expected%code), trim(label) // ': canonical entry differs')
      call require(actual%model%lubrication_model == expected%model%lubrication_model, &
                   trim(label) // ': lubrication model differs')
      call require(abs(actual%geom%diameter_mm - expected%geom%diameter_mm) <= epsilon(1.0_dp), &
                   trim(label) // ': diameter differs')
      call require(abs(actual%geom%length_mm - expected%geom%length_mm) <= epsilon(1.0_dp), &
                   trim(label) // ': length differs')
      call require(abs(actual%geom%clearance_diam_mm - expected%geom%clearance_diam_mm) <= epsilon(1.0_dp), &
                   trim(label) // ': clearance differs')
      call require(abs(actual%geom%heat_exchange_area_m2 - expected%geom%heat_exchange_area_m2) <= epsilon(1.0_dp), &
                   trim(label) // ': heat area differs')
      call require(actual%geom%bore_shape_class == expected%geom%bore_shape_class, &
                   trim(label) // ': bore shape differs')
   end subroutine assert_same_entry

   subroutine require(condition, message)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      if (.not. condition) then
         write(*,'(a)') 'FAIL: ' // trim(message)
         error stop 1
      end if
   end subroutine require

   pure function lower_ascii_for_test(value) result(lower)
      character(len=*), intent(in) :: value
      character(len=len(value)) :: lower
      integer :: j, ascii_code

      lower = value
      do j = 1, len_trim(lower)
         ascii_code = iachar(lower(j:j))
         if (ascii_code >= iachar('A') .and. ascii_code <= iachar('Z')) then
            lower(j:j) = achar(ascii_code - iachar('A') + iachar('a'))
         end if
      end do
   end function lower_ascii_for_test

end program test_catalog_code
