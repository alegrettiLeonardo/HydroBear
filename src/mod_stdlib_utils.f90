module mod_stdlib_utils
   !! ========================================================================
   !! WEG_jb - Small stdlib-friendly utility wrappers
   !!
   !! This module is intentionally lightweight. It provides a stable place for
   !! helper procedures that may later be swapped to stdlib equivalents without
   !! affecting the rest of the code base.
   !! ========================================================================
   use mod_kinds, only : dp
   implicit none
   private

   public :: clamp_dp
   public :: safe_filename

contains

   pure elemental function clamp_dp(x, xmin, xmax) result(y)
      real(dp), intent(in) :: x, xmin, xmax
      real(dp) :: y
      y = max(xmin, min(x, xmax))
   end function clamp_dp

   pure function safe_filename(name) result(out)
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: out
      out = adjustl(trim(name))
      if (len_trim(out) == 0) out = 'weg_jb_report.out'
   end function safe_filename

end module mod_stdlib_utils
