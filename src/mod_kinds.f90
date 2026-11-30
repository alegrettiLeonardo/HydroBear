module mod_kinds
   !! ========================================================================
   !! WEG_jb - Precision and kind parameters
   !!
   !! Centralized numerical kinds used across the project.
   !! ========================================================================
   use, intrinsic :: iso_fortran_env, only : real64, int32, int64, output_unit, error_unit
   implicit none
   private

   public :: dp, sp, i4, i8, stdout, stderr

   integer, parameter :: sp = kind(1.0)
   integer, parameter :: dp = real64
   integer, parameter :: i4 = int32
   integer, parameter :: i8 = int64
   integer, parameter :: stdout = output_unit
   integer, parameter :: stderr = error_unit

end module mod_kinds
