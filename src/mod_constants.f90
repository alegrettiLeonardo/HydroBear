module mod_constants
   !! ========================================================================
   !! WEG_jb - Global mathematical and physical constants
   !! ========================================================================
   use mod_kinds, only : dp
   implicit none
   private

   public :: zero, one, two, half
   public :: pi, twopi, deg2rad, rad2deg
   public :: grav, pa_atm, kelvin_offset
   public :: tiny_real, huge_real
   public :: default_tol, default_max_iter

   real(dp), parameter :: zero = 0.0_dp
   real(dp), parameter :: one  = 1.0_dp
   real(dp), parameter :: two  = 2.0_dp
   real(dp), parameter :: half = 0.5_dp

   real(dp), parameter :: pi      = acos(-1.0_dp)
   real(dp), parameter :: twopi   = two*pi
   real(dp), parameter :: deg2rad = pi/180.0_dp
   real(dp), parameter :: rad2deg = 180.0_dp/pi

   real(dp), parameter :: grav          = 9.80665_dp
   real(dp), parameter :: pa_atm        = 101325.0_dp
   real(dp), parameter :: kelvin_offset = 273.15_dp

   real(dp), parameter :: tiny_real = epsilon(one)
   real(dp), parameter :: huge_real = huge(one)

   real(dp), parameter :: default_tol = 1.0e-8_dp
   integer,  parameter :: default_max_iter = 20000

end module mod_constants
