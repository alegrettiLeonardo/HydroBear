module mod_solid_thermal
   !! ========================================================================
   !! WEG_jb - Stator/shell thermal resistance network
   !!
   !! This module implements a compact thermal model for the bearing shell and
   !! external environment. The stator is represented by a 1D radial thermal
   !! resistance network composed of:
   !!
   !!   1) conduction across the shell thickness t_s with conductivity k_s
   !!   2) external convection to ambient air with coefficient h_ext
   !!
   !! Per-unit-area resistances:
   !!   R_cond = t_s / k_s
   !!   R_conv = 1 / h_ext
   !!   R_tot  = R_cond + R_conv
   !!
   !! Heat-flux law:
   !!   q'' = (T_film - T_amb) / R_tot
   !!
   !! If the oil-film solver supplies the wall heat flux q'', then the updated
   !! inner wall temperature is obtained from:
   !!   T_wall,new = T_amb + q'' * R_tot
   !!
   !! The outer surface temperature is:
   !!   T_outer = T_amb + q'' * R_conv
   !! ========================================================================
   use mod_kinds,     only : dp, stdout, stderr
   use mod_constants, only : zero, one, tiny_real
   use mod_types,     only : solid_thermal_t
   implicit none
   private

   public :: compute_equivalent_wall_resistance
   public :: update_wall_temperature_from_heat_flux
   public :: compute_wall_heat_flux_from_film
   public :: air_properties, natural_convection_air, housing_heat_rejection, solve_sump_temperature

   real(dp), parameter :: sigma_sb   = 5.670374419e-8_dp   ! W/(m2 K4), CODATA 2018
   real(dp), parameter :: r_air      = 287.05_dp           ! J/(kg K)
   real(dp), parameter :: g_std      = 9.80665_dp          ! m/s2

contains

   subroutine compute_equivalent_wall_resistance(solid)
      !! ---------------------------------------------------------------------
      !! Compute the equivalent thermal resistance per unit area of the shell.
      !! ---------------------------------------------------------------------
      type(solid_thermal_t), intent(inout) :: solid

      if (solid%shell_conductivity <= tiny_real) then
         write(stderr,'(a,1x,es12.5)') '[mod_solid_thermal] Invalid shell conductivity:', solid%shell_conductivity
         error stop 'shell_conductivity must be > 0.'
      end if

      if (solid%use_external_convection) then
         if (solid%h_ext <= tiny_real) then
            write(stderr,'(a,1x,es12.5)') '[mod_solid_thermal] Invalid external convection coefficient:', solid%h_ext
            error stop 'h_ext must be > 0 when external convection is enabled.'
         end if
         solid%r_conv_eq = one / solid%h_ext
      else
         solid%r_conv_eq = zero
      end if

      solid%r_cond_eq  = solid%shell_thickness / solid%shell_conductivity
      solid%r_total_eq = solid%r_cond_eq + solid%r_conv_eq

      if (solid%r_total_eq <= tiny_real) then
         write(stderr,'(a,1x,es12.5)') '[mod_solid_thermal] Invalid equivalent thermal resistance:', solid%r_total_eq
         error stop 'Equivalent thermal resistance must be > 0.'
      end if

      ! ---- Gate I1: electrically-insulated spherical seating ---------------
      ! SBCalc convention: when the bearing is electrically insulated from
      ! the support, the housing-to-ambient heat-transfer conductance is
      ! reduced by `insulated_heat_transfer_factor` (typ. 0.70). This is
      ! modelled as an extra series thermal resistance:
      !   R_total_eff = R_total / factor   (i.e.  G_eff = factor * G)
      ! R_cond and R_conv are left unchanged, so T_outer = T_amb + q''*R_conv
      ! retains its physical meaning (outer surface of the shell). When
      ! `bearing_insulated = .false.` (default) the original resistance is
      ! preserved bitwise.
      if (solid%bearing_insulated) then
         solid%r_total_eq = solid%r_total_eq &
            / max(solid%insulated_heat_transfer_factor, tiny_real)
      end if

      ! Gate 9S: apply catalog heat area factor.
      ! A larger effective heat-exchange area reduces the per-unit-journal-area
      ! thermal resistance proportionally: R_total_eff = R_total / factor.
      if (solid%use_catalog_heat_area .and. abs(solid%heat_area_factor - 1.0_dp) > tiny_real) then
         solid%r_total_eq = solid%r_total_eq / max(solid%heat_area_factor, tiny_real)
      end if

      solid%h_equiv = one / solid%r_total_eq

      if (solid%verbose) then
         write(stdout,'(a)') '--- Shell thermal network ---'
         write(stdout,'(a,es14.6,a)') 'R_cond  = ', solid%r_cond_eq,  ' [m^2.K/W]'
         write(stdout,'(a,es14.6,a)') 'R_conv  = ', solid%r_conv_eq,  ' [m^2.K/W]'
         write(stdout,'(a,es14.6,a)') 'R_total = ', solid%r_total_eq, ' [m^2.K/W]'
         write(stdout,'(a,es14.6,a)') 'h_eq    = ', solid%h_equiv,    ' [W/m^2.K]'
         if (solid%bearing_insulated) then
            write(stdout,'(a,f8.4)')  'insulated_heat_transfer_factor = ', &
                                       solid%insulated_heat_transfer_factor
            write(stdout,'(a)')       '(bearing electrically insulated: R_total includes insulator series)'
         end if
         if (solid%use_catalog_heat_area) then
            write(stdout,'(a,f8.4)')  'catalog_heat_area_factor = ', solid%heat_area_factor
            write(stdout,'(a)')       '(catalog heat exchange area applied to R_total)'
         end if
      end if

   end subroutine compute_equivalent_wall_resistance


   subroutine compute_wall_heat_flux_from_film(t_film, solid, q_wall)
      !! ---------------------------------------------------------------------
      !! Compute q'' from the current oil-film temperature field.
      !!
      !! q'' = (T_film - T_amb) / R_tot
      !!
      !! Assumes compute_equivalent_wall_resistance(solid) has been called
      !! prior to the iterative loop. A defensive guard recalculates only if
      !! R_total_eq was never initialized.
      !! ---------------------------------------------------------------------
      real(dp),             intent(in)    :: t_film(:,:)
      type(solid_thermal_t),intent(inout) :: solid
      real(dp),             intent(out)   :: q_wall(size(t_film,1),size(t_film,2))

      if (solid%r_total_eq <= tiny_real) call compute_equivalent_wall_resistance(solid)
      q_wall = (t_film - solid%t_amb) / solid%r_total_eq

   end subroutine compute_wall_heat_flux_from_film


   subroutine update_wall_temperature_from_heat_flux(q_wall, solid, t_wall, t_outer, verbose)
      !! ---------------------------------------------------------------------
      !! Update the inner wall temperature and the outer wall temperature field
      !! given the heat flux leaving the oil film.
      !!
      !! Inner wall temperature:
      !!   T_wall,target  = T_amb + q'' * R_tot
      !!   T_wall,new     = (1-a) * T_wall,old + a * T_wall,target
      !! where a = wall_relax.
      !!
      !! Outer wall temperature:
      !!   T_outer = T_amb + q'' * R_conv
      !! ---------------------------------------------------------------------
      real(dp),              intent(in)    :: q_wall(:,:)
      type(solid_thermal_t), intent(inout) :: solid
      real(dp),              intent(inout) :: t_wall(:,:)
      real(dp),              intent(out)   :: t_outer(size(q_wall,1),size(q_wall,2))
      logical, optional,     intent(in)    :: verbose

      logical  :: print_log
      real(dp) :: a_relax

      if (size(t_wall,1) /= size(q_wall,1) .or. size(t_wall,2) /= size(q_wall,2)) then
         error stop 't_wall and q_wall must have identical shapes.'
      end if

      ! Defensive guard: recalculate only if never initialized.
      if (solid%r_total_eq <= tiny_real) call compute_equivalent_wall_resistance(solid)

      a_relax = max(zero, min(one, solid%wall_relax))
      print_log = solid%verbose
      if (present(verbose)) print_log = verbose
      t_outer  = solid%t_amb + q_wall * solid%r_conv_eq
      t_wall   = (one - a_relax) * t_wall + a_relax * (solid%t_amb + q_wall * solid%r_total_eq)

      if (print_log) then
         write(stdout,'(a,es12.4)') 'wall_relax = ', a_relax
         write(stdout,'(a,es14.6,a,es14.6)') 'T_wall[min,max] = ', minval(t_wall), '  ', maxval(t_wall)
         write(stdout,'(a,es14.6,a,es14.6)') 'T_outer[min,max]= ', minval(t_outer), '  ', maxval(t_outer)
         write(stdout,'(a,es14.6,a,es14.6)') 'q_wall[min,max] = ', minval(q_wall), '  ', maxval(q_wall)
      end if
   end subroutine update_wall_temperature_from_heat_flux

   ! =========================================================================
   ! Rodada 5 / P0.3 - rejeicao de calor da carcaca ao ar (conveccao natural + radiacao)
   ! =========================================================================
   pure subroutine air_properties(t_k, p_pa, rho, mu, k, cp, pr, nu, alpha)
      !! Ar seco como gas ideal (R = 287,05 J/(kg K)).  mu e k pela lei de Sutherland com os parametros de
      !! White, Viscous Fluid Flow (3a ed., Tab. 1-2 e 1-3): mu0 = 1,716e-5 Pa s, k0 = 0,0241 W/(m K),
      !! T0 = 273 K, S_mu = 111 K, S_k = 194 K.  cp = 1007 J/(kg K) (Incropera, Tab. A.4, 300 K; variacao
      !! < 0,5 % entre 250 e 400 K).  Dominio declarado: 250-400 K, pressao proxima da atmosferica.
      real(dp), intent(in)  :: t_k, p_pa
      real(dp), intent(out) :: rho, mu, k, cp, pr, nu, alpha
      real(dp) :: tr
      tr = t_k / 273.0_dp
      mu = 1.716e-5_dp * tr**1.5_dp * (273.0_dp + 111.0_dp) / (t_k + 111.0_dp)
      k  = 0.0241_dp   * tr**1.5_dp * (273.0_dp + 194.0_dp) / (t_k + 194.0_dp)
      cp = 1007.0_dp
      rho = p_pa / (r_air * t_k)
      pr = mu * cp / k
      nu = mu / rho
      alpha = k / (rho * cp)
   end subroutine air_properties


   pure subroutine natural_convection_air(t_s, t_amb, l_c, geometry, p_pa, h, ra, nu_num, in_range)
      !! Conveccao natural externa em AR: propriedades na temperatura de filme (T_s + T_amb)/2, beta = 1/T_f
      !! (gas ideal - valido para o ar, nao para o oleo).  Correlacoes de Churchill & Chu (1975):
      !!   cilindro horizontal isotermico (Int. J. Heat Mass Transfer 18, 1049-1053), Ra_D <= 1e12:
      !!     Nu = {0,60 + 0,387 Ra^(1/6) / [1 + (0,559/Pr)^(9/16)]^(8/27)}^2
      !!   placa vertical isotermica (Int. J. Heat Mass Transfer 18, 1323-1329), toda a faixa de Ra:
      !!     Nu = {0,825 + 0,387 Ra^(1/6) / [1 + (0,492/Pr)^(9/16)]^(8/27)}^2
      real(dp),         intent(in)  :: t_s, t_amb, l_c, p_pa
      character(len=*), intent(in)  :: geometry
      real(dp),         intent(out) :: h, ra, nu_num
      logical,          intent(out) :: in_range
      real(dp) :: tf, rho, mu, k, cp, pr, nu, alpha, dt
      tf = 0.5_dp * (t_s + t_amb)
      call air_properties(tf, p_pa, rho, mu, k, cp, pr, nu, alpha)
      dt = max(t_s - t_amb, zero)
      ra = g_std * (one / tf) * dt * l_c**3 / (nu * alpha)
      if (trim(geometry) == 'vertical_plate') then
         nu_num = (0.825_dp + 0.387_dp * ra**(1.0_dp/6.0_dp) / (one + (0.492_dp/pr)**(9.0_dp/16.0_dp))**(8.0_dp/27.0_dp))**2
         in_range = .true.
      else
         nu_num = (0.60_dp + 0.387_dp * ra**(1.0_dp/6.0_dp) / (one + (0.559_dp/pr)**(9.0_dp/16.0_dp))**(8.0_dp/27.0_dp))**2
         in_range = ra <= 1.0e12_dp
      end if
      in_range = in_range .and. tf >= 250.0_dp .and. tf <= 400.0_dp
      h = nu_num * k / l_c
   end subroutine natural_convection_air


   pure subroutine housing_heat_rejection(t_s, t_amb, area, l_c, geometry, emissivity, p_pa, q_conv, q_rad, h, ra, nu_num, in_range)
      !! Q_conv = h_ar A (T_s - T_amb);  Q_rad = eps sigma A (T_s^4 - T_amb^4)  (superficie cinzenta em recinto grande).
      real(dp),         intent(in)  :: t_s, t_amb, area, l_c, emissivity, p_pa
      character(len=*), intent(in)  :: geometry
      real(dp),         intent(out) :: q_conv, q_rad, h, ra, nu_num
      logical,          intent(out) :: in_range
      call natural_convection_air(t_s, t_amb, l_c, geometry, p_pa, h, ra, nu_num, in_range)
      q_conv = h * area * (t_s - t_amb)
      q_rad  = emissivity * sigma_sb * area * (t_s**4 - t_amb**4)
   end subroutine housing_heat_rejection


   pure subroutine solve_sump_temperature(q_in, t_amb, area, l_c, geometry, emissivity, p_pa, t_s, q_conv, q_rad, h, ra, nu_num, ok)
      !! Resolve Q_conv(T_s) + Q_rad(T_s) = q_in por bissecao (funcao estritamente crescente em T_s >= T_amb).
      real(dp),         intent(in)  :: q_in, t_amb, area, l_c, emissivity, p_pa
      character(len=*), intent(in)  :: geometry
      real(dp),         intent(out) :: t_s, q_conv, q_rad, h, ra, nu_num
      logical,          intent(out) :: ok
      real(dp) :: lo, hi, mid, f_mid
      logical  :: rng
      integer  :: it
      ok = .false.
      lo = t_amb
      hi = t_amb + 400.0_dp
      call housing_heat_rejection(hi, t_amb, area, l_c, geometry, emissivity, p_pa, q_conv, q_rad, h, ra, nu_num, rng)
      if (q_conv + q_rad < q_in) then
         t_s = hi
         return
      end if
      do it = 1, 200
         mid = 0.5_dp * (lo + hi)
         call housing_heat_rejection(mid, t_amb, area, l_c, geometry, emissivity, p_pa, q_conv, q_rad, h, ra, nu_num, rng)
         f_mid = q_conv + q_rad - q_in
         if (f_mid > zero) then
            hi = mid
         else
            lo = mid
         end if
         if (hi - lo <= 1.0e-10_dp) exit
      end do
      t_s = 0.5_dp * (lo + hi)
      call housing_heat_rejection(t_s, t_amb, area, l_c, geometry, emissivity, p_pa, q_conv, q_rad, h, ra, nu_num, rng)
      ok = rng
   end subroutine solve_sump_temperature

end module mod_solid_thermal
