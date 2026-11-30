module mod_geometry
   !! ========================================================================
   !! WEG_jb - Film geometry utilities
   !!
   !! Film thickness model for a cylindrical journal bearing with eccentricity
   !! and optional small tilt (misalignment) terms.
   !!
   !! Local film thickness:
   !!   h(theta,z) = c
   !!              - e_x cos(theta)
   !!              - e_y sin(theta)
   !!              + z * (tilt_x cos(theta) - tilt_y sin(theta))
   !!
   !! with z measured from the axial mid-plane.
   !!
   !! Circumferential derivative:
   !!   dh/dtheta =  e_x sin(theta)
   !!              - e_y cos(theta)
   !!              - z * (tilt_x sin(theta) + tilt_y cos(theta))
   !!
   !! Axial derivative:
   !!   dh/dz = tilt_x cos(theta) - tilt_y sin(theta)
   !! ========================================================================
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_kinds,     only : dp, stdout
   use mod_constants, only : zero, tiny_real
   use mod_types,     only : bearing_geom_t, mesh_t
   implicit none
   private

   public :: compute_film_geometry
   public :: evaluate_local_film_thickness
   public :: evaluate_local_dh_dtheta
   public :: evaluate_local_dh_dz
   public :: sanitize_initial_eccentricity

contains

   pure elemental function evaluate_local_film_thickness(theta, z, geom) result(h)
      real(dp),               intent(in) :: theta
      real(dp),               intent(in) :: z
      type(bearing_geom_t),   intent(in) :: geom
      real(dp) :: h

      h = geom%clearance_rad                                   &
        - geom%eccentricity_x * cos(theta)                     &
        - geom%eccentricity_y * sin(theta)                     &
        + z * ( geom%misalign_x * cos(theta)                   &
              - geom%misalign_y * sin(theta) )
   end function evaluate_local_film_thickness


   pure elemental function evaluate_local_dh_dtheta(theta, z, geom) result(dh_dtheta)
      real(dp),             intent(in) :: theta
      real(dp),             intent(in) :: z
      type(bearing_geom_t), intent(in) :: geom
      real(dp) :: dh_dtheta

      dh_dtheta = geom%eccentricity_x * sin(theta)             &
                - geom%eccentricity_y * cos(theta)             &
                - z * ( geom%misalign_x * sin(theta)           &
                      + geom%misalign_y * cos(theta) )
   end function evaluate_local_dh_dtheta


   pure elemental function evaluate_local_dh_dz(theta, z, geom) result(dh_dz)
      real(dp),             intent(in) :: theta
      real(dp),             intent(in) :: z
      type(bearing_geom_t), intent(in) :: geom
      real(dp) :: dh_dz

      dh_dz = geom%misalign_x * cos(theta) - geom%misalign_y * sin(theta)
   end function evaluate_local_dh_dz


   subroutine compute_film_geometry(geom, mesh, h, dh_dtheta, dh_dz, h_floor)
      !! ---------------------------------------------------------------------
      !! Build the film-thickness field and its first derivatives.
      !!
      !! Inputs:
      !!   geom  -> bearing geometry and journal position
      !!   mesh  -> structured theta-z mesh (cell centers)
      !!
      !! Outputs:
      !!   h          -> local film thickness [m]
      !!   dh_dtheta  -> circumferential derivative wrt theta [m/rad]
      !!   dh_dz      -> axial derivative [dimensionless]
      !!
      !! Optional:
      !!   h_floor -> lower bound used to avoid zero/negative film values in
      !!              the numerical assembly. When omitted, a tiny positive
      !!              floor is used.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t), intent(in)  :: geom
      type(mesh_t),         intent(in)  :: mesh
      real(dp),             intent(out) :: h(:,:)
      real(dp),             intent(out) :: dh_dtheta(:,:)
      real(dp), optional,   intent(out) :: dh_dz(:,:)
      real(dp), optional,   intent(in)  :: h_floor

      integer :: i, j
      real(dp) :: hmin_local

      if (size(h,1) /= mesh%ntheta .or. size(h,2) /= mesh%nz) then
         error stop 'compute_film_geometry: h has incompatible shape.'
      end if
      if (size(dh_dtheta,1) /= mesh%ntheta .or. size(dh_dtheta,2) /= mesh%nz) then
         error stop 'compute_film_geometry: dh_dtheta has incompatible shape.'
      end if
      if (present(dh_dz)) then
         if (size(dh_dz,1) /= mesh%ntheta .or. size(dh_dz,2) /= mesh%nz) then
            error stop 'compute_film_geometry: dh_dz has incompatible shape.'
         end if
      end if
      if (.not. allocated(mesh%theta) .or. .not. allocated(mesh%z)) then
         error stop 'compute_film_geometry: mesh coordinates are not allocated.'
      end if

      hmin_local = tiny_real
      if (present(h_floor)) hmin_local = max(h_floor, tiny_real)

      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            h(i,j) = evaluate_local_film_thickness(mesh%theta(i), mesh%z(j), geom)
            dh_dtheta(i,j) = evaluate_local_dh_dtheta(mesh%theta(i), mesh%z(j), geom)
            if (present(dh_dz)) dh_dz(i,j) = evaluate_local_dh_dz(mesh%theta(i), mesh%z(j), geom)
         end do
      end do

      where (h < hmin_local) h = hmin_local

   end subroutine compute_film_geometry

subroutine sanitize_initial_eccentricity(geom, eps_seed_max, &
                                         eps_before, eps_after, &
                                         hmin_before, hmin_after, &
                                         was_clamped, ierr)
   !! -------------------------------------------------------------------------
   !! Gate de sanidade da SEMENTE inicial de excentricidade (chute numerico).
   !!
   !! Impede que o solver inicie o equilibrio com eps_seed > eps_seed_max
   !! (default 0.80). A correcao preserva a direcao original (ex/ey).
   !!
   !! P0.4 (qualificacao): folga radial invalida (<= 0, NaN ou Infinity) NAO e
   !! tratada aqui por substituicao: a rotina retorna ierr = 1 SEM efetuar
   !! nenhuma divisao (antes: SIGFPE em eps = e0 / c_ref) e o chamador deve
   !! encerrar com erro controlado. Semente nao finita retorna ierr = 2.
   !! -------------------------------------------------------------------------
   type(bearing_geom_t), intent(inout) :: geom
   real(dp), optional,   intent(in)    :: eps_seed_max
   real(dp), optional,   intent(out)   :: eps_before, eps_after
   real(dp), optional,   intent(out)   :: hmin_before, hmin_after
   logical,  optional,   intent(out)   :: was_clamped
   integer,  optional,   intent(out)   :: ierr

   real(dp) :: c_ref, e0, eps, eps_max, scale
   real(dp) :: ex_val, ey_val, eps_b, eps_a, hmin_b, hmin_a
   logical  :: clamped, c_ok, e_ok
   real(dp), parameter :: EPS_SEED_MAX_DEFAULT = 0.80_dp
   real(dp), parameter :: EPS_SEED_MIN_LIM     = 0.05_dp

   clamped = .false.
   c_ref = geom%clearance_rad
   ex_val = geom%eccentricity_x
   ey_val = geom%eccentricity_y
   if (present(ierr)) ierr = 0

   c_ok = ieee_is_finite(c_ref)
   if (c_ok) c_ok = (c_ref > zero)
   e_ok = ieee_is_finite(ex_val) .and. ieee_is_finite(ey_val)

   if (.not. c_ok .or. .not. e_ok) then
      if (.not. c_ok) then
         write(stdout, '(a)') ' [ERROR] sanitize_initial_eccentricity: clearance_rad invalid (<=0, NaN or Inf).'
         if (present(ierr)) ierr = 1
      else
         write(stdout, '(a)') ' [ERROR] sanitize_initial_eccentricity: non-finite eccentricity seed.'
         if (present(ierr)) ierr = 2
      end if
      ! Nenhuma divisao e efetuada; a posicao e deixada na origem e a condicao
      ! e sinalizada (was_clamped = .true., ierr /= 0).
      geom%eccentricity_x = zero
      geom%eccentricity_y = zero
      if (present(eps_before))  eps_before  = zero
      if (present(eps_after))   eps_after   = zero
      if (present(hmin_before)) hmin_before = zero
      if (present(hmin_after))  hmin_after  = zero
      if (present(was_clamped)) was_clamped = .true.
      return
   end if

   ! Estado antes da correcao
   e0 = sqrt(ex_val*ex_val + ey_val*ey_val)
   eps = e0 / c_ref
   eps_b = eps
   hmin_b = c_ref - e0

   eps_max = EPS_SEED_MAX_DEFAULT
   if (present(eps_seed_max)) eps_max = eps_seed_max
   eps_max = max(EPS_SEED_MIN_LIM, min(eps_max, 0.80_dp))

   if (eps > eps_max .and. e0 > tiny_real) then
      scale = (eps_max * c_ref) / e0
      ex_val = ex_val * scale
      ey_val = ey_val * scale
      clamped = .true.
   end if

   ! Aplicar semente corrigida
   geom%eccentricity_x = ex_val
   geom%eccentricity_y = ey_val

   ! Estado depois da correcao
   e0 = sqrt(ex_val*ex_val + ey_val*ey_val)
   eps_a = e0 / c_ref
   hmin_a = c_ref - e0

   if (present(eps_before))  eps_before  = eps_b
   if (present(eps_after))   eps_after   = eps_a
   if (present(hmin_before)) hmin_before = hmin_b
   if (present(hmin_after))  hmin_after  = hmin_a
   if (present(was_clamped)) was_clamped = clamped
end subroutine sanitize_initial_eccentricity

end module mod_geometry
