module mod_mesh
   !! ========================================================================
   !! WEG_jb - Structured theta-z mesh and pad/groove mask
   !!
   !! The mesh is cell-centered:
   !!   theta_i = (i-1/2) * dtheta,  i=1..ntheta
   !!   z_j     = -L/2 + (j-1/2) * dz, j=1..nz
   !!
   !! The boolean mask active(i,j) identifies control volumes that belong to
   !! hydrodynamic pads. Inactive cells represent feed grooves and inter-pad
   !! gaps. Pads are assumed equally spaced around the circumference.
   !!
   !! A convenient convention is used: theta=0 is placed at the center of a
   !! groove, which avoids cutting a pad at the periodic interface.
   !! ========================================================================
   use mod_kinds,     only : dp, i4
   use mod_constants, only : zero, half, twopi, deg2rad, tiny_real
   use mod_types,     only : bearing_geom_t, mesh_t
   implicit none
   private

   public :: generate_structured_mesh
   public :: build_active_mask
   public :: initialize_mesh

contains

   subroutine initialize_mesh(geom, mesh)
      type(bearing_geom_t), intent(in)    :: geom
      type(mesh_t),         intent(inout) :: mesh

      call generate_structured_mesh(geom, mesh)
      call build_active_mask(geom, mesh)
   end subroutine initialize_mesh


   subroutine generate_structured_mesh(geom, mesh)
      !! ---------------------------------------------------------------------
      !! Generate a cell-centered structured mesh over the full circumference
      !! and the full axial length.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t), intent(in)    :: geom
      type(mesh_t),         intent(inout) :: mesh

      integer(i4) :: i

      if (mesh%ntheta < 3) error stop 'generate_structured_mesh: ntheta must be >= 3.'
      if (mesh%nz     < 3) error stop 'generate_structured_mesh: nz must be >= 3.'
      if (geom%length <= tiny_real) error stop 'generate_structured_mesh: bearing length must be > 0.'

      mesh%dtheta = twopi / real(mesh%ntheta, dp)
      mesh%dz     = geom%length / real(mesh%nz, dp)

      if (allocated(mesh%theta)) deallocate(mesh%theta)
      if (allocated(mesh%z))     deallocate(mesh%z)
      if (allocated(mesh%active)) deallocate(mesh%active)
      if (allocated(mesh%cos_theta)) deallocate(mesh%cos_theta)
      if (allocated(mesh%sin_theta)) deallocate(mesh%sin_theta)

      allocate(mesh%theta(mesh%ntheta))
      allocate(mesh%z(mesh%nz))
      allocate(mesh%active(mesh%ntheta, mesh%nz))
      allocate(mesh%cos_theta(mesh%ntheta))
      allocate(mesh%sin_theta(mesh%ntheta))

      do i = 1, mesh%ntheta
         mesh%theta(i) = (real(i,dp) - half) * mesh%dtheta
         mesh%cos_theta(i) = cos(mesh%theta(i))
         mesh%sin_theta(i) = sin(mesh%theta(i))
      end do

      do i = 1, mesh%nz
         mesh%z(i) = -half * geom%length + (real(i,dp) - half) * mesh%dz
      end do

      mesh%active = .false.
   end subroutine generate_structured_mesh


   subroutine build_active_mask(geom, mesh)
      !! ---------------------------------------------------------------------
      !! Build the hydrodynamic pad mask. For a bearing with n_pads pads and
      !! pad angular extent pad_arc_deg per pad:
      !!
      !!   sector_angle = 2*pi / n_pads
      !!   gap_angle    = sector_angle - pad_angle
      !!
      !! Cells within pad sectors are marked active=.true.; others belong to
      !! feed grooves or inter-pad gaps and are inactive.
      !! ---------------------------------------------------------------------
      type(bearing_geom_t), intent(in)    :: geom
      type(mesh_t),         intent(inout) :: mesh

      integer(i4) :: i, j, k
      real(dp)    :: pad_angle, sector_angle, gap_angle, theta0, local_angle
      logical     :: inside_pad

      if (.not. allocated(mesh%theta) .or. .not. allocated(mesh%active)) then
         error stop 'build_active_mask: mesh arrays are not allocated.'
      end if
      if (geom%n_pads < 1) error stop 'build_active_mask: n_pads must be >= 1.'

      pad_angle    = geom%pad_arc_deg * deg2rad
      sector_angle = twopi / real(geom%n_pads, dp)
      gap_angle    = sector_angle - pad_angle

      if (pad_angle <= zero) error stop 'build_active_mask: pad_arc_deg must be > 0.'
      if (gap_angle < -1.0e-12_dp) then
         error stop 'build_active_mask: total pad arc exceeds 360 degrees.'
      end if

      ! theta=0 is centered in a groove for cleaner periodicity.
      ! Rodada 8: o padrao sulco/sapata pode ser girado rigidamente (pad_offset_deg, padrao 0 = historico;
      ! a soma com zero preserva theta0 bit a bit).  Os sulcos ficam centrados em pad_offset + k*sector.
      theta0 = half * max(gap_angle, zero) + geom%pad_offset_deg * deg2rad

      do i = 1, mesh%ntheta
         inside_pad = .false.
         do k = 0, geom%n_pads - 1
            local_angle = modulo(mesh%theta(i) - (theta0 + real(k,dp)*sector_angle), twopi)
            if (local_angle >= zero .and. local_angle < pad_angle) then
               inside_pad = .true.
               exit
            end if
         end do

         do j = 1, mesh%nz
            mesh%active(i,j) = inside_pad
         end do
      end do

      ! P0.6 (rodada 3): arco DISCRETO por sapata (regra do centro da celula) e borda de entrada.
      mesh%pad_arc_discrete_deg = real(count(mesh%active(:,1)), dp) * mesh%dtheta / deg2rad / real(geom%n_pads, dp)
      mesh%pad_leading_edge_deg = zero
      do i = 1, mesh%ntheta
         if (mesh%active(i,1)) then
            mesh%pad_leading_edge_deg = real(i - 1, dp) * mesh%dtheta / deg2rad
            exit
         end if
      end do

   end subroutine build_active_mask

end module mod_mesh
