module mod_vtk_out
   !! ======================================================================
   !! HydroWEG - Legacy VTK export matching the classic Hydrojet profile plot
   !!
   !! IMPORTANT:
   !!   This exporter writes the computational surface in the same spirit as
   !!   the classic "Hydrojet Pressure Profile" window, not as a physical
   !!   cylinder.
   !!
   !!   Coordinates written to the VTK STRUCTURED_GRID:
   !!      X = theta [rad]
   !!      Y = z / R [-]
   !!      Z = normalized gauge pressure [-]
   !!
   !!   Scalars exported at each node:
   !!      - Pressure          : absolute pressure [Pa]
   !!      - Pressure_Gauge    : gauge pressure relative to p_min [Pa]
   !!      - Pressure_Norm     : normalized gauge pressure [-]
   !!      - Temperature       : film temperature [K]
   !!      - Film_Thickness    : film thickness [m]
   !!
   !!   This makes the default rendering much closer to the Hydrojet profile
   !!   screenshot where x=circumference, y is normalized axial direction,
   !!   and z is pressure height.
   !! ======================================================================
   use mod_kinds, only : dp, i4
   use mod_types, only : bearing_geom_t, mesh_t, film_state_t
   implicit none
   private

   public :: export_vtk

contains

   subroutine export_vtk(filename, geom, mesh, state)
      character(len=*),     intent(in) :: filename
      type(bearing_geom_t), intent(in) :: geom
      type(mesh_t),         intent(in) :: mesh
      type(film_state_t),   intent(in) :: state

      integer(i4) :: iu
      integer(i4) :: i, j
      integer(i4) :: npts
      real(dp)    :: x, y, zc
      real(dp)    :: pmin, pmax, pspan, p_gauge, p_norm
      real(dp)    :: r_scale

      if (.not. allocated(mesh%theta))   error stop 'export_vtk: mesh%theta is not allocated.'
      if (.not. allocated(mesh%z))       error stop 'export_vtk: mesh%z is not allocated.'
      if (.not. allocated(state%p))      error stop 'export_vtk: state%p is not allocated.'
      if (.not. allocated(state%t_film)) error stop 'export_vtk: state%t_film is not allocated.'
      if (.not. allocated(state%h))      error stop 'export_vtk: state%h is not allocated.'

      if (size(mesh%theta) /= mesh%ntheta) error stop 'export_vtk: inconsistent theta size.'
      if (size(mesh%z)     /= mesh%nz)     error stop 'export_vtk: inconsistent z size.'
      if (size(state%p,1)      /= mesh%ntheta .or. size(state%p,2)      /= mesh%nz) error stop 'export_vtk: state%p size mismatch.'
      if (size(state%t_film,1) /= mesh%ntheta .or. size(state%t_film,2) /= mesh%nz) error stop 'export_vtk: state%t_film size mismatch.'
      if (size(state%h,1)      /= mesh%ntheta .or. size(state%h,2)      /= mesh%nz) error stop 'export_vtk: state%h size mismatch.'

      npts = mesh%ntheta * mesh%nz

      pmin  = minval(state%p)
      pmax  = maxval(state%p)
      pspan = max(pmax - pmin, 1.0e-30_dp)
      r_scale = max(geom%radius, 1.0e-30_dp)

      open(newunit=iu, file=trim(filename), status='replace', action='write', form='formatted')

      write(iu,'(a)') '# vtk DataFile Version 3.0'
      write(iu,'(a)') 'HydroWEG Pressure Profile Surface'
      write(iu,'(a)') 'ASCII'
      write(iu,'(a)') 'DATASET STRUCTURED_GRID'
      write(iu,'(a,1x,i0,1x,i0,1x,i0)') 'DIMENSIONS', mesh%ntheta, mesh%nz, 1
      write(iu,'(a,1x,i0,1x,a)') 'POINTS', npts, 'float'

      !---------------------------------------------------------------------
      ! Geometry chosen to mimic the classic Hydrojet profile screen:
      !   x = circumferential coordinate in radians
      !   y = axial coordinate normalized by journal radius
      !   z = normalized gauge pressure (0 to 1 approximately)
      !---------------------------------------------------------------------
      do j = 1, mesh%nz
         y = mesh%z(j) / r_scale
         do i = 1, mesh%ntheta
            x = mesh%theta(i)
            p_gauge = max(0.0_dp, state%p(i,j) - pmin)
            zc = p_gauge / pspan
            write(iu,'(3(1x,es24.16))') real(x), real(y), real(zc)
         end do
      end do

      write(iu,'(a,1x,i0)') 'POINT_DATA', npts

      write(iu,'(a)') 'SCALARS Pressure float 1'
      write(iu,'(a)') 'LOOKUP_TABLE default'
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            write(iu,'(1x,es24.16)') real(state%p(i,j))
         end do
      end do

      write(iu,'(a)') 'SCALARS Pressure_Gauge float 1'
      write(iu,'(a)') 'LOOKUP_TABLE default'
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            p_gauge = max(0.0_dp, state%p(i,j) - pmin)
            write(iu,'(1x,es24.16)') real(p_gauge)
         end do
      end do

      write(iu,'(a)') 'SCALARS Pressure_Norm float 1'
      write(iu,'(a)') 'LOOKUP_TABLE default'
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            p_gauge = max(0.0_dp, state%p(i,j) - pmin)
            p_norm = p_gauge / pspan
            write(iu,'(1x,es24.16)') real(p_norm)
         end do
      end do

      write(iu,'(a)') 'SCALARS Temperature float 1'
      write(iu,'(a)') 'LOOKUP_TABLE default'
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            write(iu,'(1x,es24.16)') real(state%t_film(i,j))
         end do
      end do

      write(iu,'(a)') 'SCALARS Film_Thickness float 1'
      write(iu,'(a)') 'LOOKUP_TABLE default'
      do j = 1, mesh%nz
         do i = 1, mesh%ntheta
            write(iu,'(1x,es24.16)') real(state%h(i,j))
         end do
      end do

      ! -------------------------------------------------------------------
      ! Turbulence diagnostic fields (always exported once the host solver
      ! has allocated them; laminar baseline gives k_theta=k_z=12 and
      ! Re_turb=0, which still displays correctly in ParaView/VisIt).
      ! -------------------------------------------------------------------
      if (allocated(state%re_turb)) then
         if (size(state%re_turb,1) == mesh%ntheta .and. size(state%re_turb,2) == mesh%nz) then
            write(iu,'(a)') 'SCALARS Re_turb float 1'
            write(iu,'(a)') 'LOOKUP_TABLE default'
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  write(iu,'(1x,es24.16)') real(state%re_turb(i,j))
               end do
            end do
         end if
      end if

      if (allocated(state%k_turb_theta)) then
         if (size(state%k_turb_theta,1) == mesh%ntheta .and. size(state%k_turb_theta,2) == mesh%nz) then
            write(iu,'(a)') 'SCALARS k_turb_theta float 1'
            write(iu,'(a)') 'LOOKUP_TABLE default'
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  write(iu,'(1x,es24.16)') real(state%k_turb_theta(i,j))
               end do
            end do
         end if
      end if

      if (allocated(state%k_turb_z)) then
         if (size(state%k_turb_z,1) == mesh%ntheta .and. size(state%k_turb_z,2) == mesh%nz) then
            write(iu,'(a)') 'SCALARS k_turb_z float 1'
            write(iu,'(a)') 'LOOKUP_TABLE default'
            do j = 1, mesh%nz
               do i = 1, mesh%ntheta
                  write(iu,'(1x,es24.16)') real(state%k_turb_z(i,j))
               end do
            end do
         end if
      end if

      close(iu)
   end subroutine export_vtk

end module mod_vtk_out
