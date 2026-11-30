program test_force_reference
   !! Rodada 5 / P0.6 - teste unitario da integracao da forca de pressao (compute_hydrodynamic_forces).
   !!
   !! Campos sinteticos na malha EMNLB (2 x 130 graus, 121 x 31 nao alinhada; 144 x 31 alinhada):
   !!  T1  pressao uniforme p0 em todas as celulas: forca referida ao sulco (p_ref = p0) = 0 exatamente;
   !!      integral de superficie completa de (p - p0) = 0.
   !!  T2  campo de filme + sulcos com a MESMA pressao p_g: forca ativa com p_ref = p_g igual a integral de
   !!      superficie completa de (p - c) para qualquer constante c (invariancia de referencia, sem perda
   !!      de forca hidrostatica real).
   !!  T3  sulcos com pressoes DIFERENTES (p_g1 /= p_g2): a forca ativa referida a um unico p_ref NAO
   !!      reproduz a integral de superficie completa; a diferenca e a forca hidrostatica liquida dos sulcos
   !!      (registrada; documenta que o modelo de forca e exato apenas com pressao de sulco unica, que e o
   !!      unico caso representavel pela entrada atual p_inlet).
   use mod_kinds,     only : dp
   use mod_types,     only : bearing_geom_t, mesh_t
   use mod_mesh,      only : initialize_mesh
   use mod_integrals, only : compute_hydrodynamic_forces
   implicit none
   type(bearing_geom_t) :: geom
   type(mesh_t) :: mesh
   real(dp), allocatable :: p(:,:)
   real(dp) :: fx, fy, gx, gy, darea, f_scale, c
   integer :: i, j, k, nfail, nt(2)
   logical :: ok

   nfail = 0
   nt = [121, 144]
   geom%diameter = 0.080_dp; geom%radius = 0.040_dp; geom%length = 0.0614_dp
   geom%n_pads = 2; geom%pad_arc_deg = 130.0_dp; geom%clearance_rad = 71.25e-6_dp
   do k = 1, 2
      mesh%ntheta = nt(k); mesh%nz = 31
      call initialize_mesh(geom, mesh)
      if (allocated(p)) deallocate(p)
      allocate(p(mesh%ntheta, mesh%nz))
      darea = geom%radius * mesh%dtheta * mesh%dz
      f_scale = 1.0e6_dp * geom%diameter * geom%length          ! 1 MPa x area projetada

      ! T1
      p = 2.0e5_dp
      call compute_hydrodynamic_forces(geom, mesh, p, fx, fy, p_ref=2.0e5_dp)
      call full_surface(p, 2.0e5_dp, gx, gy)
      ok = abs(fx) + abs(fy) == 0.0_dp .and. hypot(gx, gy) <= 1.0e-12_dp * f_scale
      call report('T1_uniform_ntheta', nt(k), hypot(fx, fy), hypot(gx, gy), ok)

      ! T2: filme sintetico nas sapatas, sulcos a p_g
      call film_field(p, 1.5e5_dp, 1.5e5_dp)
      call compute_hydrodynamic_forces(geom, mesh, p, fx, fy, p_ref=1.5e5_dp)
      ok = .true.
      do i = 0, 2
         c = 1.0e5_dp * real(i, dp)
         call full_surface(p, c, gx, gy)
         ok = ok .and. hypot(gx - fx, gy - fy) <= 1.0e-10_dp * hypot(fx, fy)
      end do
      call report('T2_single_groove_pressure', nt(k), hypot(fx, fy), hypot(gx - fx, gy - fy), ok)

      ! T3: sulcos com pressoes diferentes (fora do dominio da entrada atual)
      call film_field(p, 1.5e5_dp, 4.0e5_dp)
      call compute_hydrodynamic_forces(geom, mesh, p, fx, fy, p_ref=minval(p, mask=.not. mesh%active))
      call full_surface(p, 0.0_dp, gx, gy)
      ok = hypot(gx - fx, gy - fy) > 1.0e-3_dp * hypot(gx, gy)    ! esperado: diferenca nao nula
      call report('T3_unequal_groove_pressures_detected', nt(k), hypot(gx, gy), hypot(gx - fx, gy - fy), ok)
   end do
   if (nfail > 0) then
      write(*,'(a,i0)') 'FAILED: ', nfail
      error stop 1
   end if
   write(*,'(a)') 'ALL PASS'

contains

   subroutine film_field(pp, pg1, pg2)
      !! filme parabolico em z e senoidal em theta nas sapatas; sulco de theta < pi a pg1, de theta > pi a pg2
      real(dp), intent(out) :: pp(:,:)
      real(dp), intent(in)  :: pg1, pg2
      integer :: ii, jj
      real(dp) :: zr, th
      do jj = 1, mesh%nz
         zr = (real(jj, dp) - 0.5_dp) / real(mesh%nz, dp)
         do ii = 1, mesh%ntheta
            th = atan2(mesh%sin_theta(ii), mesh%cos_theta(ii))
            if (mesh%active(ii, jj)) then
               pp(ii, jj) = pg1 + 3.0e6_dp * 4.0_dp * zr * (1.0_dp - zr) * max(sin(th + 0.3_dp), 0.0_dp)
            else if (th >= 0.0_dp) then
               pp(ii, jj) = pg1
            else
               pp(ii, jj) = pg2
            end if
         end do
      end do
   end subroutine film_field

   subroutine full_surface(pp, cref, ox, oy)
      !! integral sobre TODA a superficie do munhao (sapatas + sulcos) de (p - cref)
      real(dp), intent(in)  :: pp(:,:), cref
      real(dp), intent(out) :: ox, oy
      integer :: ii, jj
      ox = 0.0_dp; oy = 0.0_dp
      do jj = 1, mesh%nz
         do ii = 1, mesh%ntheta
            ox = ox - (pp(ii, jj) - cref) * mesh%cos_theta(ii) * darea
            oy = oy - (pp(ii, jj) - cref) * mesh%sin_theta(ii) * darea
         end do
      end do
   end subroutine full_surface

   subroutine report(name, n, a, b, passed)
      character(len=*), intent(in) :: name
      integer, intent(in) :: n
      real(dp), intent(in) :: a, b
      logical, intent(in) :: passed
      write(*,'(a,a,a,i0,a,es13.5,a,es13.5,a,a)') 'RESULT|', name, '|ntheta=', n, '|F=', a, '|dev=', b, '|', merge('PASS', 'FAIL', passed)
      if (.not. passed) nfail = nfail + 1
   end subroutine report

end program test_force_reference
