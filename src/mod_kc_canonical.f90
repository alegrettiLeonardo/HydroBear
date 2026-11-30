module mod_kc_canonical
   !! ========================================================================
   !! HydroBear - Representacao canonica dos coeficientes dinamicos (P0.3)
   !!
   !! REPRESENTACAO CANONICA INTERNA (unica fonte para relatorios, CSV, JSON e
   !! adaptadores):
   !!
   !!   * unidades SI: K [N/m], C [N.s/m];
   !!   * eixos do solver (x, y): theta medido a partir de +x, crescente de +x
   !!     para +y; z completa o triedro direto; rotacao positiva (omega > 0)
   !!     no sentido +theta (anti-horario visto de +z);
   !!   * filme: h = c - x cos(theta) - y sin(theta), (x, y) = posicao do centro
   !!     do munhao em relacao ao centro do mancal;
   !!   * F = forca do FILME sobre o MUNHAO: Fx = -int p cos(theta) dA,
   !!     Fy = -int p sin(theta) dA;
   !!   * convencao restauradora:  dF = -K dq - C dqdot,
   !!        K_ij = -dF_i/dq_j ,  C_ij = -dF_i/dqdot_j ;
   !!     K(1,1)=Kxx, K(1,2)=Kxy, K(2,1)=Kyx, K(2,2)=Kyy (idem C);
   !!   * "carga" op%load = forca que o filme deve exercer no equilibrio
   !!     (F_filme = load); a carga EXTERNA sobre o munhao e W = -load.
   !!
   !! REFERENCIAL DA CARGA (DIN 31657 / SBCalc: indices 1, 2):
   !!
   !!   e2 = direcao da carga externa W/|W|;
   !!   e1 = e2 girado de 90 graus no sentido da rotacao do eixo;
   !!   q_L = A q ,  A = [e1^T ; e2^T]   (A ortogonal, det A = -1 para omega > 0
   !!   e carga em -y: A = diag(1, -1));
   !!   transformacao passiva:  K_L = A K A^T ,  C_L = A C A^T .
   !!
   !!   Para a carga usual (W em -y, omega > 0):
   !!      c11 = +Kxx   c12 = -Kxy   c21 = -Kyx   c22 = +Kyy
   !!   Nenhuma inversao global de sinal e aplicada: uma transformacao passiva
   !!   preserva tracos e determinantes (invariantes verificados em teste).
   !!
   !!   Angulo de atitude beta: da direcao da carga externa ate o vetor
   !!   excentricidade, medido no sentido da rotacao; sx = e sin(beta) (normal
   !!   a carga), sy = e cos(beta) (na direcao da carga).
   !! ========================================================================
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_kinds,     only : dp
   use mod_types,     only : dynamic_coeffs_t
   implicit none
   private

   real(dp), parameter :: rad2deg = 57.295779513082320876798154814105_dp

   public :: kc_matrices_si
   public :: load_frame_basis
   public :: transform_passive
   public :: kc_load_frame
   public :: attitude_angle_deg
   public :: load_frame_displacements
   public :: kc_all_finite

contains

   pure subroutine kc_matrices_si(dyn, k, c)
      !! Matrizes canonicas (SI, eixos do solver).
      type(dynamic_coeffs_t), intent(in)  :: dyn
      real(dp),               intent(out) :: k(2,2), c(2,2)
      k(1,1) = dyn%kxx; k(1,2) = dyn%kxy; k(2,1) = dyn%kyx; k(2,2) = dyn%kyy
      c(1,1) = dyn%cxx; c(1,2) = dyn%cxy; c(2,1) = dyn%cyx; c(2,2) = dyn%cyy
   end subroutine kc_matrices_si


   pure subroutine load_frame_basis(load_x, load_y, omega, a, ok)
      !! Linhas de A: e1 (normal a carga, no sentido da rotacao) e e2 (direcao da
      !! carga externa W = -load).
      real(dp), intent(in)  :: load_x, load_y, omega
      real(dp), intent(out) :: a(2,2)
      logical,  intent(out) :: ok
      real(dp) :: wn, d(2), s

      a = 0.0_dp
      ok = ieee_is_finite(load_x) .and. ieee_is_finite(load_y) .and. ieee_is_finite(omega)
      if (.not. ok) return
      wn = sqrt(load_x * load_x + load_y * load_y)
      ok = (wn > 0.0_dp) .and. (omega /= 0.0_dp)
      if (.not. ok) return
      d = [-load_x / wn, -load_y / wn]
      s = sign(1.0_dp, omega)
      ! e1 = R(+90 graus * s) d
      a(1,1) = -s * d(2)
      a(1,2) =  s * d(1)
      a(2,1) = d(1)
      a(2,2) = d(2)
   end subroutine load_frame_basis


   pure function transform_passive(a, m) result(ml)
      !! q_L = A q ,  F_L = A F  =>  M_L = A M A^T   (A ortogonal)
      real(dp), intent(in) :: a(2,2), m(2,2)
      real(dp) :: ml(2,2)
      ml = matmul(a, matmul(m, transpose(a)))
   end function transform_passive


   pure subroutine kc_load_frame(dyn, load_x, load_y, omega, k_l, c_l, ok)
      type(dynamic_coeffs_t), intent(in)  :: dyn
      real(dp),               intent(in)  :: load_x, load_y, omega
      real(dp),               intent(out) :: k_l(2,2), c_l(2,2)
      logical,                intent(out) :: ok
      real(dp) :: a(2,2), k(2,2), c(2,2)

      k_l = 0.0_dp
      c_l = 0.0_dp
      call load_frame_basis(load_x, load_y, omega, a, ok)
      if (.not. ok) return
      call kc_matrices_si(dyn, k, c)
      k_l = transform_passive(a, k)
      c_l = transform_passive(a, c)
   end subroutine kc_load_frame


   pure subroutine load_frame_displacements(load_x, load_y, omega, ex, ey, s1, s2, ok)
      !! Deslocamento do munhao no referencial da carga: s1 = sx (normal),
      !! s2 = sy (na direcao da carga).
      real(dp), intent(in)  :: load_x, load_y, omega, ex, ey
      real(dp), intent(out) :: s1, s2
      logical,  intent(out) :: ok
      real(dp) :: a(2,2)
      s1 = 0.0_dp
      s2 = 0.0_dp
      call load_frame_basis(load_x, load_y, omega, a, ok)
      if (.not. ok) return
      s1 = a(1,1) * ex + a(1,2) * ey
      s2 = a(2,1) * ex + a(2,2) * ey
   end subroutine load_frame_displacements


   pure function attitude_angle_deg(load_x, load_y, omega, ex, ey) result(beta)
      !! beta em (-180, 180]: positivo no sentido da rotacao, a partir da carga.
      real(dp), intent(in) :: load_x, load_y, omega, ex, ey
      real(dp) :: beta, s1, s2
      logical :: ok
      beta = 0.0_dp
      call load_frame_displacements(load_x, load_y, omega, ex, ey, s1, s2, ok)
      if (.not. ok) return
      if (s1 == 0.0_dp .and. s2 == 0.0_dp) return
      beta = atan2(s1, s2) * rad2deg
   end function attitude_angle_deg


   pure logical function kc_all_finite(dyn)
      type(dynamic_coeffs_t), intent(in) :: dyn
      kc_all_finite = ieee_is_finite(dyn%kxx) .and. ieee_is_finite(dyn%kxy) .and. &
                      ieee_is_finite(dyn%kyx) .and. ieee_is_finite(dyn%kyy) .and. &
                      ieee_is_finite(dyn%cxx) .and. ieee_is_finite(dyn%cxy) .and. &
                      ieee_is_finite(dyn%cyx) .and. ieee_is_finite(dyn%cyy)
   end function kc_all_finite

end module mod_kc_canonical
