module mod_validation
   !! ========================================================================
   !! HydroBear - Validacao de entradas (qualificacao cientifica, P0.4)
   !!
   !! Todas as entradas fisicas e numericas sao verificadas ANTES de qualquer
   !! grandeza derivada, montagem ou divisao.  Entradas invalidas terminam a
   !! execucao com erro controlado:
   !!
   !!     INPUT_INVALID|<codigo>|<mensagem>          (stdout e stderr)
   !!     codigo de saida do processo = 2
   !!
   !! Nenhuma geometria invalida e substituida por valores arbitrarios.
   !! Os testes usam ieee_is_finite antes de qualquer comparacao, de modo que
   !! NaN/Infinity nao disparam traps IEEE (build Debug com -ffpe-trap).
   !! ========================================================================
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use mod_kinds, only : dp, i4, stdout, stderr
   implicit none
   private

   integer, parameter, public :: exit_code_invalid_input = 2

   !! Sentinela de "valor nao informado" para vetores de varredura.
   real(dp), parameter, public :: not_provided = -8.765432109876543e300_dp

   !! Limites de recursos (malha) do executavel cientifico.
   integer(i4), parameter, public :: max_ntheta = 2048_i4
   integer(i4), parameter, public :: max_nz     = 512_i4

   integer, save :: n_errors = 0

   public :: validation_reset
   public :: validation_fail
   public :: validation_error_count
   public :: validation_finish
   public :: check_positive
   public :: check_finite
   public :: check_range
   public :: is_provided
   public :: validate_geometry_si

contains

   subroutine validation_reset()
      n_errors = 0
   end subroutine validation_reset


   integer function validation_error_count() result(n)
      n = n_errors
   end function validation_error_count


   subroutine validation_fail(code, message)
      character(len=*), intent(in) :: code, message
      n_errors = n_errors + 1
      write(stdout,'(a,a,a,a)') 'INPUT_INVALID|', trim(code), '|', trim(message)
      write(stderr,'(a,a,a,a)') 'INPUT_INVALID|', trim(code), '|', trim(message)
   end subroutine validation_fail


   subroutine validation_finish()
      !! Encerra com codigo 2 se houve qualquer erro de validacao.
      if (n_errors > 0) then
         write(stdout,'(a,i0,a)') 'INPUT_INVALID|SUMMARY|', n_errors, ' invalid input(s); no calculation was performed.'
         flush(stdout)
         flush(stderr)
         stop exit_code_invalid_input
      end if
   end subroutine validation_finish


   pure logical function is_provided(x)
      real(dp), intent(in) :: x
      is_provided = .true.
      if (ieee_is_finite(x)) is_provided = (x /= not_provided)
   end function is_provided


   subroutine check_finite(code, name, x, ok)
      character(len=*), intent(in) :: code, name
      real(dp),         intent(in) :: x
      logical, optional, intent(out) :: ok
      logical :: good
      good = ieee_is_finite(x)
      if (.not. good) call validation_fail(code, trim(name)//' must be finite (NaN/Infinity rejected).')
      if (present(ok)) ok = good
   end subroutine check_finite


   subroutine check_positive(code, name, x, ok)
      character(len=*), intent(in) :: code, name
      real(dp),         intent(in) :: x
      logical, optional, intent(out) :: ok
      logical :: good
      character(len=32) :: buf
      good = ieee_is_finite(x)
      if (.not. good) then
         call validation_fail(code, trim(name)//' must be finite (NaN/Infinity rejected).')
      else if (x <= 0.0_dp) then
         good = .false.
         write(buf,'(es12.4)') x
         call validation_fail(code, trim(name)//' must be > 0; got '//trim(adjustl(buf))//'.')
      end if
      if (present(ok)) ok = good
   end subroutine check_positive


   subroutine check_range(code, name, x, lo, hi, ok)
      !! Exige lo < x < hi (limites exclusivos).
      character(len=*), intent(in) :: code, name
      real(dp),         intent(in) :: x, lo, hi
      logical, optional, intent(out) :: ok
      logical :: good
      character(len=32) :: bx, bl, bh
      good = ieee_is_finite(x)
      if (.not. good) then
         call validation_fail(code, trim(name)//' must be finite (NaN/Infinity rejected).')
      else if (x <= lo .or. x >= hi) then
         good = .false.
         write(bx,'(es12.4)') x
         write(bl,'(es12.4)') lo
         write(bh,'(es12.4)') hi
         call validation_fail(code, trim(name)//' out of range; got '//trim(adjustl(bx))// &
                              ', required ('//trim(adjustl(bl))//', '//trim(adjustl(bh))//').')
      end if
      if (present(ok)) ok = good
   end subroutine check_range


   subroutine validate_geometry_si(diameter, length, clearance_rad, ex, ey, context)
      !! Verificacao final em SI das grandezas usadas pelo nucleo (apos catalogo,
      !! politica de folga DIN e expansao termica).  c_r > 0, c_r < R e, quando
      !! a posicao e fisica (nao apenas semente), h_min = c_r - |e| > 0.
      real(dp),         intent(in) :: diameter, length, clearance_rad, ex, ey
      character(len=*), intent(in) :: context
      logical :: ok_d, ok_l, ok_c, ok_e
      real(dp) :: e

      call check_positive('GEOMETRY_DIAMETER', trim(context)//': diameter [m]', diameter, ok_d)
      call check_positive('GEOMETRY_LENGTH', trim(context)//': length [m]', length, ok_l)
      call check_positive('GEOMETRY_CLEARANCE', trim(context)//': radial clearance [m]', clearance_rad, ok_c)
      if (ok_d .and. ok_c) then
         if (clearance_rad >= 0.5_dp * diameter) then
            call validation_fail('GEOMETRY_CLEARANCE', trim(context)//': radial clearance must be smaller than the journal radius.')
         end if
      end if
      ok_e = ieee_is_finite(ex) .and. ieee_is_finite(ey)
      if (.not. ok_e) then
         call validation_fail('GEOMETRY_ECCENTRICITY', trim(context)//': eccentricity must be finite.')
      else if (ok_c) then
         e = sqrt(ex * ex + ey * ey)
         if (e >= clearance_rad) then
            call validation_fail('GEOMETRY_ECCENTRICITY', trim(context)// &
                                 ': eccentricity outside the clearance circle (h_min <= 0).')
         end if
      end if
   end subroutine validate_geometry_si

end module mod_validation
