module mod_journal_center_io
   !! =====================================================================
   !! Journal center locus CSV export utilities
   !!
   !! Exports the journal center positions (ex, ey) and clearance radius to
   !! a CSV file that can be consumed by external plotting tools.
   !! =====================================================================
   use mod_kinds, only : dp, i4
   implicit none
   private

   public :: write_journal_center_locus_csv

contains

   subroutine write_journal_center_locus_csv(filename, ex, ey, clearance_rad)
      character(len=*), intent(in) :: filename
      real(dp),         intent(in) :: ex(:)
      real(dp),         intent(in) :: ey(:)
      real(dp),         intent(in) :: clearance_rad

      integer :: iu, ios, n, k
      real(dp) :: ecc_abs, ecc_ratio

      n = size(ex)

      if (n /= size(ey)) then
         error stop 'write_journal_center_locus_csv: ex and ey must have the same size.'
      end if

      if (n <= 0) then
         error stop 'write_journal_center_locus_csv: input arrays must not be empty.'
      end if

      if (clearance_rad <= 0.0_dp) then
         error stop 'write_journal_center_locus_csv: clearance_rad must be positive.'
      end if

      open(newunit=iu, file=trim(filename), status='replace', action='write', &
           form='formatted', iostat=ios)
      if (ios /= 0) then
         error stop 'write_journal_center_locus_csv: failed to open output file.'
      end if

      write(iu,'(a)') 'index,ex_m,ey_m,ecc_abs_m,ecc_ratio,clearance_rad_m'

      do k = 1, n
         ecc_abs   = sqrt(ex(k)*ex(k) + ey(k)*ey(k))
         ecc_ratio = ecc_abs / clearance_rad

         write(iu,'(i0,a,es24.16,a,es24.16,a,es24.16,a,es24.16,a,es24.16)') &
              k, ',', ex(k), ',', ey(k), ',', ecc_abs, ',', ecc_ratio, ',', clearance_rad
      end do

      close(iu)
   end subroutine write_journal_center_locus_csv

end module mod_journal_center_io
