
module mod_catalog
   !! ========================================================================
   !! HydroWEG - Catálogo de mancais com duas camadas
   !!
   !! Camada 1: dados nominais de catálogo
   !!    - diameter_mm
   !!    - length_mm
   !!    - clearance_diam_mm
   !!
   !! Camada 2: default de modelagem do solver
   !!    - lubrication_model
   !!
   !! Base atualmente suportada neste módulo:
   !!    - RENK Type E (EM/EF, RH1046 / RH1085)
   !!    - Miba ZM Center Flange Mounted Bearing (sizes 7...28)
   !!    - Miba ZR Pedestal Bearing (sizes 9...28)
   !!
   !! Regras preservadas / adotadas:
   !!    - diameter_mm e length_mm em milímetros
   !!    - geom%diameter e geom%length em metros
   !!    - clearance_diam_mm calculada pela mesma política psi_m já usada
   !!      para RENK, via clearance_from_diameter_mm(D)
   !!
   !! Convenção de catalog_code:
   !!    - RENK_<SERIES>_<SIZE-TOKEN>
   !!      ex.: RENK_EMNLB_9-80
   !!
   !!    - MIBA_<SERIES>_<SIZE-TOKEN>
   !!      ex.: MIBA_ZMNLB_11-125
   !!
   !! Para Miba ZM e ZR, neste primeiro passo, o escopo implementado cobre:
   !!    - Shape of bore / lubrication: L
   !!    - Geometry of thrust bearing: Q ou B
   !!    - Heat dissipation: N, Z, X, W, U, T
   !!
   !! Convenção adotada para length_mm:
   !!    - RENK: coluna B1 dos folhetos RH1046 / RH1085
   !!    - Miba ZM: coluna B das tabelas "ZM bearing dimensions" e
   !!      "ZM 28 bearing dimensions"
   !!    - Miba ZR: coluna B da tabela "ZR bearing dimensions"
   !!
   !! Regras de lubrication_model:
   !!    - RENK ...N... => 2 (oil bath / sump cooling)
   !!    - RENK ...Z... => 1 (forced lubrication)
   !!    - Miba ...N... => 2 (self-contained / loose oil ring / sump)
   !!    - Miba ...W... => 2 (sump resfriado, tratado como self-contained)
   !!    - Miba ...Z/X/U/T... => 1 (circulação / bomba / sistema forçado)
   !! ========================================================================
   use mod_kinds, only : dp, i4, stderr
   use mod_types, only : bearing_geom_t, solver_control_t, &
                         BORE_UNKNOWN, BORE_PLAIN_CYLINDRICAL, &
                         BORE_TWO_LOBE, BORE_FOUR_LOBE, BORE_TILTING_PAD_FIXED
   implicit none
   private

   type, public :: catalog_geom_layer_t
      real(dp) :: diameter_mm         = 0.0_dp
      real(dp) :: length_mm           = 0.0_dp
      real(dp) :: clearance_diam_mm      = 0.0_dp
      real(dp) :: heat_exchange_area_m2  = 0.0_dp
      integer(i4) :: bore_shape_class    = BORE_PLAIN_CYLINDRICAL
   end type catalog_geom_layer_t

   type, public :: catalog_model_layer_t
      integer(i4) :: lubrication_model = 2_i4
   end type catalog_model_layer_t

   type, public :: catalog_entry_t
      character(len=64)           :: code  = 'NONE'
      type(catalog_geom_layer_t)  :: geom
      type(catalog_model_layer_t) :: model
   end type catalog_entry_t

    character(len=16), parameter :: em_size_tokens(*) = [ character(len=16) :: &
       '9-80',   '9-90',   '9-100',  &
       '9S-80',  '9S-90',  '9S-100', &
       '11-90',  '11-100', '11-110', '11-125', &
       '14-125', '14-140', '14-160', '14-180', &
       '18-160', '18-180', '18-200', '18-225', &
       '22-200', '22-225', '22-250', '22-280', '22-300', &
       '28-250', '28-280', '28-300', '28-315', '28-335', '28-355' ]

    character(len=16), parameter :: ef_size_tokens(*) = [ character(len=16) :: &
       '9-80',   '9-90',   '9-100',  &
       '9S-80',  '9S-90',  '9S-100', &
       '11-90',  '11-100', '11-110', '11-125', &
       '14-125', '14-140', '14-160', '14-180', &
       '18-160', '18-180', '18-200', '18-225', &
       '22-200', '22-225', '22-250', '22-280', '22-300', &
       '28-250', '28-280', '28-300', '28-315', '28-335', '28-355' ]

   character(len=8), parameter :: em_series_tokens(*) = [ character(len=8) :: &
      'EMNLB', 'EMNLQ', 'EMZLB', 'EMZLQ' ]

   character(len=8), parameter :: ef_series_tokens(*) = [ character(len=8) :: &
      'EFNLB', 'EFNLQ', 'EFZLB', 'EFZLQ' ]

    character(len=16), parameter :: zm_size_tokens(*) = [ character(len=16) :: &
       '7-60',   '7-70',   '7-80',   &
       '9-80',   '9-90',   '9-100',  &
       '11-90',  '11-100', '11-110', '11-125', &
       '14-125', '14-140', '14-160', '14-180', &
       '18-160', '18-180', '18-200', '18-225', &
       '22-200', '22-225', '22-250', '22-280', '22-300', &
       '28-250', '28-280', '28-300', '28-315', '28-335', '28-355' ]

    character(len=16), parameter :: zr_size_tokens(*) = [ character(len=16) :: &
       '9-80',   '9-90',   '9-100',  &
       '11-90',  '11-100', '11-110', '11-125', &
       '14-125', '14-140', '14-160', '14-180', &
       '18-160', '18-180', '18-200', '18-225', &
       '22-200', '22-225', '22-250', '22-280', '22-300', &
       '28-250', '28-280', '28-300', '28-315', '28-335', '28-355' ]

   character(len=8), parameter :: zm_series_tokens(*) = [ character(len=8) :: &
      'ZMNLQ', 'ZMNLB', &
      'ZMZLQ', 'ZMZLB', &
      'ZMXLQ', 'ZMXLB', &
      'ZMWLQ', 'ZMWLB', &
      'ZMULQ', 'ZMULB', &
      'ZMTLQ', 'ZMTLB' ]

   character(len=8), parameter :: zr_series_tokens(*) = [ character(len=8) :: &
      'ZRNLQ', 'ZRNLB', &
      'ZRZLQ', 'ZRZLB', &
      'ZRXLQ', 'ZRXLB', &
      'ZRWLQ', 'ZRWLB', &
      'ZRULQ', 'ZRULB', &
      'ZRTLQ', 'ZRTLB' ]

   integer(i4), parameter :: n_renk_codes = int(size(em_series_tokens) * size(em_size_tokens) + &
                                                 size(ef_series_tokens) * size(ef_size_tokens), i4)
   integer(i4), parameter :: n_miba_codes = int(size(zm_series_tokens) * size(zm_size_tokens) + &
                                                size(zr_series_tokens) * size(zr_size_tokens), i4)
   integer(i4), parameter, public :: n_catalog_codes = n_renk_codes + n_miba_codes

   public :: apply_catalog_geometry
   public :: get_catalog_entry
   public :: get_all_catalog_codes
   public :: is_catalog_all_request
   public :: normalize_catalog_code

contains

   pure function normalize_catalog_code(value) result(normalized)
      !! Normalize catalog identifiers without locale-dependent facilities.
      !! Leading/trailing blanks are removed and ASCII a-z is mapped to A-Z.
      character(len=*), intent(in) :: value
      character(len=len(value)) :: normalized
      integer :: i, ascii_code

      normalized = adjustl(trim(value))
      do i = 1, len_trim(normalized)
         ascii_code = iachar(normalized(i:i))
         if (ascii_code >= iachar('a') .and. ascii_code <= iachar('z')) then
            normalized(i:i) = achar(ascii_code - iachar('a') + iachar('A'))
         end if
      end do
   end function normalize_catalog_code

   pure function catalog_lookup_code(value) result(code)
      !! Keep accepting the historic RENK shorthand (for example EMNLB_9-80)
      !! while using the fully-qualified canonical identifier internally.
      character(len=*), intent(in) :: value
      character(len=64) :: code
      character(len=16) :: legacy_series
      integer :: separator

      code = normalize_catalog_code(value)
      separator = index(code, '_')
      if (separator > 1 .and. index(code, 'RENK_') /= 1 .and. index(code, 'MIBA_') /= 1) then
         legacy_series = code(:separator-1)
         if (token_in_array(legacy_series, em_series_tokens) .or. &
             token_in_array(legacy_series, ef_series_tokens)) then
            code = 'RENK_' // trim(code)
         end if
      end if
   end function catalog_lookup_code

   logical function is_catalog_all_request(code) result(flag)
      character(len=*), intent(in) :: code
      character(len=64) :: token

      token = normalize_catalog_code(code)
      select case (token)
      case ('ALL', 'CATALOG_ALL', 'RENK_ALL', 'MIBA_ALL', 'ALL_CATALOG')
         flag = .true.
      case default
         flag = .false.
      end select
   end function is_catalog_all_request

   subroutine get_all_catalog_codes(codes)
      character(len=64), intent(out) :: codes(n_catalog_codes)
      integer(i4) :: i, j, k

      codes = ''
      k = 0_i4

      do i = 1, int(size(em_series_tokens), i4)
         do j = 1, int(size(em_size_tokens), i4)
            k = k + 1_i4
            codes(k) = 'RENK_' // trim(em_series_tokens(i)) // '_' // trim(em_size_tokens(j))
         end do
      end do

      do i = 1, int(size(ef_series_tokens), i4)
         do j = 1, int(size(ef_size_tokens), i4)
            k = k + 1_i4
            codes(k) = 'RENK_' // trim(ef_series_tokens(i)) // '_' // trim(ef_size_tokens(j))
         end do
      end do

      do i = 1, int(size(zm_series_tokens), i4)
         do j = 1, int(size(zm_size_tokens), i4)
            k = k + 1_i4
            codes(k) = 'MIBA_' // trim(zm_series_tokens(i)) // '_' // trim(zm_size_tokens(j))
         end do
      end do

      do i = 1, int(size(zr_series_tokens), i4)
         do j = 1, int(size(zr_size_tokens), i4)
            k = k + 1_i4
            codes(k) = 'MIBA_' // trim(zr_series_tokens(i)) // '_' // trim(zr_size_tokens(j))
         end do
      end do
   end subroutine get_all_catalog_codes

   subroutine apply_catalog_geometry(geom, ctrl)
      type(bearing_geom_t), intent(inout)             :: geom
      type(solver_control_t), intent(inout), optional :: ctrl
      type(catalog_entry_t) :: entry
      logical :: found
      character(len=64) :: original_code, normalized_code

      original_code = geom%catalog_code
      normalized_code = normalize_catalog_code(original_code)

      if (len_trim(normalized_code) == 0 .or. trim(normalized_code) == 'NONE') then
         geom%catalog_code = 'NONE'
         call retain_manual_geometry(geom)
         if (present(ctrl)) then
            write(stderr,'(a,i0,a)') '[INFO] Catalog: catalog_code absent; using explicit/default geometry and lubrication_model=', &
                                     ctrl%lubrication_model, '.'
         else
            write(stderr,'(a)') '[INFO] Catalog: catalog_code absent; using explicit/default geometry.'
         end if
         return
      end if

      if (is_catalog_all_request(normalized_code)) then
         geom%catalog_code = normalized_code
         call retain_manual_geometry(geom)
         write(stderr,'(a,a,a)') '[INFO] Catalog: request "', trim(normalized_code), &
                                  '" is a catalog-list selector, not a bearing entry; using explicit/default geometry.'
         return
      end if

      call get_catalog_entry(normalized_code, entry, found)

      if (.not. found) then
         write(stderr,'(a)') 'FATAL [CATALOG]: catalog_code was provided but no catalog entry matched.'
         write(stderr,'(a,a,a)') '  Original value   : "', trim(original_code), '"'
         write(stderr,'(a,a,a)') '  Normalized value : "', trim(normalized_code), '"'
         call report_catalog_suggestions(normalized_code)
         write(stderr,'(a)') '  No geometry or lubrication defaults were applied.'
         error stop 2
      end if

      geom%catalog_code               = entry%code
      geom%diameter                   = entry%geom%diameter_mm / 1000.0_dp
      geom%length                     = entry%geom%length_mm   / 1000.0_dp
      geom%clearance_catalog_cold_rad = 0.5_dp * entry%geom%clearance_diam_mm / 1000.0_dp
      geom%clearance_cold_rad         = geom%clearance_catalog_cold_rad
      geom%radius                     = 0.5_dp * geom%diameter
      geom%clearance_rad              = geom%clearance_cold_rad
      geom%bore_shape_class           = entry%geom%bore_shape_class
      geom%heat_exchange_area_m2      = entry%geom%heat_exchange_area_m2

      ! SBCalc-aligned default: use DIN 31698 midband clearance CD=(CDmin+CDmax)/2.
      ! User can override via clearance_policy in the namelist.
      if (len_trim(geom%clearance_policy) == 0) geom%clearance_policy = 'din_midband'

      if (present(ctrl)) then
         ! Catalog lubrication is authoritative whenever a catalog entry is selected.
         ! Without a catalog entry, the explicit/default control value is retained.
         ctrl%lubrication_model = entry%model%lubrication_model
         write(stderr,'(a,a,a,a,a,i0,a)') '[INFO] Catalog: original="', trim(original_code), &
              '" normalized="', trim(normalized_code), '" matched="' // trim(entry%code) // &
              '"; properties loaded, lubrication_model=', ctrl%lubrication_model, '.'
      else
         write(stderr,'(a,a,a,a,a)') '[INFO] Catalog: original="', trim(original_code), &
              '" normalized="', trim(normalized_code), '" matched="' // trim(entry%code) // '"; properties loaded.'
      end if
   end subroutine apply_catalog_geometry

   subroutine retain_manual_geometry(geom)
      type(bearing_geom_t), intent(inout) :: geom

      geom%radius = geom%diameter * 0.5_dp
      geom%clearance_catalog_cold_rad = geom%clearance_cold_rad
      geom%clearance_rad = geom%clearance_cold_rad
      if (len_trim(geom%clearance_policy) == 0) geom%clearance_policy = 'catalog_cd_validate'
   end subroutine retain_manual_geometry

   subroutine report_catalog_suggestions(code)
      character(len=*), intent(in) :: code
      character(len=64) :: codes(n_catalog_codes), lookup_code
      character(len=64) :: best_codes(3), displaced_code
      integer :: best_distance(3), distance, displaced_distance
      integer :: i, j, threshold

      call get_all_catalog_codes(codes)
      lookup_code = catalog_lookup_code(code)
      best_codes = ''
      best_distance = huge(1)

      do i = 1, n_catalog_codes
         distance = edit_distance(trim(lookup_code), trim(codes(i)))
         do j = 1, size(best_codes)
            if (distance < best_distance(j)) then
               displaced_distance = best_distance(j)
               displaced_code = best_codes(j)
               best_distance(j) = distance
               best_codes(j) = codes(i)
               distance = displaced_distance
               codes(i) = displaced_code
            end if
         end do
      end do

      threshold = max(2, len_trim(lookup_code) / 5)
      if (best_distance(1) <= threshold) then
         write(stderr,'(a)') '  Did you mean:'
         do i = 1, size(best_codes)
            if (best_distance(i) <= threshold) write(stderr,'(a,a)') '    - ', trim(best_codes(i))
         end do
      end if
   end subroutine report_catalog_suggestions

   pure integer function edit_distance(left, right) result(distance)
      character(len=*), intent(in) :: left, right
      integer :: previous(0:len(right)), current(0:len(right))
      integer :: i, j, substitution_cost

      do j = 0, len(right)
         previous(j) = j
      end do
      do i = 1, len(left)
         current(0) = i
         do j = 1, len(right)
            substitution_cost = merge(0, 1, left(i:i) == right(j:j))
            current(j) = min(current(j-1) + 1, previous(j) + 1, previous(j-1) + substitution_cost)
         end do
         previous = current
      end do
      distance = previous(len(right))
   end function edit_distance

   subroutine get_catalog_entry(code_in, entry, found)
      character(len=*),      intent(in)  :: code_in
      type(catalog_entry_t), intent(out) :: entry
      logical,               intent(out) :: found

      character(len=64) :: code
      character(len=16) :: family
      character(len=16) :: series
      character(len=16) :: size_token
      logical :: ok

      entry = catalog_entry_t()
      found = .false.

      code = catalog_lookup_code(code_in)
      if (len_trim(code) == 0) code = 'NONE'

      if (code == 'NONE' .or. is_catalog_all_request(code)) return

      call split_catalog_code(code, family, series, size_token, ok)
      if (.not. ok) return
      if (.not. is_supported_series(family, series)) return

      entry%code = code

      select case (trim(normalize_catalog_code(family)))
      case ('RENK')
         call set_geom_from_renk_size_token(size_token, entry%geom, found)
      case ('MIBA')
         select case (series(1:2))
         case ('ZM')
            call set_geom_from_miba_zm_size_token(size_token, entry%geom, found)
         case ('ZR')
            call set_geom_from_miba_zr_size_token(size_token, entry%geom, found)
         case default
            found = .false.
         end select
      case default
         found = .false.
      end select
      if (.not. found) return

      entry%geom%bore_shape_class       = infer_bore_shape_class(series)
      entry%model%lubrication_model     = infer_lubrication_model(series)
   end subroutine get_catalog_entry

   subroutine split_catalog_code(code, family, series, size_token, ok)
      character(len=*),  intent(in)  :: code
      character(len=16), intent(out) :: family
      character(len=16), intent(out) :: series
      character(len=16), intent(out) :: size_token
      logical,           intent(out) :: ok

      character(len=64) :: token
      integer :: p

      token = normalize_catalog_code(code)
      family = ''
      series = ''
      size_token = ''
      ok = .false.

      if (index(token, 'RENK_') == 1) then
         family = 'RENK'
         token = token(6:)
      else if (index(token, 'MIBA_') == 1) then
         family = 'MIBA'
         token = token(6:)
      else
         return
      end if

      p = index(token, '_')
      if (p <= 1) return

      series     = adjustl(trim(token(:p-1)))
      size_token = adjustl(trim(token(p+1:)))
      ok = .true.
   end subroutine split_catalog_code

   logical function is_supported_series(family, series) result(flag)
      character(len=*), intent(in) :: family
      character(len=*), intent(in) :: series

      select case (trim(normalize_catalog_code(family)))
      case ('RENK')
         flag = token_in_array(series, em_series_tokens) .or. token_in_array(series, ef_series_tokens)
      case ('MIBA')
         flag = token_in_array(series, zm_series_tokens) .or. token_in_array(series, zr_series_tokens)
      case default
         flag = .false.
      end select
   end function is_supported_series

   pure logical function token_in_array(token, arr) result(found)
      character(len=*), intent(in) :: token
      character(len=*), intent(in) :: arr(:)
      integer :: i

      found = .false.
      do i = 1, size(arr)
         if (trim(normalize_catalog_code(token)) == trim(normalize_catalog_code(arr(i)))) then
            found = .true.
            exit
         end if
      end do
   end function token_in_array

   integer(i4) function infer_lubrication_model(series) result(model)
      character(len=*), intent(in) :: series
      character(len=1) :: heat_token

      model = 2_i4
      if (len_trim(series) < 3) return

      ! Convenção unificada:
      !   posição 3 da série = token de dissipação / alimentação.
      !   RENK: N -> sump ; Z -> forced
      !   Miba: N/W -> sump/self-contained ; Z/X/U/T -> forced
      heat_token = normalize_catalog_code(series(3:3))

      select case (heat_token)
      case ('N')
         model = 2_i4
      case ('W')
         model = 2_i4
      case ('Z', 'X', 'U', 'T')
         model = 1_i4
      case default
         model = 2_i4
      end select
   end function infer_lubrication_model

   integer(i4) function infer_bore_shape_class(series) result(bore_class)
      character(len=*), intent(in) :: series
      character(len=1) :: bore_token

      bore_class = BORE_UNKNOWN
      if (len_trim(series) < 4) then
         bore_class = BORE_PLAIN_CYLINDRICAL
         return
      end if

      bore_token = normalize_catalog_code(series(4:4))

      select case (bore_token)
      case ('C', 'L', 'F')
         bore_class = BORE_PLAIN_CYLINDRICAL
      case ('Y')
         bore_class = BORE_TWO_LOBE
      case ('V')
         bore_class = BORE_FOUR_LOBE
      case ('K')
         bore_class = BORE_TILTING_PAD_FIXED
      case default
         bore_class = BORE_PLAIN_CYLINDRICAL
      end select
   end function infer_bore_shape_class

    pure real(dp) function renk_heat_area_m2(size_token) result(area)
       character(len=*), intent(in) :: size_token

       select case (trim(normalize_catalog_code(size_token)))
       case ('9-80', '9-90', '9-100')
          area = 377566.47e-6_dp
       case ('9S-80', '9S-90', '9S-100')
          area = 0.52_dp
       case ('11-90', '11-100', '11-110', '11-125')
          area = 0.49_dp
       case ('14-125', '14-140', '14-160', '14-180')
          area = 0.95_dp
       case ('18-160', '18-180', '18-200', '18-225')
          area = 1.21_dp
       case ('22-200', '22-225', '22-250', '22-280', '22-300')
          area = 1.45_dp
       case ('28-250', '28-280', '28-300', '28-315', '28-335', '28-355')
          area = 2.40_dp
       case default
          area = 0.0_dp
       end select
    end function renk_heat_area_m2

     subroutine set_geom_from_renk_size_token(size_token, geom_layer, found)
       character(len=*),           intent(in)  :: size_token
       type(catalog_geom_layer_t), intent(out) :: geom_layer
       logical,                    intent(out) :: found

       real(dp) :: d_mm, l_mm

       geom_layer = catalog_geom_layer_t()
       found = .true.

       select case (trim(normalize_catalog_code(size_token)))
       ! -----------------------------------------------------------------
       ! Série EM - RH1046 / Série EF - RH1085
       ! Coluna mapeada em length_mm: B1
       ! Folga fria: clearance_diam_mm = psi_m(plain cylindrical bore) * D / 1000
       ! com psi_m tomado da coluna de velocidade >10...25 m/s.
       ! -----------------------------------------------------------------
       case ('9-80')
          d_mm =  80.0_dp ; l_mm =  61.4_dp
       case ('9-90')
          d_mm =  90.0_dp ; l_mm =  61.4_dp
       case ('9-100')
          d_mm = 100.0_dp ; l_mm =  65.0_dp

       case ('9S-80')
          d_mm =  80.0_dp ; l_mm =  61.4_dp
       case ('9S-90')
          d_mm =  90.0_dp ; l_mm =  61.4_dp
       case ('9S-100')
          d_mm = 100.0_dp ; l_mm =  65.0_dp

       case ('11-90')
          d_mm =  90.0_dp ; l_mm =  81.4_dp
       case ('11-100')
          d_mm = 100.0_dp ; l_mm =  81.4_dp
       case ('11-110')
          d_mm = 110.0_dp ; l_mm =  81.4_dp
       case ('11-125')
          d_mm = 125.0_dp ; l_mm =  85.0_dp

      case ('14-125')
         d_mm = 125.0_dp ; l_mm = 105.4_dp
      case ('14-140')
         d_mm = 140.0_dp ; l_mm = 105.4_dp
      case ('14-160')
         d_mm = 160.0_dp ; l_mm = 106.4_dp
      case ('14-180')
         d_mm = 180.0_dp ; l_mm = 106.4_dp

      case ('18-160')
         d_mm = 160.0_dp ; l_mm = 135.7_dp
      case ('18-180')
         d_mm = 180.0_dp ; l_mm = 135.7_dp
      case ('18-200')
         d_mm = 200.0_dp ; l_mm = 140.4_dp
      case ('18-225')
         d_mm = 225.0_dp ; l_mm = 140.4_dp

      case ('22-200')
         d_mm = 200.0_dp ; l_mm = 168.5_dp
      case ('22-225')
         d_mm = 225.0_dp ; l_mm = 168.5_dp
      case ('22-250')
         d_mm = 250.0_dp ; l_mm = 175.7_dp
      case ('22-280')
         d_mm = 280.0_dp ; l_mm = 175.7_dp
      case ('22-300')
         d_mm = 300.0_dp ; l_mm = 175.7_dp

      case ('28-250')
         d_mm = 250.0_dp ; l_mm = 213.2_dp
      case ('28-280')
         d_mm = 280.0_dp ; l_mm = 213.2_dp
      case ('28-300')
         d_mm = 300.0_dp ; l_mm = 218.5_dp
      case ('28-315')
         d_mm = 315.0_dp ; l_mm = 218.5_dp
      case ('28-335')
         d_mm = 335.0_dp ; l_mm = 218.5_dp
      case ('28-355')
         d_mm = 355.0_dp ; l_mm = 218.5_dp

      case default
         found = .false.
         return
      end select

       call set_geom(geom_layer, d_mm, l_mm, clearance_from_diameter_mm(d_mm))
       geom_layer%heat_exchange_area_m2 = renk_heat_area_m2(size_token)
    end subroutine set_geom_from_renk_size_token

   subroutine set_geom_from_miba_zm_size_token(size_token, geom_layer, found)
      character(len=*),           intent(in)  :: size_token
      type(catalog_geom_layer_t), intent(out) :: geom_layer
      logical,                    intent(out) :: found

      real(dp) :: d_mm, l_mm

      geom_layer = catalog_geom_layer_t()
      found = .true.

      select case (trim(normalize_catalog_code(size_token)))
      ! -----------------------------------------------------------------
      ! Miba ZM Center Flange Mounted Bearing
      ! Coluna mapeada em length_mm: B
      ! Tabelas usadas:
      !   - "ZM bearing dimensions"
      !   - "ZM 28 bearing dimensions"
      !
      ! Observação:
      !   o catálogo Miba usa D(H7) como diâmetro nominal do mancal.
      !   Aqui ele é mapeado diretamente para o D usado pelo solver.
      ! -----------------------------------------------------------------
      case ('7-60')
         d_mm =  60.0_dp ; l_mm =  50.0_dp
      case ('7-70')
         d_mm =  70.0_dp ; l_mm =  50.0_dp
      case ('7-80')
         d_mm =  80.0_dp ; l_mm =  50.0_dp

      case ('9-80')
         d_mm =  80.0_dp ; l_mm =  61.4_dp
      case ('9-90')
         d_mm =  90.0_dp ; l_mm =  61.4_dp
       case ('9-100')
          d_mm = 100.0_dp ; l_mm =  65.0_dp

       case ('11-90')
          d_mm =  90.0_dp ; l_mm =  81.4_dp
       case ('11-100')
          d_mm = 100.0_dp ; l_mm =  81.4_dp
       case ('11-110')
          d_mm = 110.0_dp ; l_mm =  81.4_dp
       case ('11-125')
          d_mm = 125.0_dp ; l_mm =  85.0_dp

       case ('14-125')
          d_mm = 125.0_dp ; l_mm = 105.4_dp
       case ('14-140')
          d_mm = 140.0_dp ; l_mm = 105.4_dp
       case ('14-160')
          d_mm = 160.0_dp ; l_mm = 106.4_dp
       case ('14-180')
          d_mm = 180.0_dp ; l_mm = 106.4_dp

       case ('18-160')
          d_mm = 160.0_dp ; l_mm = 135.7_dp
       case ('18-180')
          d_mm = 180.0_dp ; l_mm = 135.7_dp
       case ('18-200')
          d_mm = 200.0_dp ; l_mm = 140.4_dp
       case ('18-225')
          d_mm = 225.0_dp ; l_mm = 140.4_dp

       case ('22-200')
          d_mm = 200.0_dp ; l_mm = 168.5_dp
       case ('22-225')
          d_mm = 225.0_dp ; l_mm = 168.5_dp
       case ('22-250')
          d_mm = 250.0_dp ; l_mm = 175.7_dp
       case ('22-280')
          d_mm = 280.0_dp ; l_mm = 175.7_dp
       case ('22-300')
          d_mm = 300.0_dp ; l_mm = 175.7_dp

       case ('28-250')
          d_mm = 250.0_dp ; l_mm = 213.2_dp
       case ('28-280')
          d_mm = 280.0_dp ; l_mm = 213.2_dp
       case ('28-300')
          d_mm = 300.0_dp ; l_mm = 218.5_dp
       case ('28-315')
          d_mm = 315.0_dp ; l_mm = 218.5_dp
       case ('28-335')
          d_mm = 335.0_dp ; l_mm = 218.5_dp
       case ('28-355')
          d_mm = 355.0_dp ; l_mm = 218.5_dp

       case default
          found = .false.
          return
       end select

       call set_geom(geom_layer, d_mm, l_mm, clearance_from_diameter_mm(d_mm))
    end subroutine set_geom_from_miba_zm_size_token

   subroutine set_geom_from_miba_zr_size_token(size_token, geom_layer, found)
      character(len=*),           intent(in)  :: size_token
      type(catalog_geom_layer_t), intent(out) :: geom_layer
      logical,                    intent(out) :: found

      real(dp) :: d_mm, l_mm

      geom_layer = catalog_geom_layer_t()
      found = .true.

      select case (trim(normalize_catalog_code(size_token)))
      ! -----------------------------------------------------------------
      ! Miba ZR Pedestal Bearing
      ! Coluna mapeada em length_mm: B
      ! Tabela usada:
      !   - "ZR bearing dimensions"
      !
      ! Observação:
      !   o catálogo Miba usa D(H7) como diâmetro nominal do mancal.
      !   Aqui ele é mapeado diretamente para o D usado pelo solver.
      ! -----------------------------------------------------------------
      case ('9-80')
         d_mm =  80.0_dp ; l_mm =  61.4_dp
      case ('9-90')
         d_mm =  90.0_dp ; l_mm =  61.4_dp
       case ('9-100')
          d_mm = 100.0_dp ; l_mm =  65.0_dp

       case ('11-90')
          d_mm =  90.0_dp ; l_mm =  81.4_dp
       case ('11-100')
          d_mm = 100.0_dp ; l_mm =  81.4_dp
       case ('11-110')
          d_mm = 110.0_dp ; l_mm =  81.4_dp
       case ('11-125')
          d_mm = 125.0_dp ; l_mm =  85.0_dp

       case ('14-125')
          d_mm = 125.0_dp ; l_mm = 105.4_dp
       case ('14-140')
          d_mm = 140.0_dp ; l_mm = 105.4_dp
       case ('14-160')
          d_mm = 160.0_dp ; l_mm = 106.4_dp
       case ('14-180')
          d_mm = 180.0_dp ; l_mm = 106.4_dp

       case ('18-160')
          d_mm = 160.0_dp ; l_mm = 135.7_dp
       case ('18-180')
          d_mm = 180.0_dp ; l_mm = 135.7_dp
       case ('18-200')
          d_mm = 200.0_dp ; l_mm = 140.4_dp
       case ('18-225')
          d_mm = 225.0_dp ; l_mm = 140.4_dp

       case ('22-200')
          d_mm = 200.0_dp ; l_mm = 168.5_dp
       case ('22-225')
          d_mm = 225.0_dp ; l_mm = 168.5_dp
       case ('22-250')
          d_mm = 250.0_dp ; l_mm = 175.7_dp
       case ('22-280')
          d_mm = 280.0_dp ; l_mm = 175.7_dp
       case ('22-300')
          d_mm = 300.0_dp ; l_mm = 175.7_dp

       case ('28-250')
          d_mm = 250.0_dp ; l_mm = 213.2_dp
       case ('28-280')
          d_mm = 280.0_dp ; l_mm = 213.2_dp
       case ('28-300')
          d_mm = 300.0_dp ; l_mm = 218.5_dp
       case ('28-315')
          d_mm = 315.0_dp ; l_mm = 218.5_dp
       case ('28-335')
          d_mm = 335.0_dp ; l_mm = 218.5_dp
       case ('28-355')
          d_mm = 355.0_dp ; l_mm = 218.5_dp

       case default
          found = .false.
          return
       end select

       call set_geom(geom_layer, d_mm, l_mm, clearance_from_diameter_mm(d_mm))
    end subroutine set_geom_from_miba_zr_size_token

   pure real(dp) function clearance_from_diameter_mm(diameter_mm) result(cd_mm)
      real(dp), intent(in) :: diameter_mm
      real(dp) :: psi_per_mille

      ! Tabela completa de psi_m, plain cylindrical bore,
      ! adotando a coluna v > 10 ... 25 m/s:
      !   D <= 100 mm        -> psi_m = 1.90 o/oo
      !   100 < D <= 250 mm  -> psi_m = 1.60 o/oo
      !   250 < D <= 500 mm  -> psi_m = 1.32 o/oo
      !
      ! Relação geométrica usada:
      !   psi_m = (c_rad / r) * 1000
      !   clearance_diam = 2*c_rad = psi_m * D / 1000
      if (diameter_mm <= 100.0_dp) then
         psi_per_mille = 1.90_dp
      else if (diameter_mm <= 250.0_dp) then
         psi_per_mille = 1.60_dp
      else
         psi_per_mille = 1.32_dp
      end if

      cd_mm = psi_per_mille * diameter_mm / 1000.0_dp
   end function clearance_from_diameter_mm

   subroutine set_geom(geom_layer, diameter_mm, length_mm, clearance_diam_mm, bore_shape_class)
      type(catalog_geom_layer_t), intent(out) :: geom_layer
      real(dp), intent(in) :: diameter_mm, length_mm, clearance_diam_mm
      integer(i4), intent(in), optional :: bore_shape_class

      geom_layer%diameter_mm       = diameter_mm
      geom_layer%length_mm         = length_mm
      geom_layer%clearance_diam_mm = clearance_diam_mm
      geom_layer%bore_shape_class  = BORE_PLAIN_CYLINDRICAL
      if (present(bore_shape_class)) geom_layer%bore_shape_class = bore_shape_class
   end subroutine set_geom

end module mod_catalog
