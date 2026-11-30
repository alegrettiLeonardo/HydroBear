module mod_types
   !! ========================================================================
   !! WEG_jb - Main derived types
   !!
   !! Multi-case operating support:
   !!   - up to max_operating_cases operating points can be read from namelist
   !!   - scalar fields (speed_rpm, load_x, load_y) represent the CURRENT case
   !!   - vector fields store the full sweep definition
   !! ========================================================================
   use mod_kinds,     only : dp, i4
   use mod_constants, only : zero, one, pa_atm, default_tol, default_max_iter
   implicit none
   private

   integer(i4), parameter, public :: max_operating_cases = 100

   public :: bearing_geom_t
   public :: operating_cond_t
   public :: oil_prop_t
   public :: mesh_t
   public :: solid_thermal_t
   public :: solver_control_t
   public :: film_state_t
   public :: performance_results_t
   public :: dynamic_coeffs_t
   public :: energy_balance_t

   integer(i4), parameter, public :: BORE_UNKNOWN = 0_i4
   integer(i4), parameter, public :: BORE_PLAIN_CYLINDRICAL = 1_i4
   integer(i4), parameter, public :: BORE_TWO_LOBE = 2_i4
   integer(i4), parameter, public :: BORE_FOUR_LOBE = 3_i4
   integer(i4), parameter, public :: BORE_TILTING_PAD_ADJUSTABLE = 4_i4
   integer(i4), parameter, public :: BORE_TILTING_PAD_FIXED = 5_i4

   type :: bearing_geom_t
      real(dp) :: diameter        = 0.100_dp
      real(dp) :: radius          = 0.050_dp
      real(dp) :: length          = 0.100_dp
      real(dp) :: clearance_rad      = 100.0e-6_dp
      real(dp) :: clearance_cold_rad = 100.0e-6_dp
      character(len=64) :: catalog_code = 'NONE'
      real(dp) :: pad_arc_deg     = 120.0_dp
      integer(i4) :: n_pads       = 2
      ! Rodada 8 / P0.4: rotacao rigida do padrao sulco/sapata [graus, no sentido de theta crescente = sentido de
      ! rotacao].  Sulcos centrados em pad_offset_deg + k*360/n_pads.  0 = historico (sulcos nas juncoes 0/180 graus).
      real(dp) :: pad_offset_deg  = zero
      real(dp) :: preload         = zero
      real(dp) :: offset_factor   = zero
      real(dp) :: roughness_rq    = zero
      real(dp) :: eccentricity_x  = zero
      real(dp) :: eccentricity_y  = zero
      real(dp) :: misalign_x      = zero
      real(dp) :: misalign_y      = zero
      integer(i4) :: bore_shape_class = BORE_UNKNOWN
      logical     :: use_din_clearance = .true.
      character(len=32) :: clearance_policy = 'catalog_cd_validate'
      real(dp) :: clearance_catalog_cold_rad = 100.0e-6_dp
      real(dp) :: din_ref_speed_rpm = -1.0_dp
      real(dp) :: din_ref_surface_speed = -1.0_dp
      real(dp) :: psim_ref_din = -1.0_dp
      real(dp) :: cd_min_din_mm = -1.0_dp
      real(dp) :: cd_max_din_mm = -1.0_dp
      logical  :: din_reference_found = .false.
      logical  :: din_cd_range_found = .false.
      logical  :: din_clearance_in_range = .false.
      real(dp) :: heat_exchange_area_m2 = 0.0_dp
   end type bearing_geom_t

   type :: operating_cond_t
      ! ---- current operating point (scalar) ----
      real(dp) :: speed_rpm       = 3000.0_dp
      real(dp) :: omega           = zero
      real(dp) :: load_x          = zero
      real(dp) :: load_y          = 1000.0_dp
      real(dp) :: p_inlet         = pa_atm
      real(dp) :: p_outlet        = pa_atm
      real(dp) :: t_inlet         = 313.15_dp
      real(dp) :: t_amb           = 313.15_dp
      real(dp) :: supply_flow     = zero
      real(dp) :: ecc_dot_x       = zero
      real(dp) :: ecc_dot_y       = zero
      logical  :: forced_lubrication = .false.

      ! ---- multi-case sweep definition ----
      integer(i4) :: n_cases = 1
      real(dp)    :: speed_rpm_vec(max_operating_cases) = 0.0_dp
      real(dp)    :: load_x_vec(max_operating_cases)    = 0.0_dp
      real(dp)    :: load_y_vec(max_operating_cases)    = 0.0_dp

      ! ---- SBCalc-style steady-state design speed (N0). Negative => use din_ref ----
      real(dp)    :: design_speed_rpm = -1.0_dp
   end type operating_cond_t

   type :: oil_prop_t
      character(len=32) :: name   = 'ISO_VG_GENERIC'
      real(dp) :: mu_ref          = 2.0e-2_dp
      real(dp) :: rho_ref         = 860.0_dp
      real(dp) :: cp_ref          = 2000.0_dp
      real(dp) :: k_ref           = 0.13_dp
      real(dp) :: t_ref           = 313.15_dp
      real(dp) :: beta_mu         = 2.5e-2_dp
      real(dp) :: beta_rho        = 7.0e-4_dp
      real(dp) :: mu_min          = 1.0e-4_dp
      real(dp) :: rho_min         = 600.0_dp

      ! ---- SBCalc-style selection metadata (does not alter physics) ----
      character(len=16) :: selection = 'manual'   ! 'manual' | 'automatic' | 'different'
      integer(i4)       :: iso_vg    = -1_i4
      real(dp)          :: eta0_mpas = -1.0_dp
      real(dp)          :: t0_c      = -1.0_dp
      real(dp)          :: eta1_mpas = -1.0_dp
      real(dp)          :: t1_c      = -1.0_dp
      ! ---- Rodada 5 / P0.5: pontos de referencia rastreaveis da lei de Walther [cSt] ----
      real(dp)          :: nu40_cst  = -1.0_dp
      real(dp)          :: nu100_cst = -1.0_dp
   end type oil_prop_t

   type :: mesh_t
      real(dp)    :: pad_arc_discrete_deg = zero   !! arco por sapata efetivamente representado pela mascara [graus]
      real(dp)    :: pad_leading_edge_deg = zero   !! borda de entrada (face) da 1a sapata na malha [graus]
      integer(i4) :: ntheta = 121
      integer(i4) :: nz     = 31
      real(dp)    :: dtheta = zero
      real(dp)    :: dz     = zero
      real(dp), allocatable :: theta(:)
      real(dp), allocatable :: z(:)
      real(dp), allocatable :: cos_theta(:)  !! cached cos(theta)
      real(dp), allocatable :: sin_theta(:)  !! cached sin(theta)
      logical,  allocatable :: active(:,:)
   end type mesh_t

   type :: solid_thermal_t
      real(dp) :: shell_thickness    = 0.020_dp
      real(dp) :: shell_conductivity = 46.0_dp
      real(dp) :: h_ext              = 10.0_dp
      real(dp) :: t_amb              = 313.15_dp
      real(dp) :: wall_relax         = 0.50_dp
      logical  :: use_external_convection = .true.
      logical  :: verbose            = .false.
      real(dp) :: r_cond_eq          = zero
      real(dp) :: r_conv_eq          = zero
      real(dp) :: r_total_eq         = zero
      real(dp) :: h_equiv            = zero
      ! ---- Gate I1: SBCalc-style electrically-insulated spherical seating ----
      ! When .true., the effective housing-to-ambient conductance is reduced
      ! by `insulated_heat_transfer_factor` in (0, 1]. Default: .false. so
      ! existing cases are bitwise reproducible.
      logical  :: bearing_insulated              = .false.
      real(dp) :: insulated_heat_transfer_factor = 0.70_dp
      logical  :: use_catalog_heat_area          = .false.
      real(dp) :: heat_area_factor               = 1.0_dp
      ! ---- Rodada 5 / P0.2-P0.4: caminho filme -> munhao (h_journal = 0: munhao adiabatico) ----
      real(dp) :: h_journal                      = 0.0_dp      ! [W/(m2 K)]
      real(dp) :: t_journal                      = 313.15_dp   ! [K]
   end type solid_thermal_t

   type :: solver_control_t
      integer(i4) :: max_iter_reynolds = default_max_iter
      integer(i4) :: max_iter_energy   = default_max_iter
      real(dp)    :: tol_reynolds      = default_tol
      real(dp)    :: tol_energy        = default_tol
      real(dp)    :: omega_sor         = 1.60_dp
      logical     :: sor_log_screen    = .true.
      integer(i4) :: sor_log_every     = 50
      logical     :: verbose           = .true.
      real(dp)    :: p_cav             = pa_atm
      logical     :: enforce_cavitation = .true.
      character(len=32) :: cavitation_model = 'jfo'
      integer(i4) :: max_outer_thd     = 200
      real(dp)    :: tol_outer_thd     = 1.0e-6_dp
      real(dp)    :: relax_pressure    = 0.5_dp
      real(dp)    :: relax_temperature = 0.6_dp
      integer(i4) :: lubrication_model = 1
      real(dp)    :: teff_limit = 363.15_dp
      character(len=32) :: thermal_model = 'thd'
      real(dp)    :: isothermal_temp = -1.0_dp
      logical     :: include_shaft_conduction = .false.
      logical     :: include_thermal_expansion = .true.
      logical     :: auto_convergence_recovery = .true.
      logical     :: auto_retry_load_sign = .false.
      logical     :: auto_retry_initial_quadrants = .true.
      real(dp)    :: lambda_max = 1.0e4_dp

      ! ---- Gate R1: robust equilibrium controls (defaults preserve old strict behavior
      !      while still applying the new absolute floor in low-load regimes) ----
      real(dp)    :: force_abs_tol_N        = 1.0_dp
      real(dp)    :: force_rel_tol          = 1.0e-6_dp
      real(dp)    :: force_scale_floor_N    = 100.0_dp
      real(dp)    :: low_load_threshold_N   = 1000.0_dp
      real(dp)    :: eps_small_equilibrium  = 1.0e-3_dp
      real(dp)    :: max_delta_eps          = 0.25_dp
      real(dp)    :: ecc_max_fraction       = 0.98_dp
      integer(i4) :: max_broyden_resets     = 3_i4
      logical     :: use_load_continuation  = .true.
      integer(i4) :: n_load_steps           = 4_i4

      ! ---- thermal carry-over calibration (5th iteration defaults) ----
      real(dp)    :: carryover_base        = 0.15_dp
      real(dp)    :: carryover_speed_gain  = 0.60_dp
      real(dp)    :: carryover_recirc_gain = 0.25_dp

      ! ---- forced-lubrication supply closure ----
      logical     :: infer_forced_supply    = .false.
      real(dp)    :: gamma_forced_makeup    = 2.0_dp

      ! ---- SBCalc-style report format (consumed by mod_report) ----
      character(len=32) :: report_format = 'standard_bearing'

      ! ---- smooth JFO switch control ----
      real(dp)    :: epsilon_smooth_eq  = 1.0e-3_dp
      real(dp)    :: epsilon_smooth_dyn = 5.0e-3_dp
      logical     :: is_dynamic_perturbation = .false.

      ! ---- Qualificacao cientifica (P0.2 / P0.5) -------------------------
      ! jfo_switch_model:
      !   'elrod_nodal'      Elrod-Adams nodal: fluxo de Poiseuille proporcional
      !                      a Phi = max(theta-1, 0); mobilidade exata no filme
      !                      completo e condicao de Reynolds na ruptura.
      !   'legacy_symmetric' chaveamento original por face, centrado em
      !                      theta = 1 (g(1) = 0.5), mantido para regressao.
      character(len=32) :: jfo_switch_model = 'elrod_nodal'
      ! .true.: equilibrio, rigidez e amortecimento usam a MESMA lei de
      ! cavitacao (mesmo eps), de modo que K/C sejam a linearizacao do modelo
      ! de forcas do equilibrio.  .false.: comportamento original (tres eps).
      logical     :: jfo_consistent_linearization = .true.
      ! .true.: reutiliza out/warm_start_eq.dat entre execucoes (original).
      logical     :: use_persistent_warm_start = .true.
      ! .true.: grava <report_file>.result.json (representacao canonica em SI).
      logical     :: write_result_json = .true.
      ! .false.: viscosidade independente da pressao (comparacoes isoviscosas
      ! com DIN 31652 / nucleo independente). .true.: Roelands (original).
      logical     :: include_piezoviscosity = .true.
      ! thermal_transport:
      !   'conservative' a equacao de energia usa os MESMOS fluxos de massa por
      !                  face da discretizacao de Reynolds/JFO (incluindo a fracao
      !                  de preenchimento) e pondera dissipacao e troca de parede
      !                  pela fracao molhada.
      !   'legacy'       formulacao original: velocidades medias por diferencas
      !                  centrais da pressao, filme tratado como completo.
      character(len=24) :: thermal_transport = 'conservative'
      ! Criterio de parada do JFO por RESIDUO VERDADEIRO de massa (por celula,
      ! normalizado pelo fluxo de Couette de filme unitario).  A norma de
      ! atualizacao de theta tem um piso de arredondamento (~1e-12, crescente com
      ! a pressao de alimentacao, porque a pressao e beta*(theta-1)); quando a
      ! tolerancia pedida esta abaixo desse piso e a atualizacao estagna, a
      ! solucao e aceita somente se o residuo de massa for <= tol_mass_residual.
      real(dp)    :: tol_mass_residual = 1.0e-8_dp
      ! Rodada 4 / P0.3: |residuo de energia|/fonte exigido no aceite do laco externo THD.
      real(dp)    :: tol_energy_balance = 1.0e-8_dp
      ! P0.7 (rodada 2): passo base das diferencas finitas de K/C como fracao de h_min
      ! (padrao 1 %, identico ao comportamento original; exposto para estudos de sensibilidade).
      real(dp)    :: fd_step_fraction  = 1.0e-2_dp
      ! D-27 (rodada 3): se o equilibrio estagnar, mede-se o erro de forca do solver interno
      ! (F(tol) - F(tol/10)) e, se ele exceder 10 % da tolerancia de forca, a tolerancia interna e
      ! apertada por decadas (ate 1e-13) e o equilibrio e retomado.  O criterio de forca nao muda.
      logical     :: adaptive_inner_tolerance = .true.
      logical     :: thd_trace = .false.     ! rodada 4: uma linha [THDTRACE] por iteracao externa THD
      logical     :: thd_seed_inlet_mixing = .false.  ! rodada 5: semente da mistura entre avaliacoes (0f27e87)
      real(dp)    :: jfo_bulk_modulus = 1.5e9_dp      ! rodada 5 / P0.7: modulo volumetrico Elrod-Adams [Pa] (antes fixo no codigo)
      ! ---- Rodada 6 / P0.1-P0.3: diagnostico de campos (desligado por padrao) ----
      integer(i4)       :: field_dump_every = 0_i4
      character(len=16) :: diag_freeze      = 'none'
      character(len=256):: diag_state_file  = ''
      real(dp)          :: diag_t_init_c    = -999.0_dp
      ! ---- Rodada 7 / P0.11: limites computacionais do laco externo THD (as tolerancias de aceite NAO mudam) ----
      ! thd_stagnation_window: encerra como NAO convergido quando o estado esta congelado (dP, dT, dF e mistura <= tol),
      ! os apertos internos de energia se esgotaram e o residuo de energia/massa nao caiu 10 % em uma janela de N
      ! iteracoes externas (0 desliga).  max_wall_time_s: orcamento de tempo de parede do laco THD (0 = sem limite).
      integer(i4)       :: thd_stagnation_window = 10_i4
      real(dp)          :: max_wall_time_s  = 0.0_dp
      ! ---- Rodada 8 / P0.5: posicao prescrita (diagnostico).  .true. resolve o filme uma vez na posicao ex_um/ey_um
      ! do deck (sem busca de equilibrio, sem sanitizacao da semente, sem recuperacao) e calcula K/C nessa posicao.
      logical           :: prescribed_position = .false.
      ! ---- Rodada 5 / P0.2-P0.4: rede termica (grupo THERMAL_NETWORK) ----
      character(len=16) :: thermal_network       = 'legacy'      ! 'legacy' | 'consistent'
      character(len=16) :: shaft_thermal_mode    = 'adiabatic'   ! 'adiabatic' | 'prescribed' | 'resistance'
      real(dp)          :: h_journal             = -1.0_dp       ! [W/(m2 K)] filme -> munhao
      real(dp)          :: t_shaft_prescribed    = -1.0_dp       ! [K]
      real(dp)          :: r_shaft_axial         = -1.0_dp       ! [K/W] munhao -> ambiente
      real(dp)          :: carryover_fraction    = 1.0_dp        ! fracao da saida da sapata que reentra na seguinte
      real(dp)          :: ring_flow             = -1.0_dp       ! [m3/s] vazao entregue pelo anel (< 0: nao limitada)
      real(dp)          :: ring_loss_w           = 0.0_dp        ! [W] perda prescrita do anel, depositada no banho
      character(len=16) :: housing_ambient_model = 'qs'          ! 'qs' | 'air_natural'
      character(len=24) :: housing_geometry      = 'horizontal_cylinder'  ! | 'vertical_plate'
      real(dp)          :: housing_area_m2       = -1.0_dp
      real(dp)          :: housing_char_length_m = -1.0_dp
      real(dp)          :: housing_emissivity    = -1.0_dp       ! obrigatoria em air_natural (0 = sem radiacao)
      real(dp)          :: p_ambient_pa          = 101325.0_dp
      real(dp)          :: r_bush_sump           = 0.0_dp        ! [m2 K/W] serie bucha -> no S (0: limite superior)
      real(dp)          :: g_bath_housing        = 0.0_dp        ! [W/K] rodada 6 / P1.1: banho B <-> carcaca H (0: nos fundidos, R5)
      integer(i4) :: eq_final_probe = 0_i4   ! rodada 4: reavaliacoes diagnosticas do estado final (0 = desligado)

      ! ---- Optional turbulence (anisotropic Ng-Pan / Taylor-Dowson /
      !      Constantinescu coefficients). DEFAULT OFF preserves the
      !      laminar bitwise baseline.
      logical           :: include_turbulence          = .false.
      character(len=32) :: turbulence_model            = 'none'
      real(dp)          :: re_turb_transition          = 1000.0_dp
      real(dp)          :: re_turb_full                = 2000.0_dp
      real(dp)          :: ktheta_max                  = 200.0_dp
      real(dp)          :: kz_max                      = 200.0_dp
       logical           :: turbulence_smooth_transition = .true.

        ! ---- Qs speed-dependent model (thermal_qs_model) ----
        character(len=32) :: thermal_qs_model = 'natural_ra'
        real(dp) :: qs_constant = 1542.0_dp
        real(dp) :: qs_v_ref = 10.0_dp
        real(dp) :: qs_f_min = 0.35_dp
        real(dp) :: qs_m_speed = 0.25_dp
        real(dp) :: qs_k_area = 0.30_dp
        real(dp) :: qs_shell_factor_emnlb = 1.0_dp
        real(dp) :: qs_shell_factor_efnlb = 1.0_dp
        real(dp) :: qs_size_factor_09 = 1.0_dp
        real(dp) :: qs_size_factor_09s = 1.0_dp
        real(dp) :: qs_size_factor_11 = 1.0_dp
        real(dp) :: qs_size_factor_14 = 1.0_dp
        real(dp) :: qs_size_factor_18 = 1.0_dp
        real(dp) :: qs_size_factor_22 = 1.0_dp
        real(dp) :: qs_size_factor_28 = 1.0_dp

        ! ---- Qs natural_ra model (Rayleigh/Nusselt natural convection) ----
        real(dp) :: thermal_nat_C = 0.07_dp
        real(dp) :: thermal_nat_n = 0.25_dp
        real(dp) :: thermal_nat_k = 0.13_dp
        real(dp) :: thermal_nat_h_min = 3.0_dp
        real(dp) :: thermal_nat_h_max = 5000.0_dp
        real(dp) :: thermal_nat_qs_ratio_min = 0.50_dp
        real(dp) :: thermal_nat_qs_ratio_max = 1.50_dp
        character(len=32) :: thermal_nat_tref_mode = 'auto'
        character(len=32) :: thermal_nat_props_mode = 'python_compat'
    end type solver_control_t

   type :: film_state_t
      ! Mixed inlet temperature per pad (K) for a THD continuation state.
      real(dp), allocatable :: t_mix_pad(:)
      real(dp), allocatable :: h(:,:)
      real(dp), allocatable :: p(:,:)
      real(dp), allocatable :: theta_jfo(:,:)
      real(dp), allocatable :: t_film(:,:)
      real(dp), allocatable :: t_wall(:,:)
      real(dp), allocatable :: t_outer(:,:)
      real(dp), allocatable :: q_wall(:,:)
      real(dp), allocatable :: mu(:,:)
      real(dp), allocatable :: rho(:,:)
      !! Turbulence coefficient fields used consistently by Reynolds,
      !! energy and integrals. Allocated unconditionally by the solver
      !! (so consumers can always read them); initialised to the laminar
      !! Poiseuille floor k_theta=k_z=12 and re_turb=0.  When
      !! ctrl%include_turbulence = .true. the Reynolds solver overwrites
      !! these fields each pass; otherwise they remain at the laminar
      !! floor and the solver is bitwise-identical to the pre-T2 baseline.
      real(dp), allocatable :: re_turb(:,:)
      real(dp), allocatable :: k_turb_theta(:,:)
      real(dp), allocatable :: k_turb_z(:,:)
   end type film_state_t

   type :: energy_balance_t
      !! Balancos de massa e de energia do FILME (volume de controle = volumes
      !! ativos das sapatas), integrados parcela a parcela a partir das equacoes
      !! efetivamente discretizadas.  Nenhuma parcela e obtida por diferenca.
      !! Unidades: W, kg/s, m3/s, K.
      logical  :: evaluated = .false.
      character(len=24) :: transport = 'legacy'   !! 'legacy' | 'conservative'
      ! ---- energia ----
      real(dp) :: p_couette        = zero   !! dissipacao de Couette usada como fonte (ponderada pela fracao molhada)
      real(dp) :: p_poiseuille     = zero   !! dissipacao de Poiseuille usada como fonte
      real(dp) :: p_source         = zero   !! fonte total da equacao de energia
      real(dp) :: p_flow_work      = zero   !! trabalho de escoamento liquido que SAI: sum (p_b - p_out) Q_b
      real(dp) :: p_shaft          = zero   !! potencia mecanica coerente: p_source + p_flow_work
      real(dp) :: h_out_axial      = zero   !! entalpia que sai pelas bordas axiais
      real(dp) :: h_in_axial       = zero   !! entalpia que entra pelas bordas axiais
      real(dp) :: h_out_groove     = zero   !! entalpia que sai para os sulcos
      real(dp) :: h_in_groove      = zero   !! entalpia que entra dos sulcos
      real(dp) :: q_wall           = zero   !! calor cedido a parede (bucha/eixo equivalente)
      real(dp) :: q_cond_groove    = zero   !! conducao para os sulcos (faces de Dirichlet)
      real(dp) :: q_journal        = zero   !! calor cedido ao munhao (rodada 5; zero se adiabatico)
      real(dp) :: e_continuity     = zero   !! sum_P cp*T_P*(saida liquida de massa): defeito de continuidade do campo de transporte
      real(dp) :: residual         = zero   !! P_source - (H_out-H_in) - Q_wall - Q_cond + E_continuity
      real(dp) :: residual_rel     = zero   !! residual / P_source
      ! ---- massa ----
      real(dp) :: m_in_groove      = zero
      real(dp) :: m_out_groove     = zero
      real(dp) :: m_in_axial       = zero
      real(dp) :: m_out_axial      = zero
      real(dp) :: m_residual       = zero   !! entrada - saida (regime permanente)
      real(dp) :: m_residual_rel   = zero   !! / vazao de entrada
      real(dp) :: m_cell_residual_max = zero !! maior residuo de massa por celula / fluxo de Couette de referencia
      real(dp) :: q_in_groove      = zero   !! vazoes volumetricas correspondentes [m3/s]
      real(dp) :: q_out_groove     = zero
      real(dp) :: q_in_axial       = zero
      real(dp) :: q_out_axial      = zero
      ! ---- temperaturas de mistura (ponderadas pela capacidade termica do escoamento) ----
      real(dp) :: t_in_mix         = zero
      real(dp) :: t_out_mix        = zero
   end type energy_balance_t

   type :: performance_results_t
      real(dp) :: hmin         = zero
      real(dp) :: pmax         = zero
      real(dp) :: tmax_film    = zero
      real(dp) :: tmean_film   = zero
      real(dp) :: tmax_wall    = zero
      real(dp) :: tmean_wall   = zero
      real(dp) :: flow_lateral = zero
      real(dp) :: flow_inlet   = zero
      real(dp) :: power_loss   = zero
      real(dp) :: ecc_x        = zero
      real(dp) :: ecc_y        = zero
      !! Converged effective (thermally expanded) radial clearance [m].
      real(dp) :: clearance_eff = zero
      !! Diagnostic: viscosity-equivalent effective temperature [K].
      !! T such that mu(T) = area-mean(mu). Comparable to DIN 31652 Teff.
      real(dp) :: teff_visc    = zero
      !! ---- Thermal diagnostics for export (Parte 2) ----
      real(dp) :: q_leak        = zero  ! [m3/s] lateral leakage
      real(dp) :: q_recirc      = zero  ! [m3/s] recirculated flow
      real(dp) :: q_supply_eff  = zero  ! [m3/s] effective supply flow
      real(dp) :: t_base        = zero  ! [K] sump/base temperature
      real(dp) :: q_shaft_amb   = zero  ! [W] conducao pelo eixo para o ambiente (modelo de carter)
      real(dp) :: p_sump_in     = zero  ! [W] potencia entregue ao carter no fechamento termico
      real(dp) :: t_base_unclamped = zero ! [K] temperatura do carter antes dos limitadores
      logical  :: sump_closure_used = .false. ! .true. no modelo autolubrificado (lubrication_model = 2)
      real(dp) :: t_in_eff      = zero  ! [K] effective inlet temperature
      real(dp) :: alpha_co      = zero  ! [--] carry-over coefficient
      real(dp) :: h_equiv       = zero  ! [W/m2.K] equiv. heat transfer coeff
      real(dp) :: r_total_eq    = zero  ! [m2.K/W] equiv. thermal resistance
      real(dp) :: heat_exchange_area_m2 = zero  ! [m2] catalog heat exchange area
      real(dp) :: heat_area_factor      = zero  ! [--] heat area factor
      real(dp) :: v_surface_mps = zero  ! [m/s] shaft surface speed
      real(dp) :: qs_model      = zero  ! [W/K] Qs used (legacy, speed_area or natural_ra)
      real(dp) :: qs_base       = zero  ! [W/K] Qs base (C_qs * D * L)
      real(dp) :: qs_speed_factor = zero  ! [--] speed factor applied
      real(dp) :: qs_shell_factor  = zero  ! [--] shell type factor applied
      real(dp) :: qs_size_factor   = zero  ! [--] size factor applied
      real(dp) :: qs_area_factor   = zero  ! [--] area factor applied
      ! ---- Qs natural_ra diagnostics ----
      real(dp) :: qs_natural_raw     = zero  ! [W/K] raw Qs from Rayleigh/Nusselt
      real(dp) :: qs_natural_limited = zero  ! [W/K] Qs after clamp against legacy
      real(dp) :: qs_legacy_equiv    = zero  ! [W/K] legacy Qs for ratio clamp
      real(dp) :: qs_ratio_legacy    = zero  ! [--] qs_limited / qs_legacy_equiv
      real(dp) :: h_conv_natural     = zero  ! [W/m2K] conv. coeff from Nu*k/D
      real(dp) :: Ra_natural         = zero  ! [--] Rayleigh number
      real(dp) :: Nu_natural         = zero  ! [--] Nusselt number
      real(dp) :: A_boundary_used    = zero  ! [m2] area actually used in Qs calc
       real(dp) :: T_ref_qs           = zero  ! [K] ref temperature used for DeltaT
       integer(i4) :: n_thermal_iters = 0     ! [--] THD outer iterations count (diagnostic only)
       ! Rodada 4 / P0.3: estado de convergencia simultanea do laco externo THD (ultima iteracao).
       logical     :: thd_evaluated = .false., thd_converged = .false., thd_balance_checked = .false., thd_mass_checked = .false.
       real(dp)    :: thd_dp_rel = -1.0_dp, thd_dt_rel = -1.0_dp, thd_df_rel = -1.0_dp
       real(dp)    :: thd_dmix_rel = -1.0_dp   ! rodada 5: ponto fixo da mistura de entrada
       ! Rodada 7 / P0.11: motivo de parada do laco externo THD e tempo de parede do laco [s]
       character(len=32) :: thd_stop_reason = ''
       real(dp)    :: thd_wall_s = -1.0_dp
       logical     :: case_budget_exhausted = .false.   ! orcamento max_wall_time_s do caso esgotado
       real(dp)    :: case_wall_s = -1.0_dp              ! tempo de parede do equilibrio do caso [s]
       ! ---- Rodada 5: rede termica consistente (diagnosticos; W, K, m3/s) ----
       logical     :: net_consistent = .false., net_feed_starved = .false., net_sump_ok = .true.
       real(dp)    :: net_t_sump = -1.0_dp, net_t_journal = -1.0_dp, net_t_feed = -1.0_dp
       real(dp)    :: net_p_source = 0.0_dp, net_q_wall = 0.0_dp, net_q_journal = 0.0_dp, net_q_cond_groove = 0.0_dp
       real(dp)    :: net_h_net = 0.0_dp, net_q_into_sump = 0.0_dp, net_q_conv = 0.0_dp, net_q_rad = 0.0_dp
       real(dp)    :: net_q_shaft_out = 0.0_dp, net_ring_loss = 0.0_dp, net_e_continuity = 0.0_dp
       real(dp)    :: net_h_air = -1.0_dp, net_ra_air = -1.0_dp, net_nu_air = -1.0_dp
       real(dp)    :: net_film_residual = 0.0_dp, net_sump_residual = 0.0_dp, net_journal_residual = 0.0_dp
       real(dp)    :: net_t_bath = -1.0_dp, net_q_to_bath = 0.0_dp, net_bath_residual = 0.0_dp   ! rodada 6 / P1.1
       real(dp)    :: net_global_residual = 0.0_dp, net_dsump_rel = -1.0_dp
       real(dp)    :: net_feed_demand = 0.0_dp, net_feed_available = -1.0_dp, net_q_spill = 0.0_dp
       real(dp)    :: net_q_inlet = 0.0_dp, net_q_carry = 0.0_dp
       real(dp)    :: thd_r_energy = -1.0_dp, thd_r_mass = -1.0_dp
       type(energy_balance_t) :: eb            ! balancos de massa e energia do filme
       integer(i4) :: eq_inner_levels = 0_i4     ! D-27: decadas de aperto da tolerancia interna usadas
       real(dp) :: eq_inner_tol_used = zero      ! D-27: tol_reynolds efetivamente usada no equilibrio
       real(dp) :: eq_inner_force_noise = zero   ! D-27: erro de forca interno medido na estagnacao [N]
       real(dp) :: power_loss_legacy = zero    ! [W] torque*Omega pela formula original (Couette de filme completo)
    end type performance_results_t

   type :: dynamic_coeffs_t
      real(dp) :: kxx = zero
      real(dp) :: kxy = zero
      real(dp) :: kyx = zero
      real(dp) :: kyy = zero
      real(dp) :: cxx = zero
      real(dp) :: cxy = zero
      real(dp) :: cyx = zero
      real(dp) :: cyy = zero
      real(dp) :: fd_dx = zero
      real(dp) :: fd_dy = zero
      real(dp) :: fd_dv = zero

      ! ---- Validade e diagnosticos da linearizacao (P0.5) ----------------
      ! Representacao canonica: SI [N/m, N.s/m], eixos do solver (x, y),
      ! forca do filme sobre o munhao, K = -dF/dq, C = -dF/dqdot.
      ! Colunas: 1 = perturbacao em x, 2 = perturbacao em y.
      logical     :: evaluated      = .false.  !! a linearizacao foi tentada
      logical     :: valid          = .false.  !! as 8 componentes sao validas
      logical     :: k_col_valid(2) = .false.  !! (Kxx,Kyx) e (Kxy,Kyy)
      logical     :: c_col_valid(2) = .false.  !! (Cxx,Cyx) e (Cxy,Cyy)
      integer(i4) :: n_pert_solves  = 0_i4
      integer(i4) :: n_pert_failed  = 0_i4
      integer(i4) :: max_pert_iters = 0_i4
      real(dp)    :: max_pert_residual = zero  !! maior residuo (norma de atualizacao) das solucoes perturbadas
      real(dp)    :: min_pert_film     = zero  !! menor h nas posicoes perturbadas [m]
      real(dp)    :: richardson_gap_k  = zero  !! max |D(h/2)-D(h)| / ||K||  (estimativa de erro de truncamento)
      real(dp)    :: richardson_gap_c  = zero
      real(dp)    :: eps_smooth_k      = zero  !! eps do chaveamento JFO usado nas perturbacoes de posicao
      real(dp)    :: eps_smooth_c      = zero  !! idem, perturbacoes de velocidade
      real(dp)    :: eps_smooth_eq     = zero  !! idem, equilibrio
      logical     :: thermal_frozen    = .true. !! temperatura/viscosidade congeladas na linearizacao
      character(len=96) :: message  = ''
   end type dynamic_coeffs_t

end module mod_types
