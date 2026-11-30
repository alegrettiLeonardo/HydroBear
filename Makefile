# ============================================================================
# WEG_jb - Makefile ajustado
# - Detecta automaticamente se as fontes estão em ./src ou no diretório atual
# - Compila módulos opcionais como mod_vtk_out.f90 e mod_journal_center_io.f90
# - Mantém dependências explícitas para uso seguro com make -j
# ============================================================================

PROJECT   := WEG_jb
OBJDIR    := obj
BINDIR    := bin
TARGET    := $(BINDIR)/weg_jb.x

# Detecta layout do projeto
DEFAULT_SRCDIR := src
ifeq ($(wildcard $(DEFAULT_SRCDIR)/main.f90),)
  SRCDIR := .
else
  SRCDIR := $(DEFAULT_SRCDIR)
endif

FC        := gfortran
MODE      := release
OPENMP    := 1
VECREPORT ?= 0
PROFILE   ?= 0
PYTHON    ?= python

ifeq ($(OS),Windows_NT)
  EXEEXT := .exe
  RUN_PREFIX :=
else
  EXEEXT := .x
  RUN_PREFIX := ./
endif

STDLIB_INC ?=
STDLIB_LIB ?=

WARNFLAGS := -Wall -Wextra -Wimplicit-interface -Wunderflow -Wcharacter-truncation \
             -Wno-unused-dummy-argument -Wno-unused-parameter
# Fortran 2018 (qualificacao P0.6); -cpp e usado apenas pelos testes condicionais.
BASEFLAGS := -std=f2018 -cpp -fimplicit-none -ffree-line-length-none -J$(OBJDIR) -I$(OBJDIR)
DBGFLAGS  := -g -O0 -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow \
             -finit-real=snan -finit-integer=-99999
OMPFLAGS  :=
OPTFLAGS  :=
VECFLAGS  :=
PROFFLAGS :=

ifeq ($(OPENMP),1)
  OMPFLAGS += -fopenmp
else
  OMPFLAGS += -fopenmp-simd
endif

# ---------------------------------------------------------------------------
# Perfis de otimizacao (ver doc/qualification/QUALIFICACAO_DEBUG_RELEASE.md)
#
#   MODE=release  (padrao, QUALIFICADO): -O2 com aritmetica IEEE estrita.
#                 Sem -ffast-math / -ffinite-math-only / reassociacao / FMA
#                 implicito / LTO: as verificacoes de NaN/Infinity e as
#                 comparacoes numericas Debug x Release permanecem validas.
#   MODE=fast     (NAO qualificado): flags agressivas do Makefile original
#                 (-O3 -march=native -ffast-math -ffinite-math-only -flto).
#                 -ffinite-math-only permite ao compilador remover testes de
#                 NaN/Infinity; usar apenas para medicao de desempenho.
#   MODE=debug    -O0, verificacoes de limites e traps IEEE.
# ---------------------------------------------------------------------------
ifeq ($(FC),gfortran)
  ifeq ($(MODE),fast)
    OPTFLAGS += -O3 -march=native -mtune=native -funroll-loops -fbacktrace \
                -ffast-math -fno-trapping-math -fno-signed-zeros \
                -ffinite-math-only -fno-math-errno \
                -fprefetch-loop-arrays -flto
  else
    OPTFLAGS += -O2 -g1 -fbacktrace -fno-fast-math -ffp-contract=off \
                -fno-unsafe-math-optimizations -frounding-math -fsignaling-nans
  endif
  ifeq ($(VECREPORT),1)
    VECFLAGS += -fopt-info-vec-optimized -fopt-info-vec-missed
  endif
  ifeq ($(PROFILE),1)
    PROFFLAGS += -pg
  endif
else ifeq ($(FC),ifx)
  OPTFLAGS += -O2 -qopenmp -fp-model=strict -traceback
  OMPFLAGS :=
  ifeq ($(PROFILE),1)
    PROFFLAGS += -pg
  endif
else ifeq ($(FC),ifort)
  OPTFLAGS += -O2 -qopenmp -fp-model=strict -traceback
  OMPFLAGS :=
  ifeq ($(PROFILE),1)
    PROFFLAGS += -pg
  endif
endif

ifeq ($(MODE),debug)
  FFLAGS := $(BASEFLAGS) $(DBGFLAGS) $(WARNFLAGS) $(OMPFLAGS) $(VECFLAGS) $(PROFFLAGS) $(STDLIB_INC)
  LDFLAGS := $(DBGFLAGS) $(OMPFLAGS) $(PROFFLAGS) $(STDLIB_LIB)
else
  FFLAGS := $(BASEFLAGS) $(OPTFLAGS) $(WARNFLAGS) $(OMPFLAGS) $(VECFLAGS) $(PROFFLAGS) $(STDLIB_INC)
  LDFLAGS := $(OPTFLAGS) $(OMPFLAGS) $(PROFFLAGS) $(STDLIB_LIB)
endif

# Criacao portavel de diretorios: sh (Linux, MSYS/Git Bash) ou cmd.exe.
ifneq ($(findstring sh,$(notdir $(SHELL))),)
  MKDIR_P = mkdir -p $(1)
else
  MKDIR_P = if not exist "$(1)" mkdir "$(1)"
endif

# ---------------------------------------------------------------------------
# Módulos opcionais: entram apenas se o arquivo existir no layout detectado
# ---------------------------------------------------------------------------
OPTIONAL_SOURCE_FILES := $(wildcard $(SRCDIR)/mod_vtk_out.f90) \
                         $(wildcard $(SRCDIR)/mod_journal_center_io.f90)
OPTIONAL_OBJECTS := $(patsubst $(SRCDIR)/%.f90,$(OBJDIR)/%.o,$(OPTIONAL_SOURCE_FILES))

# ---------------------------------------------------------------------------
# Ordem principal das fontes
# ---------------------------------------------------------------------------
CORE_SOURCES := \
  $(SRCDIR)/mod_kinds.f90 \
  $(SRCDIR)/mod_constants.f90 \
  $(SRCDIR)/mod_stdlib_utils.f90 \
  $(SRCDIR)/mod_types.f90 \
  $(SRCDIR)/mod_validation.f90 \
  $(SRCDIR)/mod_clearance_din.f90 \
  $(SRCDIR)/mod_catalog.f90 \
  $(SRCDIR)/mod_solid_thermal.f90 \
  $(SRCDIR)/mod_geometry.f90 \
  $(SRCDIR)/mod_mesh.f90 \
  $(SRCDIR)/mod_oil_props.f90 \
  $(SRCDIR)/mod_scaling.f90 \
  $(SRCDIR)/mod_turbulence.f90 \
  $(SRCDIR)/mod_reynolds.f90 \
  $(SRCDIR)/mod_energy.f90 \
  $(SRCDIR)/mod_integrals.f90 \
  $(OPTIONAL_SOURCE_FILES) \
  $(SRCDIR)/mod_solver.f90 \
  $(SRCDIR)/mod_equilibrium.f90 \
  $(SRCDIR)/mod_dynamics.f90 \
  $(SRCDIR)/mod_kc_canonical.f90 \
  $(SRCDIR)/mod_report.f90 \
  $(SRCDIR)/mod_namelist_io.f90 \
  $(SRCDIR)/mod_traceability.f90 \
  $(SRCDIR)/mod_result_json.f90 \
  $(SRCDIR)/main.f90

EXTRA_SOURCES := $(filter-out $(CORE_SOURCES),$(sort $(wildcard $(SRCDIR)/*.f90)))
SOURCES       := $(CORE_SOURCES) $(EXTRA_SOURCES)
OBJECTS       := $(patsubst $(SRCDIR)/%.f90,$(OBJDIR)/%.o,$(SOURCES))

.PHONY: all release debug fast vecreport profile dirs clean run info test test-unit test-reynolds test-jfo \
        test-negative test-catalog test-catalog-regression

all: release

release: dirs $(TARGET)

debug:
	@$(MAKE) MODE=debug OPENMP=$(OPENMP) FC="$(FC)" STDLIB_INC="$(STDLIB_INC)" STDLIB_LIB="$(STDLIB_LIB)" release

fast:
	@$(MAKE) MODE=fast OPENMP=$(OPENMP) FC="$(FC)" STDLIB_INC="$(STDLIB_INC)" STDLIB_LIB="$(STDLIB_LIB)" release

vecreport:
	@$(MAKE) MODE=release VECREPORT=1 OPENMP=$(OPENMP) FC="$(FC)" STDLIB_INC="$(STDLIB_INC)" STDLIB_LIB="$(STDLIB_LIB)" release

profile:
	@$(MAKE) MODE=release PROFILE=1 OPENMP=$(OPENMP) FC="$(FC)" STDLIB_INC="$(STDLIB_INC)" STDLIB_LIB="$(STDLIB_LIB)" release

dirs:
	@$(call MKDIR_P,$(OBJDIR))
	@$(call MKDIR_P,$(BINDIR))

$(TARGET): $(OBJECTS) | dirs
	$(FC) $(OBJECTS) -o $@ $(LDFLAGS)

$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | dirs
	$(FC) $(FFLAGS) -c $< -o $@

run: $(TARGET)
	OMP_STACKSIZE=8M ./$(TARGET)

# ---------------------------------------------------------------------------
# Testes (qualificacao cientifica)
#   make test              unitario + Reynolds + JFO + entradas invalidas
#   make MODE=debug test   idem com traps IEEE
# Tolerancias pre-definidas nos proprios programas de teste.
# ---------------------------------------------------------------------------
LIB_OBJECTS := $(filter-out $(OBJDIR)/main.o,$(OBJECTS))

test: test-unit test-reynolds test-jfo test-energy test-negative

test-unit: $(TARGET)
	$(FC) $(FFLAGS) $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_geometry.o \
		test/test_sanitize_eccentricity.f90 -o $(BINDIR)/test_sanitize_eccentricity$(EXEEXT) $(LDFLAGS)
	$(RUN_PREFIX)$(BINDIR)/test_sanitize_eccentricity$(EXEEXT)

test-reynolds: $(TARGET)
	$(FC) $(FFLAGS) $(LIB_OBJECTS) test/test_reynolds_verification.f90 -o $(BINDIR)/test_reynolds_verification$(EXEEXT) $(LDFLAGS)
	$(RUN_PREFIX)$(BINDIR)/test_reynolds_verification$(EXEEXT)

test-jfo: $(TARGET)
	$(FC) $(FFLAGS) -DHB_SWITCH $(LIB_OBJECTS) test/test_jfo_verification.f90 -o $(BINDIR)/test_jfo_verification$(EXEEXT) $(LDFLAGS)
	$(RUN_PREFIX)$(BINDIR)/test_jfo_verification$(EXEEXT)

test-energy: $(TARGET)
	$(FC) $(FFLAGS) $(LIB_OBJECTS) test/test_energy_verification.f90 -o $(BINDIR)/test_energy_verification$(EXEEXT) $(LDFLAGS)
	$(RUN_PREFIX)$(BINDIR)/test_energy_verification$(EXEEXT)

test-negative: $(TARGET)
	$(PYTHON) tools/qualification/negative_inputs.py --exe $(TARGET) --out $(BINDIR)/negative_inputs.json

test-catalog: $(TARGET) $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_catalog.o
	$(FC) $(FFLAGS) $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_catalog.o \
		test/test_catalog_code.f90 -o $(BINDIR)/test_catalog_code$(EXEEXT) $(OMPFLAGS)
	$(RUN_PREFIX)$(BINDIR)/test_catalog_code$(EXEEXT)
	$(PYTHON) test/test_catalog_integration.py --solver $(TARGET)

test-catalog-regression: test-catalog
	$(PYTHON) test/test_catalog_integration.py --solver $(TARGET) --regression

info:
	@echo "PROJECT   = $(PROJECT)"
	@echo "SRCDIR    = $(SRCDIR)"
	@echo "FC        = $(FC)"
	@echo "MODE      = $(MODE)"
	@echo "OPENMP    = $(OPENMP)"
	@echo "FFLAGS    = $(FFLAGS)"
	@echo "LDFLAGS   = $(LDFLAGS)"
	@echo "SOURCES   = $(SOURCES)"

clean:
	@rm -rf $(OBJDIR) $(BINDIR)

# ============================================================================
# DEPENDÊNCIAS DE MÓDULOS
# ============================================================================

# Nível 1: Base
$(OBJDIR)/mod_constants.o:      $(OBJDIR)/mod_kinds.o
$(OBJDIR)/mod_stdlib_utils.o:   $(OBJDIR)/mod_kinds.o

# Nível 2: Tipos
$(OBJDIR)/mod_types.o:          $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o
$(OBJDIR)/mod_clearance_din.o:  $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o
$(OBJDIR)/mod_validation.o:     $(OBJDIR)/mod_kinds.o

# Nível 3: Geometria, propriedades e catálogo
$(OBJDIR)/mod_geometry.o:       $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o
$(OBJDIR)/mod_mesh.o:           $(OBJDIR)/mod_types.o $(OBJDIR)/mod_geometry.o
$(OBJDIR)/mod_catalog.o:        $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o
$(OBJDIR)/mod_solid_thermal.o:  $(OBJDIR)/mod_types.o $(OBJDIR)/mod_geometry.o
$(OBJDIR)/mod_oil_props.o:      $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o
$(OBJDIR)/mod_scaling.o:        $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_constants.o
$(OBJDIR)/mod_turbulence.o:     $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_types.o

# Nível 4: Equações e integrais
$(OBJDIR)/mod_reynolds.o:       $(OBJDIR)/mod_mesh.o $(OBJDIR)/mod_oil_props.o $(OBJDIR)/mod_scaling.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_turbulence.o
$(OBJDIR)/mod_energy.o:         $(OBJDIR)/mod_mesh.o $(OBJDIR)/mod_solid_thermal.o $(OBJDIR)/mod_oil_props.o $(OBJDIR)/mod_scaling.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_turbulence.o
$(OBJDIR)/mod_integrals.o:      $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_turbulence.o

# Módulos opcionais
$(OBJDIR)/mod_vtk_out.o:        $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o
$(OBJDIR)/mod_journal_center_io.o: $(OBJDIR)/mod_kinds.o

# Nível 5: Solver e pós-processamento
$(OBJDIR)/mod_solver.o:         $(OBJDIR)/mod_reynolds.o $(OBJDIR)/mod_energy.o $(OBJDIR)/mod_integrals.o $(OBJDIR)/mod_scaling.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_catalog.o
$(OBJDIR)/mod_namelist_io.o:    $(OBJDIR)/mod_types.o $(OBJDIR)/mod_catalog.o $(OBJDIR)/mod_clearance_din.o $(OBJDIR)/mod_validation.o
$(OBJDIR)/mod_traceability.o:   $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_oil_props.o $(OBJDIR)/mod_catalog.o
$(OBJDIR)/mod_kc_canonical.o:   $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o
$(OBJDIR)/mod_report.o:         $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_constants.o $(OBJDIR)/mod_clearance_din.o $(OBJDIR)/mod_turbulence.o $(OBJDIR)/mod_catalog.o $(OBJDIR)/mod_kc_canonical.o
$(OBJDIR)/mod_result_json.o:    $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_traceability.o $(OBJDIR)/mod_kc_canonical.o
$(OBJDIR)/mod_equilibrium.o:    $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_geometry.o $(OBJDIR)/mod_solver.o $(OBJDIR)/mod_integrals.o
$(OBJDIR)/mod_dynamics.o:       $(OBJDIR)/mod_kinds.o $(OBJDIR)/mod_types.o $(OBJDIR)/mod_solver.o $(OBJDIR)/mod_integrals.o

# Main: acrescenta automaticamente objetos opcionais presentes
$(OBJDIR)/main.o: $(OBJDIR)/mod_solver.o \
                  $(OBJDIR)/mod_report.o \
                  $(OBJDIR)/mod_traceability.o \
                  $(OBJDIR)/mod_result_json.o \
                  $(OBJDIR)/mod_validation.o \
                  $(OBJDIR)/mod_namelist_io.o \
                  $(OBJDIR)/mod_dynamics.o \
                  $(OBJDIR)/mod_equilibrium.o \
                  $(OBJDIR)/mod_oil_props.o \
                  $(OBJDIR)/mod_geometry.o \
                  $(OPTIONAL_OBJECTS)
