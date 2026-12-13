# ==============================================================================
# Makefile multiplataforma - THERMOSTATIC3D (Fortran 2008 + OpenMP + LAPACK)
# Suporta automaticamente: Windows (MSYS2/MinGW), Google Colab, Linux e macOS
#
# Uso com mingw32-make no Windows (PowerShell / CMD) ou make no Linux/WSL:
#   mingw32-make               -> Compila versao otimizada (-O3 -fopenmp)
#   mingw32-make run           -> Compila (se necessario) e executa o solver
#   mingw32-make run THREADS=4 -> Executa definindo 4 threads OpenMP
#   mingw32-make debug         -> Compila com verificacoes de limites/FPE
#   mingw32-make serial        -> Compila sem OpenMP (execucao sequencial)
#   mingw32-make clean         -> Remove executavel e arquivos .o / .mod
#   mingw32-make info          -> Mostra configuracao detectada
# ==============================================================================

SRC      := thermostatic3d.f90
OBJ      := thermostatic3d.o
MODS     := bem_constants.mod bem_types.mod bem_geometry.mod bem_kernels.mod \
            bem_assembly.mod bem_solver.mod bem_stress.mod bem_io_and_postproc.mod

FC       := gfortran
FFLAGS_BASE   := -std=f2008 -Wall -Wextra
FFLAGS        := $(FFLAGS_BASE) -O3 -fopenmp
FFLAGS_SERIAL := $(FFLAGS_BASE) -O3
FFLAGS_DEBUG  := $(FFLAGS_BASE) -g -O0 -fopenmp -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
LDFLAGS       := -fopenmp
EMPTY         :=

# ------------------------------------------------------------------------------
# Deteccao automatica do Sistema Operacional / Ambiente
# ------------------------------------------------------------------------------
IS_WINDOWS := $(or $(filter Windows_NT,$(OS)),$(findstring mingw,$(MAKE_HOST)),$(findstring windows,$(MAKE_HOST)))

ifneq ($(IS_WINDOWS),)
    DETECTED_OS := Windows
    SHELL       := cmd.exe
    ifneq ($(wildcard C:/msys64/ucrt64/bin/gfortran.exe),)
        export PATH := C:\msys64\ucrt64\bin;$(PATH)
    endif
    EXE_EXT     := .exe
    LIBS        := -llapack -lblas
    RUN_PREFIX  := .\$(EMPTY)
    ifdef THREADS
        RUN_CMD = set OMP_NUM_THREADS=$(THREADS)&& .\$(TARGET) $(ARGS)
    else
        RUN_CMD = .\$(TARGET) $(ARGS)
    endif
else
    UNAME_S := $(shell uname -s)
    COLAB_CHECK := $(or $(COLAB_RELEASE_TAG),$(COLAB_GPU),$(COLAB_JUPYTER_IP),$(wildcard /usr/colab),$(wildcard /content/sample_data))

    ifneq ($(COLAB_CHECK),)
        DETECTED_OS := Google_Colab
    else ifeq ($(UNAME_S),Linux)
        DETECTED_OS := Linux
    else
        DETECTED_OS := $(UNAME_S)
    endif

    EXE_EXT    :=
    RUN_PREFIX := ./

    ifdef THREADS
        RUN_CMD = OMP_NUM_THREADS=$(THREADS) ./$(TARGET) $(ARGS)
    else
        RUN_CMD = ./$(TARGET) $(ARGS)
    endif

    # Selecao automatica de LAPACK/BLAS em Linux / Google Colab / macOS
    ifeq ($(UNAME_S),Darwin)
        LIBS := -framework Accelerate
    else ifneq ($(wildcard /usr/lib/x86_64-linux-gnu/liblapack.so /usr/lib/aarch64-linux-gnu/liblapack.so /usr/lib64/liblapack.so /usr/lib/liblapack.so),)
        LIBS := -llapack -lblas
    else ifneq ($(wildcard /usr/lib/x86_64-linux-gnu/libopenblas.so /usr/lib/aarch64-linux-gnu/libopenblas.so /usr/lib64/libopenblas.so /usr/lib/libopenblas.so),)
        LIBS := -lopenblas
    else
        LIBS := -llapack -lblas
    endif
endif

TARGET := thermostatic3d$(EXE_EXT)

.PHONY: all check-env debug serial run clean info help

all: check-env $(TARGET)

# No Google Colab, instala automaticamente gfortran/LAPACK caso nao estejam presentes
check-env:
ifeq ($(DETECTED_OS),Google_Colab)
	@command -v $(FC) >/dev/null 2>&1 || (echo "[Colab] Instalando gfortran..." && apt-get update -qq && apt-get install -y -qq gfortran)
	@ld -llapack -lblas --verbose >/dev/null 2>&1 || ld -lopenblas --verbose >/dev/null 2>&1 || \
		(echo "[Colab] Instalando liblapack-dev e libblas-dev..." && apt-get update -qq && apt-get install -y -qq liblapack-dev libblas-dev)
endif

$(TARGET): $(OBJ)
ifeq ($(DETECTED_OS),Windows)
	@echo [Makefile] Ambiente detectado: $(DETECTED_OS) ^| Linkando $(TARGET)...
else
	@echo "[Makefile] Ambiente detectado: $(DETECTED_OS) | Linkando $(TARGET)..."
endif
	$(FC) $(LDFLAGS) -o $(TARGET) $(OBJ) $(LIBS)

%.o: %.f90
ifeq ($(DETECTED_OS),Windows)
	@echo [Makefile] Ambiente detectado: $(DETECTED_OS) ^| Compilando $<...
else
	@echo "[Makefile] Ambiente detectado: $(DETECTED_OS) | Compilando $<..."
endif
	$(FC) $(FFLAGS) -c $< -o $@

debug: check-env $(SRC)
	$(FC) $(FFLAGS_DEBUG) $(SRC) -o $(TARGET) $(LIBS)

serial: check-env $(SRC)
	$(FC) $(FFLAGS_SERIAL) $(SRC) -o $(TARGET) $(LIBS)

run: all
	$(RUN_CMD)

info:
ifeq ($(DETECTED_OS),Windows)
	@echo Sistema detectado : $(DETECTED_OS)
	@echo Compilador        : $(FC)
	@echo Flags             : $(FFLAGS)
	@echo Bibliotecas       : $(LIBS)
	@echo Executavel        : $(TARGET)
else
	@echo "Sistema detectado : $(DETECTED_OS)"
	@echo "Compilador        : $(FC)"
	@echo "Flags             : $(FFLAGS)"
	@echo "Bibliotecas       : $(LIBS)"
	@echo "Executavel        : $(TARGET)"
endif

clean:
ifeq ($(DETECTED_OS),Windows)
	@if exist "$(TARGET)" del /Q /F "$(TARGET)"
	@if exist "*.o" del /Q /F *.o
	@if exist "*.mod" del /Q /F *.mod
	@echo [Makefile] Arquivos de compilacao removidos.
else
	@rm -f $(TARGET) $(OBJ) $(MODS) *.mod
	@echo "[Makefile] Arquivos de compilacao removidos."
endif

help:
	@echo ======================================================================
	@echo  THERMOSTATIC3D - Comandos disponiveis (mingw32-make ou make):
	@echo    mingw32-make               - Compila com otimizacao -O3 e OpenMP
	@echo    mingw32-make debug         - Compila em modo debug (-fcheck=all)
	@echo    mingw32-make serial        - Compila versao sequencial (sem OpenMP)
	@echo    mingw32-make run           - Compila e executa o solver
	@echo    mingw32-make run THREADS=4 - Executa usando 4 threads OpenMP
	@echo    mingw32-make clean         - Remove executavel e arquivos .mod/.o
	@echo    mingw32-make info          - Exibe configuracao do ambiente
	@echo ======================================================================
