# --- compiler and flags ------------------------

FC = ifort

FFLAGS_DEF = -m64 -xCORE-AVX512 -fp-model strict -fomit-frame-pointer -fPIC -g
FFLAGS_WP  = -r8
FFLAGS_OPT = -O3 -align -parallel
FFLAGS_PAR = -qopenmp
FFLAGS_CHECK = -O2 -check all -g -traceback -fpe0 -ftrapuv

FFLAGS = $(FFLAGS_DEF) $(FFLAGS_WP) $(FFLAGS_OPT)
#FFLAGS = $(FFLAGS_DEF) $(FFLAGS_WP) $(FFLAGS_CHECK)

NETCDF_INCS = $(shell nf-config --fflags)
NETCDF_LIBS = $(shell nf-config --flibs)

# --- libs etc ---------------------------------------

INCS = $(NETCDF_INCS)
LIBS = $(NETCDF_LIBS)
