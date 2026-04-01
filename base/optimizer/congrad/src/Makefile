#
# Makefile for Mike Fisher's conjugate gradient optimizer for TM5 4DVAR
# Build with " make congrad.exe machine=machine_name"
# Make sure that ../../machine_specs/machine-${machine_name}.mk exists
#

# --- settings ----------------------------------

machine = default


# --- help --------------------------------------

help:
	@echo " "
	@echo " usage:"
	@echo " "
	@echo "   make congrad.exe   # compile executable"
	@echo " "
	@echo "   make clean       # remove objects"
	@echo "   make clean-all   # remove objects and executable"
	@echo " "
	@echo " options:"
	@echo "   machine=$(machine)  # specifies name of machine specific include file"
	@echo " "

# --- machine specific settings ------------------------
include ../../machine_specs/machine-$(machine).mk

# --- implicit rules ---------------------------------

# how to form object files from Fortran source:
%.o: %.F90
	$(FC) $< -c -o $@ $(FFLAGS) $(INCS)
	@echo ' '

lapack.o         	: lapack.F90
m_option_parser.o	: m_option_parser.F90
conjuGrad.o      	: conjuGrad.F90 lapack.o m_option_parser.o
conjuGrad_main.o 	: conjuGrad_main.F90 conjuGrad.o

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# targets
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

congrad.exe: conjuGrad_main.o
	  $(FC) -o $@ $(FFLAGS) *.o $(LIBS)

clean:
	rm -f *.{mod,o}

clean-all:
	rm -f *.{mod,o} conjuGrad
