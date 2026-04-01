# --- settings ----------------------------------

machine = default

# --- help --------------------------------------

help:
	@echo " "
	@echo " usage:"
	@echo " "
	@echo "   make m1qn3.exe # compile executable"
	@echo " "
	@echo "   make clean     # remove objects"
	@echo "   make clean-all # remove objects and executable"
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

m_option_parser.o	: m_option_parser.F90
m1qn3_interface.o	: m1qn3_interface.F90 m_option_parser.o
m1qn3.o    			: m1qn3.F90 m1qn3_interface.o
m1qn3_main.o		: m1qn3_main.F90 m1qn3_interface.o m1qn3.o

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# targets
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

m1qn3.exe: m1qn3_main.o
	  $(FC) -o $@ $(FFLAGS) *.o $(LIBS)

clean:
	rm -f *.{mod,o}

clean-all:
	rm -f *.{mod,o} m1qn3.exe
