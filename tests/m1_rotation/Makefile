# M1 with rotation against exact Lorentz boosts.   make [FC=ifort FFLAGS=-O3 MODFLAG=-module]
FC = gfortran
FFLAGS = -O2
DEFS = -DHAVE_LAPACK=1
MODFLAG = -J
SRC = ../../src
B = build
FILES = $(SRC)/GR1D_module.F90 $(SRC)/timers.F90 test_frame.F90 $(SRC)/M1/M1_frame.F90 $(SRC)/M1/M1_implicitstep.F90
run: $(B)/test_frame
	$(B)/test_frame
$(B)/test_frame: $(FILES) Makefile
	@mkdir -p $(B)
	$(FC) $(FFLAGS) $(DEFS) $(MODFLAG) $(B) $(FILES) -o $@
debug:
	$(MAKE) B=build_debug FFLAGS="-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -finit-real=snan"
clean:
	rm -rf build build_*
