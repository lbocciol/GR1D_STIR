# M1 with rotation against exact Lorentz boosts.   make [FC=ifort FFLAGS=-O3 MODFLAG=-module]
FC = gfortran
FFLAGS = -O2
DEFS = -DHAVE_LAPACK=1
MODFLAG = -J
SRC = ../../src
B = build
FILES = $(SRC)/GR1D_module.F90 $(SRC)/timers.F90 test_frame.F90 $(SRC)/M1/M1_frame.F90 $(SRC)/M1/M1_angmom.F90 $(SRC)/M1/M1_implicitstep.F90
run: $(B)/test_frame
	$(B)/test_frame
$(B)/test_frame: $(FILES) Makefile
	@mkdir -p $(B)
	$(FC) $(FFLAGS) $(DEFS) $(MODFLAG) $(B) $(FILES) -o $@
# rotating sphere against Monte Carlo, about 10 minutes on 64 cores: make sphere, python3 run_sphere.py mc m1, then
# compare_sphere.py mc m1 and plot_sphere.py mc m1 ../../docs/M1_rotation_sphere.pdf
# the sources are copied: src/ may hold .mod files of another compiler
SPH = GR1D_module timers ppm TVD_reconstruction allocate_vars initialize_vars M1/M1_frame M1/M1_angmom M1/M1_reconstruct \
	M1/M1_closure M1/M1_explicitterms M1/M1_implicitstep
SPHF = GR1D_module.F90 timers.F90 ppm.F90 TVD_reconstruction.F90 test_sphere.F90 allocate_vars.F90 initialize_vars.F90 M1_frame.F90 \
	M1_angmom.F90 M1_reconstruct.F90 M1_closure.F90 M1_explicitterms.F90 M1_implicitstep.F90 lapack.f90 setup.o
sphere: $(B)/test_sphere $(B)/mc_sphere
# real stars: make sphere star, then run_star.py and compare_star.py
star: $(B)/mc_star
$(B)/mc_star: mc_star.c
	@mkdir -p $(B)
	gcc -O3 -march=x86-64-v3 -fopenmp -w mc_star.c -o $@ -lm
$(B)/mc_sphere: mc_sphere.c sphere_setup.h
	@mkdir -p $(B)
	gcc -O3 -fopenmp -w mc_sphere.c -o $@ -lm
$(B)/test_sphere: $(SPH:%=$(SRC)/%.F90) test_sphere.F90 test_frame.F90 sphere_setup.h Makefile
	@mkdir -p $(B)/s
	cp $(SPH:%=$(SRC)/%.F90) test_sphere.F90 sphere_setup.h $(B)/s/
	sed -n '/^! the two LAPACK routines/,$$p' test_frame.F90 > $(B)/s/lapack.f90
	cd $(B)/s && gcc -O3 -w -include math.h -x c -c sphere_setup.h -o setup.o && gfortran -O2 -fopenmp -ffree-line-length-none -DHAVE_LAPACK=1 $(SPHF) -o ../test_sphere
# exact solution for slow rotation, and which piece of M1 differs from it (compute node, see the headers):
#   exact_sphere.py DIR/exact, closure_or_angmom.py DIR2 build | run | table, phi_moments.py
equations:
	python3 check_equations.py
	python3 mc_clock.py
debug:
	$(MAKE) B=build_debug FFLAGS="-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -finit-real=snan"
clean:
	rm -rf build build_*
