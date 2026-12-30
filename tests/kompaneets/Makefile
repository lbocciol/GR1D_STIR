# Kompaneets tests, see README.md.   make [FC=ifort FFLAGS=-O2] unit | hook | debug | python | gr1d | mc
FC = gfortran
FFLAGS = -O2 -Wall
OMPFLAG = -fopenmp
DBGFLAGS = -O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -finit-real=snan
SRC = ../../src
B = build
MODFLAG = -J
UNIT = test_couplings test_flux test_implicit test_lab_mapping
KOM = $(SRC)/M1/M1_Kompaneets.F90
HOOKSRC = $(SRC)/GR1D_module.F90 stub_nuc_eos.F90 $(SRC)/M1/M1_frame.F90 $(KOM) test_utils.F90 test_hook.F90

.PHONY: unit hook debug python gr1d mc clean
unit: $(UNIT:%=$(B)/%.ok)
hook: $(B)/test_hook.ok
debug:
	$(MAKE) B=build_debug FFLAGS="$(DBGFLAGS)" unit hook
python:
	python3 ref_kompaneets.py
	$(MAKE) $(B)/kappa_cli
	python3 check_table.py $(B)/kappa_cli
gr1d:
	./run_gr1d_short.sh
mc:
	@mkdir -p $(B)
	gcc -O3 -fopenmp -Wall montecarlo/mc_nux.c -o $(B)/mc_nux -lm

$(B)/kom.o: $(KOM) test_utils.F90
	@mkdir -p $(B)
	$(FC) $(FFLAGS) -DKOMPANEETS_STANDALONE $(MODFLAG) $(B) -c $(KOM) -o $@
	$(FC) $(FFLAGS) $(MODFLAG) $(B) -c test_utils.F90 -o $(B)/utils.o
$(B)/kappa_cli $(UNIT:%=$(B)/%): $(B)/%: %.F90 $(B)/kom.o
	$(FC) $(FFLAGS) -I$(B) $< $(B)/kom.o $(B)/utils.o -o $@
$(B)/test_hook: $(HOOKSRC)
	@mkdir -p $(B)/hook
	$(FC) $(FFLAGS) $(OMPFLAG) -DHAVE_NUC_EOS=1 $(MODFLAG) $(B)/hook $(HOOKSRC) -o $@
$(B)/%.ok: $(B)/%
	@rm -f $@
	@echo "== $* ($(B))"; $< > $(B)/$*.log 2>&1 || { cat $(B)/$*.log; exit 1; }
	@tail -1 $(B)/$*.log; touch $@
clean:
	rm -rf build build_*
