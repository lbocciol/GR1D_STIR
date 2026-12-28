# Tests of the Kompaneets neutrino-nucleon scattering module

Test numbers (A, P, C, G, S) are those of `PLAN.md`.

| Command (in this directory) | What | Needs |
|---|---|---|
| `make -j unit` | kernels alone: `test_couplings`, `test_flux`, `test_implicit`, `test_lab_mapping` | gfortran, seconds |
| `make hook` | driver `M1_Kompaneets` with a stub EOS and opacity module | gfortran with OpenMP |
| `make -j debug` | the same with run-time checks, floating-point traps and signalling NaNs | |
| `make python` | independent reference: exact collision integral, port of the scheme, comparison with the NuLib table | numpy, h5py, tables in `../Tables` |
| `run_gr1d_short.sh REF NEW WORKDIR DUMP..` | G1-G5: 1 and 20 steps of GR1D from restart dumps | GR1D binaries of the baseline commit (see `PLAN.md`) and of this branch, a compute node |
| `montecarlo/prepare.py`, `make mc`, `build/mc_nux` | Monte Carlo transport of nux (or anue: `prepare.py .. --anue`) through a frozen GR1D profile, with exact kinematics: an independent check of the size of the effect. Usage in `mc_nux.c` | gcc, h5py; minutes on a compute node |
| `regrid_dump.py in.h5 table.h5 out.h5` | restart file on another energy grid, for runs with frozen matter | h5py |
| `compare_runs.py off_dir on_dir ..` | averages of full runs, on minus off, and failure criteria | h5py |

`make python` rewrites `reference/*.dat`, which `test_flux` reads. Another compiler:
`make B=build_ifort FC=ifort FFLAGS=-O3 OMPFLAG=-qopenmp MODFLAG="-module " unit hook`.

`params/make_params.py out.par OUTDIR=.. KEY=VALUE ..` fills `params/base.par`, which is
`sample_parameter_files/latest_recommended_params` with the changes of Part 7 of the plan. Paths in it are
relative to the repository root, and GR1D wipes `OUTDIR` at the start.
