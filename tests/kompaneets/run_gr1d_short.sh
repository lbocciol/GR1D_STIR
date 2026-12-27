#!/bin/bash
# G1-G5: short GR1D runs from restart dumps. Run from anywhere:
#   run_gr1d_short.sh REF_BINARY NEW_BINARY WORKDIR DUMP [DUMP ..]      (WORKDIR relative to the repository root)
# REF_BINARY: GR1D of the baseline commit (see PLAN.md). Uses up to 16 cores for a few minutes. Exit code 1 if a test fails.
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE/../.." || exit 1
REF=${1:?reference binary}; NEW=${2:?new binary}; WORK=${3:?work directory}; shift 3
export OMP_STACKSIZE=512M OMP_PROC_BIND=false; ulimit -s unlimited
bad=0
run() { # name binary threads extra-steps KEY=VALUE..
  local d=$WORK/$tag/$1 bin=$2 nth=$3 nst=$4; shift 4
  mkdir -p "$d"
  python3 "$HERE/params/make_params.py" "$d.par" OUTDIR="$d" RESTART=1 RESTART_FILE="$dump" NTMAX=$((N0+nst)) "$@"
  OMP_NUM_THREADS=$nth "$bin" "$d.par" > "$d.log" 2>&1
  grep -q "ntmax reached" "$d.log" || echo "RUN FAILED $d.log"
}
last() { ls "$WORK/$tag/$1"/restart_nt_*.h5 | sort | tail -1; }
same() { # label run1 run2
  local out; out=$(h5diff "$(last $2)" "$(last $3)" 2>&1); local rc=$?
  if [ $rc -eq 0 ] && [ -z "$out" ]; then echo "ok   $1"; else echo "FAIL $1"; echo "$out" | head -20; bad=1; fi
}
for dump in "$@"; do
  tag=$(basename "$dump" .h5)
  N0=$(python3 -c "import h5py,sys;print(int(h5py.File(sys.argv[1])['nt'][0]))" "$dump")
  echo "== $tag"
  run ref1 $REF 1 20 & run ref8 $REF 8 20 & run absent $NEW 4 20 & run zero $NEW 4 20 KOMP=0 & wait
  run on1 $NEW 1 20 KOMP=1 & run on8 $NEW 8 20 KOMP=1 & run on8b $NEW 8 20 KOMP=1 & wait
  run supp $NEW 4 20 KOMP=1 SUPP=1 & run one_off $NEW 4 1 KOMP=0 & run one_on $NEW 4 1 KOMP=1 & wait
  same "G1 unmodified code, 1 and 8 threads" ref1 ref8
  same "G2 flag absent = unmodified code" ref1 absent
  same "G2 flag 0 = unmodified code" ref1 zero
  same "G4 flag on, 1 and 8 threads" on1 on8
  same "G5 flag on, two restarts" on8 on8b
  python3 "$HERE/check_onestep.py" "$dump" "$(last one_off)" "$(last one_on)" || bad=1
  grep -hiE "Kompaneets:|NaN|no tolerance" "$WORK/$tag"/*.log | head
done
exit $bad
