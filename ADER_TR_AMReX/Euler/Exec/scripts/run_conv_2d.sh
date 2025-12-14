#!/usr/bin/env bash
# 2D convergence runner for ADER AMReX (TT solver).
# Parses HIGH-PRECISION errors from stdout (THE L*_ERR IS: ...),
# then writes StudyConv/Output/ADER-TT<ord>_Conv2D.dat with:
#   - errors in scientific notation, exactly 4 sig figs (%.3e)
#   - first-row orders as "--", later as %.4f
#   - runtime with %.4f

set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
EXEC_DIR="$HERE/.."
cd "$EXEC_DIR"

# EXE="./main2d.gnu.MPI.ex"
EXE="./main2d.llvm.ex"
INPUTS="input_files/inputs_conv2"
OUTDIR="StudyConv/Output"
mkdir -p "$OUTDIR"

# Prompts (run_efficiency_2d.py will feed these via stdin)
read -rp "Coarsest mesh N (cells per dim, square): " N0
read -rp "How many meshes (factor 2 each time): " K
read -rp "Desired method accuracy (e.g., 3,4,5,6): " ACC
read -rp "MPI ranks [default 6]: " RANKS
RANKS="${RANKS:-10}"

# Read solver tag (TT) & old order; we override with ACC
read GRP _OLDORD < <(scripts/get_solver_info_2d.sh)
: "${GRP:=TT_FORCEALPHA}"
SOLVER_FMT=$(echo "ADER-${GRP}${ACC}" | tr _ -)

# Restore inputs on exit
trap '[[ -f "${INPUTS}.backup_runconv2d" ]] && mv -f "${INPUTS}.backup_runconv2d" "$INPUTS" || true' EXIT
cp -f "$INPUTS" "${INPUTS}.backup_runconv2d"

# ---- Patch helpers ----
patch_accuracy() {
  local ACC="$1"
  awk -v ACC="$ACC" '
    BEGIN{done=0}
    /^[[:space:]]*par\.ACCURACY[[:space:]]*=/ {
      cmt=""; if (index($0,"#")>0) cmt=substr($0, index($0,"#"));
      printf("par.ACCURACY = %s%s\n", ACC, (cmt!=""?" "cmt:""));
      done=1; next
    }
    {print}
    END{ if(!done){ exit 2 } }
  ' "$INPUTS" > "${INPUTS}.tmp" && mv "${INPUTS}.tmp" "$INPUTS"
}

patch_ncell() {
  local N="$1"
  awk -v N="$N" '
    BEGIN{patched=0}
    /^[[:space:]]*amr\.n_cell[[:space:]]*=/ {
      rhs=substr($0, match($0,/=/)+1); n=split(rhs, t, /[[:space:]]+/); rep=0
      printf("amr.n_cell =");
      for(i=1;i<=n;i++){
        if(t[i]~/^[0-9]+$/){rep++; if(rep<=2) t[i]=N}
        if(length(t[i])>0) printf(" %s", t[i])
      }
      printf("\n"); patched=1; next
    }
    {print}
    END{ if(!patched){ exit 2 } }
  ' "$INPUTS" > "${INPUTS}.tmp" && mv "${INPUTS}.tmp" "$INPUTS"
} 

# ---- Parse from STDOUT log (high precision) ----
# Return "L1 L2 Linf runtime"
parse_from_log() {
  local log="$1"
  local L1 L2 LI RT
  L1=$(awk '/THE L1_ERR IS:/   {v=$NF} END{print v}' "$log")
  L2=$(awk '/THE L2_ERR IS:/   {v=$NF} END{print v}' "$log")
  LI=$(awk '/THE LINF_ERR IS:/ {v=$NF} END{print v}' "$log")
  RT=$(awk '/^Run time =/      {v=$NF} END{print v}' "$log")
  echo "$L1 $L2 $LI $RT"
}

# ---- Apply chosen accuracy once ----
patch_accuracy "$ACC" || { echo "ERROR: could not set par.ACCURACY"; exit 1; }
echo "Set par.ACCURACY = $ACC"

MESHS=(); L1S=(); L2S=(); LIS=(); RTS=()

for ((m=0; m< K; m++)); do
  N=$(( N0 << m ))
  echo ""
  echo "=================="
  echo "Run $((m+1))/$K :: N = ${N} x ${N} :: MPI ranks = ${RANKS} :: ACCURACY = ${ACC}"
  echo "=================="

  patch_ncell "$N" || { echo "ERROR patching amr.n_cell"; exit 1; }

  # Run and capture stdout (high precision)
  LOG=$(mktemp)
  set +e
  mpiexec -n "$RANKS" "$EXE" "$INPUTS" | tee "$LOG"
  rc=$?
  set -e
  (( rc == 0 )) || { echo "ERROR: solver exit $rc on N=${N}"; rm -f "$LOG"; exit $rc; }

  read -r L1 L2 LI RT < <(parse_from_log "$LOG")
  rm -f "$LOG"

  # sanity check
  for v in "$L1" "$L2" "$LI" "$RT"; do
    [[ "$v" =~ ^[-+]?([0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?)$ ]] || { echo "ERROR: parse failed"; exit 2; }
  done

  # Pretty line: 4 sig figs in scientific
  printf "Parsed: L1=%.3e  L2=%.3e  Linf=%.3e  runtime=%.4fs\n" "$L1" "$L2" "$LI" "$RT"

  MESHS+=("$N"); L1S+=("$L1"); L2S+=("$L2"); LIS+=("$LI"); RTS+=("$RT")
done

# ---- Write convergence .dat (4 sig figs sci) ----
DAT="$OUTDIR/ADER-${GRP}${ACC}_Conv2D.dat"
: > "$DAT"
echo "# N  L1  O1  L2  O2  Linf  Oinf  runtime" >> "$DAT"

for i in "${!MESHS[@]}"; do
  N="${MESHS[$i]}"; L1="${L1S[$i]}"; L2="${L2S[$i]}"; LI="${LIS[$i]}"; RT="${RTS[$i]}"

  if (( i == 0 )); then
    O1s="--"; O2s="--"; OIs="--"
  else
    Np="${MESHS[$((i-1))]}"
    r=$(awk -v a="$N" -v b="$Np" 'BEGIN{ if (b==0) print 0; else print a/b }')
    O1s=$(awk -v ep="${L1S[$((i-1))]}" -v e="$L1" -v r="$r" 'BEGIN{ if (ep>0 && e>0 && r>1) printf("%.4f", log(ep/e)/log(r)); else print "--"; }')
    O2s=$(awk -v ep="${L2S[$((i-1))]}" -v e="$L2" -v r="$r" 'BEGIN{ if (ep>0 && e>0 && r>1) printf("%.4f", log(ep/e)/log(r)); else print "--"; }')
    OIs=$(awk -v ep="${LIS[$((i-1))]}" -v e="$LI" -v r="$r" 'BEGIN{ if (ep>0 && e>0 && r>1) printf("%.4f", log(ep/e)/log(r)); else print "--"; }')
  fi

  # Errors in **scientific with exactly 4 sig figs** (%.3e)
  printf "%d %.3e %s %.3e %s %.3e %s %.4f\n" \
         "$N" "$L1" "$O1s" "$L2" "$O2s" "$LI" "$OIs" "$RT" >> "$DAT"
done

echo ""
echo "Wrote convergence data:"
echo "  $DAT"
