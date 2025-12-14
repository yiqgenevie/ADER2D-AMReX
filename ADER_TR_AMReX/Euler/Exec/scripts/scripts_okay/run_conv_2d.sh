#!/usr/bin/env bash
# 2D convergence runner for ADER AMReX (TT solver).
# - Prompts for: N0, K, ACCURACY, MPI ranks (default 6)
# - Patches par.ACCURACY and the first two entries of amr.n_cell for each run
# - Collects L1/L2/Linf + runtime; writes StudyConv/Output/ADER-TT<ord>_Conv2D.dat

set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
EXEC_DIR="$HERE/.."
cd "$EXEC_DIR"

EXE="./main2d.gnu.MPI.ex"
INPUTS="input_files/inputs_conv"
ERRFILE="StudyConv/Err_EULER_2D_ADER_TT.dat"
OUTDIR="StudyConv/Output"
mkdir -p "$OUTDIR"

# Prompts
read -rp "Coarsest mesh N (cells per dim, square): " N0
read -rp "How many meshes (factor 2 each time): " K
read -rp "Desired method accuracy (e.g., 3,4,5,6): " ACC
read -rp "MPI ranks [default 6]: " RANKS
RANKS="${RANKS:-6}"

# Read solver tag (still TT) & old order (for info only); we'll override with ACC
read GRP _OLDORD < <(scripts/get_solver_info_2d.sh)
: "${GRP:=TT}"

SOLVER_FMT=$(echo "ADER-${GRP}${ACC}" | tr _ -)

# Backup inputs; restore on exit
trap '[[ -f "${INPUTS}.backup_runconv2d" ]] && mv -f "${INPUTS}.backup_runconv2d" "$INPUTS" || true' EXIT
cp -f "$INPUTS" "${INPUTS}.backup_runconv2d"

# ---- Patch helpers ----

# Set par.ACCURACY = ACC  (preserve spacing/comments)
patch_accuracy() {
  local ACC="$1"
  awk -v ACC="$ACC" '
    BEGIN{done=0}
    /^[[:space:]]*par\.ACCURACY[[:space:]]*=/ {
      # keep comment if present
      cmt=""
      if (index($0,"#")>0) { cmt=substr($0, index($0,"#")) }
      printf("par.ACCURACY = %s%s\n", ACC, (cmt!=""?" "cmt:""))
      done=1
      next
    }
    {print}
    END{ if(!done){ exit 2 } }
  ' "$INPUTS" > "${INPUTS}.tmp" && mv "${INPUTS}.tmp" "$INPUTS"
}

# Replace the FIRST TWO integer tokens on amr.n_cell with N N (keep trailing tokens)
patch_ncell() {
  local N="$1"
  awk -v N="$N" '
    BEGIN{patched=0}
    /^[[:space:]]*amr\.n_cell[[:space:]]*=/ {
      line=$0
      pre=substr(line,1, match(line, /=/))
      rhs=substr(line, match(line, /=/)+1)
      n=split(rhs, t, /[[:space:]]+/)
      rep=0
      for (i=1;i<=n;i++){
        if (t[i] ~ /^[0-9]+$/) { rep++; if (rep<=2) t[i]=N }
      }
      printf("amr.n_cell =")
      for (i=1;i<=n;i++){ if(length(t[i])>0) printf(" %s", t[i]) }
      printf("\n")
      patched=1
      next
    }
    {print}
    END{ if(!patched){ exit 2 } }
  ' "$INPUTS" > "${INPUTS}.tmp" && mv "${INPUTS}.tmp" "$INPUTS"
}

# Wait & parse the error file into: L1 L2 Linf runtime
parse_errfile() {
  local f="$1"
  local timeout_s=60
  local waited=0
  while [[ ! -s "$f" && $waited -lt $timeout_s ]]; do
    sleep 0.2
    waited=$((waited+1))
  done
  [[ -s "$f" ]] || { echo "ERROR: $f not written after ${timeout_s}s." >&2; return 1; }

  mapfile -t nums < <(awk '
    $0 !~ /^[[:space:]]*#/ {
      for(i=1;i<=NF;i++)
        if ($i ~ /^[-+]?([0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?)$/) print $i
    }' "$f" | head -n 4)

  (( ${#nums[@]} >= 4 )) || { echo "ERROR: parse $f (got ${#nums[@]} numbers)" >&2; return 1; }
  echo "${nums[0]} ${nums[1]} ${nums[2]} ${nums[3]}"
}

# ---- Apply chosen accuracy once before running the mesh loop ----
if ! patch_accuracy "$ACC"; then
  echo "ERROR: could not patch par.ACCURACY in $INPUTS" >&2
  exit 1
fi
echo "Set par.ACCURACY = $ACC"

MESHS=(); L1S=(); L2S=(); LIS=(); RTS=()

for ((m=0; m< K; m++)); do
  N=$(( N0 << m ))
  echo ""
  echo "=================="
  echo "Run $((m+1))/$K :: N = ${N} x ${N} :: MPI ranks = ${RANKS} :: ACCURACY = ${ACC}"
  echo "=================="

  patch_ncell "$N" || { echo "ERROR patching amr.n_cell"; exit 1; }
  rm -f "$ERRFILE"

  set +e
  mpiexec -n "$RANKS" "$EXE" "input_files/inputs_conv"
  rc=$?
  set -e
  (( rc == 0 )) || { echo "ERROR: solver exit $rc on N=${N}"; exit $rc; }

  if ! read -r L1 L2 LI RT < <(parse_errfile "$ERRFILE"); then
    echo "ERROR: parsing $ERRFILE for N=${N}" >&2; exit 1
  fi
  echo "Parsed: L1=${L1}  L2=${L2}  Linf=${LI}  runtime=${RT}s"

  MESHS+=("$N"); L1S+=("$L1"); L2S+=("$L2"); LIS+=("$LI"); RTS+=("$RT")
done

# Convergence .dat (now includes chosen order in the name: ADER-TT<ACC>_Conv2D.dat)
DAT="$OUTDIR/${SOLVER_FMT}_Conv2D.dat"
: > "$DAT"

for i in "${!MESHS[@]}"; do
  N="${MESHS[$i]}"; L1="${L1S[$i]}"; L2="${L2S[$i]}"; LI="${LIS[$i]}"; RT="${RTS[$i]}"
  if (( i == 0 )); then O1=0; O2=0; OI=0
  else
    Np="${MESHS[$((i-1))]}"
    r=$(awk -v a="$N" -v b="$Np" 'BEGIN{print a/b}')
    O1=$(awk -v eprev="${L1S[$((i-1))]}" -v e="$L1" -v r="$r" 'BEGIN{print log(eprev/e)/log(r)}')
    O2=$(awk -v eprev="${L2S[$((i-1))]}" -v e="$L2" -v r="$r" 'BEGIN{print log(eprev/e)/log(r)}')
    OI=$(awk -v eprev="${LIS[$((i-1))]}" -v e="$LI" -v r="$r" 'BEGIN{print log(eprev/e)/log(r)}')
  fi
  printf "%d %.10e %.6f %.10e %.6f %.10e %.6f %.4f\n" \
    "$N" "$L1" "$O1" "$L2" "$O2" "$LI" "$OI" "$RT" >> "$DAT"
done

echo ""
echo "Wrote convergence data:"
echo "  $DAT"
