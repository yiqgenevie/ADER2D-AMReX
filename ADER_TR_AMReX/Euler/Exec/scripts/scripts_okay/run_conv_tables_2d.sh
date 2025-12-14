#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
EXEC_DIR="$HERE/.."
cd "$EXEC_DIR"

OUTDIR="StudyConv/Output"
mkdir -p "$OUTDIR"

# 1) Run the convergence study (prompts include ACCURACY + MPI ranks)
scripts/run_conv_2d.sh

# 2) Pick newest .dat
DAT=$(ls -1t "$OUTDIR"/*.dat | head -1) || { echo "No .dat in $OUTDIR"; exit 1; }
echo "Newest data file: $DAT"

# 3) Parse solver label and order directly from the .dat filename
#    Expect: .../ADER-TT<ord>_Conv2D.dat  (e.g., ADER-TT3_Conv2D.dat)
base="$(basename "$DAT")"
# Strip prefix/suffix -> "TT3"
tag="${base#ADER-}"
tag="${tag%_Conv2D.dat}"

# Split into GRP (letters) and ORD (digits)
GRP="$(echo "$tag" | sed -E 's/[^A-Za-z].*$//')"   # TT
ORD="$(echo "$tag" | sed -E 's/^[^0-9]*([0-9]+).*$/\1/')"  # 3,4,5,...

solverFmt="ADER-${GRP}${ORD}"

# 4) Caption
CAP="Convergence on Euler 2D (SMOOTHVORT), periodic in y, \\(\\gamma=1.4\\). Solver: \\textbf{$solverFmt}. Runtime is wall-clock seconds."

# 5) ASCII table -> OUTDIR
TXT="${OUTDIR}/${solverFmt}_Conv2D_table.txt"
scripts/make_conv_table.sh "$DAT" ascii "$GRP" "$ORD" "$CAP" > "$TXT"

# 6) LaTeX (+ PDF if available) -> OUTDIR
TEX="${OUTDIR}/${solverFmt}_Conv2D_Table.tex"
PDF="${OUTDIR}/${solverFmt}_Conv2D_Table.pdf"
scripts/make_conv_table.sh "$DAT" latex "$GRP" "$ORD" "$CAP" > "$TEX"

if command -v pdflatex >/dev/null 2>&1; then
  (pdflatex -interaction=batchmode -output-directory "$OUTDIR" "$TEX" >/dev/null) || true
  rm -f "${TEX%.tex}.aux" "${TEX%.tex}.log" 2>/dev/null || true
else
  echo "pdflatex not found; produced LaTeX only."
fi

echo "Tables written:"
echo "  $TXT"
echo "  $TEX"
[[ -f "$PDF" ]] && echo "  $PDF"
