#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
EXEC_DIR="$HERE/.."
CFG="${EXEC_DIR}/input_files/inputs_conv2"

GRP=$(grep -E '^[[:space:]]*par\.GRP_SOLVER' "$CFG" | sed -E 's/.*=[[:space:]]*//; s/[[:space:]]+.*$//')
ORD=$(grep -E '^[[:space:]]*par\.ACCURACY'   "$CFG" | sed -E 's/.*=[[:space:]]*//; s/[[:space:]]+.*$//')

GRP=${GRP%%#*}
ORD=${ORD%%#*}
: "${GRP:=HEOC-FORCEALPHA}"
: "${ORD:=3}"

echo "${GRP} ${ORD}"
