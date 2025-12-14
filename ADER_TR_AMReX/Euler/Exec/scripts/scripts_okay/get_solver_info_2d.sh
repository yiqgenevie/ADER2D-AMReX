#!/usr/bin/env bash
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
EXEC_DIR="$HERE/.."
CFG="${EXEC_DIR}/input_files/inputs_conv"

GRP=$(grep -E '^[[:space:]]*par\.GRP_SOLVER' "$CFG" | sed -E 's/.*=[[:space:]]*//; s/[[:space:]]+.*$//')
ORD=$(grep -E '^[[:space:]]*par\.ACCURACY'   "$CFG" | sed -E 's/.*=[[:space:]]*//; s/[[:space:]]+.*$//')

GRP=${GRP%%#*}
ORD=${ORD%%#*}
: "${GRP:=TT}"
: "${ORD:=5}"

echo "${GRP} ${ORD}"
