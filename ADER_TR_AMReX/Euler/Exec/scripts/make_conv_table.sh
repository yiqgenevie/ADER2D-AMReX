#!/usr/bin/env bash
# make_conv_table.sh <dat_file> <style: latex|text|ascii> <solver_prefix> <solver_suffix> "<caption>"
set -euo pipefail

if ! command -v gawk >/dev/null 2>&1; then
  echo "ERROR: gawk not found (needed for %.*e). Install with: sudo apt-get install -y gawk" >&2
  exit 1
fi

DAT="${1:?need .dat path}"
STYLE="${2:-latex}"              # latex | text | ascii
SOLVER_PREFIX="${3:-ADER}"
SOLVER_SUFFIX="${4:-}"
CAP="${5:-Convergence results}"

# Precision controls (for %e: digits AFTER the decimal; 3 => 4 significant figures)
ERRP="${ERRP:-3}"   # errors in scientific notation -> 4 sig figs by default
ORDP="${ORDP:-4}"   # order columns -> 4 decimals
RTP="${RTP:-4}"     # runtime -> 4 decimals

solverFmt="${SOLVER_PREFIX}${SOLVER_SUFFIX}"

# map ascii->text
case "$STYLE" in
  ascii|text) MODE="text" ;;
  latex)      MODE="latex" ;;
  *)          MODE="text" ;;
esac

gawk -v mode="$MODE" -v solver="$solverFmt" -v cap="$CAP" \
     -v errp="$ERRP" -v ordp="$ORDP" -v rtp="$RTP" '
BEGIN{
    solverLatex = "\\textbf{" solver "}";
    if(mode=="latex"){
        print "\\documentclass[10pt]{article}";
        print "\\usepackage[a4paper,margin=2cm]{geometry}";
        print "\\usepackage{amsmath}";
        print "\\begin{document}";
        print "";
        print "\\begin{table}[h]";
        print "\\centering";
        # cap is passed in exactly as provided (so you can include math like \(\\gamma\))
        print "\\caption{" cap " \\vspace{0.3cm}}";
        print "\\begin{tabular}{|c|c|c|c|c|c|c|c|c|}\\hline";
        print "Solver & $N$ & $L_1$ & $O_{1}$ & $L_2$ & $O_{2}$ & $L_{\\infty}$ & $O_{\\infty}$ & runtime [s] \\\\ \\hline";
    } else {
        printf "%-18s %-8s %-18s %-10s %-18s %-10s %-18s %-10s %-12s\n",
               "Solver","N","L1","O1","L2","O2","Linf","Oinf","runtime";
        print  "---------------------------------------------------------------------------------------------------------------------";
    }
}
# .dat columns: N  L1  O1  L2  O2  Linf  Oinf  runtime
$1 !~ /^#/ && NF>=8 {
    N    = $1;
    L1   = $2;  O1 = $3;
    L2   = $4;  O2 = $5;
    Linf = $6;  Oi = $7;
    RT   = $8;

    # format orders (keep -- if non-numeric)
    O1s = (O1=="--"||O1=="-") ? "--" : sprintf("%.*f", ordp, O1+0);
    O2s = (O2=="--"||O2=="-") ? "--" : sprintf("%.*f", ordp, O2+0);
    Ois = (Oi=="--"||Oi=="-") ? "--" : sprintf("%.*f", ordp, Oi+0);

    if(mode=="latex"){
        printf "%s & %d & %.*e & %s & %.*e & %s & %.*e & %s & %.*f \\\\\n",
               solverLatex, N,
               errp, L1+0, O1s,
               errp, L2+0, O2s,
               errp, Linf+0, Ois,
               rtp, RT+0;
    } else {
        printf "%-18s %-8d % -*e %-10s % -*e %-10s % -*e %-10s %-12.*f\n",
               solver, N,
               errp, L1+0, O1s,
               errp, L2+0, O2s,
               errp, Linf+0, Ois,
               rtp, RT+0;
    }
}
END{
    if(mode=="latex"){
        print "\\hline\\end{tabular}";
        print "\\end{table}";
        print "";
        print "\\end{document}";
    }
}
' "$DAT"
