#!/usr/bin/env bash
# Usage:
#   make_conv_table.sh <dat_file> <style: latex|text> <solver_prefix> <solver_suffix> "<caption>"
# Example:
#   ERRP=12 ORDP=6 RTP=5 ./make_conv_table.sh ADER-TT5_Conv2D.dat latex "ADER-TT" "5" "Convergence table"

set -euo pipefail

DAT="${1:?need .dat path}"
STYLE="${2:-latex}"              # latex | text
SOLVER_PREFIX="${3:-ADER}"
SOLVER_SUFFIX="${4:-}"
CAP="${5:-Convergence results}"

# === Configurable precision (defaults are generous) ===
# ERRP: digits after decimal for errors (scientific)
# ORDP: digits after decimal for observed orders
# RTP : digits after decimal for runtime
ERRP="${ERRP:-14}"
ORDP="${ORDP:-6}"
RTP="${RTP:-6}"

# You can pass the full solver label already formatted if you prefer.
solverFmt="${SOLVER_PREFIX}${SOLVER_SUFFIX}"

awk -v sty="$STYLE" -v solver="$solverFmt" -v cap="$CAP" \
    -v errp="$ERRP" -v ordp="$ORDP" -v rtp="$RTP" '
BEGIN{
    solverLatex = "\\\\textbf{" solver "}";

    if(sty=="latex"){
        print "\\\\documentclass[10pt]{article}";
        print "\\\\usepackage[a4paper,margin=2cm]{geometry}";
        print "\\\\usepackage{amsmath}";
        print "\\\\begin{document}";
        print "";
        print "\\\\begin{table}[h]";
        print "\\\\centering";
        print "\\\\caption{" cap " \\\\vspace{0.3cm}}";
        print "\\\\begin{tabular}{|c|c|c|c|c|c|c|c|c|}\\\\hline";
        print "Solver & $N$ & $L_1$ & $O_{1}$ & $L_2$ & $O_{2}$ & $L_{\\\\infty}$ & $O_{\\\\infty}$ & runtime [s] \\\\ \\\\hline";
    } else {
        printf "%-18s %-8s %-18s %-10s %-18s %-10s %-18s %-10s %-12s\n",
               "Solver","N","L1","O1","L2","O2","Linf","Oinf","runtime";
        print  "---------------------------------------------------------------------------------------------------------------------";
    }
}
# Expected .dat layout (9 fields):
# N L1 O1 L2 O2 Linf Oinf runtime
$1!~/^#/ && NF>=8 {
    N      = $1;
    L1     = $2;  O1 = $3;
    L2     = $4;  O2 = $5;
    Linf   = $6;  Oinf = $7;
    RT     = $8;

    # Print with dynamic precision. Requires gawk (supports %.*e / %.*f).
    if(sty=="latex"){
        # If order fields contain "--", keep them as strings; otherwise format numerically.
        O1s = (O1=="--") ? "--" : sprintf("%.*f", ordp, O1+0);
        O2s = (O2=="--") ? "--" : sprintf("%.*f", ordp, O2+0);
        Ois = (Oinf=="--") ? "--" : sprintf("%.*f", ordp, Oinf+0);

        printf "%s & %d & %.*e & %s & %.*e & %s & %.*e & %s & %.*f \\\\\n",
               solverLatex, N,
               errp, L1+0, O1s,
               errp, L2+0, O2s,
               errp, Linf+0, Ois,
               rtp, RT+0;
    } else {
        O1s = (O1=="--") ? "--" : sprintf("%.*f", ordp, O1+0);
        O2s = (O2=="--") ? "--" : sprintf("%.*f", ordp, O2+0);
        Ois = (Oinf=="--") ? "--" : sprintf("%.*f", ordp, Oinf+0);

        printf "%-18s %-8d % -*e %-10s % -*e %-10s % -*e %-10s %-12.*f\n",
               solver, N,
               errp, L1+0, O1s,
               errp, L2+0, O2s,
               errp, Linf+0, Ois,
               rtp, RT+0;
    }
}
END{
    if(sty=="latex"){
        print "\\\\hline\\\\end{tabular}";
        print "\\\\end{table}";
        print "";
        print "\\\\end{document}";
    }
}
' "$DAT"
