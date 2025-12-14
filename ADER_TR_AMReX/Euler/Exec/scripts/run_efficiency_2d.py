#!/usr/bin/env python3
import os
import shutil
import subprocess
from pathlib import Path
from decimal import Decimal, getcontext

getcontext().prec = 30  # numeric safety for parsing/fit

# ================== USER SETTINGS (edit here) ==================
orders = [3]                     # which orders to run
norm_choice = "L2"                  # "L1", "L2", or "Linf" for efficiency dataset
error_levels = [1e-8, 1e-10, 1e-12] # used later by plot_efficiency_bar.py

# coarsest mesh N0 (cells per dim), number of meshes K, MPI ranks
N0_by_order   = {2: 64, 3: 48, 4: 32, 5: 24, 6: 16}
K_by_order    = {2:  5, 3:  5, 4:  5, 5:  5, 6:  5}
ranks_default = 6

# Also create LaTeX (and text) tables for each run?
CREATE_TABLES = True
# ===============================================================

# Paths (relative to Euler/Exec/, i.e., same place as your other scripts)
BASE = Path(__file__).resolve().parent.parent   # .../Euler/Exec
RUN_2D = BASE / "scripts" / "run_conv_2d.sh"
OUTDIR = BASE / "StudyConv" / "Output"          # where *_Conv2D.dat files go
EFFDIR = BASE / "StudyConv" / "Efficiency"      # efficiency outputs
PLOT_BAR = BASE / "scripts" / "plot_efficiency_bar.py"
MAKE_TABLE = BASE / "scripts" / "make_conv_table.sh"

DAT_GLOB = "ADER-TR1{ord}_Conv2D.dat"  # produced by run_conv_2d.sh

def _parse_conv2d_dat(dat_path: Path, norm_choice: str):
    """
    Read a convergence .dat with 8 columns:
      mesh  L1  O1  L2  O2  Linf  Oinf  runtime
    Return list of (mesh, err, runtime) using chosen norm.
    """
    rows = []
    if not dat_path.exists():
        return rows
    which = norm_choice.upper()
    for line in dat_path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) < 8:
            continue
        try:
            N    = int(float(parts[0]))
            L1   = Decimal(parts[1])
            L2   = Decimal(parts[3])
            Linf = Decimal(parts[5])
            rt   = Decimal(parts[7])
        except Exception:
            continue
        err = L1 if which == "L1" else (L2 if which == "L2" else Linf)
        if err > 0 and rt > 0:
            rows.append((N, err, rt))
    return rows

def run_one_order(order: int, N0: int, K: int, ranks: int) -> Path:
    """
    Drive the interactive run_conv_2d.sh by feeding answers via stdin:
      N0, K, ACCURACY, RANKS
    Returns the path to the produced ADER-TR1<ord>_Conv2D.dat.
    """
    print(f"\n=== 2D Efficiency: ORDER={order}  N0={N0}  K={K}  MPI={ranks} ===")
    if not RUN_2D.exists():
        raise FileNotFoundError(f"Cannot find {RUN_2D}")

    # Provide four answers on separate lines to stdin.
    answers = f"{N0}\n{K}\n{order}\n{ranks}\n".encode()
    rc = subprocess.run(["bash", str(RUN_2D)], cwd=BASE, input=answers).returncode
    if rc != 0:
        raise RuntimeError(f"run_conv_2d.sh failed for order {order} (rc={rc})")

    # Expected file name
    dat = OUTDIR / DAT_GLOB.format(ord=order)
    if not dat.exists():
        # Fallback: pick newest .dat if name changed for any reason
        candidates = sorted(OUTDIR.glob("*.dat"), key=lambda p: p.stat().st_mtime, reverse=True)
        if not candidates:
            raise FileNotFoundError(f"No .dat files found in {OUTDIR}")
        dat = candidates[0]
        print(f"  (warning) Expected {DAT_GLOB.format(ord=order)}, using newest: {dat.name}")
    return dat

def make_tables_for_dat(dat_path: Path):
    """
    Create text and LaTeX tables (and PDF if pdflatex is available) from a given .dat.
    Uses ERRP=3 so errors print with 4 significant figures in scientific notation.
    """
    if not MAKE_TABLE.exists():
        print(f"⚠️  Table script not found: {MAKE_TABLE}")
        return
    base = dat_path.name  # e.g., ADER-TT4_Conv2D.dat
    tag  = base.removeprefix("ADER-").removesuffix("_Conv2D.dat")  # e.g., "TT4"
    # Split letters (group) and digits (order)
    grp = "".join([c for c in tag if c.isalpha()]) or "TR1"
    ord_digits = "".join([c for c in tag if c.isdigit()]) or "?"
    solverFmt = f"ADER-{grp}{ord_digits}"

    # Output names
    tex = OUTDIR / f"{solverFmt}_Conv2D_Table.tex"
    pdf = OUTDIR / f"{solverFmt}_Conv2D_Table.pdf"
    txt = OUTDIR / f"{solverFmt}_Conv2D_table.txt"

    # Caption (match your other script)
    cap = (r"Convergence on Euler 2D (SMOOTHVORT), periodic in y, "
           r"\(\gamma=1.4\). Solver: \textbf{" + solverFmt + r"}. "
           r"Runtime is wall-clock seconds.")

    env = os.environ.copy()
    # ERRP=3 -> %.*e with 3 digits after decimal = 4 significant figures
    env.update({"ERRP": "3", "ORDP": "4", "RTP": "4"})

    # Text table (optional; nice to have alongside LaTeX)
    try:
        with open(txt, "w") as f:
            subprocess.run(
                ["bash", str(MAKE_TABLE), str(dat_path), "text", grp, ord_digits, cap],
                cwd=BASE, env=env, check=True, stdout=f
            )
        print(f"📝 Wrote text table: {txt}")
    except Exception as e:
        print(f"⚠️  Could not write text table: {e}")

    # LaTeX table
    try:
        with open(tex, "w") as f:
            subprocess.run(
                ["bash", str(MAKE_TABLE), str(dat_path), "latex", grp, ord_digits, cap],
                cwd=BASE, env=env, check=True, stdout=f
            )
        print(f"📄 Wrote LaTeX table: {tex}")
    except Exception as e:
        print(f"⚠️  Could not write LaTeX table: {e}")
        return

    # Compile to PDF if available
    if shutil.which("pdflatex"):
        try:
            subprocess.run(
                ["pdflatex", "-interaction=batchmode", "-output-directory", str(OUTDIR), str(tex)],
                cwd=BASE, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
            )
            # clean aux/log
            for ext in (".aux", ".log"):
                aux = tex.with_suffix(ext)
                if aux.exists():
                    aux.unlink(missing_ok=True)
            print(f"✅ Compiled PDF: {pdf}")
        except Exception as e:
            print(f"⚠️  pdflatex failed: {e}")
    else:
        print("ℹ️  pdflatex not found; LaTeX source written without PDF.")

def main():
    EFFDIR.mkdir(parents=True, exist_ok=True)

    # Gather all orders into one dataset (for efficiency plots)
    out_dat = EFFDIR / f"Efficiency2D_{norm_choice.upper()}.dat"
    with out_dat.open("w") as out:
        out.write(f"# Efficiency data 2D (norm={norm_choice}, "
                  f"levels={','.join(f'{e:.0e}' for e in error_levels)})\n")
        out.write("# Columns per block: mesh  error  runtime\n\n")

        for ordv in orders:
            N0 = N0_by_order.get(ordv, 32)
            K  = K_by_order.get(ordv, 6)
            dat_path = run_one_order(ordv, N0, K, ranks_default)

            # NEW: create LaTeX (and text) tables for this order
            if CREATE_TABLES:
                make_tables_for_dat(dat_path)

            # Efficiency dataset
            rows = _parse_conv2d_dat(dat_path, norm_choice)
            out.write(f"# ORDER {ordv}\n")
            for (N, err, rt) in rows:
                # keep high precision here; change to .3e if you prefer 4 sig figs
                out.write(f"{N:6d}  {float(err):.8e}  {float(rt):.6f}\n")
            out.write("\n")

    print(f"\n📄 Wrote 2D efficiency dataset: {out_dat}")

    # Hand off to your bar-plotter
    if PLOT_BAR.exists():
        print("▶️  Launching plot_efficiency_bar.py …")
        subprocess.run(["python3", str(PLOT_BAR), str(out_dat)], cwd=EFFDIR)
    else:
        print(f"⚠️  plot_efficiency_bar.py not found at {PLOT_BAR}")
        print(f"    You can run it manually from {EFFDIR} as:")
        print(f"      python3 plot_efficiency_bar.py {out_dat.name}")

if __name__ == "__main__":
    main()
