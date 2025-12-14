#!/usr/bin/env python3
import subprocess
import sys
import re
from pathlib import Path
from decimal import Decimal, getcontext

getcontext().prec = 30  # set precision to 30 significant digits


# ================== USER SETTINGS (edit here) ==================
orders = [4,5]      # only these orders in 2-D
norm_choice = "L2"         # which error to fit: "L1", "L2", or "Linf"
error_levels = [1e-8, 1e-10, 1e-12]  # used later by plot_efficiency_bar.py

# Per-order inputs for the interactive runner:
# coarsest mesh N0 (cells per dim), number of meshes K, MPI ranks
N0_by_order   = {2:64,3:48, 4: 32, 5: 24, 6: 24} #{2:48, 3: 32, 4: 24, 5: 24}
K_by_order    = {2:5,3:5, 4:6,5:6, 6:5  }#{2:5,3:5,4:5,5:5} #,  3: 4,  4: 4,  5: 4}
ranks_default = 6
# ===============================================================

# Paths (relative to Euler/Exec/, i.e., same place as your other scripts)
BASE = Path(__file__).resolve().parent.parent   # .../Euler/Exec
RUN_2D = BASE / "scripts" / "run_conv_2d.sh"
OUTDIR = BASE / "StudyConv" / "Output"          # where *_Conv2D.dat files go
EFFDIR = BASE / "StudyConv" / "Efficiency"      # new: efficiency outputs
PLOT_BAR = BASE / "scripts" / "plot_efficiency_bar.py"  # reuse your plotter

DAT_GLOB = "ADER-TT{ord}_Conv2D.dat"  # produced by run_conv_2d.sh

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
            N   = int(float(parts[0]))
            L1  = Decimal(parts[1])
            L2  = Decimal(parts[3])
            Linf= Decimal(parts[5])
            rt  = Decimal(parts[7])
        except ValueError:
            continue
        if which == "L1":       err = L1
        elif which == "L2":     err = L2
        else:                   err = Linf
        if err > 0 and rt > 0:
            rows.append((N, err, rt))
    return rows

def run_one_order(order: int, N0: int, K: int, ranks: int):
    """
    Drive the interactive run_conv_2d.sh by feeding answers via stdin:
      N0, K, ACCURACY, RANKS
    """
    print(f"\n=== 2D Efficiency: ORDER={order}  N0={N0}  K={K}  MPI={ranks} ===")
    if not RUN_2D.exists():
        raise FileNotFoundError(f"Cannot find {RUN_2D}")

    # Provide the four answers on separate lines to stdin.
    answers = f"{N0}\n{K}\n{order}\n{ranks}\n".encode()
    rc = subprocess.run(["bash", str(RUN_2D)], cwd=BASE, input=answers).returncode
    if rc != 0:
        raise RuntimeError(f"run_conv_2d.sh failed for order {order} (rc={rc})")

    # Expect newest file named like ADER-TT<ord>_Conv2D.dat
    dat = OUTDIR / DAT_GLOB.format(ord=order)
    if not dat.exists():
        # Fallback: pick newest .dat if name changed for any reason
        candidates = sorted(OUTDIR.glob("*.dat"), key=lambda p: p.stat().st_mtime, reverse=True)
        if not candidates:
            raise FileNotFoundError(f"No .dat files found in {OUTDIR}")
        dat = candidates[0]
        print(f"  (warning) Expected {DAT_GLOB.format(ord=order)}, using newest: {dat.name}")
    return dat

def main():
    EFFDIR.mkdir(parents=True, exist_ok=True)

    # Gather all orders into one dataset
    out_dat = EFFDIR / f"Efficiency2D_{norm_choice.upper()}.dat"
    with out_dat.open("w") as out:
        out.write(f"# Efficiency data 2D (norm={norm_choice}, levels={','.join(f'{e:.0e}' for e in error_levels)})\n")
        out.write("# Columns per block: mesh  error  runtime\n\n")

        for ordv in orders:
            N0 = N0_by_order.get(ordv, 32)
            K  = K_by_order.get(ordv, 6)
            dat_path = run_one_order(ordv, N0, K, ranks_default)
            rows = _parse_conv2d_dat(dat_path, norm_choice)
            out.write(f"# ORDER {ordv}\n")
            for (N, err, rt) in rows:
                out.write(f"{N:6d}  {err:.8e}  {rt:.6f}\n")
            out.write("\n")

    print(f"\n📄 Wrote 2D efficiency dataset: {out_dat}")

    # Hand off to your bar-plotter (same look & feel as 1D)
    if PLOT_BAR.exists():
        print("▶️  Launching plot_efficiency_bar.py …")
        subprocess.run(["python3", str(PLOT_BAR), str(out_dat)], cwd=EFFDIR)
    else:
        print(f"⚠️  plot_efficiency_bar.py not found at {PLOT_BAR}")
        print(f"    You can run it manually from {EFFDIR} as:")
        print(f"      python3 plot_efficiency_bar.py {out_dat.name}")

if __name__ == "__main__":
    main()
