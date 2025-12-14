#!/usr/bin/env python3
import sys
import argparse
from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt

# ===== User-configurable error levels =====
err_levels = [1e-8, 1e-10, 1e-12]
# ==========================================

# Font & style (Times-like without needing LaTeX installed)
plt.rcParams.update({
    "text.usetex": False,
    "mathtext.fontset": "stix",
    "font.family": "STIXGeneral",
    "font.size": 16,
    "axes.titlesize": 18,
    "axes.labelsize": 18,
    "legend.fontsize": 11,   # small; stacked in a box
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "axes.unicode_minus": False,
})

def read_efficiency_dat(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"Cannot find file: {path}")
    meta = {"norm": None, "error_level": None}
    by_order = {}
    current_order = None
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("# Efficiency data"):
                m_norm = re.search(r"norm=([A-Za-z0-9_+\-]+)", s)
                if m_norm:
                    meta["norm"] = m_norm.group(1)
                m_err = re.search(r"error_level=([0-9eE.+\-]+)", s)
                if m_err:
                    try:
                        meta["error_level"] = float(m_err.group(1))
                    except ValueError:
                        pass
                continue
            if s.startswith("# ORDER"):
                try:
                    current_order = int(s.split()[-1])
                    if current_order not in by_order:
                        by_order[current_order] = []
                except Exception:
                    current_order = None
                continue
            if s.startswith("#") or current_order is None:
                continue
            parts = s.split()
            if len(parts) >= 3:
                try:
                    mesh = int(float(parts[0]))
                    err = float(parts[1])
                    runtime = float(parts[2])
                    by_order[current_order].append((mesh, err, runtime))
                except ValueError:
                    continue
    for k, rows in by_order.items():
        if rows:
            by_order[k] = np.array(rows, dtype=float)
    return meta, by_order

def fit_loglog(time_s: np.ndarray, err: np.ndarray):
    # Fit log10(err) = a + b * log10(time)
    logt = np.log10(time_s)
    loge = np.log10(err)
    b, a = np.polyfit(logt, loge, 1)  # slope, intercept
    return a, b

def runtime_for_error(a: float, b: float, target_error: float):
    # Solve for time s.t. log10(err) = a + b*log10(time)
    if abs(b) < 1e-14:
        return np.nan
    logt = (np.log10(target_error) - a) / b
    return 10 ** logt

def _human_time(x: float) -> str:
    # Pretty label for bar tops (no sci notation)
    if x >= 1000:
        return f"{x:.1f}"
    elif x >= 100:
        return f"{x:.1f}"
    elif x >= 10:
        return f"{x:.1f}"
    else:
        return f"{x:.1f}"

def make_grouped_barplot(by_order, err_levels, norm, out_pdf: Path):
    orders_sorted = sorted(by_order.keys())
    n_orders = len(orders_sorted)
    n_levels = len(err_levels)

    # Build runtimes [n_levels x n_orders]
    runtimes = np.full((n_levels, n_orders), np.nan)
    has_data = np.zeros((n_levels, n_orders), dtype=bool)

    for j, order in enumerate(orders_sorted):
        arr = by_order[order]
        # keep positive values only
        arr = arr[(arr[:, 1] > 0) & (arr[:, 2] > 0)]
        if arr.size == 0:
            continue
        a, b = fit_loglog(arr[:, 2], arr[:, 1])
        for i, level in enumerate(err_levels):
            rt = runtime_for_error(a, b, level)
            if np.isfinite(rt) and rt > 0:
                runtimes[i, j] = rt
                has_data[i, j] = True

    # Pastel colors + transparency
    pastel = [
        (1.0, 0.6, 0.6),   # pastel red
        (0.6, 0.85, 0.6),  # pastel green
        (0.6, 0.7, 1.0),   # pastel blue
        (1.0, 0.8, 0.6),   # pastel orange
        (0.85, 0.6, 0.85), # pastel purple
        (0.7, 0.9, 0.9),   # pastel cyan
    ]

    # Legend labels (stacked)
    norm_disp = (norm or "").upper()
    norm_tag = {"": "", "L1": "L1", "L2": "L2",
                "LINF": "Linf", "L-INF": "Linf", "L_INFINITY": "Linf"}.get(norm_disp, norm_disp)
    legend_labels = [f"{norm_tag} err = {lvl:.1e}" if norm_tag else f"err = {lvl:.1e}"
                     for lvl in err_levels]

    fig, ax = plt.subplots(figsize=(8.8, 6.0))
    x = np.arange(n_orders)
    bar_width = 0.8 / n_levels
    offset0 = -0.4 + bar_width/2
    ax.set_yscale("log")

    # Compute y-limits that include the tallest bar + headroom for labels
    finite_vals = runtimes[np.isfinite(runtimes) & (runtimes > 0)]
    if finite_vals.size == 0:
        ymin, ymax = 1e-3, 1.0
    else:
        ymin = max(1e-3, np.nanmin(finite_vals)*0.8)
        ymax = np.nanmax(finite_vals)
        ymax *= 2.5  # generous headroom so labels stay inside
    ax.set_ylim(ymin, ymax)

    # Draw bars + labels
    for i in range(n_levels):
        color = pastel[i % len(pastel)]
        bar_x = x + offset0 + i * bar_width
        # Where runtime is missing, draw a tiny hatched placeholder instead of nothing
        heights = np.where(has_data[i], runtimes[i], ymin*1.02)
        bars = ax.bar(
            bar_x,
            heights,
            width=bar_width,
            color=color,
            edgecolor="black",
            linewidth=0.9,
            alpha=0.8,
            label=legend_labels[i],
            hatch=np.where(has_data[i], "", "//")
        )
        # Horizontal bar labels, clipped inside y-limit
        y_top = ax.get_ylim()[1]
        for k, bar in enumerate(bars):
            rt = runtimes[i, k]
            if np.isfinite(rt) and rt > 0:
                y_text = min(rt * 1.10, y_top * 0.9)
                txt = _human_time(rt)
            else:
                y_text = min((ymin*1.10), y_top * 0.95)
                txt = "n/a"
            x_pos = bar.get_x() + bar.get_width() - 0.02*bar.get_width()
            ax.text(
                x_pos,
                y_text,
                txt,
                ha="right", va="bottom",
                fontsize=10.5
            )

    # X ticks: just the orders, centered on groups
    ax.set_xticks(x)
    ax.set_xticklabels([f"{o}" for o in orders_sorted])
    xmin, xmax = ax.get_xlim()
    ax.set_xlim(xmin - 0.1, xmax)   # push left boundary half a tick left

    # Labels
    ax.set_xlabel("Order of accuracy")
    ax.set_ylabel("Total wall clock time [s]")

    # Grid and legend (stacked, boxed in the top-right)
    ax.grid(True, which="both", axis="y", linestyle=":", linewidth=0.8)
    ax.legend(
        loc="upper right",
        frameon=True,
        fancybox=False,
        edgecolor="black",
        facecolor="white",
        framealpha=1.0,
        ncol=1,
        borderpad=0.6
    )

    plt.tight_layout()
    plt.savefig(out_pdf, format="pdf")
    plt.close()
    print(f"Saved grouped bar plot: {out_pdf.resolve()}")

def main():
    parser = argparse.ArgumentParser(description="Grouped bar chart of runtimes to reach given error levels")
    parser.add_argument("datfile", help="Efficiency_*.dat")
    args = parser.parse_args()

    dat_path = Path(args.datfile)
    meta, by_order = read_efficiency_dat(dat_path)
    norm = meta.get("norm", None)
    out_pdf = dat_path.with_suffix("").name + "_grouped_barplot.pdf"
    make_grouped_barplot(by_order, err_levels, norm, Path(out_pdf))

if __name__ == "__main__":
    main()
