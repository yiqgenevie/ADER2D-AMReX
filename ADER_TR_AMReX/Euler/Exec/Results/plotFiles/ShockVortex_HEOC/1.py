import yt
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams["font.family"] = "serif"
mpl.rcParams["font.serif"] = ["Times New Roman", "Times"]
mpl.rcParams["mathtext.fontset"] = "stix"
mpl.rcParams["font.size"] = 12

PLOTFILE = "plt_sv01385"
FIELD    = ("boxlib", "RHO")

# 物理域范围（你要严格 0-4 / 0-1）
X0, X1 = 0.0, 2.0
Y0, Y1 = 0.0, 1.0

# 图像分辨率（长条域 4:1）
NX, NY = 2400, 600

# 颜色范围（先对齐你 VisIt 的 max）
ZMIN, ZMAX = 0.999, 1.954
CMAP = "Rainbow"

ds = yt.load(PLOTFILE)
print("time =", float(ds.current_time))

# 关键：用 slice 对象（它有 axis），不要用 region
# "z" 对应 axis=2
sl = ds.slice(2, 0.0)

# FRB 的 bounds 格式是 (xmin, xmax, ymin, ymax)
frb = yt.FixedResolutionBuffer(sl, (X0, X1, Y0, Y1), (NX, NY))
A = frb[FIELD].d  # numpy 2D array, shape ~ (NY, NX)

# --- matplotlib: 底图 + 等值线 ---
fig, ax = plt.subplots(figsize=(8, 4.2), dpi=300)

im = ax.imshow(
    A,
    origin="lower",
    extent=[X0, X1, Y0, Y1],   # 强制物理坐标
    vmin=ZMIN, vmax=ZMAX,
    cmap=CMAP,
    aspect="auto"
)

# 等值线（你可以调 levels 数量）
levels = np.linspace(ZMIN, ZMAX, 35)
ax.contour(
    np.linspace(X0, X1, NX),
    np.linspace(Y0, Y1, NY),
    A,
    levels=levels,
    colors="k",
    linewidths=0.35,
    alpha=0.7
)

ax.set_xlim(X0, X1)
ax.set_ylim(Y0, Y1)
ax.set_xlabel("x")
ax.set_ylabel("y")

cbar = fig.colorbar(im, ax=ax, pad=0.02)
cbar.set_label("RHO")

fig.tight_layout()
out = f"ShockVortex_RHO_contour_{PLOTFILE}.png"
fig.savefig(out)
print("Saved:", out)
