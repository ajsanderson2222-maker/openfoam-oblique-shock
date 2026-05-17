"""
Render mesh schematic for the oblique shock case.
Output: images/mesh.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

IMAGES = Path("images")

# Domain: 4.1 x 1.0 m, 400 x 80 uniform cells
Lx, Ly = 4.1, 1.0
Nx, Ny = 400, 80

x = np.linspace(0, Lx, Nx + 1)
y = np.linspace(0, Ly, Ny + 1)

fig, axes = plt.subplots(2, 1, figsize=(13, 6), gridspec_kw={"height_ratios": [2, 1]})

# ── Top: full domain, every 10th gridline ────────────────────────────────────
ax = axes[0]
x_stride, y_stride = 10, 4
for xv in x[::x_stride]:
    ax.axvline(xv, color="steelblue", lw=0.35, alpha=0.7)
for yv in y[::y_stride]:
    ax.axhline(yv, color="steelblue", lw=0.35, alpha=0.7)

# Theoretical shock line (theta=10 deg, beta=28.13 deg)
beta = np.radians(28.13)
x_sh = np.array([0, Ly / np.tan(beta)])
y_sh = Ly - x_sh * np.tan(beta)
ax.plot(x_sh, y_sh, "r--", lw=1.5, label="Incident shock  β = 28.1°")

# Reflected shock from bottom symmetry plane
x_refl_start = Ly / np.tan(beta)
x_refl = np.array([x_refl_start, Lx])
y_refl = (x_refl - x_refl_start) * np.tan(beta)
ax.plot(x_refl, y_refl, "r:", lw=1.5, label="Reflected shock")

ax.set_xlim(0, Lx)
ax.set_ylim(0, Ly)
ax.set_ylabel("y (m)", fontsize=10)
ax.set_title(f"Oblique shock domain — Ma = 2.9, θ = 10°  "
             f"(flow left → right,  {Nx}×{Ny} uniform mesh)", fontsize=10)
ax.tick_params(labelbottom=False)
ax.legend(fontsize=8, loc="upper right")

# Annotate regions
ax.text(0.3, 0.75, "Freestream\nMa = 2.9\np = 1,  T = 1", fontsize=8,
        ha="center", va="center", color="navy")
ax.text(1.5, 0.5, "Post-shock\np ≈ 2.0,  T ≈ 1.23", fontsize=8,
        ha="center", va="center", color="darkred")
ax.annotate("Symmetry plane\n(shock reflection)", xy=(2.5, 0),
            xytext=(2.5, 0.12), ha="center", fontsize=7,
            arrowprops=dict(arrowstyle="->", color="k"))

# ── Bottom: zoom on leading region — every 4th x, every 2nd y ────────────────
ax2 = axes[1]
x_zoom = x[x <= 1.0]
y_zoom = y

x_stride2, y_stride2 = 4, 2
for xv in x_zoom[::x_stride2]:
    ax2.axvline(xv, color="steelblue", lw=0.5, alpha=0.8)
for yv in y_zoom[::y_stride2]:
    ax2.axhline(yv, color="steelblue", lw=0.5, alpha=0.8)

# Shock in zoom region
x_sh2 = np.array([0, 1.0])
y_sh2 = Ly - x_sh2 * np.tan(beta)
ax2.plot(x_sh2, y_sh2, "r--", lw=1.5)
ax2.annotate(f"β = 28.1° from\nhorizontal",
             xy=(0.5, Ly - 0.5 * np.tan(beta)),
             xytext=(0.55, 0.45),
             arrowprops=dict(arrowstyle="->", color="darkred"),
             fontsize=8, color="darkred")

ax2.set_xlim(0, 1.0)
ax2.set_ylim(0, Ly)
ax2.set_xlabel("x (m)", fontsize=10)
ax2.set_ylabel("y (m)", fontsize=10)
ax2.set_title("Zoom — leading section (x < 1 m),  cell size = 10.25 mm × 12.5 mm", fontsize=10)

fig.tight_layout()
fig.savefig(IMAGES / "mesh.png", dpi=150)
plt.close(fig)
print("mesh.png done")
