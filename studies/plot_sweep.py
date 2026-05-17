"""
Wedge angle sweep study: CFD shock angle vs theta-beta-M theory (Ma=2.9).
Output: ../images/study_sweep.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter1d

HERE   = Path(__file__).parent
IMGDIR = HERE.parent / "images"

gamma = 1.4
M1    = 2.9

def theta_from_beta(beta_deg):
    b = np.radians(beta_deg)
    num = 2 / np.tan(b) * (M1**2 * np.sin(b)**2 - 1)
    den = M1**2 * (gamma + np.cos(2*b)) + 2
    val = num / den
    return np.degrees(np.arctan(val)) if val > 0 else 0.0

def beta_theory(theta_deg):
    mu = np.degrees(np.arcsin(1 / M1))
    return brentq(lambda b: theta_from_beta(b) - theta_deg, mu + 0.01, 65.0)

THETAS = [5, 10, 15, 20]
X_LINES    = [0.25, 0.40, 0.50, 0.75, 1.00, 1.25, 1.50]
LINE_NAMES = ["x025", "x040", "x050", "x075", "x100", "x125", "x150"]

def extract_shock_angle(case_dir, x_cross_limit):
    """Only use sampling lines well before the incident shock hits the symmetry bottom."""
    pp = sorted((case_dir / "postProcessing" / "pressureLines").iterdir())[-1]
    xs, ys = [], []
    for xv, name in zip(X_LINES, LINE_NAMES):
        if xv >= min(x_cross_limit - 0.2, x_cross_limit * 0.55):  # stay well clear of reflection
            continue
        fpath = pp / f"{name}.xy"
        if not fpath.exists():
            continue
        d = np.loadtxt(fpath, comments="#")
        y_vals, p_vals = d[:, 0], d[:, 1]
        p_smooth = gaussian_filter1d(p_vals, sigma=3)
        dp = np.abs(np.gradient(p_smooth, y_vals))
        # mask out top and bottom 5% to avoid BC-induced gradient spikes
        interior = (y_vals > 0.05) & (y_vals < 0.95)
        dp_interior = np.where(interior, dp, 0)
        thresh = 0.3 * dp_interior.max()
        peaks = [i for i in range(1, len(dp)-1)
                 if dp_interior[i] > thresh and dp[i] > dp[i-1] and dp[i] > dp[i+1]]
        if not peaks:
            peaks = [np.argmax(dp_interior)]
        peak = max(peaks, key=lambda i: y_vals[i])
        xs.append(xv)
        ys.append(y_vals[peak])
    if len(xs) < 2:
        return None
    coeffs = np.polyfit(xs, ys, 1)
    return np.degrees(np.arctan(-coeffs[0]))

# ── Collect results ───────────────────────────────────────────────────────────

theta_cfd, beta_cfd, beta_th = [], [], []

for theta in THETAS:
    case = HERE / f"theta{theta}"
    bth = beta_theory(theta)
    x_cross = 1.0 / np.tan(np.radians(bth))
    beta = extract_shock_angle(case, x_cross)
    if beta is None:
        print(f"  theta={theta}: no data")
        continue
    print(f"  theta={theta}: CFD beta={beta:.2f} deg,  theory={bth:.2f} deg,  err={beta-bth:.2f} deg")
    theta_cfd.append(theta)
    beta_cfd.append(beta)
    beta_th.append(bth)

# ── Theory curve ──────────────────────────────────────────────────────────────

theta_ref = np.linspace(1, 33, 400)
beta_ref  = []
for th in theta_ref:
    try:
        beta_ref.append(beta_theory(th))
    except Exception:
        beta_ref.append(np.nan)
beta_ref = np.array(beta_ref)

mu = np.degrees(np.arcsin(1 / M1))

# ── Plot ──────────────────────────────────────────────────────────────────────

fig, ax = plt.subplots(figsize=(9, 5))

ax.plot(theta_ref, beta_ref, "k-", lw=2, label="θ-β-M theory  (Ma = 2.9)")
ax.scatter(theta_cfd, beta_cfd, s=100, color="#e41a1c", zorder=5,
           label="CFD — shockFluid (inviscid)")

# Error bars / connecting lines to theory
for th, bc, bt in zip(theta_cfd, beta_cfd, beta_th):
    ax.plot([th, th], [bc, bt], "r-", lw=0.8, alpha=0.5)

ax.axhline(mu, color="grey", lw=0.8, ls="--", label=f"Mach angle  μ = {mu:.1f}°")

# Detachment annotation
th_det = theta_ref[np.nanargmax(beta_ref[beta_ref < 89])]
ax.axvline(th_det, color="orange", lw=0.9, ls=":")
ax.text(th_det + 0.3, mu + 2, f"detachment\nθ ≈ {th_det:.0f}°",
        fontsize=8, color="darkorange")

ax.set_xlabel("Wedge half-angle  θ  (degrees)", fontsize=11)
ax.set_ylabel("Shock angle  β  (degrees)", fontsize=11)
ax.set_title(f"Oblique shock wedge sweep — Ma = {M1}  (inviscid, shockFluid)", fontsize=11)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 35)
ax.set_ylim(mu - 2, 70)

fig.tight_layout()
fig.savefig(IMGDIR / "study_sweep.png", dpi=150)
plt.close(fig)
print("study_sweep.png done")
