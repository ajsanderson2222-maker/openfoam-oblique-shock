"""
Post-processing for the oblique shock validation case.
Produces:
  images/contours.png   — Mach number and pressure field
  images/validation.png — CFD shock angle vs theta-beta-M theory
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter1d

IMAGES = Path("images")
IMAGES.mkdir(exist_ok=True)

gamma = 1.4
M1    = 2.9

# ── Oblique shock theory ──────────────────────────────────────────────────────

def theta_from_beta(beta_deg):
    b = np.radians(beta_deg)
    num = 2 / np.tan(b) * (M1**2 * np.sin(b)**2 - 1)
    den = M1**2 * (gamma + np.cos(2*b)) + 2
    val = num / den
    return np.degrees(np.arctan(val)) if val > 0 else 0.0

def beta_theory(theta_deg):
    mu = np.degrees(np.arcsin(1 / M1))
    return brentq(lambda b: theta_from_beta(b) - theta_deg, mu + 0.01, 65.0)

THETA_BASE = 10.0
BETA_THEORY = beta_theory(THETA_BASE)

# ── 1. Flow field contours ────────────────────────────────────────────────────

try:
    from vtk import vtkUnstructuredGridReader
    from vtk.util.numpy_support import vtk_to_numpy
    import subprocess

    vtk_dir = Path("VTK")
    if not vtk_dir.exists() or not list(vtk_dir.glob("*.vtk")):
        subprocess.run(
            ["bash", "-c",
             "source /opt/openfoam13/etc/bashrc && foamToVTK -latestTime"],
            capture_output=True
        )

    vtk_files = sorted(vtk_dir.glob("openfoam-oblique-shock_*.vtk"))
    if not vtk_files:
        vtk_files = sorted(vtk_dir.glob("*.vtk"))

    if vtk_files:
        reader = vtkUnstructuredGridReader()
        reader.SetFileName(str(vtk_files[-1]))
        reader.Update()
        mesh = reader.GetOutput()

        pts = vtk_to_numpy(mesh.GetPoints().GetData())
        x, y, z = pts[:, 0], pts[:, 1], pts[:, 2]
        z_unique = np.unique(z)
        z_mid = z_unique[np.argmin(np.abs(z_unique))]
        mask = np.abs(z - z_mid) < 1e-6
        xm, ym = x[mask], y[mask]

        pd = mesh.GetPointData()
        def get(name):
            a = pd.GetArray(name)
            return vtk_to_numpy(a)[mask] if a is not None else None

        p_arr = get("p")
        U_arr = pd.GetArray("U")
        U_arr = vtk_to_numpy(U_arr)[mask] if U_arr is not None else None

        from scipy.interpolate import griddata
        xi = np.linspace(0, 4.1, 600)
        yi = np.linspace(0, 1.0, 150)
        Xi, Yi = np.meshgrid(xi, yi)

        fig, axes = plt.subplots(2, 1, figsize=(13, 5))

        if p_arr is not None:
            Pi = griddata((xm, ym), p_arr, (Xi, Yi), method="linear")
            c0 = axes[0].contourf(Xi, Yi, Pi, levels=60, cmap="plasma")
            fig.colorbar(c0, ax=axes[0], label="p / p∞")
            axes[0].set_title("Pressure field — oblique shock, Ma = 2.9, θ = 10°", fontsize=10)
            axes[0].set_ylabel("y (m)")
            axes[0].tick_params(labelbottom=False)
            # annotate theoretical shock line
            b = np.radians(BETA_THEORY)
            x_sh = np.array([0, 1.0 / np.tan(b)])
            y_sh = 1.0 - x_sh * np.tan(b)
            axes[0].plot(x_sh, y_sh, "w--", lw=1.2, label=f"Theory β = {BETA_THEORY:.1f}°")
            axes[0].legend(fontsize=8, loc="upper right")

        if U_arr is not None:
            Ux, Uy = U_arr[:, 0], U_arr[:, 1]
            # speed of sound c = sqrt(gamma) in normalised units (R_spec=1/gamma, T fields in units of T_inf)
            # Actually c = sqrt(gamma * p_abs / rho) but easier: M = |U| / c(T)
            # In tutorial normalization: c = sqrt(T) (since c_inf=1 at T_inf=1)
            # We don't have T from VTK easily, approximate M from U magnitude / freestream c
            Umag = np.sqrt(Ux**2 + Uy**2)
            Mi = griddata((xm, ym), Umag, (Xi, Yi), method="linear")
            c1 = axes[1].contourf(Xi, Yi, Mi, levels=60, cmap="RdBu_r")
            fig.colorbar(c1, ax=axes[1], label="|U| (normalised)")
            axes[1].set_title("|U| field", fontsize=10)
            axes[1].set_ylabel("y (m)")
            axes[1].set_xlabel("x (m)")

        fig.tight_layout()
        fig.savefig(IMAGES / "contours.png", dpi=150)
        plt.close(fig)
        print("contours.png done")

except Exception as e:
    print(f"Contours skipped: {e}")

# ── 2. Shock angle measurement from pressure profiles ─────────────────────────

# Sample lines at different x, find shock y-location from max dp/dy
x_lines   = [0.50, 0.75, 1.00, 1.25, 1.50]
line_names = ["x050", "x075", "x100", "x125", "x150"]

pp_dir = sorted(Path("postProcessing/pressureLines").iterdir())[-1]

shock_x = []
shock_y = []

for xv, name in zip(x_lines, line_names):
    fpath = pp_dir / f"{name}.xy"
    if not fpath.exists():
        continue
    d = np.loadtxt(fpath, comments="#")
    y_vals = d[:, 0]
    p_vals = d[:, 1]

    # smooth and find max |dp/dy| = shock location
    p_smooth = gaussian_filter1d(p_vals, sigma=3)
    dp = np.abs(np.gradient(p_smooth, y_vals))
    idx = np.argmax(dp)
    # only count as incident shock (above reflected shock) — take highest-y peak
    # find all local maxima above threshold
    thresh = 0.3 * dp.max()
    peaks = [i for i in range(1, len(dp)-1)
             if dp[i] > thresh and dp[i] > dp[i-1] and dp[i] > dp[i+1]]
    if not peaks:
        peaks = [idx]
    # take the highest-y peak (incident shock, not reflected)
    peak = max(peaks, key=lambda i: y_vals[i])
    shock_x.append(xv)
    shock_y.append(y_vals[peak])

shock_x = np.array(shock_x)
shock_y = np.array(shock_y)

# Fit line to shock_x, shock_y: y = y0 - x*tan(beta)
# tan(beta) = -slope of y vs x
coeffs = np.polyfit(shock_x, shock_y, 1)
slope = coeffs[0]
beta_cfd = np.degrees(np.arctan(-slope))   # beta is positive angle from horizontal

print(f"CFD shock angle beta = {beta_cfd:.2f} deg  (theory: {BETA_THEORY:.2f} deg)")

# ── 3. Validation plot ────────────────────────────────────────────────────────

theta_arr = np.linspace(1, 33, 300)
beta_arr  = []
for th in theta_arr:
    try:
        beta_arr.append(beta_theory(th))
    except Exception:
        beta_arr.append(np.nan)
beta_arr = np.array(beta_arr)

fig, ax = plt.subplots(figsize=(8, 5))

ax.plot(theta_arr, beta_arr, "k-", lw=1.8, label="Oblique shock theory (θ-β-M, Ma=2.9)")
ax.scatter([THETA_BASE], [beta_cfd], s=120, color="#e41a1c", zorder=5,
           label=f"CFD result  β = {beta_cfd:.1f}°  (theory {BETA_THEORY:.1f}°)")

# Mach angle reference
mu = np.degrees(np.arcsin(1 / M1))
ax.axhline(mu, color="grey", lw=0.8, ls="--", label=f"Mach angle μ = {mu:.1f}°")

ax.set_xlabel("Wedge half-angle  θ  (degrees)", fontsize=11)
ax.set_ylabel("Shock angle  β  (degrees)", fontsize=11)
ax.set_title(f"Oblique shock validation — Ma = {M1}  (inviscid)", fontsize=11)
ax.legend(fontsize=9)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 35)
ax.set_ylim(mu - 2, 70)

# Annotate detachment limit
ax.axvline(theta_arr[np.nanargmax(beta_arr[beta_arr < 89])], color="orange",
           lw=0.8, ls=":", label="_detachment")
ax.text(33.5, 67, "detachment\nlimit", ha="center", fontsize=8, color="darkorange")

fig.tight_layout()
fig.savefig(IMAGES / "validation.png", dpi=150)
plt.close(fig)
print("validation.png done")
