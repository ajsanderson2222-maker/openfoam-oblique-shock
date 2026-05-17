# Oblique Shock — Compressible Flow Validation

OpenFOAM 13 simulation of a Ma = 2.9 oblique shock reflection validated against
the exact analytical solution from the **θ-β-M relation**. Because the flow is
inviscid and supersonic throughout, the CFD result can be compared directly to
classical gas dynamics theory with no empirical fitting — making this an ideal
benchmark for the compressible solver.

---

## Physics

When a supersonic flow encounters a wedge or ramp, the flow is turned by the
wedge half-angle θ and a planar oblique shock forms at angle β to the upstream
flow direction. Unlike a normal shock, an oblique shock only partially decelerates
the flow — the downstream Mach number remains supersonic for all attached shocks.

The relationship between θ, β, and the freestream Mach number M₁ is the
**θ-β-M relation**:

```
tan θ = 2 cot β · (M₁² sin²β − 1) / (M₁²(γ + cos 2β) + 2)
```

For a given M₁ and θ, this has two solutions:
- **Weak shock** (smaller β) — the physically observed solution for attached shocks
- **Strong shock** (larger β) — only occurs in constrained geometries

If θ exceeds the maximum deflection angle θ_max(M₁), no attached oblique shock
solution exists and the shock detaches, forming a curved bow shock upstream of
the body. For Ma = 2.9 with γ = 1.4, detachment occurs at **θ ≈ 33°**.

The post-shock conditions follow from Rankine-Hugoniot relations applied to the
normal component of the upstream flow (M_n1 = M₁ sin β):

```
p₂/p₁   = 1 + 2γ/(γ+1) · (M_n1² − 1)
T₂/T₁   = (p₂/p₁) · [2 + (γ−1)M_n1²] / [(γ+1)M_n1²]
M_n2    = √{[1 + (γ−1)/2 · M_n1²] / [γM_n1² − (γ−1)/2]}
M₂      = M_n2 / sin(β − θ)
```

These relations provide the exact post-shock state used as boundary conditions
and as the validation target for the CFD shock angle β.

---

## Solver Selection — Why `shockFluid`?

OpenFOAM provides two broad families of fluid solvers:

| Solver family | Approach | Suitable when |
|---|---|---|
| `incompressibleFluid` / `foamRun (SIMPLE)` | Pressure-based, incompressible | Ma ≪ 0.3, no density variation |
| `shockFluid` | Density-based, compressible | Ma > ~0.6, shocks present |

**Pressure-based solvers cannot be used here.** They assume density is constant
(or weakly coupled to pressure via a thermodynamic relation solved separately).
Across a shock, density jumps by a factor of ~2–3 in a single cell — the
pressure-velocity coupling in SIMPLE/PISO breaks down entirely and the solution
diverges or produces a smeared non-physical result.

**`shockFluid` uses a density-based approach** (Kurganov flux scheme by default)
where the conserved variables ρ, ρU, and ρE are updated directly from the
Euler/Navier-Stokes fluxes at each face. The flux is evaluated using a Riemann
solver that naturally handles supersonic flow and discontinuities. This is the
same mathematical framework as production compressible codes (e.g. NASA's FUN3D,
DLR's TAU), adapted for OpenFOAM's finite-volume structure.

**Viscosity is set to zero (μ = 0).** The oblique shock relation is derived for
an inviscid ideal gas. Including viscosity would introduce a boundary layer that
modifies the effective wedge angle and displaces the shock — making comparison
to the analytical theory less clean and requiring a much finer near-wall mesh.
For a pure compressible flow validation, inviscid is the correct choice.

**The gas is normalised** (p∞ = 1, T∞ = 1, c∞ = 1) using a high molecular
weight fluid (molWeight = 11640 kg/kmol) so that the freestream speed of sound
equals 1 m/s and U∞ = Ma = 2.9 m/s directly in SI. This keeps all field values
O(1) and avoids floating-point scale issues without changing any physics.

**Time-stepping uses adaptive CFL** (maxCo = 0.2). Although the target is a
steady state, `shockFluid` is a transient solver — the steady shock forms as a
wave that propagates from the boundary condition into the uniform initial field
and settles. CFL < 1 is required throughout to keep the explicit Riemann update
stable; CFL = 0.2 provides margin for the strong gradient regions near the shock.

---

## Domain and Setup

The case models an oblique shock reflection. The domain is a 4.1 m × 1.0 m
rectangle (1 cell deep, effectively 2D). The incident shock originates from the
top-left corner, imposed via Dirichlet boundary conditions on the top wall.

| Parameter | Value |
|---|---|
| Freestream Mach number M₁ | 2.9 |
| Gas model | Normalised ideal gas (p∞ = 1, T∞ = 1, c∞ = 1) |
| Viscosity | Inviscid (μ = 0) |
| Solver | `shockFluid` — density-based, Kurganov flux |
| Reconstruction scheme | van Leer (2nd order, monotone) |
| Mesh | 400 × 80 uniform structured (32 000 cells) |
| Base wedge angle θ | 10° |
| Theoretical shock angle β | 28.1° |
| Run time | t = 10 s (transient to steady state) |

### How the shock is generated — boundary conditions

There is **no physical wedge geometry** in this mesh. The domain is a plain
rectangle. The shock is created entirely through the boundary conditions: the
inlet and top wall prescribe two different thermodynamic states, and the only
physically consistent wave that can connect them inside the domain is an oblique
shock at the angle given by θ-β-M theory.

```
       inlet          top wall (post-shock state)
         │  U=(2.9,0,0)    U=(2.65,−0.47,0)
         │  p=1, T=1       p=2.01, T=1.23
         ▼                 ▼
    ┌────┬──────────────────────────────┐  ← top wall (fixedValue)
    │    ╲                              │
    │     ╲  shock forms here           │
    │      ╲  (only stable wave that    │
    │       ╲  connects the two states) │
    │        ╲                          │
    └──────────╲────────────────────────┘  ← bottom (symmetryPlane)
    inlet       ╲ reflection
    (fixedValue)  outlet (zeroGradient)
```

The **top-left corner** is where the freestream (inlet) and post-shock (top wall)
states meet. The solver propagates this discontinuity as a wave into the uniform
initial field. Because `shockFluid` solves the compressible Euler equations, the
only stable solution is an oblique shock at the angle predicted by the θ-β-M
relation — the shock "settles" to that angle as the transient dies out.

The post-shock boundary values are **not guessed** — they are computed exactly
from the Rankine-Hugoniot relations for each wedge angle θ before running:

| Boundary | U | p | T |
|---|---|---|---|
| Inlet | (2.9, 0, 0) | 1 | 1 |
| Top wall (θ = 10°) | (2.650, −0.467, 0) | zeroGradient | 1.234 |
| Bottom | symmetryPlane | symmetryPlane | symmetryPlane |
| Outlet | zeroGradient | zeroGradient | zeroGradient |

This means the setup **requires knowing the answer** (β from theory) before the
simulation can be configured. It is a consistency check — verifying that
`shockFluid` propagates the shock at the correct angle — rather than a predictive
simulation. A fully predictive approach would use an actual wedge wall with an
inviscid slip condition and let the solver determine β from the geometry alone.

The van Leer reconstruction gives second-order spatial accuracy in smooth regions
while remaining monotone across discontinuities, suppressing spurious oscillations
at the shock that would otherwise cause negative temperatures or densities.

![Mesh](images/mesh.png)

---

## Results

### Flow field

The pressure and velocity magnitude contours clearly show three distinct regions:

1. **Upstream (freestream):** p/p∞ = 1, |U| = 2.9 — undisturbed supersonic flow
2. **Post incident shock:** p/p∞ ≈ 2.0, |U| decreases, flow deflected downward by θ
3. **Post reflected shock:** p rises again as the reflected shock turns the flow
   back to horizontal

The theoretical shock angle β = 28.1° is overlaid as a dashed white line — it
sits precisely on the CFD pressure discontinuity across the full domain width.

![Contours](images/contours.png)

---

### Validation — CFD shock angle vs theory

The shock angle is extracted by locating the peak pressure gradient (|∂p/∂y|)
along vertical sampling lines at multiple x-stations upstream of the reflection
point. A least-squares linear fit to the shock y-position vs x gives the shock
slope, from which β is recovered as β = arctan(−dy_shock/dx).

Only sampling lines in the incident shock region (well upstream of the reflection
point x_cross = L_y / tan β) are used; lines in the reflection zone pick up the
second shock and corrupt the measurement.

**Base case (θ = 10°):**

| Quantity | Value |
|---|---|
| Theory β | 28.13° |
| CFD β | 28.27° |
| Error | 0.14° (0.5%) |

![Validation](images/validation.png)

The CFD point sits directly on the θ-β-M curve. The Mach angle
μ = arcsin(1/M₁) = 20.2° is the absolute lower bound — a shock cannot form
at a shallower angle for this Mach number. The detachment limit at θ ≈ 33°
marks where the weak-shock solution ceases to exist.

---

## Study — Wedge Angle Sweep (θ = 5° to 20°)

The same domain was run at four wedge angles covering a wide range of shock
strengths, from near-Mach-angle (weak, low pressure ratio) to approaching
detachment (strong, high pressure ratio). For each case the post-shock boundary
conditions were recomputed exactly from the Rankine-Hugoniot relations.

![Sweep](images/study_sweep.png)

| θ (°) | β theory (°) | β CFD (°) | Error (°) | p₂/p₁ theory |
|---|---|---|---|---|
|  5 | 23.86 | 23.98 | +0.12 | 1.44 |
| 10 | 28.13 | 28.27 | +0.14 | 2.01 |
| 15 | 33.01 | 33.32 | +0.31 | 2.75 |
| 20 | 38.58 | 38.75 | +0.17 | 3.65 |

**Maximum error: 0.31° (< 1%)** across a 4× range of pressure ratio.

The small positive bias (+0.1° to +0.3°) is consistent with finite mesh smearing
of the shock front: the pressure gradient peak is shifted slightly toward the
high-pressure side of the shock, causing a marginal over-estimate of β. At 400×80
cells this bias is negligible for engineering purposes.

The nonlinear shape of the θ-β-M curve is well captured — the shock steepens
rapidly as θ approaches the detachment limit, and the pressure ratio across it
intensifies from 1.44× at θ = 5° to 3.65× at θ = 20°. All four CFD points
fall within the scatter expected from a 32 000-cell uniform mesh.

Cases at θ = 25° and above were not included: at these angles the incident shock
crosses the symmetry boundary within the first metre of the domain (x_cross < 1 m),
and the complex Mach reflection pattern that develops is outside the scope of the
simple oblique shock validation.

---

## Running the Case

```bash
source /opt/openfoam13/etc/bashrc

blockMesh
foamRun
foamToVTK -latestTime

python3 postprocess.py
```

Or use the provided Allrun script:

```bash
./Allrun
```

### Study

```bash
cd studies
# cases are pre-run; to re-run:
for case in theta5 theta10 theta15 theta20; do
    cd $case && blockMesh && foamRun && cd ..
done
python3 plot_sweep.py
```

---

## References

Anderson, J.D. (2003). *Modern Compressible Flow*, 3rd edition. McGraw-Hill.
Chapter 9: Oblique Shocks and Expansion Waves.

Kurganov, A. and Tadmor, E. (2000). *New high-resolution central schemes for
nonlinear conservation laws and convolution-diffusion equations*. Journal of
Computational Physics, **160**(1), 241–282.

van Leer, B. (1979). *Towards the ultimate conservative difference scheme. V.
A second-order sequel to Godunov's method*. Journal of Computational Physics,
**32**(1), 101–136.
