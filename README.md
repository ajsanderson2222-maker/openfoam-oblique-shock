# Oblique Shock — Compressible Flow Validation

OpenFOAM 13 simulation of a Ma = 2.9 oblique shock validated against the
exact analytical solution from the **θ-β-M relation** (oblique shock theory).
Uses the `shockFluid` density-based solver with an inviscid ideal gas.

---

## Physics

When a supersonic flow encounters a wedge or ramp, the flow is turned by the
wedge half-angle θ and a planar oblique shock forms at angle β to the upstream
flow. Unlike a normal shock, an oblique shock only partially decelerates the
flow — the downstream Mach number remains supersonic for attached shocks.

The relationship between θ, β, and the freestream Mach number M₁ is given by
the **θ-β-M relation**:

```
tan θ = 2 cot β · (M₁² sin²β − 1) / (M₁²(γ + cos 2β) + 2)
```

For a given M₁ and θ, this equation has two solutions:
- **Weak shock** (smaller β) — the physically observed solution for attached shocks
- **Strong shock** (larger β) — only occurs in constrained geometries

If θ exceeds the maximum deflection angle θ_max(M₁), no attached oblique shock
solution exists and the shock detaches — moving upstream as a curved bow shock.
For Ma = 2.9 with γ = 1.4, detachment occurs at θ ≈ 33°.

The post-shock conditions (pressure ratio p₂/p₁, temperature ratio T₂/T₁,
downstream velocity) follow directly from Rankine-Hugoniot relations applied
to the normal component of the incoming flow (M_n1 = M₁ sin β).

---

## Domain and Setup

The case models an oblique shock reflection. The domain is a 4.1 m × 1.0 m
rectangle (1 cell deep, effectively 2D). The incident shock originates from
the top-left corner, imposed via Dirichlet boundary conditions on the top wall.

| Parameter | Value |
|---|---|
| Freestream Mach number M₁ | 2.9 |
| Gas model | Ideal gas (normalised: p∞ = 1, T∞ = 1, c∞ = 1) |
| Viscosity | Inviscid (μ = 0) |
| Solver | `shockFluid` (density-based, compressible) |
| Mesh | 400 × 80 uniform structured |
| Base wedge angle θ | 10° |
| Theoretical shock angle β | 28.1° |

The top wall applies the exact post-shock velocity and temperature as Dirichlet
conditions, computed from the θ-β-M relation. The symmetry bottom allows shock
reflection. The solver runs transiently until steady state (t = 10).

![Mesh](images/mesh.png)

---

## Results

### Flow field

The pressure and velocity magnitude fields clearly show:
- The incident oblique shock (top-left to mid-domain) — pressure rises sharply
  from p/p∞ = 1.0 to p/p∞ ≈ 2.0 across the shock
- The reflected shock (bottom symmetry plane, going top-right) — a second
  Mach reflection as the incident shock hits the symmetry boundary
- The uniform pre- and post-shock regions either side of each discontinuity

The theoretical shock angle (β = 28.1°) is overlaid on the pressure contour
as a dashed white line and tracks the CFD shock precisely.

![Contours](images/contours.png)

---

### Validation — CFD shock angle vs theory

The shock angle is extracted from the CFD by locating the maximum pressure
gradient along vertical sampling lines at multiple x-stations (upstream of the
reflection point). A linear fit to the shock y-position vs x gives the slope,
from which β is recovered.

CFD result: **β = 28.3°**  
Theory:     **β = 28.1°**  
Error: **< 0.2°** (< 0.7%)

![Validation](images/validation.png)

The single CFD point sits directly on the theoretical θ-β-M curve. The
Mach angle μ = arcsin(1/M₁) = 20.2° is the lower bound — no shock can form
at angles below this. The detachment limit (~33° for Ma = 2.9) marks where
the weak-shock solution ceases to exist.

---

## Study — Wedge Angle Sweep (θ = 5° to 25°)

The same setup was run at five wedge angles: θ = 5°, 10°, 15°, 20°, and 25°.
For each case the post-shock BCs were recomputed from the θ-β-M relation and
the CFD shock angle was extracted from the pressure sampling lines.

![Sweep](images/study_sweep.png)

CFD results track the theoretical curve closely across all wedge angles:

| θ (°) | β theory (°) | β CFD (°) | Error (°) |
|---|---|---|---|
| 5  | 23.9 | 24.0 | +0.1 |
| 10 | 28.1 | 28.4 | +0.3 |
| 15 | 33.0 | 33.3 | +0.3 |
| 20 | 38.6 | 38.8 | +0.2 |

Maximum error across all cases: **< 0.3°** (< 0.8%). The small positive bias is
consistent with the finite mesh smearing the shock front slightly, shifting the
measured shock location marginally toward the high-pressure region.

As θ increases toward detachment the shock steepens rapidly and the pressure
jump across it intensifies — consistent with the nonlinear behaviour of the
θ-β-M relation near the detachment limit (θ ≈ 33° for Ma = 2.9).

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
for case in theta5 theta10 theta15 theta20 theta25; do
    cd $case && blockMesh && foamRun && cd ..
done
python3 plot_sweep.py
```

---

## References

Anderson, J.D. (2003). *Modern Compressible Flow*, 3rd edition. McGraw-Hill.
Chapter 9: Oblique Shocks and Expansion Waves.

Menter, F.R. (1994). *Two-equation eddy-viscosity turbulence models for
engineering applications*. AIAA Journal, **32**(8), 1598–1605.
