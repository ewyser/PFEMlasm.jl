# Unsaturated hydro-mechanics: status (2026-11-11)

Branch `feat-hydro-unsat` (from `feat-hydro`; not merged). Goal: progressive failure of a 2D slope as it wets.

## Summary

- **Done:** an unsaturated u–p formulation. It is checked against an independent 1D solution on Liakopoulos's drainage
  column: pore pressure within 0.3%, settlement within 1.1%.
- **Stopped on:** Hidano et al.'s (2024) wetted sand slope. The first 340 s of inflow run (about 7 s per 20 s step).
  At 360 s one element on the crest's top surface loses all its stiffness and the solver can no longer converge. The
  slope itself does not fail there.
- **Decision needed:** how to treat a cohesionless free surface (options below).

## What is implemented

The formulation is pseudo-triphasic (air at zero pressure), after Liu et al. (2024, CMAME 427:117013, Eqs 11, 20,
24–27, 60) and Yamaguchi et al. (2023, Landslides 20:1617, Eq 4). The source is `src/continuum/retention.jl` (the
curves) and `src/solver/hydro.jl`.

| Piece | Form |
|---|---|
| Retention (`Skeleton(; retention)`) | `Saturated()` (default), `LinearRetention`, `VanGenuchten` with Mualem's conductivity, `Liakopoulos` |
| Effective stress | Bishop, `σ = σ' − Sw pw I` |
| Fluid storage | `n (Sw − Swn) + n Sw Δpw/Kw`, written as a difference so that water mass is conserved (Celia et al. 1990) |
| Skeleton coupling | volume change weighted by `Sw` |
| Conductivity | `k kr(Sw)` |
| Mixture density | follows the water gained, one step late (a stated choice) |
| Prescribed pressure | a `HeldPressure(p)` or `HydrostaticPressure(surface)` group (an inflow's head), evaluated per vertex as `HydraulicPoints.held` (whether held) and `.value` (at what pressure) |

- Saturated runs are bit-identical to before. All tests pass.
- The split coupling (implicit displacement, fractional-step pressure) was discarded. It was conditionally stable in
  the time step. Its general fix, a correct stiffness bound under compression, was kept on `feat-hydro`.

## Check: Liakopoulos's drainage column

![Liakopoulos](liakopoulos.png)

Setup (`liakopoulos.jl`):

- A 1 m column, 2 × 20 T7 elements.
- Lewis & Schrefler's parameters, with k = 4.5e-6 m/s and real water.
- Reference: the same equations in 1D on 400 cells (small strain), with the same time steps.

Results:

- Pore pressure within 29 Pa of 9.2 kPa.
- Top settlement within 1.1% (1.54 mm at 120 min).
- 194 steps in 4.4 min.

## Hidano et al. (2024) §5.3: the wetted sand slope

Setup (`hidano_slope.jl`, figures by `hidano_plot.jl`):

- **Geometry:** a 56° slope, 0.30 m high.
- **Sand:** Hencky elasticity with Drucker–Prager, c = 0 and φ = 35°. Van Genuchten with n = 12.9; initially
  Sw = 0.12, pw = −4.31 kPa.
- **Inflow:** through the lowest 50 mm of the back face, with the head rising to 0.62 m over 120 s: a
  `HydrostaticPressure(0.62)` group (kind `hydrostatic`, `surface = 0.62` m; was the `head` kind with `hw`), scaled
  over time by the period's `load` (a `LoadHistory`).
- **Free surface:** a `Seepage()` group: held at zero where saturated, impermeable where not.
- **Mesh:** h = 0.02 m, 593 T7 elements.
- **Experiment:** failure starts at the toe around 2,400 s.

Why it was chosen over Liu et al.'s §4.6 rainfall slope: Liu's table (φ′ = 0, c ≤ 17 kPa, a 27 m drop at 32.5°,
c/γH ≈ 0.03) gives a slope that cannot stand even before the rain.

### Two solver fixes needed on the way

Both are uncommitted until the test run finishes; then committed on this branch.

1. **Wetting.** The pore pressure diverged within 3 iterations at the inflow. The conductivity grows about 1000× as
   the soil wets, so a bound taken at the step's start is too small. Fix: the pressure field's diagonal and spectral
   bound are rebuilt at every iteration (the `Rebuild` refresh of `dyrel!(fields)`). Every 10 iterations was too late.
2. **Drying.** The rebuilt diagonal then shrank where the soil dried, because the moisture capacity and the
   conductivity vanish there. The pore pressure ran away to −1e9 Pa and inverted elements through Bishop's stress.
   Fix: the diagonal never falls below its value at the step's start (`flow_operator(…; floor)`). A larger Jacobi
   diagonal is only slower.

With both fixes, a wetting step converges in about 1,500–6,000 iterations, 7–25 s.

### The stall at 360 s

![Hidano slope at 300 and 360 s](hidano_300_360s.png)

What the figure shows:

- **Wetting:** the front spreads radially from the inflow, as in Hidano's Fig 13. 57 of 330 vertices are saturated
  at 360 s.
- **Up to 340 s:** the slope is stable. Displacements stay below 0.05 mm and plastic strain below 0.25%.
- **From 340 to 360 s:** one triangle on the crest's top surface (x ≈ 0.08 m) yields alone. Its plastic strain
  reaches 0.5 and one vertex rises 5 mm. The relaxation drifts without converging: 250k+ iterations with the force
  residual stuck at 1.3%. Capped at 2 × 30,000 iterations, the step ends unconverged.

Diagnosis:

- **Not the pore pressure:** it is smooth there, −4.34 kPa ± 10 Pa along the whole top surface.
- **The cause is mechanical.** The sand has c = 0, as in Hidano's Table 6. The crust is held only by the suction
  stress, Sw·pw ≈ 0.48 kPa of confinement. As the wetted zone below loses its suction it swells and stretches the dry
  crust. A surface element reaches the apex of the Drucker–Prager cone, where it carries zero stress.
- **Why the solver can't converge:** a vertex surrounded only by such elements has no stiffness, so the relaxation has
  nothing to converge to. Hidano's MPM has no mesh, so a loose surface particle there does not block the solve.

## Options to continue

| | Option | For | Against |
|---|---|---|---|
| 1 | **A small cohesion**, e.g. c = 50 Pa (~10% of the suction stress), stated as a regularisation. **Recommended first.** | One change in the script; one ~1 h rerun (with a watchdog). | Slightly stronger slope: failure may come later than 2,400 s. Check by running c = 25 / 50 / 100 Pa and comparing the failure time. |
| 2 | **Let the free surface crumble, as PFEM does:** remesh during the hydro run so that the alpha shape drops a detached particle. Accept a step whose only unconverged vertices are isolated ones. | Keeps c = 0, as in the paper. | A consolidation period has no remeshing yet (`run!` refuses it; `remesh!` already carries `pw`). The convergence test must tell isolated vertices from a real failure. More work, riskier. |
| 3 | **A tension cut-off with residual stiffness**, e.g. Popov et al.'s capped Drucker–Prager (`CappedDruckerPrager`, already in the code). | Physically motivated for a crust in extension. | It still leaves zero stress at the apex; it does not by itself give stiffness to a free vertex. |

Whichever option is taken, these come next:

- Remeshing inside a consolidation period will be needed anyway for the post-failure run-out (the slide in Hidano's
  Fig 18), as in `run!`.
- Shorter steps around failure. Restart states are saved every 300 s (`hidano_<tag>_t<t>.jls`), and the script
  restarts from one: argument 5.

## Still open

- The drawing-interface task: choosing a mechanical, hydro or hydro-mechanical formulation.
- Merging into `dev` (`--no-ff`) once the hydro work is validated.
- Juel et al.'s §5.3 should be rerun with the monolithic solver, holding every node horizontally. That work found the
  2D column buckles at J ≈ 0.5, while Morris's solution is 1D.
