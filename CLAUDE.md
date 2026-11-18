# PFEMlasm.jl — Notes for Claude

The particle finite element method (PFEM) for geomaterials, solved quasi-statically by dynamic relaxation (DR).
Plan: `~/.claude/plans/i-remembered-that-we-woolly-cook.md`. Papers in `../../reference/library/`, the reference library, one folder per topic (`articles/<topic>/`, e.g. `pfem/`, `mpm/`,
`pseudo_transient/`, `plasticity/return_mapping/`, `poroelasticity/`; `books/<topic>/`, e.g. continuum mechanics,
plasticity and FEM textbooks such as de Souza Neto, Simo & Hughes, Belytschko; `theses/`; `benchmarks/`), files named
`author-etal-year-keywords.pdf` (a few without author or year keep their old name): look there before citing a classic
from memory. New PDFs not yet renamed and sorted are in `../../reference/raw/`.

**Why it exists** (2026-11-07): DR on MPM needs `stab.sfrac` against small-cut nodes (ElastoPlasm), and SPH's DR
(SPHlasm, paused) needs an hourglass penalty, which makes the plastic run-out depend on the number of load steps.
PFEM keeps Lagrangian particles but solves on a body-fitted mesh of them:
- no small cuts;
- element quadrature, so no zero-energy modes and no penalty.

- **Copy only** (the user's decision): nothing is a dependency of ElastoPlasm, SPHlasm or FEMTools.jl. Copied files keep
  their first-line provenance header (`# Copied from <package> @ <commit> : <path> …`) and stay verbatim, so a re-sync
  is a diff:
  - `src/constitutive/` comes from SPHlasm @ 3b154d9 (itself ElastoPlasm @ f877c7bd, with the 2×2
    `_symmetric_eigen` fix);
  - `src/fem/{elements,shape_functions,integration_points}.jl` come from FEMTools.jl @ 13837c7 (MIT, Albert de
    Montserrat), triangles only;
  - `src/solver/dyrel.jl` comes from SPHlasm;
  - `lib/PFEMDraw/` is a copy of EasyDraw.jl @ 7cca3ad (ElastoPlasm's `lib/EasyDraw`, the user's choice over depending
    on it: "change it freely there"), renamed PFEMDraw, a package of its own developed by path (`Pkg.develop`, as
    EasyDraw is for ElastoPlasm). Every copied file has the provenance header; changes are marked `PFEM:`; new files
    (`src/pages/mesh/`) say so on their first line.

  General libraries are ordinary dependencies: StaticArrays, Adapt, DelaunayTriangulation.jl.
- Conventions as in ElastoPlasm:
  - `T2` is the float type; stress `p` is positive in compression;
  - write `T2(…)` literals, `function … end` blocks, docstrings with `# Fields`;
  - Conventional Commits; scratch output under `dump/`;
  - every numerical choice cites a source, and one taken without a source is marked "a stated choice".

## Discretisation

- **Elements** (`src/fem/triangles.jl`): a `TriMesh{T2,K}` is made of one element, `K<:AbstractTriangleElement`, which
  `FiniteElements`, the solver, the remesh and the plots dispatch on (`get_elements()`: by name, `T3`, `T6`, `T7`,
  `T7straight`):
  - `T3Element`: linear, FEMTools' 3-point rule; locks as ν → 0.5;
  - `T6Element`: quadratic, 6-point Dunavant rule, isoparametric; displacement only (P2/P1disc is not stable);
  - `T7Element`: quadratic plus a cubic bubble (P2+, FEMTools' `QuadraticElement{2,7}`), 7-point rule, isoparametric
    (the edge and bubble nodes move with `Δu`, so edges curve); displacement or mixed;
  - `T7StraightElement`: Popov, Berlie & Kaus's Crouzeix–Raviart element (2025, §3.7, Fig 4; `../../reference/library/articles/plasticity/return_mapping/
    popov-etal-2025-dilatant-visco-elasto-viscoplasticity.pdf`): P2+ on straight edges (subparametric: `FiniteElements` maps from the corners, and `relax!` puts
    the edge and bubble nodes back at the midpoints and the centroid after each step, `straighten!`), 6-point rule;
    displacement or mixed.

  `has_pressure`, `is_straight`, `nodes_per_element` are their traits; `FiniteElements{T2,NN,NQ,L}` (`src/fem/finite_elements.jl`) and every loop take
  `NN` (nodes) and `NQ` (quadrature points) from them. Generalising from T7 only reproduced the earlier results to
  round-off (≤5e-13 relative; `dump/elements/baseline.jl`, identical iteration counts): the new code is
  deterministic run to run, so the difference is StaticArrays' `muladd` compiled differently (ElastoPlasm's gotcha).
  Seen again on 2026-11-13: the pore pressure interpolated through `point_value` (`src/fem/p1.jl`) instead of written
  out in `pore_law` and `residual!` moved Terzaghi by 1e-11 relative, the same operations; those two sites keep it
  written out (with `corners`). Check refactors against digests of whole runs (every frame's arrays), not the suite.

  The state is stored at the quadrature points:
  - the logarithmic elastic strain;
  - the Kirchhoff stress;
  - the equivalent plastic strain;
  - `J = det F`, `ρ₀`, and the zone (the model is the zone's skeleton's, `point_models(D)`; `D.state`, `State`).

  Mesh: `TriMesh` (vertices = particles first, then edge nodes, then bubbles, as the element has them; `e2n`
  `nodes_per_element` × elements);
  `rectangle_triangles` (`src/fem/mesh.jl`, checkerboard diagonals); `FiniteElements` (∇N, dΩ, xq per quadrature point).
- **Updated Lagrangian static solve** (`src/solver/`: `discretum.jl` the discretum, `step.jl` the step and `residual!`, `relax.jl` the solve, `load.jl` the load steps). For each load step, on the step-start mesh:
  - `ΔF = I + ∇Δu`;
  - the elastic step (`elastic_step`): Hencky's push-forward, or the hypoelastic Jaumann update
    (`law=HypoelasticSolid()`: the stress updated, `D.state.ϵ` an `InfinitesimalStrain` left at zero; tested on the column,
    displacement and mixed), then the return map (`plastic_step`, VM/DP/DPC);
  - `fⁱⁿᵗ = ∫ σ ∇ₓN dΩ` on the current configuration, `σ = τ/J`, `∇ₓN = ∇N ΔF⁻¹`, `dΩ = det ΔF dΩₙ` from the
    step-start `∇N`, `dΩₙ` (fixed during the DR iterations), as the user asked it to read; until then it was written
    pulled back, `∫ P̂∇N dΩₙ` with `P̂ = τΔF⁻ᵀ/Jₙ` (Sutcliffe et al.'s and ElastoPlasm's `dr_fint` form): the same
    integral, results equal to round-off (≤2e-12 relative, same iterations; `dump/elements/baseline.jl`);
  - Duretz's DR (`dyrel!`, Eqs 14–21) with λmax re-measured every 500 iterations by a power iteration (FEMTools'
    `measure_λmax`), capped by the Gershgorin bound at rest: a stated choice (Duretz §7.3 re-evaluates the Gershgorin
    bound every 100 iterations). The cap is wrong under strong compression (Hencky's tangent stiffer than at rest:
    Juel §5.3 at `J ≈ 0.3`, measured 1.5–2.2 times the cap, the relaxation diverged), so when the power iteration's own
    value, a lower bound, exceeds the cap, the measure is used;
  - the Jacobi diagonal and Gershgorin bound from the exact small-strain elastic element stiffness
    (`stiffness_estimate`), not ForwardDiff as the plan said: exact at rest, and the re-measure follows the nonlinear
    tangent.
  - `panic!(msg)` (`dyrel.jl`, asked for by the user) throws a `PanicError` when a relaxation's residual is not finite,
    or (several fields, `dyrel!(fields, res!)`) grew `panic_growth` = 1e6 times its start (named `diverge` until 2026-11-16, as the
    `Solver`'s refusal still is): before, a NaN iterated to `itmax` (1e6 iterations per outer
    iteration: the "45 min without a step" of Tang's cyclic box and Juel's §5.3). `dyrel!` first asks the caller's
    `stop` (an inverted element in `load!`/`run!` stays a refused, retried step). The body is updated only after a
    converged step, so it stays at the last accepted one (Juel §5.3: step 13 caught in 30 s, `J` finite).
- **The step's structure** (branch `refactor-unknowns`, 2026-11-13; plan `~/.claude/plans/drifting-growing-simon.md`):
  a `Step` holds one load or time step's data (start configuration, gravity, forces, inertia, mixed pressure, plastic
  flag, the trial state `residual!` writes); what a step solves is a stage's `unknowns` (`Unknowns`,
  `src/solver/unknowns.jl`: names of the body's fields only, `:u`, `:T`, `:pw`, each once; asked for by the user: "a
  stricter implementation, where you cannot have a list with unknowns that do not exist"; until `00d80ef` the body's
  `B.unknowns`). `relax!(B, g; thermal, fluid, …)` solves the displacement with the field whose physics it is given
  (`step_unknowns`: both, or one without a duration, are `ArgumentError`s) and solves the
  displacement increment with the unknowns besides it, a tuple of `Temperature` (`thermal.jl`) and `PorePressure` (`hydro.jl`), each with
  `coupling` (what the momentum's residual reads of it), `start_pressure!` (its part of the mixed formulation's
  starting pressure) and `accept!`; `solve!(Δu, B, S, others...)` picks its method by the unknowns given; the
  relaxation of several fields together is `dyrel!(fields, res!)`, each field a `Relaxing` (iterate, residual,
  diagonal, scale, pseudo-time state) with its refresh rule (`Remeasure`, `Rebound`, `Rebuild`). A consolidation step
  is `relax!(…; fluid)` with the mixed formulation (`time_step(Val(:consolidate), …)`). The list says what is solved;
  the physics (constants, conditions, per-point properties, evaluated on the body each step) is the body's. Future (the user,
  not now): the user picks the unknowns freely and the selection defines the problem type. Every change digest-identical (`test/validation/digest.jl`) but one:
  every relaxation is `dyrel!(fields)` (the single-field `dyrel!` and `relax_heat!` removed, `0ff2e28`), and at a check
  the damping comes from the update just made, before the spectrum's refresh (FEMTools.jl's order); results moved
  within the tolerance (≤1.7e-11 displacement, ≤9.4e-10 temperature change, on the digest cases). A NaN in a heat
  solve is now a `panic!`.
- **What and how: Discretization + Physics → Body, Body + stages → Problem** (branch `refactor-problem` from
  `refactor-unknowns`, 2026-11-14; the user: "Discretization + Physic -> Body, Body + Solver -> Problem", "a problem
  dictates what needs to be solved, and the solver specifies how"; plan `~/.claude/plans/drifting-growing-simon.md`;
  report Part III: Fig. "The implementation at a glance", "The data model, field by field", Table "Before and after").
  Every commit digest-identical, suite green.
  - **One way to solve** (the user's "one way"): `solve!(Problem(body, stages; after))`, nothing else. A stage's
    options are its `Solver`'s; `load!`, `run!`, `relax!`, `step!` are not exported and take no option keywords
    (`relax!`/`step!` take `solver=`, the tests call them as step units through `P.relax!`). Tests and scripts use
    `test/stage.jl`'s `body(mesh, model, ρ; G, sides, groups, thermal, hydraulic…)` and `solve_stage!(B, U, analysis;
    plastic, ramp, load, after, options…)`, a one-stage `solve!(Problem(…))`.
  - The descriptions, **plain data** (the user chose data only: no `x -> …` anywhere). **Since
    `refactor-physics-agnostic` (2026-11-15): Continuum → Discretization → Body**, the user's model: "a Continuum is
    always space and time governed by physics"; "Discretization is a discretization of a Continuum"; physics and
    geometry agnostic of the numerical method ("really important"). Time joined it in `refactor-time` (below).
    - `src/continuum/` knows no mesh, no element, no body: `Space(; L, zones, groups, tol)` (`space.jl`: the domain,
      named zones, named `Group(name, shape; boundary)` targets; groups are *material* targets, picked in the reference
      configuration; the sides are *spatial* ones, walls tested at the current positions; `on_sides`, `zone_index`),
      `Physics(; G, mechanics, thermal, hydraulic, thermomechanics, thermohydraulic)` (`physics.jl`: values by zone
      name, a number, a `Dict` or a vector; conditions by name: `GroupCondition(group, kind; values…)`, checked by
      `get_group_values`; `Mechanics.sides` a kind by side name; no `Mechanics` = a rigid body), the laws
      (`freezing.jl`, `retention.jl`), `Continuum(space, time, physics)` (`continuum.jl`: checks every zone, group and
      side named exists, one value per zone, the initial values and the periods' physics).
    - `src/fem/discretization.jl`: `Discretization(C; element, elements | h, min_angle)` (a `Meshing`; a given mesh a
      `GivenMesh`, below); `discretize(D)` meshes the
      space's zones (`triangulate_zones`; PFEMDraw's `partition(L, zones)`). fem's quadrature data is
      `FiniteElements(mesh)` (was `Geometry`).
    - `src/solver/evaluate.jl`: the continuum on a mesh (`thermal_points(C, B)`, `hydraulic_points(C, B)`,
      `body_groups`, `side_fixity` → `Sides`, now `src/solver/sides.jl`, `initial_state!`) and `Body(D)`
      (`continuum_body(mesh, C)` inside); `B.physics`, the physics in force (`B.continuum` for a while, see the audit
      below); a `Period`'s `physics` replaces the body's on the same space. The `Solver`'s
      remesh `h` is gone: the spacing is the discretization's. Case layer: `case_continuum` (was `case_physics`),
      `case_space`, `case_discretization(case, C)`. Tests: `test/stage.jl`'s `body(…; sides=Dict, L, groups=targets)`,
      `target(name, shape, kind; values…)`, `continuum(physics; L, groups)`.
    - Load order, a strict stack: constitutive → continuum → finite elements → solver → PFEM, post → case.
    Things over time are tables: `LoadHistory(t, f)` (`src/continuum/time.jl`).
  - **The continuum's time** (`refactor-time`, 2026-11-15; the user: "since Continuum is a function of space and time,
    both should be discretized. Then a Discretization is about Space and Time"). `Continuum(space, time, physics)`:
    `Time(; initial=Initial(; T, pw), periods=[Period(; duration, inertia, plastic, ramp, load, physics)…])`
    (`src/continuum/time.jl`). No `duration`: an **equilibrium** (was `analysis = "static"`); `inertia` (was
    `"dynamic"`); `plastic` (was `Stage`'s; default `false` kept). `Initial`: by zone, or a function of the point;
    `initial_state!` sets the body's (the case's zone `T0` through it; `case_temperature` removed; between zones
    `mean(Cs)`, was `mean(ρs)·mean(cs)`: equal where the grains agree, every case file). The **time discretization
    is the `Discretization`'s**: `steps`, one per period, `TimeSteps(Δt; Δt_min, Δt_max, θ₁, θ₂)` or `LoadSteps(n)`
    (default 10), and `mixed` (an element pair); `Discretization(C, mesh; spacing, mixed, steps)` on a given mesh
    replaced `Body(mesh, C)`. The **adaptive control stays the `Solver`'s** (`adaptive`, `β`, `limit`, `split`,
    `stall`), as remeshing is (the user's choice: "split like remeshing"). `Solver` lost `analysis`, `t_end`, `Δt`,
    `Δt_min`, `Δt_max`, `lstps`, `θ₁`, `θ₂`, `mixed`; `relax!(…; mixed)`, `step!(…; θ₁, θ₂)`. (Then `Stage(unknowns,
    solver)`, removed by `refactor-evolves`, below.) The body counts its periods (`B.solved`, `B.t`); `Problem` pairs
    solvers with the periods left;
    `extend!(B, periods; steps)` appends to its history (the user chose it over declaring every history up front),
    time running on across solves (a script's `after` wanting a period's own time subtracts `B.t`). Internally
    `solve!` builds a `PeriodStage` (stage + period + steps + mixed) and the drivers read `stage_options(st, kind)`
    (the solver's options plus the period's duration and the steps'). Case files: `[[settings.time.period]]`
    (`analysis`, `elastic`, `duration` (was `t_end`), `ramp`) paired in order with `[[settings.run.stage]]` (`lstps`,
    `dt`); PFEMDraw's `Settings.time`, `Catalog.period`, the Workflow page shows a period and its stage per box; a file
    whose stages hold period keys is refused (`case_periods`). Everything bit-identical: the 7 digests, every
    validation script's recorded values (two_layers' `upper_slower` within 1e-15: the local time `s.t − B.t`).
  - **What evolves, and no more "stage"** (`refactor-evolves`, 2026-11-15; the user: the unknowns "say what evolves in
    Time", and "Everything has to be consistent with these data structures"). `Unknowns` is the continuum's
    (`src/continuum/unknowns.jl`); `Period(; evolves)` says which fields evolve over it, derived by default
    (`period_fields`: every field the physics in force has a part for, `(:u,)` in an equilibrium); `Continuum` checks
    an explicit one against the period's physics. **`Stage` is gone**: `Problem(B, solver=Solver(); after)` (one for
    every period left) or `Problem(B, solvers; after)` (one each). Internally `PeriodRun` (fields, solver, period, steps,
    mixed; was `PeriodStage`), `run_options` (was `stage_options`), `get_period_drivers` (was `get_stage_solvers`),
    `src/solver/period_run.jl` (was `stage.jl`). A case's `mechanical.status = "off"` now builds no `Mechanics` (a rigid
    body, as the code defines it; before, a `Mechanics` the stages left out, which the derived fields exposed: two tests
    then solved `u` of a thermal-only case). Case files: `[[settings.run.steps]]` (was `[[settings.run.stage]]`: a
    period's time discretization, `lstps` or `dt`); `case_steps`/`steps_option` (was `case_stages`/`stage_option`),
    `case_time_steps` (the `TimeSteps`/`LoadSteps` of one), `case_solver` (was `case_stage`); a file with `run.stage`
    is refused. PFEMDraw: `Catalog.steps` (was `stage`), the Workflow page's `add_period!`, `remove_period!`,
    `move_period!`, `set_period!`, `pick_period!`, `period_shown`, `period_steps(v)`. Tests: `test/period.jl`,
    `solve_period!(B, U, analysis; …)` (was `test/stage.jl`, `solve_stage!`). **Reading older notes:** a "stage" is a
    period with its solver; `Stage(U, Solver(; o…))` is `Period(; evolves=U)` (usually derived) and a `Solver(; o…)`;
    `[[settings.run.stage]]` is a period plus its steps.
  - **The audit of the data structures** (still `refactor-evolves`, 2026-11-16; the user asked for a deep audit before
    merging, then: address all now). What changed, and why:
    - **The body holds the physics in force, not a second continuum**: `B.physics::Union{Physics,Nothing}` (was
      `B.continuum`, a copy of the discretization's continuum with another physics, rebuilt by `solve!`, which re-ran
      the whole history's checks from the physics in force: an initial temperature then a period without the thermal
      part threw after period 1 had run). The continuum is `B.discretization.continuum` only; `thermal_points(B)`,
      `hydraulic_points(B; f)` evaluate the physics in force (`thermal_points(space, P, mesh)` the core,
      `thermal_points(C, …)` kept for scripts); `body_space(B)`. `Body`'s `physics`/`discretization` are typed.
    - **A `Problem` solves the periods it was made for**: `start` (the body's `solved` then), one per solver; `solve!`
      refuses a body that has moved since (solved twice, or by another problem). Before, `extend!` after `Problem`
      silently skipped periods (`zip`) or paired solvers with the wrong ones.
    - **A period's physics keeps the mechanics' values** (`same_data`, checked by `Continuum`: the same `Mechanics`, or
      one made again from equal values; identity, tried first, refused the unsaturated test's, built again by its
      `column`): the body's model, density, sides and groups are built once, so a period changing them was silently
      half-applied (the gravity followed, the model did not; the docstring promised "a zone's values changed").
      Pre-existing since `Stage(…; physics)`.
    - **A ramp only on the first period** (`Continuum`): a later one dropped the gravity to zero and ramped it back.
      Pre-existing.
    - **What evolves is derived by one rule, `derived_unknowns(names, in_time)`**, which `period_unknowns` and
      `check_case` both call: in time every field the physics has a part for; in an equilibrium the displacement
      alone, unless the body holds pore water (then all its fields, which no driver solves). The `(:u, :T)` static
      driver entry is gone (`load!` held T anyway: the case's thermo-mechanical equilibrium now derives `(:u,)`, same
      result, digests the same). Before, `Problem` accepted a derived `(:u,)` equilibrium of a wet body that
      `check_case` refused. `load!` holds T and pw and does not read them (stated in its docstring; it said "read").
    - **A consolidation after another period is allowed** on both sides: the rule ("applies its load from rest", case
      layer only, "not checked from a loaded state") was stale: `test/testset/hydro.jl` runs one second, against the 1D
      reference; with the ramp only on the first period nothing reloads from rest.
    - **One table of the fields**: `get_unknown_fields()` is a NamedTuple, per field its physics part, letter and word
      (`field_part(P, n)`, `physics_fields(P)`, `physics_name`), read by the checks, the derivation and the names (it
      was written in about seven places).
    - **`Discretization(continuum, meshing, mixed, steps)`**: `meshing` a `Meshing` (element, elements, min_angle) or a
      `GivenMesh` (mesh, spacing), dispatched in `discretize`; `zone_sizes` refuses a given mesh (it read `elements =
      []`, `min_angle = NaN`). `TimeSteps` resolves its bounds (`Δt_min = Δt/1024`, `Δt_max = Δt`, `Δt_min ≤ Δt ≤
      Δt_max` checked) and holds θ or `nothing`; the kind's θ is `step_theta(s, kind)`, from `get_theta_defaults()`
      (½ `run`, 0.6 `consolidate`; out of `get_solver_defaults`).
    - **The case file: one list, `[[settings.sequence]]`**, each period an entry with its time discretization in its
      table `[settings.sequence.steps]` (`load_steps`, was `lstps`; `dt`), so periods and steps cannot be miscounted
      (they were two lists paired by order). `period_option(case, p, "steps.dt")`; `case_steps`, `steps_option`,
      `case_workflow` gone. `[settings.time]` (PFEMDraw), `run.steps` and `run.stage` are refused with a message.
      `check_case` builds the case's discretization (`case_discretization`), so it lists what the constructors refuse
      (a step or duration not positive, a ramp after the first period) instead of repeating their rules.
    - **PFEMDraw's sequence is generic**: `Settings.sequence::Vector{Dict}` (was `time`), `Catalog.sequence` (the
      fields of one entry; a dotted key `steps.dt` stored in a table of the entry, through `getoption`/`setoption!`) and
      `Catalog.entry` (what an entry is called, `"period"` here; was `Catalog.period` and `Catalog.steps`); `Values.
      sequence`, `add_entry!`, `remove_entry!`, `move_entry!`, `set_entry!`, `pick_entry!`, `entry_shown`,
      `entry_value`; the Workflow page's title, heading and button name the entry.
    - **Names**: `Period(; unknowns)` (was `evolves`), `period_unknowns` (was `period_fields`); `run_options` gives
      `duration` (was `t_end`) and `load_steps` (was `lstps`); a `PeriodRun` is `r` (was `st`), the steps' parameter
      `R` (was `ST`, the strain's letter). `docs/api/problem_api.md` (the set-aside proposal) calls its stages periods.
    - Not done (the case API's, `docs/api/case_api.md`): a case file cannot write a period's `unknowns`, `physics` or
      `load` (`LoadHistory`).
  - **The second audit** (still `refactor-evolves`, 2026-11-16; "rerun an even deeper audit: consistency, readability,
    implementation logic and overall simplicity", then "go ahead"). Bugs fixed, results unchanged (the 7 digests):
    - **Held displacements applied once**: `load!` applied `(f − done)·U` from zero in every equilibrium, so a second
      one added `U` again (3.5 → 7.0 on a small Duretz shear; pre-existing on dev, reachable through `extend!`), as did
      a ramped or `LoadHistory` period after another; a period in time with neither never applied them, silently. Now
      the body records **the load it stands under**, `B.gravity` and `B.factor` (the groups' forces' and held
      displacements' factor), and every step applies the load from there: `step_load(B, gravity, f)` → `(; g, force,
      held)`, `held_increment(B, f) = (f − B.factor)·node_shift(B)`, `reached!` after an accepted step. `load!` goes from
      the load reached to the full load (`g0 + (G − g0)s`), so a later equilibrium starts at full load. A dynamic step
      keeps its held components, so a held displacement that would move in a dynamic period is refused
      (`no_held_change`). Bit-identical for a first period (`0 + G·s == G·s`).
    - **A later equilibrium with nothing changed converged never**: no load and no held increment left the residual's
      scale at round-off. `displacement_setup` (`relax.jl`) now takes at least the force the body's stresses exert,
      reactions included (`residual!(…; masked=false)` at `Δu = 0`): zero at a first period's start, so nothing moves.
    - **Rigid-body steps** (`heat`, `darcy`, `thermo_flow`): a step at its iteration cap is refused (`it < cap`;
      `thermo_flow_step!` returns `(it, converged)`, its warning gone), the gravity is ramped as the period says
      (`DarcyStep`/`ThermoFlowStep` lost their fixed `g`), and `adaptive` applies only when the displacement evolves (it
      grew Δt by 1.25 every step, measuring nothing). The consolidation passes `admissible` and `ld.held`; it stays
      mixed whatever `D.mixed` (stated in the code: `D.mixed` is the mechanics' periods'; the terzaghi case has no
      `formulation = "mixed"`, so requiring it would break the case files).
    - **`check_case`**: a period's value is read through its catalog field (`period_option` → `PFEMDraw.field_value`),
      so `load_steps = 10.5`, `elastic = "yes"` are listed errors, not a crash; the groups are checked before the
      discretization is built (an error was listed twice); the other kind of period's steps key warns as not read.
      The catalog's `ramp` shows on every period in time, labelled "first period only" (it was wet-only, though `run!`
      ramps the dry mechanics).
    - **Simpler**: `physics_in_force(periods, P)` is the one walk of the physics in force (`check_time`,
      `period_plan(B)`, which `Problem` and `solve!` both read; `periods_left` gone; `Problem`'s unknowns check, which
      could not fail, gone). `get_period_drivers()` (a `Dict` used as a set) became `get_solvable_periods()`, a list of
      `(unknowns, analysis)`; `solve!` picks `load!`/`run!` by `duration === nothing`. `mixed` read from `r.mixed` only
      (not in `run_options`), `run_span` gone, `water_factor` a `Float64`.
    - **Names and docs**: `record_frames(…; until)` (was `t_end`); PFEMDraw's `Catalog.entry` defaults to `"item"`
      (the heading pluralises with an `s`: "Entrys"); `Body` fields aligned and its docstring current; `relax!`'s
      `thermal`/`fluid` take a `Continuum` (it said `Physics`); `make_cases.jl` splits an entry by the steps' keys.
    - **Left, the user's to decide**: the evaluators' four entry points each (`(C, mesh)`, `(space, P, mesh)`,
      `(C, B)`, `(B)`; the drivers use only `(B)`); `same_data`, needed only because a period carries a whole `Physics`
      whose mechanics must not change; `case_catalog()` rebuilt per read; `Problem.after`, `Initial`'s `::Any`.
    - **The report's Part 3 (Implementation) was rewritten from scratch** for the code as it stands: packages and
      layers, the data model (one class diagram), solving (`period_plan`, the solvable periods, the kinds of step,
      `load!` from the load reached), the case layer and the catalog, the window, the tests.
  - **Hydraulic groups** (2026-11-14): `drained`, `pressure` (`p`), `head` (free water at the level `hw`: held at
    `ρw G (hw − z)` below it, at the current z, free above), `seepage` (held at zero where `pw ≥ 0` at the step's start,
    impermeable where not; Hidano et al. 2024 §5.3). A stage's `load` scales the held `p` and `hw` (and the forces);
    `hydraulic_points(C, B; f)`; the points of a rigid body's stage are evaluated each step only when they vary
    (`water_varies`). `hidano_slope.jl` is now data (a `head` and a `seepage` group, `load=LoadHistory([0,120]…)`).
  - `Body(Discretization(C, mesh))` builds a body on a given mesh (`body_groups`; `B.discretization.continuum` is C,
    `B.physics` its physics in force); `Body(mesh,
    model, ρ; fixed, …)` is the low-level form (no continuum: a `Problem` refuses it). `thermal_points`/`hydraulic_points` evaluate the T
    and H parts on a mesh at the initial positions `x − u` (`ThermalPoints`, `HydraulicPoints`, formerly `Thermal`/
    `Darcy`).
  - `Solver` (`src/solver/solver.jl`): the iterative method's options, the step control, the remeshing (since
    `refactor-time` no `analysis`, `t_end`, `Δt`, `lstps`, θ, `mixed`); an option not given is the default of the kind
    of step (`get_solver_defaults` keys `relax`, `step`, `load`, `run`,
    `consolidate`, `heat`, `darcy`, `thermo_flow`). No `t`, `after`, `inertia` (the analysis decides).
  - `Problem(B, solvers)`, `solve!` (`src/solver/problem.jl`; until `refactor-evolves` with `Stage(unknowns, solver)`):
    equilibria → `load!` (load steps), others → `run!(B, r::PeriodRun; t0, after)`, **one time loop for every physics**: each step's kind
    from the unknowns (`time_kind`: `:run` = `(:u,)`/`(:u,:T)` by `relax!`/`step!`; `:consolidate`; `:heat`,
    `:darcy`, `:thermo_flow` through the rigid body by `heat_step!`, `darcy_step!`, `thermo_flow_step!`), each a small
    type built by `time_step(Val(kind), B, stage, o)` (`MechanicsStep`, `ConsolidationStep`, `HeatStep`, `DarcyStep`,
    `ThermoFlowStep`: what it precomputes, field by field) and advanced by `advance!(step, t, dt, cap, admissible, λv)
    -> (it, ok, text)` (closures until `refactor-readability`). `consolidate!`,
    `heat!`, `darcy!`, `thermo_flow!` are gone (`00d80ef`). A stage's times run from 0 (its steps, ramp, load);
    `run!`'s results and `after` get the problem's time (`t0 + t`). Every stage in time returns `run!`'s time series
    (`.iterations`, `.t`, …); a static one the iterations per load step. `ramp` ramps gravity and forces in every
    stage in time (until then `run!` had its own `tg`, unused).
  - The physics' names come from the unknowns (`case_unknowns`, `physics_name`: "M + T (mechanical, thermal)", …,
    "THM"); `"TM"`, `"HM"`, `"TH"` are gone from the code (the user: "TM or HM are confusing").
  - Checks of the migration (`00d80ef`): the 7 digests identical; `tm_check`, `heat_check`, `th_check`,
    `darcy_check` print the same numbers as before (compared with a worktree of the commit before). Explicit nodal
    forces in tests/scripts became `traction` groups (the same consistent forces); `liu_dynamic`'s `f1(t)` a
    `LoadHistory` sampled every 1e-4 s (to round-off of the interpolation).
  - **Reading older notes** (the sections below keep the names of their time): `consolidate!(B, fluid; …)` is now a
    stage `(:u, :pw)`, `heat!(T, mesh, th; …)` a stage `(:T,)` on a rigid body, `darcy!` `(:pw,)`, `thermo_flow!`
    `(:T, :pw)`, `run!(B; thermal)` a stage `(:u, :T)`, `B.unknowns = …` a stage's `unknowns`; their keywords are
    `Solver` options (`t_end`, `Δt`, `tol`, `θ₁`…; `dynamic=true` is `analysis = "dynamic"`) or `Stage` fields
    (`plastic`, `ramp`, `load`: a `LoadHistory` for the old `load(t)`); `G` is the physics', `force=F` a `traction` or
    `force` group.
  - **A stage's physics** (`refactor-readability`): `Stage(…; physics)` sets the physics in force from that stage on
    (`solve!` sets `B.continuum = Continuum(B.continuum.space, physics)`; `Problem` checks each stage against the physics in force then and refuses a stage's
    physics that adds or removes the mechanics); the unsaturated test, Liakopoulos and Hidano use it instead of
    assigning `B.physics` by hand. The parts check their values by zone when made (`by_zone`, `models_by_zone`).
  - **Files by role** (`refactor-readability`): `src/solver/static.jl` split into `body.jl`, `step.jl` (`Step`,
    `Mixed`, `residual!`), `relax.jl` (`solve!`, `relax!`, the preconditioner), `load.jl`; `src/case/case.jl` into
    `catalog.jl`, `read.jl`, `run.jl`, `check.jl`, `window.jl`, `examples.jl` (`case.jl` the exports and includes).
  - **Left:** the thermo-hydro-mechanical step does not exist. Remeshing a consolidation stage is refused (`run!`).
    `Solver`'s fields stay untyped (`nothing` = the kind's default).
- **Robustness:**
  - `residual!` flags an iterate that inverts a quadrature point (`det ΔF ≤ 0`, where Hencky has no log);
  - `relax!` refuses such a step, or one not converged within `itmax`;
  - `load!` splits a refused step (at most `split` = 8 times).
- **Mixed P2+/P1disc** (`relax!(…; mixed=true, γ)`, `load!` passes it on; a `T7Element` or `T7StraightElement` mesh;
  `Mixed`, `mixed_pressure`, `project_p1`, `p1_fit` in `step.jl`; `p1_fit`, the dΩ-weighted linear fit about an
  element's centroid, also maps the state in `remesh!`): the pressure `π`, linear and discontinuous per element, is an
  unknown (Crouzeix & Raviart's stable pair: no stabilisation), in the law's measure
  (`law_pressure`: Kirchhoff for Hencky, Cauchy for the hypoelastic law). **Popov et al.'s trial-pressure scheme**
  (2025, §3.3–3.4, after Duretz et al. 2021): the element's pressure `p* = pₙ + Π[(π + (γ/K)pₜ)/(1 + γ/K) − pₙ]`
  (their Eq 59: the step-start pressure `pₙ` kept point by point, only the increment linear) replaces the
  elastic law's trial pressure `pₜ` *before* the return map, which gives the true pressure (≠ p* only where the return
  moves the pressure: the Drucker–Prager apex); the continuity residual is `Π(pₜ − p*)/K` (their Eq 34: the plastic
  volume change cancels), so Drucker–Prager works as well as von Mises (they found it more robust than the "true
  pressure" scheme). Powell–Hestenes around the DR (Duretz et al. 2026, Algorithm 1; Popov et al. use Newton),
  `π ← p*`; the update is local (a 3 × 3 solve per element), no global pressure solve. Converges when
  `max|Π(pₜ − π)/K| < tol_c` (1e-9; `continuity_error`, shared with `consolidate!`: `(pₜ − p*)/K = (pₜ − π)/(K + γ)`,
  which `relax!` tested until 2026-11-13, hides the error for a large γ). `γ = 10 G_max` by default, a stated choice (Duretz: 15 × the mean viscosity). For von Mises it is the earlier scheme (pressure replaced
  after the return map) but for the strain a yielding point stores: the return map now rebuilds it from `p*` (changes of
  up to 6% in `ϵ.vol` at yielding points after one step; the stress and displacements to round-off).
  - **Reference: Popov, Berlie & Kaus (2025), GMD 18:7035** (`../../reference/library/articles/plasticity/return_mapping/popov-etal-2025-dilatant-visco-elasto-viscoplasticity.pdf`), the Crouzeix–Raviart
    element `P2+ × P−1` (§3.7, Fig 4), LBB-stable, cited for it in place of Crouzeix & Raviart (1973, not in `reference/library/`).
    Differences from this code: 6 Dunavant points (here 7); subparametric, straight edges (here the edge nodes move with
    `Δu`, so edges curve; they cite accuracy losses of curved elements, Lee & Bathe 1993; untested here); Newton, not DR.
  - **For Drucker–Prager** (§3.2–3.4): the "trial pressure" scheme (Duretz et al. 2021): the global pressure `p*` is
    the trial pressure the return map starts from, the local pressure `p = p* + KΔθᵛᵖ` the true one, and the continuity
    residual is `θ + (p* − pₙ)/K` (the plastic volumetric strain cancels), found more robust than the "true pressure"
    scheme (global pressure as the stress's pressure, plastic dilatancy in the continuity residual). For von Mises the
    two coincide, which is what `relax!` does now. Needs finite `K` with dilatancy.

- **Drucker–Prager with a tensile cap, Popov, Berlie & Kaus (2025) §2.4, §3.6** (`CappedDruckerPrager`,
  `src/constitutive/capped_drucker_prager.jl`; `material.model = "DPC"`, zone properties `phi`, `psi`, `sigma_t`
  (positive; the cap's tip at `pT = −sigma_t`), default `sigma_t = 10 kPa`, half the default `c0` as in their 0D test):
  - the cone `τII = sin φ · p + c cos φ` (their Eq 13; τII = √J₂, p positive in compression), Mohr–Coulomb's own
    plane-strain limit for ψ = 0; a circle through `pT` tangent to it (Eqs 14–16); the potential built alike with
    `sin ψ` (Eqs 17, 19). Surface and potential are C¹ everywhere, so there is no apex or corner case;
  - Eqs 15 and 18 as printed, with their brackets: `py = (pT + c cos φ/a)/(1 − k/a)` and the cap's yield function
    `a(R̂y − Ry)` (a text extraction of the PDF loses both brackets; until 2026-11-18 this note said Eq 18 was misprinted,
    which the rendered page refutes: the 2026-11-17 audit);
  - the return (`capped_return`): Newton on `(τII, p, Δλ)` (Eqs 42–47), rate-independent (`ηᵛᵖ = 0`), no creep,
    the rows scaled to pascals (a stated choice: the paper mixes rates and stresses; Newton's step is unchanged), the
    paper's back-tracking line search (γ = 0.9, α ≥ 0.1; halving is a stated choice), `τII ≥ 0` kept (a safeguard);
    `ϵp += Δλ·Aτ` (Eq 50); cohesion softening between steps (Eq 24; no friction softening; `χ`, the volumetric plastic
    strain of Eqs 25/51, which marks tensile failure, is not stored: the body has one plastic strain);
  - finite strain: the same return on Kirchhoff stress and the elastic log strain rebuilt (as `drucker_prager`), a
    stated choice (the paper is small-strain); works with the mixed formulation unchanged (the trial-pressure scheme
    above is the paper's own);
  - **checked:** their 0D test (§4.1, Fig 5, Table 1's values, linear creep folded in as an effective shear modulus;
    `test/validation/mechanics/popov_fig5.jl`, `fig5_repro.png`) reproduced: the extension's pressure stops at pT = −0.5 MPa at 12 yr, the
    shear meets the cap at p = 0, τII = 0.85 MPa at 20 yr and then follows the cone with p rising (0.30 MPa at 26 yr),
    the mixed path's pressure is lowest (−0.40 MPa) at 10 yr; Newton converged on all 43,884 plastic trial states of a
    meridional grid, ≤ 8 iterations (mean 1.9); tests: continuity across both boundaries, the return's equations at
    the converged state, the ψ = 0 closed form, the block loaded with every point on or inside the surface.
  - **The plastic slump with it** (`dump/popov/slump.jl`, `compare.jl`, `slump_compare.png`; h = 0.5 m, T7straight,
    remesh below 20°, 5 s, 8 threads): with `σₜ = 50 kPa` (the slope's DP apex is 55 kPa) it runs as DP does (293 s
    against 315 s, 44 against 51 DR iterations per step) and ends within the profiles' scatter of DP (no cap point
    active at 5 s). With the default `σₜ = 10 kPa` tension cracks open behind the head (x ≈ 9–15 m, J up to 4.5 by
    2.1 s; without remeshing J reached 20 by 2.8 s) and the run stops at t = 2.12 s (`Δt` below `Δt_min`, after `run!` got a per-step cap: before, one step stalled 20 min at 2.54 s): a point at
    the cap's tip has no stiffness against further opening, and DR iterates then invert elements whatever `Δt`. The
    paper's own cure is the Perzyna viscosity (`ηᵛᵖ > 0`), not implemented; open.
  - **Not done:** the Perzyna regularisation (`ηᵛᵖ > 0`: `F = ηᵛᵖ Δλ/Δt`, the paper's mesh-independence cure, needs a
    time step, so dynamic runs only), storing `χ`, a 2D run compared with the paper's (§4.3–4.4 are visco-plastic).

- **Shear banding, Duretz, Souche, de Borst & Le Pourhiet (2018), Test 1** (`../../reference/library/articles/plasticity/shearbanding/
  duretz-etal-2018-benefits-consistent-tangent-operator.pdf`; `dump/duretz/`: `setup.jl`, `run.jl`, `plots.jl`, `duretz_test1.png`): a 4 × 2 km
  box in pure shear (Δε = 5e-5 per increment to 1.75e-3, free slip), non-associated Drucker–Prager `√J₂ − C cos φ −
  P sin φ`, `Q = √J₂ − P sin ψ` (φ = 30°, ψ = 10°, C = 30 MPa; G = 10 GPa, K = 20 GPa; an inclusion r = 100 m with G =
  2.5 GPa). Their F and Q are `CappedDruckerPrager`'s cone exactly (the cap moved next to the apex, σₜ = 0.99 C cot φ,
  unreached); the older `DruckerPrager` has neither this fit nor ψ. Each increment is `relax!` (plastic) from the
  homogeneous pure-shear field, the sides' normal components held at it: **a body loaded by held displacements only**,
  for which `solve!` now takes the residual of the held values alone as the convergence scale (it was `‖fᵉˣᵗ‖ = 0`, so
  never converged; nothing else changes). T6straight, h = 40 m (10 m in the inclusion), 10.5k elements: 244 s, ~1,000
  DR iterations per elastic increment, 2–5k plastic; h = 25 m (6 m), 27k elements: ~30 min. Against their Figs 3–5:
  mean √J₂ elastic at 2Gε, plateau ≈ 26 MPa from ε ≈ 1.3e-3 (C cos φ = 25.98); mean plastic strain from ε = 0.7e-3
  (theirs ≈ 0.65e-3 FEM) to 3.8e-4 (10^−3.42; theirs ≈ 10^−3.4, read off the plot); bands leave the inclusion at ε ≈
  1.25e-3, reach the free-slip sides by 1.35e-3 and reflect into their diamond pattern by 1.7e-3; their angle to the
  compression axis 35.8° (median of the most strained 2%; Coulomb π/4 − (φ+ψ)/4 = 35°); lower pressure in the bands.
  At h = 25 m the means agree with h = 40 m to 0.2% (σ̄ 27.21 against 27.25 MPa, ϵ̄p 3.81 against 3.76e-4; 211k DR
  iterations, 30 min), but by 1.75e-3 one band (upper left to lower right) dominates, its reflections closing into a
  parallelogram, as in their finest FEM (76,594 elements, Figs 4f/5f); the pressure along it is noisy point to point.
  **As a case:** `test/case/duretz/duretz_case.toml` (written by `dump/duretz/make_case.jl`), the pure shear by four
  `displacement` groups (below); through `run_case` it gives σ̄ = 27.28 MPa, ϵ̄p = 3.75e-4 at the end (`from_case.jl`,
  322 s; the script's 27.25 / 3.76e-4 applied each increment to the current box, the case the total to the initial one).
  Not compared: the plastic work (not recorded); their εᵖ is plotted with our κ = √(½ εᵖ:εᵖ), the same measure as far
  as the paper defines it (εᵖ_II).

- **Prescribed displacements: `displacement` groups of nodes** (asked for: "prescribe displacement on nodes in
  draw_case"). A group kind (`get_group_kinds`) whose values `ux`, `uz` [m] (PFEMDraw: `Settings.group_values`, TOML
  `[settings.group_values.<group>]`; the catalog's `group.fields`, a `Field` each, shown for the kinds its `show_if`
  lists under `"kind"`; the Boundaries page lists them under the groups, blank = free; `set_group_value!`, an undo
  step) hold the components they give at those values at full load, the other free. `case_groups` returns them as
  `shift` per group, `Body.shift`; `node_shift(B)` gives each node's (the groups' rule of `node_fixed`, now
  `node_members`; the last group holding a component gives its value); `load!` applies them with the load, each step's
  share `(f − done)·U` passed to `relax!` as `guess`, which DR keeps on held components (`solve!`'s scale with no
  gravity: the held values' residual). A dynamic analysis then holds them where the static stage left them. Not yet:
  the window's legend draws a displaced component like one held at zero; displacements varying along a group
  (a pure shear's side is uniform, so not needed for Duretz); prescribed velocities in `run!`.

- **Point loads: `force` groups of nodes** (for the AMPLE cantilever). A group kind whose values `fx`, `fz` [N/m per unit
  thickness; shown in kN/m] are a dead load on the group at full load, shared equally by its nodes (`node_force`: the
  groups' rule of `node_fixed`; not a traction's consistent nodal forces, a stated choice, the resultant is the
  group's). It holds nothing and does not replace its nodes' sides or other groups (`holding`: the mask of the groups
  that decide what is held; a force group was first given both components held, like every kind but `free`, which
  fixed the loaded face, masked its load away and left DR dividing by a zero scale). `residual!`/`solve!`/`relax!`
  take `force` (nodal, at the step's load; in `external_norm`, the convergence scale); `load!` passes `f·F`, `run!`
  the full `F`. With no load at all the scale is 1 (an absolute tolerance). `load!`'s `after` also gets `load`, the
  fraction reached, and its messages say "x% of the load" when `G = 0`.
- **AMPLE's cantilever, Coombs & Augarde (2020) §5.2** (`test/case/cantilever/cantilever_case.toml`, written by
  `dump/cantilever/make_case.jl`; `run.jl` against the elastica): l = 10 m, d = 1 m, E = 12 MPa, ν = 0.2, Hencky, plane
  strain; the root a roller side and its mid-depth node fixed (the beam a polygon with a vertex there: groups pick
  vertices, and with a plain block the "pin" caught the corner); 100 kN/m on the end face in 50 steps, `G = 0`
  (f l²/EI = 10, EI = E d³/12). The elastica (EI θ'' = −P cos θ, by shooting) is computed in `run.jl` with E and with
  the plane-strain E/(1−ν²). Checked: 1/100 of the load gives the tip deflection of a plane-strain Timoshenko beam
  to 0.02% (the test); at α = 1 the tip is the same for 1, 5 and 20 load steps (hyperelastic, dead load) and for T6
  and T6straight. **Result** (h = 0.25 m, 261 T6, 50 steps, 758k DR iterations, 100 s at 8 threads; `cantilever_h0.25.png`):
  at f l²/EI = 10 the tip is at u/l = 0.5552, v/l = 0.8276, against the elastica's 0.555 / 0.811 (E; plane strain
  0.546 / 0.806); the curves follow the elastica's points throughout, v ~2% beyond it at full load (the beam's shear,
  d/l = 0.1, which the elastica ignores; AMPLE's own curve also ends near 0.82). **A trap met on the way:** a node picked by position after loading is another node (the mesh moves
  with the body): pick the monitored node before `load!`.

- **Hydro-mechanics, saturated, implicit u–p on DR** (the user's choice, 2026-11-10; plan
  `~/.claude/plans/i-remembered-that-we-woolly-cook.md`: 1 Darcy flow, 2 consolidation, 3 cases, 4 dynamics; unsaturated
  later). Solver grounded in Duretz et al. (2026, GMD 19:5343, §7.2: the fluid pressure relaxed with its own
  pseudo-time step and damping inside the DR iterations); PFEM references Liu et al. (2024, CMAME 427:117013, explicit
  v–w SPFEM; its benchmarks are later targets) and Wang et al. (2023, N-PFEM, drained/undrained). An earlier reply cited
  "Leon Bal et al. 2022" in `reference/library/articles/pfem/hydromechanical/`: it is not there. Implicit in time: `Kw` sets no time-step
  limit (an explicit scheme's pore-pressure waves and diffusion do), only the physics (storage `n/Kw`) and DR's
  iterations (to be measured in step 2).
  - **Step 1, Darcy flow on a rigid skeleton (`src/solver/hydro.jl`):** `Darcy` (porosity and conductivity per
    quadrature point, `Kw`, `ρw`, drained vertices), `darcy_residual!` (backward Euler, the pseudo-transient sign),
    `darcy!` (each step by `dyrel!` on a scalar field: the Jacobi diagonal and a Gershgorin bound of the linear
    operator). The pore pressure lives on the **vertices** (the particles), linear per element (Taylor–Hood with step
    2's quadratic displacement); its functions are the corner linear functions interpolated by the element's own basis
    (`p1_weights`: 1 at the corner, ½ at its edge nodes, ⅓ at the bubble), exact on T3/T6/T7, straight or curved
    (checked to 1e-16). Conductivity `k` [m/s] with the mobility `k/(ρw g₀)`, `g₀ = 9.81` whatever the body force.
    Checked (`test/validation/hydro/darcy_check.jl`, `darcy_check.png`; `darcy_dt.jl`): diffusion out of a drained top within
    0.1–0.5% of the series solution, the error Δt's (first order: 0.42, 0.20, 0.098, 0.046% for ΔT halved), T6 = T7;
    hydrostatic under gravity to 2e-4 Pa of 98 kPa; ~230–370 DR iterations per step (10–20 elements).
  - **Step 2, consolidation (`consolidate!`, `hydro.jl`):** three fields, as Duretz et al. (2026, §7.2): the
    displacement, the **total** pressure (the mixed formulation's element pressure `Mixed`, P1disc, a Powell–Hestenes
    variable: `residual!`'s mixed trial pressure is the skeleton's plus the pore pressure, `pore_law`, in the law's
    measure; the return map gets the effective part) and the pore pressure (vertices); inside each Powell–Hestenes
    iteration the displacement and the pore pressure are relaxed together by `dyrel!(fields, res!)` (each its own pseudo-time step
    and damping); the fluid mass balance writes the skeleton's volume change through its volumetric law,
    `Δεv = −[(P − Pₙ) − (pf − pfₙ)]/K` (`hydro_residual!`), so the pore pressure's block has the storage
    `n/Kw + 1/K` and stays conditioned for an incompressible fluid. Mixed elements only (T7, T7straight).
    `residual!` takes `pore` (the total stress `σ' − pw I`). **Why three fields** (the user's choice, after a
    measurement): relaxing the displacement and the pore pressure alone (the plan's first version, a fixed-stress-like
    Jacobi term in the pressure's preconditioner) took ~300 DR iterations per step at `Kw ≈ M`, 4,400 at `Kw = 10M` and
    diverged for an incompressible fluid (the pore pressure then multiplies a volume constraint); the user chose
    Duretz's PH over a fixed-stress split (Kim et al. 2011, not in `reference/library/`). Three fields: ~8.6k–15k iterations per step
    (summed over the PH iterations), nearly independent of `Kw` (1e7 … ∞; `dump/hydro/coupled_probe.jl`).
    **Revised in step 4:** the fluid balance reads the *augmented* pressure `mixed.ps` (`p*`, what the momentum sees),
    not the outer iterate `mixed.π`: frozen, the fluid felt the skeleton's compression once per outer iteration, which
    converged sublinearly when a step is nearly undrained (Liu's column, 2 ms steps: |r_c| ~ 1/outer, ~200k DR
    iterations per step, never reaching 1e-9); the earlier stopping test `(pₜ − p*)/K` hid it for a large γ (it is
    `(pₜ − π)/(K + γ)`), now `Π(pₜ − π)/K`. The storage the pore pressure sees becomes `n/Kw + 1/(K + γ)`, so γ is bounded:
    `hydro_penalty` (measured, a stated choice): quasi-static `2 M_max` (Terzaghi `Kw = ∞`: 3,659 / 2,051 / 1,568 DR
    iterations per step at 1 / 2 / 3 M, NaN at 5 M; was 9,366 with the frozen π at 5 M; same 1.1% error), dynamic
    `10·max(G, K + Kw/n)` (inertia keeps it stable: Liu's column 2 outer iterations per step; without inertia NaN at that
    γ). Popov et al. (2025, §4.4, Eq 70) have the same effective-stress split but a prescribed pf (spread by a plastic
    strain rule, no fluid balance), so no coupled solve to compare with.
    **Terzaghi** (`test/validation/hydro/terzaghi.jl`, `terzaghi_nz20.png`; column 1 × 10 m, 20 T7, E = 10 MPa, ν = 0,
    k = 1e-5 m/s, incompressible fluid, q on the drained top at t = 0⁺; ΔT 0.0005 → 0.01): undrained step `pw = q` to
    1.5e-5; isochrones within 0.15–0.43% (T = 0.05 … 1; 1% at T = 0.01, the drained boundary's layer two elements
    thick); settlement within 0.3% of the degree of consolidation; drained limit `0.99834 qH/M` (finite strain:
    Hencky with Kirchhoff gives `ε(1 − 1.5ε)`, `dump/hydro/oedometer.jl`), consistent with `∫(q − pw)/M` to 0.15%.
    212 steps, ~9.3k iterations each, 3.4 min (4 threads).
    **A trap found on the way:** the load as equal nodal shares (`node_force`'s rule) on a one-element-wide column put
    q/3 on each top corner instead of the consistent q/6, 4q/6, q/6, and the corner settled 2.3–3% too much (dry or
    wet, every element); consistent forces give the exact oedometric settlement. A force group stands for a point load;
    a distributed load needs consistent nodal forces (a `traction` group kind: done in step 3).
  - **Step 3, cases (branch `feat-hydro`, merged into `dev` only when the hydro work is validated, the user's rule):**
    `Body.pw` (per vertex; `remesh!` carries it with the particles, an added one its edge ends' mean), `Frame.pw` (frames
    recorded before do not load), quantity `pw` (`pore_at_points`). `consolidate!(B, fluid; …)` takes a `Darcy` or a
    function of the body returning one each step, uses `B.pw`, calls `after(B, (; step, t))` (so `record_frames`
    works), takes `plastic` (the return map on the effective stress; Popov's trial-pressure scheme puts the plastic
    volume change into the fluid balance through the trial total pressure). Catalog (keys `hydraulic.*` since `feat-workflow-stages`): options `hydro.status` (`pore
    water`), `hydro.drained` (sides), `hydro.Kw` [Pa], `hydro.rho_w`; zone properties `n0`, `kw` [m/s] (shown with hydro
    on); with hydro on a zone's `rho0` is the **grains'** density, the body's the mixture's `(1 − n₀)ρs + n₀ρw`; run
    `analysis = "consolidation"` (`t_end`, `dt`, `ramp`; `lstps` hidden), `run_case` → `run_consolidation` (since
    `feat-workflow-stages`: a quasi-static or dynamic stage of an HM problem, `stage_consolidation`, see "Physics and stages");
    `case_fluid(case)` (porosity `1 − (1 − n₀)/J`, conductivity by zone, drained sides and groups, all at the points'
    **initial** positions `x − u`: at the current ones a settled column's top was no longer on its drained side and
    stopped draining after one step, `|pw − series|` 90%); `check_case`: hydro needs T7/T7straight and a consolidation,
    a consolidation needs hydro. Group kinds `traction` (`tx`, `tz` [Pa] on the group's boundary edges, consistent
    nodal forces, `traction_forces!`; a flag `Body.traction` per group, its value in `Body.force`) and `drained` (no
    member bit: a hydraulic condition only, the sides untouched). `test/case/terzaghi/terzaghi_case.toml`
    (`dump/hydro/make_terzaghi_case.jl`): real water (B = 0.99864), 80 T7 unstructured, 101 steps of ΔT = 0.01, through
    `run_case`: `|pw − series| = 0.29%` of q at T = 1, 2 min. Plastic consolidation (von Mises c₀ = 3 kPa,
    `dump/hydro/plastic_consolidation.jl`): every point on the surface to 5e-13 Pa, plastic strain from the drained top
    down. Pictures: the load transfer (`dump/hydro/load_transfer.png`: water and skeleton sum to q to <0.2%), the
    Options/Physics/Create pages (`dump/check/shots_hydro/`). Not yet: an initial hydrostatic state (consolidation
    starts from pw = 0, so gravity first loads the water).
  - **Step 4, dynamics (`consolidate!(…; dynamic=true)`):** the mixture's inertia, u–p (the fluid's relative
    acceleration neglected: Zienkiewicz's low-frequency form; grounded in the u–pw SPH paper, IJNAMG 2026, in
    `reference/library/articles/sph/geomechanics/castillo-etal-2026-coupled-sph-formulation-hydromechanical.pdf`, assumption 2 and Eq 4, whose Darcy law (A12) has no solid-acceleration term either; Liu et al. Eq 14
    with `a_w = a_s` would add `ρw a_s`, not done), the momentum by Zhang et al.'s θ-scheme (`Dynamic`, as `run!`), the
    fluid balance backward Euler. **θ = 0.6 by default** (not ½): with ½ the column grew a step-to-step oscillation
    from ~0.3 s (1 MPa at 0.53 s under 1 kPa). **Liu et al. (2024) §4.1** (`test/validation/hydro/liu_dynamic.jl`,
    `liu_plot.jl`, `liu_dynamic.png`; column 2 × 10 m, 20 T7, E = 10 MPa, ν = 0.2, n = 0.35, k = 1e-2 m/s,
    Kw = 2.2 GPa (their printed 2.2 MPa is inconsistent with their base pressure), load f₁ as their Fig 3 and Zhang 2026
    Eq 41): top displacement within 0.3% of their Fig 4a extremes to 0.5 s, 1.8% at 1 s; base pore pressure troughs 1–3%
    low, peaks ~1.27 against ~1.23–1.25 kPa; θ = 0.55 and Δt = 1 ms agree to 0.4%; 500 steps in 76 s, ~560 DR
    iterations per step. Test: the column to 0.1 s (`runtests.jl`). Not yet: Verruijt §2.4's periodic-load solution.
  - **Tang et al. (2025, GMD 18:4743, `reference/library/articles/mpm/hydromechanical/tang-etal-2025-stabilized-two-phase-material.pdf`), their five examples** (`test/validation/hydro/ (tang_*.jl)`,
    one script each, figures and CSVs beside them; digitized curves `tang_fig14_digitized.csv`,
    `tang_fig19_digitized.csv`). Reproduced:
    - small-strain column (`column.jl small`): pressure profiles within 1.35%, settlement within 1.2%. The drained top
      is fixed from the **initial** positions in a `fluid(B)` rebuilt each step (at the current ones the top left its
      drained side and settled 10× too little).
    - large-strain column against Xie & Leo (`column.jl large hypo … lambda2`): settlement within 0.35%, final 0.1818
      against 0.1812 m. Xie & Leo assume `k ∝ λ²` with Cauchy `σ' = E ln λ` (the hypoelastic law in 1D): with a
      constant `k` the history was 8.5% off. The hypoelastic increment `sym(ΔF) − I` is first order: the final
      settlement overshoots 0.6%, 0.3% with ΔT/4.
    - strip load (`strip.jl`, 10 × 10 m, 20 × 20 T7, dynamic): 6.85 mm against 6.737 mm (Δt 0.5 ms: 6.854).
    - self-weight block (`selfweight.jl`, 16 × 16 T7, drained top and right): P1 23.5 against 21 kPa at 0.1 s, peak
      26.7 against 25.6, 16.8 against 17.2 at 0.5 s; P2 5.9 against 7.0 at 0.5 s; fields as their Figs 17, 18, 20.
      The top surface rises towards the free right side by 0.5 s (top 1.63 m at the axis, 1.79 m at the right, coarse
      case file), as in their Figs 17c and 20 read at 220 dpi (a low-resolution render had suggested the opposite);
      unchanged by the mesh (case or structured), the law (Hencky or hypoelastic) or θ = 0.5. Suction one element below
      the drained top near the axis from ~0.2 s, growing to −14.2 kPa (h = 25 cm) and −15.1 kPa (h = 12.5 cm) at 0.5 s:
      not the drained layer being thinner than an element (halving h barely changes it); unexplained, possibly the
      top spreading as the block slumps (their colour scale starts at 0, so their figures cannot show it). At
      h = 6.25 cm the case's run stops at 0.19 s (an element inverts; Δt = 2.5 ms).
      Their Fig 15 swaps P1 and P2 (P1 is the base).
    - **Not reproduced: the cyclic box** (`cyclic.jl`): matches their Fig 14 to t ≈ 0.3 s, then the DR stalls (45 min
      without a step, twice). The load is `40 sin(5π(t − 0.1))` kPa from 0.1 s, what Fig 14's phases imply (printed
      `40 sin 5πt`, which gives an undrained −25 kPa jump); `consolidate!` ramps gravity while `load(t)` scales the
      forces. Its first step sat at a round-off floor (`‖ru‖/nu ≈ 1.75e-9` for 140k iterations), hence the several-field `dyrel!`'s
      floor acceptance (`nfloor`, `floor`, a stated choice).
  - **Extreme compression, Juel et al. (2026, CMAME 461:119140, `reference/library/articles/mpm/semi_implicit/juel-etal-2026-stabilized-fractional-step-mpm.pdf`)
    §5.3: fails.** Only §5.3 applies (§5.4–5.5 need free water, §5.6 contact and phase separation in 3D). Adapted to
    Hencky (the mixed u–p writes the fluid's volume change through the law's constant `K`, exact only for Hencky):
    `p0 = −E ln J∞/J∞ = 611.5 kPa` for their `J∞ = √5 − 2` (76% compression), `k = k0 J³/(1 − ln J)` so that Morris's
    solution still holds (`dump/gaume/morris.jl`). Load at once: no step in 8 min (the drained top element must
    compress 76% in one step); `Kw = ∞` likewise; load ramped over 1e-4 s with ΔT 1e-6: 10 steps (top element
    `J = 0.65`, ~20 s each), then NaN in the displacement at step 11. **Open:** why the two-field relaxation diverges under a large
    compression within a step (a stale stiffness estimate as Hencky stiffens, or the pressure coupling); possibly the
    same weakness as the cyclic box's stall and Terzaghi's NaN at `γ = 5M`. Found since (on a split-coupling branch,
    implicit displacement and a projection for the pressure, which the user discarded once it proved conditionally
    stable in Δt): `solve!`'s `λmax` cap was wrong under compression (fixed, Robustness above), and the 2D column
    buckles at `J ≈ 0.5` (a dry Hencky ν = 0 skeleton stalls at `J ≈ 0.548`, near Biot's surface instability): Morris's
    solution is 1D, so hold every node horizontally. Not yet rerun with the monolithic solver.
  - **Unsaturated (branch `feat-hydro-unsat`, `src/solver/retention.jl`; the user asked for rainfall-driven progressive
    failure, restricted to 2D).** Pseudo-triphasic (air at zero pressure), Liu et al. (2024, `reference/library/articles/pfem/hydromechanical/
    liu-etal-2024-modeling-large-deformation-failure.pdf`, Eqs 11, 20, 24–27, 60) and Yamaguchi et al. (2023, Landslides 20:1617, Eq 4):
    `Darcy(…; retention)` (`Saturated()` by default, `LinearRetention`, `VanGenuchten` with Mualem's conductivity in the
    effective saturation, `Liakopoulos`); Bishop's stress `σ' − Sw pw I` (`bishop`, in `residual!` and `pore_law`), the
    fluid's storage `n(Sw − Swn) + n Sw Δpw/Kw` written as a difference (mass-conservative, Celia et al. 1990), the
    skeleton's volume change weighted by `Sw`, the conductivity `k kr(Sw)`; the relaxation's diagonal adds the moisture
    capacity at the step's start; the mixture's density followed the water gained, one step late (`gain_water!`; the
    porosity change's water not counted, as saturated; since 2026-11-18 derived, `reference_density`, Sanavia's Eq 67,
    the volume's water counted too). Saturated runs bit-identical to before (a gravity column, 5
    steps). **Liakopoulos's drainage** (`dump/unsat/liakopoulos.jl`, `liakopoulos_nz20_s1.0.png`; Lewis & Schrefler's
    k = 4.5e-6 m/s and real water, not Liu's scaled values): against the same equations in 1D on 400 cells (small
    strain, same time steps) pw within 29 Pa of 9.2 kPa, top settlement within 1.1% (1.54 mm at 120 min); 194 steps
    in 4.4 min, ~2,760 DR iterations per step (2 × 20 T7). `Darcy.held`: the pressure a drained vertex is held at
    (0 by default; an inflow's head). **The pore pressure's relaxation, unsaturated:** a van Genuchten soil with
    `n = 12.9` (Hidano's sand) wetted at an inflow diverged within 3 DR iterations from the step-start bound (the
    conductivity grows ~1000× as the soil wets); rebuilt at the iterate (the `Rebuild` refresh, every iteration: every
    10 was too late), the pore pressure then ran away where the soil dried (to −1e9 Pa: the moisture capacity and
    conductivity vanish, so did the diagonal) and inverted elements through Bishop's stress; fixed by never letting the
    diagonal fall below its step-start value (`flow_operator(…; floor)`). Hidano's slope: ~4–6k DR iterations, ~20 s
    per 10 s step (h = 0.02 m, 593 T7). **Stopped (2026-11-11), status and options in `docs/unsaturated/README.md`:**
    Hidano's slope runs to 340 s, then one crest-surface element (c = 0) reaches the cone's apex as the wetted zone
    below swells, a vertex loses all stiffness and the relaxation drifts unconverged; options: a small cohesion as a
    regularisation (recommended first), remeshing inside `consolidate!` with loose particles dropped, a tension
    cut-off. Hidano et al. (2024, IJNAMG, `reference/library/articles/mpm/semi_implicit/
    hidano-etal-2024-semi-implicit-material-point.pdf`, §5.3), a 56° sand slope (c = 0, φ = 35°) standing on suction until inflow from its back wets
    the toe (failure from ~2,400 s); Liu et al.'s §4.6 rainfall slope was set aside: their table (φ' = 0, c ≤ 17 kPa,
    a 27 m drop at 32.5°, c/γH ≈ 0.03) cannot stand before the rain.
- **Thermal and thermo-mechanics, dry, with freeze–thaw** (branch `feat-thermal` off `dev`, 2026-11-10/11; plan
  `~/.claude/plans/drifting-growing-simon.md`). After Yu, Zhao, Zhao & Liang (2024, NAG, THM-MPM for freezing and
  thawing, `../../reference/library/articles/mpm/hydromechanical/yu-etal-2024-thermo-hydro-mechanical-coupled.pdf`) and Yu et al. (2025, JMPS,
  hydrate THMC-MPM, `../../reference/library/articles/mpm/hydromechanical/yu-etal-2026-fully-coupled-thmc-mpm.pdf`: the shear-heating term). **The user's scope: thermal and thermo-mechanical
  only, no fluid coupling** (no Darcy convection, no thermal pressurisation, no pore pressure, no frost heave); freeze–thaw
  as thermal physics (the ice saturation from the temperature, latent heat, ice-weighted capacity and conductivity, ice
  cementation); the hydrate model out of scope. **Monolithic in DR** (the user's choice; both papers stagger, T first).
  Code: `src/solver/thermal.jl`; hooks in `residual!` (`heat`), `relax!` (`heat`), `run!` (`thermal`, `inertia`),
  `dyrel!(fields)` (`stop`, the `Rebound` refresh), `remesh!` (`B.T` follows the particles), `Frame.T`, quantity `T`, the case
  layer. Checks and reproductions in `test/validation/thermal/no_flow/` (one script each, figures in its `out/`).
  - **Equations.** Energy (NAG Eq 17 without convection; JMPS Eq 27 for `χ σ:ε̇ᵖ`), backward Euler in enthalpy form,
    `ΔH = C_m(Tₙ)(T − Tₙ) + ρ_c L_f n (S_l(T) − S_l(Tₙ))` (exact latent heat over a step, stated), `C_m`, `κ_m`
    algebraic averages (NAG §2.4), `n = 1 − (1 − n₀)/J`; freezing curves: exponential (Eq B15, read piecewise: 1 above
    `T_f`) and van Genuchten (Eq 25 with `p_l = 0`); convection `h(T_a − T)` (Eq 24); thermal strain (Eq 29, `β_s`
    linear) as `F = Fᵉ exp(βΔT) I` (Hencky: the log strain's volume loses `3βΔT`; hypoelastic: `p += 3KβΔT`; a wrapper
    `thermal_step`, the copied `steps.jl` untouched); ice cementation (Eqs 34, 36, 37: `s_c` is Eq 25's `X`, so van
    Genuchten only) on DP/DPC/VM's `c` and `φ` (NAG's Menetrey–Willam MC not ported, stated); plastic work
    `τ : C⁻¹(τ_trial − τ)` per point (exact for the Hencky return maps). **Temperatures in K** (branch `feat-kelvin`,
    the user: "consistency is important"; in °C until then): the stored state, the case files (`T0`, `T`, `Ta`, `Tf`),
    the catalog, the outputs and plots; the freezing curves read absolute temperatures (`Tf` = 273.15 K, van Genuchten's
    `ln(T/273.15)`); everything else only differences. The paper's digitized curves stay in °C (`_C` columns), converted
    when read. A body's `T` is 0 until a thermal case sets it (a reference for differences, read only by thermal runs).
  - **Discretisation.** Temperature P1 on the vertices (`p1_weights`, as the pore pressure). **Lumped** capacity,
    latent heat and convection (each vertex's `ΔH` at its own temperature, weighted by `∫N̂ᵢ dΩ` with the points'
    porosity and grains), a stated choice: the consistent form cooled a surface's neighbours from 263.15 to 255.35 K when
    the surface jumped to 283.15 K with `Δt` short against `h²C/κ` (the thaw slump), and the latent heat then stalled DR.
    The DR diagonal takes the freezing curve's **peak slope** (`peak_slope`) for the latent capacity at every vertex
    (stated): the slope at the iterate, or the steepest between the step's start and the iterate refreshed every 10
    iterations, both let DR overshoot and diverge (a frozen block, 177 … 304 K); with the peak, 120–160 iterations per
    step. `heat!`'s field (`operator_field`, relaxed by `dyrel!`) refreshes its diagonal every `ncheck` (10). **Its scale is
    `heat_scale`**: the step's start residual, at least the heat of 1 K over the free vertices (stated; with the start
    residual alone, one daily step of the footing stalled at 2e-9 against 1e-9 and ran to the 1e6 cap: 1,858 → 408 s,
    results within 8e-5 K). The thermo-mechanical `solve!` uses the same scale.
  - **Monolithic step (`solve!(Δu, B, S, T::Temperature)`).** Its λmax follows `solve!`'s rule (`λmax_estimate`: the measure where it
    exceeds the bound at rest; until 2026-11-13 it kept the bound). `dyrel!` on `(Δu, T)`: the momentum with the thermal strain, cemented
    strength and plastic work; the energy balance with `χ wᵖ`. Start: a heat-only predictor to the step's scale.
    Scales (stated): mechanics `max(‖fᵉˣᵗ‖, ‖∫3KβΔT∇N‖ unassembled, inertia at Δu = 0 in a dynamic step)`, else the
    held values' force; temperature `max(‖r(start)‖, ‖Σ C N̂ dΩ‖·1 K)`. **Two traps found:** the residual at Δu = 0
    in a static step is the last step's round-off, not a scale (it made a plastic step need 1e9 relative reduction); a
    self-equilibrated thermal load (all sides on rollers) has a round-off assembled residual, hence the unassembled
    thermal force. The predictor needs the step's scale, not its own start (a later Powell–Hestenes iteration starts
    converged and otherwise ground to the cap).
  - **Exact checks** (`heat_check.jl`, `tm_check.jl`, tests): conduction series, first order in Δt (0.0135 → 0.0018
    K for Δτ 0.01 → 0.00125); a convective face's steady state to 8e-8 K; energy with latent heat to 3e-10 (3.3e-8 since `heat_scale`'s floor, rerun in `test/validation/`); free
    heating `exp((1+ν)βΔT)` to 7e-9 and `τyy = −EβΔT`; all rollers `p = 3KβΔT` to 4e-16; a column heated at its top
    within 1.1% of the exact top displacement (T6 and mixed T7, the temperature's Δt error; mixed 5× the iterations);
    adiabatic shear heating `CΔT = |τzz|Δln λ/Jₙ` to 3e-10 once the flow is steady, plastic steps taking exactly the
    isothermal iteration counts. Three thermal testsets in `test/runtests.jl`; the suite 231/231.
  - **NAG reproductions** (digitized curves `nag_fig*_digitized.csv`, their panels cropped `nag_fig*.png`):
    - **TH2 frozen inclusion, Case 1** (§5.1.1, `th2.jl`, `th2_plot.jl`, `th2_compare.png`): the axis profiles as
      Fig 4a; the inclusion thaws (`T_min > 273.15 K`) at 1.270e5 s (h = 0.04 m) and 1.246e5 s (0.02 m), theirs 1.27e5 s, the
      other codes 1.18–1.44e5 s; the initial water 1.0713/1.0716 m³ against the exact 1.0717. **The inclusion's edge
      vertices start at the temperature of the two zones' mean heat content** (`mean_enthalpy_temperature`, stated;
      `case_temperature` does the same between zones): at 268.15 K the elements around it froze too (25% more ice at
      h = 0.04 m, the thaw 30% late), at 273.15 K it held no ice (the thaw 14–25% early).
    - **TH3 talik, Case 1** (§5.1.2, `th3.jl`, `th3_plot.jl`, `th3_compare.png`, h = 0.02 m, Δt = 100 s): the
      vertical-axis profiles as Fig 8a (the talik closes, the centre near 272.65 K at 2.34e5 s) and the contours and
      273.15 K line as Fig 9a at its six times.
    - **Footing, thermal only** (§5.3.2, `footing_heat.jl`, `nag_heat_plot.jl`, `nag_heat_compare.png`, Δt = 1 day,
      60 months): at h = 0.2 / 0.1 m `T_A` 279.43 / 279.43 K (theirs 279.46 at h = 0.05 m), `T_B` 273.28 / 273.26 (273.26), thaw depth
      4.43 m (~4.45); the 273.15 K lines of Fig 24d on their axis marks. h = 0.2 m: 408 s, ≤ 120 iterations per step.
      (Runs at h = 0.05 m and Δt = 0.25 day were dropped: too long, 8 h and more, for a check the two meshes already
      give.)
    - **Rock freezing temperatures** (§5.2.2, `rock.jl`, quarter of the 45 × 30 cm sample, h = 2 mm, Robin h = 100,
      T_a = 253.15 K): at 5e4 s `T_A` 263.50 K (their MPM 263.42), `T_B` 270.82 (270.56); both curves on theirs through the
      run, the experiment a little colder at B, as theirs (Fig 17a–b).
    - **Thaw slump** (§5.3.1, `slump.jl`, `slump_plot.jl`, `slump_compare_h0.1.png`, h = 0.1 m, 400 steps, 515 s):
      the thaw front as Fig 20 (≈2.05 m deep on the left against 1.97, ≈0.3 m on the right against 0.25); plastic
      strain gathers along the thaw front but stays small (max 0.0044, |u| 3.3 mm): **no failure without the pore
      pressure**, as expected (φ′ = 20° above the ~16° slope); their failure needs the thaw consolidation.
      **Open, element-scale oscillations at the thaw front** (seen by the user): the 273.15 K line zigzags at one element
      (h = 0.1 m; theirs smooth) and the plastic strain has spots and streaks along it, an element apart. Not checked;
      hypotheses: (1) with the lumped capacity and a steep curve each vertex holds near 273.15 K until its own latent heat
      is spent, so the front advances vertex by vertex (a known trait of lumped enthalpy schemes); (2) the cementation
      jumps the strength 2 → ~200 kPa within the one element the front crosses, so each zigzag is a strong/weak step for
      the mechanics. Cheap checks: a 1D column thawed from its top (front depth against time: steps of one element,
      shrinking with h?), vertex temperatures along a vertical line through the slump (plateaus at 273.15 K, one vertex
      after another?). Remedies if confirmed: a finer mesh at the front, or the latent heat distributed over the
      element (the curve sampled at the quadrature points; needs a source, and lumping was chosen against the
      undershoot). To redo with the slump once `feat-hydro` and `feat-thermal` are merged (its failure needs the pore
      pressure), as is TH2's heat map (`th2_maps.jl`: Case 1 only, the paper maps Cases 2–3, with flow).
  - **Not reproducible without the fluid** (the user's scope then): the thaw consolidation (§5.2.1), the rock's
    frost-heave strains (Fig 17c–d), the footing's resistance curves (Figs 25–28; prescribed velocities too). The
    3 %/9 % flow cases are since reproduced by the thermo-hydraulic coupling (below).
  - **Open:** the ice cementation for the exponential curve (Eq 37 needs Eq 25's λ); `Frame` holds `T`, not `S_c`
    (needs the case's curve); the thermal strain's coupling to a pore pressure (thermal pressurisation, THM).
- **Thermo-hydraulic coupling, TH** (branch `feat-validation-cases` off `feat-workflow-stages`, 2026-11-11; asked for:
  the validation cases as case files, "and especially the one that was not possible", Yu et al.'s Fig 5, the TH2
  inclusion with groundwater flow). `src/solver/thermohydro.jl`: water through freezing soil carrying heat, on a rigid
  skeleton (Yu et al. 2024, the TH part of Eqs 7 and 17).
  - **Equations.** Mass, Eq 7 without the thermal expansion terms (`β_m Ṫ`, ~1e-4 of the latent term, stated):
    `n S_l (p − pₙ)/K_w + ζ n (S_l(T) − S_l(Tₙ)) + Δt ∇·q = 0`, `ζ = 1 − ρ_c/ρ_l` (the ice term lumped, as the latent
    heat), `q = −(k k_r/(ρw g₀))(∇p − ρw g)`, the ice's impedance Eq B16, `k_r = max(10^(−nΩ(1 − S_l)), 1e-6)`
    (`ice_conductivity`, `hydraulic.impedance`, Ω = 50). Energy: `heat_residual!` with the convected heat as its
    source, `s = −Δt ρ_l c_l q·∇T`, plain Galerkin as theirs (the cell Péclet number `ρ_l c_l |q| h/(2κ_m)` must stay
    below about 1: 0.45 at 9 %, h = 0.02 m; at h = 0.1 m, 2.3, TH2 overshot to 278.40 K, at 0.04 m to 278.17).
  - **Solve (`thermo_flow!`), per backward-Euler step:** the water with the temperature fixed (`dyrel!`, its operator
    then fixed), then the energy with the pressure fixed (`dyrel!` on `operator_field`), repeated until both balance (block
    Gauss–Seidel; converged, the monolithic solution). Relaxing both together (`dyrel!` on both, as the thermo-mechanical `solve!`) diverged
    in the first TH2 step, twice: first a held inlet's unbalanced first pressures (a flux ~1e4× the true one) convected
    heat wildly (a water predictor fixed that), then the ice: frozen soil's conductivity is 1e-6 of the thawed one, so
    the water's Jacobi diagonal is tiny there, while the ice's volume change moves its balance by orders of magnitude
    more per kelvin (rebuilding the diagonal every iteration did not help). Yu et al. stagger too.
  - **Case layer:** physics `TH`, quasi-static (`stage_thermo_flow`), so the window offers Thermal + Hydraulic; group
    kind `pressure` (`p` [Pa], a held pore pressure, an inlet's head; `drained` is its zero), drawn on the Boundaries
    page; `hydraulic.impedance`. Diagnostics `liquid_volume`, `side_outflow` (the held vertices' residual: the
    conservative outflow).
  - **Exact checks** (`test/validation/thermal/flow/th_check.jl`, `th_check.png`; tests): no flow, `thermo_flow!` = `heat!` bit for bit; a
    held inlet's uniform flow, pw linear to 4e-6 Pa, a heated inlet's front against Ogata & Banks, first order in Δt
    (0.057 → 0.0086 K for 50 → 400 steps); the steady advected profile (Pe ≈ 4.1) to 1e-3 K.
  - **Permeability: the paper's "k₀ = 1.3e-10 m/s" is an intrinsic permeability in m²** (their Appendix B's word;
    Interfrost's, with μ = 1.793e-3 Pa s): K = kρg/μ = 7.11e-4 m/s (the user's choice; Grenier et al. 2018, Adv. Water
    Resour. 114, to be added to `reference/library/`). As m/s the flow would be ~4e-12 m/s, no plume. Confirmed by TH3's outflow
    matching theirs to 1–3 % (below). Their plotted k_eq is Q/(L∇h) (the outflow over the side and the gradient), not
    the printed `∫ n_l v_l·n dS/∫ n_l dS` (4.6× larger).
  - **TH2, ∇h = 3 % and 9 %** (`test/case/th2/`, `test/validation/thermal/flow/th2_flow.jl`, `th_plot.jl`; their MPM times read off Fig 10,
    `nag_fig10_readings.csv`): T3, Δt = 200 s, h = 0.04 m: T_min crosses 274.15 K at 4.10e4 s (9 %; theirs 3.88e4, the
    other codes ~3.9–4.6e4) and 6.87e4 s (3 %; 6.47e4, up to ~7.5e4); liquid 1.100 m³ at 2.65e4 (2.58e4) and 4.23e4
    (4.18e4), 1.109 m³ at 3.85e4 (3.65e4) and 6.39e4 (6.12e4); 1966 vertices, 8–14 min. At h = 0.02 m (9 %, 7693 vertices, 666 DR iterations per step, 78 min shared):
    4.19e4 s, 2.68e4, 3.92e4 (within 2 % of h = 0.04: converged; ~8 % later than their MPM, inside the codes' spread);
    3 % (944 iterations per step, 64 min): 6.79e4, 4.18e4, 6.32e4 (within 1.2 % of h = 0.04; theirs 6.47e4, 4.18e4,
    6.12e4).
    The other 12 codes' crossings of the same levels (`nag_fig10_codes.csv`, digitized from their Fig 10: their dashes on
    each level's row, each assigned to the gradient of the nearest MPM crossing; unnamed, shades too close and the palest
    near white, 2–6 of 12 found per level): T_min 274.15 K at 3.80–4.61e4 s (9 %), 6.38–7.45e4 (3 %), 1.20–1.46e5 (0 %);
    liquid 1.100 m³ at 2.50–2.98e4, 4.03–4.68e4, 5.79–7.24e4; PFEMlasm inside every range (`th2_flow_compare.png`).
    The fields in Fig 5's layout (`th2_flow_maps.png`): the plume's shapes and timing as theirs (Case 3 elongated
    downstream from t = 120, the inclusion gone by 420; Case 2 wider, the plume drifting right through 1000), drawn
    with their colour bar's 20 bands sampled off the figure (`nag_fig5_colorbar.csv`): a palette guessed by eye first
    made the same fields look different (orange where theirs is yellow).
  - **TH3, ∇h = 3 % and 9 %** (`test/case/th3/`, `test/validation/thermal/flow/th3_flow.jl`; their Fig 11 digitized, `ref/nag_fig11*_digitized.csv`):
    h = 0.04 m, Δt = 100 s. 9 % (opening): T at A 274.40/276.26/277.25/277.77/277.89 K at 1e4/5e4/1e5/2e5/3e5 s against
    274.60/276.16/277.21/277.81/277.90; k_eq 1.79e-4 → 4.52e-4 m/s against 1.80e-4 → 4.54e-4. 3 % (closing): T at A 272.38 K at
    3e5 s (272.33), k_eq to zero by 5e4 s, a little earlier than theirs (2.2e-5 against 4.2e-5 at 3e4 s). 724 vertices,
    34–44 min (two threads, shared). h = 0.02 not run (~4 h each).
- **Validation cases as case files** (`test/case/`, 19 files, `feat-validation-cases`; each with a header naming its
  source, figure and values; written by `test/case/make_th.jl` and `test/case/make_cases.jl`; every one passes
  `check_case`, tested): cantilever, column (×2), duretz, slump, terzaghi, `th2/` and `th3/`
  (Cases 1–3 each: T, then TH), `footing/` (thermal), `rock/`, `thaw_slump/` (TM, two stages), `darcy/` (hydrostatic,
  H: 4.5e-7 relative), `oedometer/` (0.99850 qH/M, Hencky's ε(1 − 1.5ε)), `tang/` (strip: 6.60 mm against 6.737;
  self-weight: P1 23.2 kPa at 0.1 s against 21, 16.7 at 0.5 s against 17.2, P2 5.6 against 7.0;
  `test/validation/hydro/tang_cases.jl`). The self-weight file uses Δt = 2.5 ms: at 5 ms the case mesher's unstructured mesh failed
  after 0.2 s, where the script's structured one ran.
  - **Run from the file itself, or not yet** (checked 2026-11-11; every file loads and passes `check_case`, tested):
    run from the file: cantilever, column (×2), duretz (`test/validation/mechanics/cantilever.jl`, `test/validation/mechanics/duretz_case.jl`, the
    tests), terzaghi (the tests, also after the penalty fix), darcy, oedometer (`test/validation/hydro/exact.jl`), tang strip and
    self-weight (`test/validation/hydro/tang_cases.jl`), th2 and th3 Cases 2–3 (`test/validation/thermal/flow/th2_flow.jl`, `th3_flow.jl`),
    and since `feat-test-validation` th2 Case 1 (1.268e5 s, 1.270e5 recorded from the hand-built setup), th3 Case 1
    (`th3.jl`, runs) and the footing (as recorded); rock and thaw_slump's scripts read their files too, not rerun.
    `terzaghi_plastic` (a von Mises skeleton, c₀ = 3 kPa) was dropped (2026-11-11, the user's decision): it was never
    run from its file.
  - **Fixed on the way:** the consolidation stage passed `consolidate!` the mixed formulation's penalty `solver.gamma ·
    G` (from the old `run_consolidation`), 10⁵ times below `consolidate!`'s own `hydro_penalty` on Tang's soft block:
    108 kPa at its base at 0.1 s (21 theirs), then NaN. The stage now leaves γ to `consolidate!`; Terzaghi's case moves
    from 10 G to 2 M (the suite's Terzaghi checks hold).
  - **Not yet expressible (follow-up, the user's scope choice):** an initial pore pressure (Tang's column, the Darcy
    diffusion check), a time-varying load (Liu's dynamic column, Tang's cyclic box), k(J) (Tang's large-strain column,
    Morris), several consolidation stages or a growing Δt (Terzaghi's figure, Morris, Liakopoulos), a retention model,
    held/seepage pore pressures with a time-varying head (Liakopoulos, Hidano), an interior held temperature or a
    displacement rate (`tm_check` (1), (2), (4)), a structured mesh.

## Plots of a run (`get_quantities`, `record_frames`)

- `get_quantities()` (`src/post/field.jl`), as ElastoPlasm's `quantities()`: per key (`p`, `σxx`, `σzz`, `σxz`, `ϵp`,
  `J`, `u`, `ux`, `uz`) its extractor at the quadrature points, readable name, unit and display scale, colour map and
  whether its range is centred on zero; `quadrature_field`, the plots and `video_window`'s quantities read it.
- `load!` calls `after(D, (; step, g, load))` on the initial state and after each accepted step, and with
  `verbose` prints a line per step. The Makie extension's `plot_steps`, such an `after` drawing each step, was removed (a stub with
  no method; the 2026-11-16 audit's Phase 2): `record_frames` (below) is the `after` that records a run.
- **Recorded runs and videos** (asked for: a video rather than images shown during the run, then "save data that are
  needed, and then create the video"; the user chose JLD2 over HDF5): `record_frames(file; every, until)`
  (`src/post/record.jl`) is an `after` writing one `Frame` (mesh as it is, `u`, `τ`, `J`, `ϵp`, step, `t` or `g`) per
  load step and per `every` seconds of a dynamic run (the first step at or past each mark, and the last; frames are
  about evenly spaced, not exactly: a stated choice, `run!` does not stop at the marks); `load_frames(file)`; the plots
  take a `Frame` as a body. The Makie extension's `animate_frames(file; what, out, framerate, size, limits)` writes the
  video (`.mp4`/`.gif` by `out`'s extension), one colour range per quantity over all frames and fixed axes (by default
  every frame's extent + 3%); `plot_frame(file, k)`. `run_case` with `plot.status` on records into
  `<folder>/frames.jld2` (the case's folder, else `./run`), every `plot.every` [s] (0.1), and makes **no video**: a
  frame is the whole state, so every quantity is drawn afterwards, and what to show is chosen then (`video_window`).
  The case's `plot.what` and `plot.format` (the automatic video's quantities and format, the Options page) were
  removed, as `plot.logscale` before them (the user: "if everything is exported, it does not make sense to ask user
  during draw_case"); a case file still setting them loads (unknown options are ignored). JLD2 is now a dependency. Checked on a 0.5 s
  dynamic plastic slump (h = 2 m, `dump/video/try.jl`): 10 frames, the video's frames drawn with the run's final colour
  ranges.
- **The video window** (asked for: "a gui similarly to draw_case to edit and create the video", "edit dynamically the
  spatial extent"; the user chose a Makie window over QML, so that the window and the video are drawn by the same
  code): `video_window(file; what, framerate, show)` (Makie extension, interactive with GLMakie): the frame (slider,
  ◀ ▶, Play), a toggle per quantity, each quantity's colour range (typed, or "all frames"), the extent (a box drag,
  scroll and right drag on the plot, the panels linked; or typed; Fit all frames), Save video (`animate_frames` with
  these, `video.<mp4|gif>` beside the frames). Panels show exactly the extent (`DataAspect`; one per row when it is
  wider than 1.5× its height), each bar drawn beside its panel at its height (a `Colorbar` with a `bbox` from the
  axis's viewport: in a grid cell it sat apart, since a fixed-aspect axis is centred in its cell and ignores
  `halign`). The extent follows the user through the axes' `targetlimits` (not `finallimits`, which an
  `autolimitaspect` widens: feeding those back made the extent drift), ignored while the window itself draws or links
  the axes (`drawing`: linking copies one axis's default 0…10 limits). Checked by driving it from code
  (`dump/video/window_check.jl`, CairoMakie, pictures) and in GLMakie (`window_gl.jl`: Play cycles ~10 frames/s). Not
  in the test suite (Makie is not a test dependency). **Save video runs in a task of its own** (`@async`, errors in the
  status line): clicked, its callback runs in GLMakie's render loop, which an error ends, closing the window (the
  user's report: the window exited, no video; from a script the click worked). **Size:** controls with small row
  gaps (776 → 488 px), a default 1600 × 800 figure (900 did not fit a laptop: macOS opened it at 847), and the window
  not made smaller than the controls (`min_window!`, GLFW's size limits; a forced `SetWindowSize` ignores them, a drag
  should not: not checked by hand). Checked at 1400 × 560: every control shown.
- **Log colour scales** (asked for: "one could prefer logscale colorbar for plastic strain"): `logscale` (quantities)
  in `plot_field!` (`log=true`), `plot_fields`, `animate_frames`, `video_window` (a log toggle beside the colour range,
  for the quantity picked; `0 < min < max` required). **Post-processing only** (the user's decision: "I asked for post
  processing to enable user to select the colorbar scale"): a case option `plot.logscale` (Options page, saved with the
  case, run_case's video) was added at first and removed; run_case's video is linear, a log scale is picked in
  `video_window` and passed to `animate_frames`. A case file still setting it loads (an unknown option is ignored). Default
  range the three decades below the largest value (`log_range`); values below it (ϵp = 0 where nothing yielded) get the
  lowest colour (clamped, Makie's `colorscale=log10`). Checked in GLMakie: ϵp 1.4e-4…0.14, toggled back to linear.
- **Revise and the Makie extension** (the user's session, after the extension changed): `video_window` failed on
  opening with `MethodError: no method matching (::PFEMlasmMakieExt.var"#…")(::HyperRectangle{2, Int64})`, thrown from a
  layout callback while GLMakie sized the window. Revise (in the user's `startup.jl`) had patched the extension
  mid-session; a fresh session with the same code and frames opens the window. After the extension changes, restart
  Julia rather than rely on Revise.
- **Per-element fields and element edges** (asked for after the slump comparison's dot plot showed pressure drops in
  the shear bands that the package's plots did not): `raw` (quantities drawn per element: `recover(…; smooth=false)`,
  each element's own P2 fit, not averaged at the nodes) and `edges` (the elements' outlines) in `plot_fields`,
  `animate_frames`, `video_window` (a "per element" toggle for the quantity picked, an "element edges" toggle for all
  panels; Save video passes both). Found on the slump's last frame (`dump/popov/p_zoom_compare.png`): **the white
  outlines were what hid the bands** (an element ~8 px at the full extent); without them the bands show even smoothed,
  and per element sharper but with each element's overshoots (spikes where a P2 fit of 7 points overshoots). The dot
  plot (`compare.jl`) drew each quadrature point's own value, no fit and no outlines. Defaults unchanged (smoothed,
  edges on). **Element mean** (`mean`, `recover(…; mean=true)`: each element one colour, its quadrature values' mean
  weighted by `dΩ`), the usual display of a localised field (a finite-difference cell's value; asked for after
  "per element" showed overshoots): no spike, the bands as strips (`dump/popov/p_zoom_modes.png`). The window's
  "per element" toggle became a **drawing** menu (smoothed / per element / element mean) for the quantity picked.
- **`run!` logs by default** (asked for: "no logs are shown" in the dynamic stage, unlike `load!`): `verbose=true`,
  one line per step (time reached of `t_end`, Δt, iterations, wall time, vmax), per refused step and per remesh;
  `run_case` says when the dynamics start.
- **Performance audit against MILAMIN** (milamin.org; Dabrowski, Krotkiewski & Schmid 2008, G3, a million unknowns a
  minute: blocked vectorised assembly, CHOLMOD Cholesky with reordering, Powell–Hestenes; the same 7-node
  Crouzeix–Raviart element and Triangle). Measured (`dump/perf/milamin_audit.jl`, `milamin_iters.jl`; i5-1038NG7,
  4 cores + HT, ±30% run to run): one residual (one DR iteration) on the slump costs ~1 µs per element at 4 threads
  (3146 elements: 3.4 ms elastic, 3.7 ms plastic; 12,734: 9.6/12.1 ms), ~3× the single thread, nothing more from 8
  (hyperthreads); the Hencky elastic step is 45–65% of it (160–230 ns per point); the serial scatter 2–5%;
  `power_λmax` (30 residuals every `nλ = 500` iterations) ~6%, 22 MB allocated per call at 12,734 elements. The
  element loop is not the gap: the iteration count is, ∝ 1/h (first elastic load step 2014 iterations at h = 1,
  4071 at h = 0.5: 9.9 s), against one sparse Cholesky per (Newton) iteration in MILAMIN (a proxy factorisation of
  the same size: 0.5–0.8 s). Newton/direct is out of scope by the user's decision (GPU scaling), so the levers inside
  DR are a better preconditioner than Jacobi (needs a reference), the Hencky step, and `power_λmax`'s allocations.
  PFEMlasm's mixed outer loop (`relax!`: the pressure updated from the penalty's) is MILAMIN's Powell–Hestenes.
- **A static load it cannot reach** (the user's report: the static plastic slump crept on for minutes near
  g ≈ 3.4): `load!` halves the increment on a refused step and doubles it after an accepted one, up to `G/lstps` (it
  jumped back to the next target, retrying a step too large each time); below `G/lstps/2^split` an error: no static
  equilibrium beyond the gravity reached, use a dynamic analysis. Plus a warning once the secant stiffness
  (Δg/Δmax|u|) falls below `soften = 0.3` of the first step's (after Bergan's current stiffness parameter, a stated
  choice). Measured (`dump/limit/curve.jl`, `limit.png`, 80 steps, 12 min): no sharp limit; the stiffness ~1 until
  g ≈ 2, then down to 0.22 at 3.56, the iterations per step ~2,000 → 3,000 → 13,000–60,000 past 3.3; the warning at
  3.43.
- **Meshing on another thread, with a progress bar** (asked for: the window lagged on dense meshes): `start_mesh!`
  (the pages' Generate mesh) runs the host's `mesh` in `Threads.@spawn` (at once with one thread), `poll_mesh!` every
  150 ms from the page (a QML `Timer`), `job_json` the stage; hosts report stages with `PFEMDraw.progress!(text, k, n)`
  (PFEMlasm: the two triangulation passes, the nodes). Slump h = 0.15 (35k elements): 4.7 s triangulating, 0.4 s
  nodes and checks, then 1.2 s building the canvas's 2.5 MB on the window's thread (not covered by the bar).
- **Degrees of freedom** (asked for): the mesh info gives the displacement dofs (free ones: the sides and groups,
  equal to the body's), and with mixed the pressure's 3 per element; `check_case` estimates them before meshing
  (V ≈ N/2, edges ≈ 3N/2: within ~3%).
- **Hencky step, measured** (`dump/perf/hencky.jl`, one thread): 265 ns per point, of which 78 ns rebuild
  `bₙ = exp(2ϵₙ)` from the step's start strain, the same at every DR iteration of a step (cacheable per point, exact);
  the rest is the push-forward's eigen (atan, cos, sin) and two logs (a closed-form 2×2 log via the invariants would
  drop the trigonometry). Not done.
- **Hydro-mechanics, the original scoping (superseded by the hydro section above)**: refs `PFEM/hydromechanical/` (Leon Bal et al. 2022: PFEM, solid velocity
  and water pressure, linear triangles with Fluid Pressure Laplacian stabilisation, monolithic Newton). Here: a
  continuous pore pressure on the vertices (the particles, so a remesh needs no transfer), P2–P1 with T6/T7 (inf-sup
  stable undrained, no stabilisation), effective stress into the return maps, the fluid mass balance in the residual,
  DR on both fields (the risk: the two blocks' scaling); validation Terzaghi, Mandel. As ElastoPlasm's plan: a
  standalone flow solve first, then the coupling.
- **The greeting** (asked for: ElastoPlasm's `welcome_log`, "the whole procedure for the slump problem"):
  `welcome_log()` (`src/welcome.jl`, printed by `__init__`): `draw_case(slump_case())`, `run_case(case)`,
  `using GLMakie`, `video_window(<folder>/frames.jld2)`. **With GLMakie loaded, `draw_case` opens its window in
  another Julia process** (`separate`, `draw_apart`): in one process GLMakie and Qt share macOS's event loop, and the
  window hung (screenshots on cocoa) or Qt's script engine overflowed ("Maximum call stack size exceeded", the user's
  session). The case goes as TOML, comes back as the file Create… wrote (so its folder); that process prints no
  greeting (`PFEMLASM_QUIET=1`). Checked on cocoa with GLMakie loaded first: the window drawn, no Qt warning, 26 s.
  Not checked: Create… through it (a click), so the read-back path is untested.
- A step that does not converge runs to `itmax` (1e6) before it is split; near the collapse a T7straight block at
  h = 0.5 m ran 18 min in one such solve with no output (the user's first run of a drawn case); `itmax=100_000` splits
  sooner.
- Fixed: `remesh!` crashed on a mesh of 6-point elements (T6, T7straight): `state_fields` still read `Geometry`'s
  parameters as `{T2,NQ}`, so it took the nodes (7) for the quadrature points (6). The remesh test now runs every
  element (T3 changes the mass by 8.5e-6 on a remesh, its ρ₀ and J constant per element; the others 1e-10).

## The remesh near collapse: the alpha shape, not the state mapping (fixed)

The user's first drawn case (a VM slope, T7straight, h = 0.5 m, 10 load steps to g = 10; `dump/test2/`, bodies per step
in `bodies/`) stopped at g = 8.75 (21 steps accepted): every attempt at the next step inverted an element after the same
1,090 iterations, whatever the increment (0.25 to 0.001 m/s²). On the saved step-21 state at the same g, the step is
accepted without a remesh, but after it (min angle 13.4° < 20°) the out-of-balance at Δu = 0 was 1.9‖fᵉˣᵗ‖ (0.09
before). Re-triangulating the same particles alone gave it, so not the mapping (which already is the "unique element
method" Zhang et al. 2017, §5, use after Hu & Randolph 1998: copy unchanged elements, locate each new point's old
element, fit its values). Two alpha-shape effects:
- it **dropped a flat triangle inside the body** at the base under the shear band (two base particles 0.94 m apart:
  circumradius 0.79 m > α h = 0.75 m), a notch: the stretched edge was split only if its triangle was kept. Now the old
  mesh's stretched edges are split *before* the alpha shape (`remesh!` step 3);
- with α = 1.5 it **bridged a concave kink** of the free surface (0.07 m² added, state extrapolated). The default is
  now α = 1.2, a stated choice: the value of Zhang et al.'s illustration (2013, §2.1.1, Fig 3: 0.9–1.3; above 1.3
  separate point groups merge), while for their own problems they used 1.4–1.6 (Oñate et al. 1.3–1.5); it was
  ESPFEM2D's 1.5, which bridged the user's slope's kink.

After both, the remesh leaves 0.6‖fᵉˣᵗ‖ and the step is accepted. The remaining 0.6 and the 0.09 before any remesh are
open: the straight T7's edge nodes are put back on straight edges after each step (`straighten!`), so the next step
starts from a geometry that is not the one equilibrium was found on — a candidate, unchecked.

## Cases and the drawing window (`src/case/case.jl`, `lib/PFEMDraw/`)

- A case is PFEMDraw's `Case` (a `Layout`: domain, grid, zones; and `Settings`: zone values, sides, options, run),
  re-exported. PFEMlasm gives it meaning: `get_catalog()` (zone `E`, `nu`, `rho_s`, `c0`, `phi`, …; sides `free`/`roller`/
  `fixed`; options `mesh.element`, `mesh.alpha`, `mesh.remesh`, `material.law`, `material.behaviour`,
  `material.model`, `solver.formulation`, `solver.gamma`, `plot.*`; run `G`; the periods, `sequence`, see "Physics and
  stages"), `case_option`, `case_mesh`
  (PFEMDraw's `partition` of the zones as constraints of a Delaunay triangulation, refined by DelaunayTriangulation.jl's
  `refine!` with a per-zone area bound and angles ≥ 25°, seeded; a stated choice), `case_discretum`, `run_case`,
  `check_case`, `block_case()` (§4.3).
- **Each zone's number of elements** (asked by the user: "the user should be able to define the number of element to
  discretize zones"; the layout's cell size was useless for PFEM): the zone property `mesh.elements` (default 200), set
  on the Mesh page. `zone_sizes`: `h = √(2A/N)`; `case_mesh` refines to area ≤ h²/2, counts, and meshes again with the
  bound scaled by count/asked (Ruppert's refinement stops below the bound: 1.5× the count in one pass), so within
  ~3–10% (block: 141/128, 544/512, 2110/2048). `refine!` adds to the points and the segment set it is given: each pass
  gets copies. Each particle carries its spacing (`D.particles.spacing`, the smallest `h` of its zones), which `remesh!` uses
  per particle (the mean of those concerned: smoothing, removal, splitting, the alpha shape's `α·h`), so zones keep
  their sizes; an added particle takes its edge's mean. `remesh!(D; h)` still takes one value for all.
- **Or one element size** (asked for: "either define number of element per region OR define global h"): the option
  `mesh.sizing` (`elements`, the default, as above; `h`, `mesh.h` [m] for every zone, `N = 2A/h²`), in `zone_sizes`
  only, so everything downstream is unchanged. On the Mesh page (a Size drop-down; with `h`, its field and each
  zone's resulting count, `editor_zone_areas`, the counts typed kept for switching back); the Options page leaves
  both out, as the element. The zones' areas are PFEMDraw's `zone_areas(partition, nz)`, shared by both. Slump at
  h = 0.5: 3,129 elements asked, 3,146 made. Chosen over editing one zone's count rescaling the others (surprising,
  and it would undo local refinement).
- **The Mesh page picks the formulation, then the element** (asked for: "add Formulation above Element, and Element
  type proposition is a function of the formulation chosen"): `solver.formulation` and `solver.gamma` (γ/G, shown when
  mixed) moved there from the Options page (`mesh_page_options()`, left out of Options). The elements offered are those
  the host's element description allows (`element_preview`'s `allowed`: with mixed, T7 and T7straight); picking mixed
  with T3/T6 moves the element to the first allowed, said in the status line (`set_formulation!`). An element with a
  pressure always draws its three pressure points, faded when the displacement formulation leaves them unused (they were
  hidden then, the user's report: "pressure is not shown on the scheme").
- `draw_case(case)`: PFEMDraw's window with the pages Layout, Physics, **Mesh**, **Boundaries**, Options, Create. The Mesh page (new in
  PFEMDraw, `src/pages/mesh/`): the element picked (`mesh.element`), drawn on its reference triangle (numbered corner,
  edge and bubble nodes, quadrature points, and with the mixed formulation the pressure's three points), the host's
  mesh on the canvas (edges, vertices = particles, edge and bubble nodes), its numbers. The host gives it through one
  hook, `mesh(case)` (`mesh_preview`); with a mesh the lattice points are hidden by default (they are not PFEM's
  particles). It also lists each zone's number of elements (`zone_counts`, `set_elements`); zone properties keyed
  `mesh.…` show there, not on Physics (`mesh_field`). The Layout page shows only Lx and Lz (no cell size, points per
  cell or 3D width; the grid stays as a drawing and snapping aid), and the canvas title only the domain. Physics lists each zone property once (EasyDraw's second list, the
  settings' own defaults, is gone; a file's defaults still apply). Options shows every section at once under its
  heading (no section drop-down), without `mesh.element`, picked on the Mesh page. "Start from a file…" shows on the
  first page only; "Load catalog…" is gone (the host's catalog is fixed; `load_catalog!` stays, tested). Zones are drawn inside the domain only (fills
  clipped; the part of an outline outside it faint and dashed, still draggable), as `case_mesh` meshes them.
- **Meshing on request**: the Mesh page meshes only on **Generate mesh** (`generate_mesh!`, "Meshing…" painted
  first through a 50 ms timer, since Julia holds the window while it meshes; no live progress bar for that reason); an
  edit afterwards marks the mesh out of date (`case_mesh(editor)`: `nothing`, `(; stale)`, `(; error)` or the mesh). The
  element diagram comes from a second, cheap host hook, `element(case)` (`element_preview`), and `check_case` no
  longer meshes (it lists the counts asked). Asked for after opening the page froze the window (below).
- **Meshing a case never hangs** (`case_mesh`): vertices within 1e-9·L of a side are put on it, and the refinement is
  capped at 10× the asked element count + 1000 vertices (an error, shown on the Create page, instead of DelaunayTriangulation's
  default cap of 10⁶). Found as a frozen window: a circle centred on the base and cut into the block had its point at
  sin(π)·r = 4e-16 m above the base; the sliver between base and zone edge was refined without end. PFEMDraw's circle
  polygons now use `sincospi` (exact zeros at the quarter points).
- **Precompiled window** (`src/precompile.jl`, PrecompileTools): every page's panel and canvas, the checks and the mesh
  preview on `block_case` for each element, run while the package precompiles (37 s, once per change). A session's first
  `draw_case` went from 44 s to 19 s (offscreen, cold); the Julia side's first use from ~30 s to 0.5 s; `using PFEMlasm`
  0.9 → 1.2 s. What is left is Qt (QML loads with the first window) and the window glue, which needs QML to compile.
  An environment that develops PFEMlasm needs `Pkg.resolve()` after a dependency is added (else "does not have
  PrecompileTools in its dependencies"). Other `PFEM:` changes: `case_key` shared by the checks and the mesh cache, a page's `page_points`/
  `page_background`, and the screenshots wait 300 ms after the canvas paints (a page's own Canvas is `available` only a
  render pass later: without it the diagram was blank in the shots).
- Tests: PFEMlasm's suite drives the Mesh page through PFEMDraw's editor without Qt; PFEMDraw's copied suite
  (299 tests, its window offscreen) still passes. Screenshots: `dump/draw/shots.jl <dir> <element> [mixed]`.

## Fields on the mesh (`src/post/field.jl`, `ext/PFEMlasmMakieExt.jl`)

- `quadrature_field(B, :p | :σxx | :σzz | :σxz | :ϵp | :J)`: a field at the quadrature points (`NQ × elements`).
- `recover(B, v; smooth=true)`: per element, the least-squares P2 fit of its 6 or 7 quadrature values at its corners
  and edge nodes (exact for a quadratic field, tested; a T3's 3 values: the linear fit, the edges at the midpoints,
  `element_points`); `smooth` averages shared nodes by element area (a stated choice; the
  Zienkiewicz–Zhu patch recovery is the published alternative).
- `field_triangles(mesh, w6)`: each element split into 4 sub-triangles through its edge nodes, following curved edges,
  as FEMTools' `plot_triangles` does for Makie's `mesh!`.
- `plot_field(B, v; smooth, edges, colormap, colorrange, title, label)` / `plot_field!(ax, B, v; …)`: Makie's `mesh!`
  with the values at the vertices, as FEMTools draws its fields. Makie is a weak dependency: load CairoMakie or GLMakie.
  `dump/env/` is a scratch environment with CairoMakie and PFEMlasm by path (`julia --project=../env fields.jl`).

## Remeshing (`src/pfem/remesh.jl`)

`remesh!` is its steps' functions: `resample_particles` (1–3 below), `retriangulate!`, `new_mesh`, `map_state` (the
UEM, with `containing_element`, shared with `remesh_velocity`); what follows the particles is listed once
(`particle_fields`: positions, displacement, spacing, groups, temperature, pore pressure), so a new vertex field is
one entry there.

Before a step, with `remesh` on (a `Solver` option, off by default; a case's `mesh.remesh`, on by default) and the
smallest element angle below `remesh_angle` (20° by default, ESPFEM2D's criterion; at most 90°, before every step),
`remesh!` (its docstring has the steps):
1. Laplacian-smooths vertices closer than 0.2h (ESPFEM2D);
2. removes one of two vertices closer than `rmin·h` (0.5);
3. adds vertices at the midpoints of the old mesh's edges longer than `lmax·h` (1.5), before the alpha shape (see "The
   remesh near collapse");
4. builds the Delaunay triangulation and alpha shape (circumradius ≤ α h, α = 1.2 by default, a stated choice; it was
   ESPFEM2D's and Zhang et al.'s 1.5), adds vertices at the midpoints of its edges still longer than `lmax·h` and
   retriangulates; the insertion order is seeded (`Xoshiro(0)`): on a regular grid four particles lie on a circle and
   either diagonal is Delaunay, so an unseeded remesh picked one at random (the block remeshed every step varied by
   2e-5 between runs);
5. carries the state over:
   - an element whose vertices existed keeps its state, matched point by point by position (Delaunay may list its
     vertices from another corner), and its edge and bubble node positions;
   - an edge that existed keeps its node;
   - a new element's points take a dΩ-weighted linear least-squares fit over the old element that contains them.

Stated choices, until Zhang et al.'s algorithm paper and Oñate/Idelsohn are in `reference/library/`. Findings on the way (block,
g = 7.5):
- Projecting every field onto the vertices (lumped L2) and interpolating left an out-of-balance of 0.56‖fᵉˣᵗ‖ after a
  remesh that changed nothing. With copy + local fit it is exact where nothing changed (6e-10); Delaunay flips about
  half the elements of the deformed checkerboard mesh, and those carry 0.39.
- Without particle removal and insertion, Delaunay on the squashed and stretched particles left 9° triangles, and any
  load increment then inverted an element.

## Audit (2026-11-11, at `cf46a3a`)

The whole project audited against its papers (each equation transcribed from the PDF and matched to a code line),
plus code, tests and this file: `docs/report/audit/report.pdf` (`report.tex`; working notes `notes.md`). Read-only:
nothing fixed. No S1. Open, by severity:
- **Fixed:** FX.1, the published comparisons moved from the ignored `dump/` into `test/validation/` (branch
  `feat-test-validation`; README with each comparison's kind, case file, scripts, reference and recorded result; own
  environment; `ref/` versioned, `out/` ignored; the case-file generators in `test/case/make_th.jl`, `make_cases.jl`,
  which rewrite the files byte for byte). Rerun from there: the exact checks (oedometer, hydrostatics, heat, thermo-
  mechanics, TH advection, Darcy, Popov's 0D test) give their recorded numbers; Terzaghi (its script brought to the
  current `consolidate!`) 0.08–0.41 % for T = 0.05 … 1; TH2 Case 1 and the footing **from their case files** give
  1.268e5 s (recorded 1.270e5 from the hand-built setup) and T_A 279.43, T_B 273.28 K, depth 4.43 m (as recorded). The
  heat check's energy now closes to 3.3e-8 relative (3e-10 recorded before `heat_scale`'s floor). The `dump/` paths
  still cited here are exploration and the measurements behind stated choices: local, not reproducible.
- **Fixed:** F5.1 (and F6.4), a quasi-static stage in time kept a preceding dynamic stage's velocities: a step without
  inertia now sets `B.v` itself, `Δu/Δt` in time (`run!` without inertia, `consolidate!` quasi-static) or zero for a
  load step (`relax!`'s `Δt`, `quasistatic_velocity!`; branch `fix-quasistatic-velocity`, tested on a moving body).
- **S2** F2.2 three plastic-strain measures (VM ‖Δεᵖ‖, DP Huang's Eq 48, DPC Popov's Δκ) under
  one `Hp` and one plotted `ϵp`; F2.3 the 2D
  DP fit unsourced, ψ = 0 unsaid.
- **S3** F2.1 Eq 18 is printed `a(R̂y − Ry)` (`cap_yield`'s docstring and the capped-cone note above say it prints `a R̂y − Ry`);
  F3.1 the mixed PH pressure is a semi-implicit variant of Duretz's Algorithm 1, not it; F3.2 `load!` still names
  `analysis = "dynamic"`; F3.3 tractions on the current length, called dead loads; F4.1–F4.3 remesh: smoothing moves
  vertex fields, heat and water not conserved, τ ≠ law(ϵ) in new elements, straight containment for curved ones;
  F5.2 `tg` absolute; F6.1 Liu's Eq 24 sign; F6.2 `hydro_penalty` vs Duretz's γ rule; F6.3 HM stages never remesh;
  F8.1 `thermal.rho_l` vs `hydraulic.rho_w`; F8.2 no Péclet check; F9.1 `run_case` kwargs to every stage; F2.4 dead
  copied code; FX.2 plasticity thin in tests; FX.3 this file's length and stale plan pointer; FX.4 `case.jl` size,
  four Jacobi builders.

## Audit of 2026-11-16 (at `b56a565`; plan `~/.claude/plans/make-a-plan-sharded-waterfall.md`)

Four layer reviews: implementation consistency, readability, logic, and the data structures. The user chose to act on
all of it in three phases: bugs, then one rule each, then the data structures.

**Phase 1, the bugs** (branch `fix-audit-bugs`). Each comes with a test that fails on the code before:
- **A remesh zeroed `u` at the edge and bubble nodes.** Only the particles' `u` was carried, so `x − u` was wrong
  there: the zone lookup of the thermal and hydraulic points at initial positions (`initial_zones`), the `u` plots and
  the frames. Now an edge or bubble node the mesh keeps (curved elements, `new_mesh`'s `from`) keeps its own `u`, and
  any other new node takes the old field interpolated at its position (`remesh_displacement`; `interpolate_nodes!` is
  shared with `remesh_velocity`). A rigid motion through a remesh is exact at every node (it was off by 1.6 m on the
  quadratic elements).
- **A consolidation step that inverted an element panicked** (no `stop` in its `solve!`). It is now refused, so the
  step is halved; `diverge` is passed through to it too.
- **Rigid-body steps (heat, Darcy, thermo-flow) relaxed `B.T`/`B.pw` in place**, so a refused step left its
  unconverged (or NaN) iterate in the body. They now relax copies and write them back when accepted. Darcy then
  still held the body's values at the period's start (`time_step`); Phase 2 made every field start from the body's
  state, then held.
- **A period stopped by an error** left the body moved but its `solved` and `t` not, so a new `Problem` ran the period
  again on the moved body. `solve!` now marks it `B.interrupted` (a new `Body` field), and `Problem`/`solve!` refuse
  such a body.
- **`relax!`'s `itmax` was each inner solve's**, about `outer_max` times looser with mixed. It is now the step's total
  over the outer iterations.
- **Overlapping conditions, one rule per physics** (the user's choice). Within the thermal groups, and within the
  hydraulic groups, the later group sets the vertex's whole condition, over that physics' sides:
  - a held temperature clears convection, and convection clears a hold;
  - a head above its surface, or a seepage face where unsaturated, frees a vertex that was drained, by a group or a
    side.

  Before, the conditions added up. The physics stay independent of each other: a node fixed mechanically still drains.
  Mechanics is unchanged: its groups add up their held components. No case file overlaps such groups.
- **Case options checked against the catalog.** `case_option` and `zone_value` read through `PFEMDraw.field_value`.
  `material.model = "MC"` used to be read as `CappedDruckerPrager`, an unknown law as Hencky and an unknown freezing
  curve as none; an unknown element crashed `check_case`. `check_case` now checks every option, run setting and zone
  value first, and lists what is wrong.
- **The descriptions refuse what nothing would read:**
  - `GroupCondition` refuses a value its kind does not take (`displacement; uy`). The case reader passes a group only
    its kind's values (`group_value_keys`), and `check_case` warns of the others, which the window keeps when a kind
    changes.
  - `zone_models` has `zone_values`' checks.
  - `Continuum` refuses `ThermoMechanics` without `Thermal`, and `ThermoHydraulic` without both parts. `Mechanics`
    may be absent: tests and `tm_check` give the mechanics through a low-level `Body`.
  - `Discretization(C; …)` refuses an unbounded `L`, no zone, `h ≤ 0`, and `min_angle` outside (0°, 60°).
  - `GivenMesh` refuses a spacing that is not one per particle.
  - `TimeSteps` refuses a θ outside (0, 1].
- **`load!`'s initial `after`** now reports the gravity the body stands under (it said 0 at a later equilibrium too).

Checked: the suite at 455/455 with no warnings; the 7 digests identical; `check.jl` all ok. No digest case remeshes a
quadratic element (the slump has `remesh = 0`, and the coarse thaw slump never falls below 20°), so the `u` fix shows
in the new test only.

**Phase 2, one rule each** (branch `refactor-audit-consistency`, from the integration branch `audit-2026-11-16`, where
each phase is merged; `dev` gets the whole audit at the end, the user's choice):
- **Options resolved once:** `load!`/`run!` resolve the period's options (`run_options`) and pass them down as
  `relax!`'s and `step!`'s `options` (the steps in time keep them, `MechanicsStep.o`, `ConsolidationStep.o`); no more
  `with(solver; …)` re-resolution in the drivers. Every kind of step's defaults now hold every option of the iteration.
- **A step's status:** `relax!`, `step!` and `advance!` return `(iterations, status, …)`, `status` one of `:converged`,
  `:inverted`, `:diverged`, `:capped`, `:inadmissible` (`step_status`, `status_text`); the `diverged` Ref is internal,
  `step!`'s `checked` closure gone; the drivers' messages say why a step was refused. `dyrel!`'s panic threshold is
  `panic_growth` (was `diverge`, the `Solver`'s refusal's name), and its cap is logged at `@debug` (the callers refuse
  the step; the thermo-flow test printed ~400 warnings).
- **Remeshing is a switch** (the user: "0 does not make sense… keep 20 by default if remesh is checked"): `Solver`'s
  `remesh::Bool` (off by default) and `remesh_angle` (20°, in (0°, 90°]); a case's `mesh.remesh` (`on`/`off`, on by
  default) and `mesh.remesh_angle`; a numeric `mesh.remesh` is refused by `check_case` with the translation; the case
  files and `make_cases.jl` say `"on"`/`"off"`; `slump_case(; remesh::Bool)`.
- **η_c** defaults to 0 in the catalog, as `ThermoMechanics` (the user's choice; no case result moves: only the thaw
  slump cements, and it writes 0.05).
- **One displacement setup:** the consolidation's `solve!` builds the displacement through `displacement_setup`
  (`λmax` capped by the Gershgorin bound, `nλ`, `λmax_safety`, `c_cfl`, `c_damp`, `ncheck`, the stop), its scale
  `max(‖fᵉˣᵗ‖, pore_force_norm)` (the residual at the starting iterate dropped); `kernel_options` has no special case.
- **One scale rule for the scalar fields** (`scalar_scale(r, floor)`, `unit_floor(dg, held)`): heat (floor: 1 K through
  the diagonal, the peak-slope latent capacity kept, stated), Darcy (new floor: 1 Pa through the diagonal), thermo-flow
  water (its unassembled flux), consolidation water (`nf h/M`).
- **One held-start convention** (the user's choice, 2026-11-16): a period in time holds its fields' held values on the
  body before its first step (`hold_period_start!`, `run!`: a boundary condition applies from `t = 0⁺`, the held
  values are the initial state there, as the diffusion series' drained face at 0); within the period every step starts
  from the body's state, then holds, so a held value changing in time counts its change over the step (`PorePressure.pwn`
  is `B.pw`, `darcy_step!` holds each step, the dynamic consolidation's start force reads `B.pw`). Before: the pore
  pressure held at every step's start (a changing head's jump unseen), the temperature never (a heated face's jump at
  a period's start gave thermal strain), Darcy at its period's start. A first version without the period's hold (the
  body's state always) moved `darcy_check` past its tolerances (4.2e-3 → 6.2e-3 at T = 0.05): the series' drained face
  is at 0 from `t = 0⁺`.
- **Duplicates:** `iteration_cap`, `maybe_remesh!`, `can_remesh` (`load!`, `run!`); `flow_rows` under `flow_operator`
  and `th_flow_operator`; `get_side_kinds()` (Mechanics, Sides, the catalog), `Sides` tests sides through `on_sides`;
  `case_fixity` gone (`side_fixity(space, sides::Dict)`); the catalog's group fields and colours from
  `get_group_values()`/`group_colors()`.
- **Dead code and docs:** `plot_steps` (a stub with no method), `case_zone`, `case_porosity`, `initial_points`, the
  thermal `resu!`'s unused argument; `dyrel.jl`'s header (no longer a verbatim copy); the Workflow page precompiled;
  stale docstrings (`solve!`, `Body.fixed`, `T7Element`, `TriMesh`).
- **Cost:** `initial_zones` reads the shape functions only (`quadrature_shapes`, no geometry); one `FiniteElements` per
  mechanical step in time (`relax!`/`step!`'s `geo`, `internal_force(B; geo)`); the thermo-mechanical heat predictor
  runs once per step (`Temperature.predicted`), not again in each Powell–Hestenes iteration.
- **Left for Phase 3:** the one element→zone map on the body (with the `Body` split, 3.4), `ThermalPoints`/
  `HydraulicPoints`' `held` + `value` (with the typed conditions, 3.1), the Points' boundary sets rebuilt only when they
  vary, `vertex_pins` (kept: the groups' pins alone, used by the tests), `T2` where `Float64`, the catalog's other
  defaults read from the constructors (only η_c and the remesh disagreed).

**Phase 3.1, typed conditions** (branch `refactor-conditions`; the design note approved, with: short exported names,
the typed form only, typed sides, and `head` renamed, the user: "Head(hw) seems odd, since we only solve for pore
pressure"):
- `src/continuum/conditions.jl`: one type per condition under `AbstractCondition` (`Condition` is Base's): the
  `MechanicalCondition`s, `SideCondition` (`Free`, `Roller`, `Fixed`, also a side's), `Displacement(; ux, uz)`,
  `LoadCondition` (`Force(; fx, fz)`, `Traction(; tx, tz)`); the `ThermalCondition`s `HeldTemperature(T)`,
  `Convection(; h, Ta)`; the `HydraulicCondition`s `Drained()`, `HeldPressure(p)`, `HydrostaticPressure(surface)`
  (was the `head` kind with `hw`), `Seepage()`. Each checks its values when made. `GroupCondition(group, condition)`;
  `Mechanics.sides::Dict{String,SideCondition}`, `Sides(L; left=Roller(), …)`; each part checks its groups by type
  (`part_groups`).
- Dispatch replaces the string chains: `held_components`, `held_shift`, `group_load`, `roller_components`
  (`body_groups`), `apply_thermal!` (`thermal_points`), `hydraulic_hold` (`hydraulic_points`), `side_held` (`Sides`);
  `water_varies` tests `isa Seepage`.
- The strings live only at the case layer's edge: one table, `get_condition_kinds()` (name → type and value keys),
  read by `condition(kind, values)`, `kind_name(c)`, `condition_kinds(T)` (the names of a type's kinds),
  `condition_keys(kind)`, `get_group_kinds()`, `get_side_kinds()`, the catalog's group fields, `check_case`,
  `node_kinds`; `group_condition(case, g)` builds a case group's (an old `head` refused with the new name).
  `get_group_values`, `group_value_keys`, `missing_group_values`, `*_group_kinds()`, `load_group_kinds()` are gone.
- The evaluated points share names: `ThermalPoints.held`, `.value` (was `.Tb`); `HydraulicPoints.held`, `.value`
  (was `.drained`, `.held`).
- Tests and scripts: `target(name, shape, condition; boundary)`, `GroupCondition("top", Drained())`, sides as
  `Dict("left" => Roller())`; a case's settings keep their strings. **Reading older notes:** `GroupCondition(g, "kind";
  values…)` is `GroupCondition(g, Kind(; values…))`; the `head` kind with `hw` is `hydrostatic` with `surface`.

**Phase 3 redesign: Material, Conditions, Unknowns, State** (the user's design, 2026-11-16; plan
`~/.claude/plans/make-a-plan-sharded-waterfall.md`). Why: the physics parts each held the properties their own
equation reads, so a property two equations read was typed twice (the porosity, the water's density, the ice's
constants, the grains' density: `rho0` beside `rho_s`); `Pores` (a first Phase 3.2, set aside), `Mixture`, `Skeleton`
alone each moved the line. The user: "why not having simply: Material, Unknown and State", "a fourth field …
Boundary Conditions and Loads", "Unknowns could have Subtype". Stages, one branch each: 1. the material; 2. the
conditions; 3. the unknowns (`MechanicalUnknowns`, `ThermalUnknowns`, `HydraulicUnknowns`) and the state in the body.

**Stage 1, the material** (branch `refactor-material`, on the uncommitted `Pores` work):
- `Skeleton` (by zone; "skeleton", the user's word and Coussy's: the solid matrix with its pore space, neutral
  between soil and rock): `ρs`, `n`, `deforming`, `cs`, `κs`, `β`, `model`, `law`, `k`, `kJ`, `retention`, `freezing`,
  `dc`, `dφ`, `ηc`, `impedance`, `χ`; `Water` (global): `ρw`, `Kw`, `cw`, `κw`, `Tm`; `Ice` (global): `ρc`, `cc`, `κc`,
  `Lf`. `Physics(; G, skeleton, water=Water(), ice=Ice(), mechanics, thermal, hydraulic)`; the parts hold only their
  conditions (`Mechanics(; sides, groups)`, `Thermal(; groups)`, `Hydraulic(; sides, groups)`); `ThermoMechanics`,
  `ThermoHydraulic`, `Pores` are gone (their values the skeleton's). A material describes itself: a property given and
  not read is not refused; one a field present reads is required (`get_skeleton_needs`: mechanics `model`, `ρs`;
  thermal `ρs`, `cs`, `κs`; hydraulic `k`).
- Derived, never given: the body's density `(1 − n₀)ρs + n₀ρw` (`body_density`; dry: `n = 0`), and at the start with
  the water actually in the pores, `(1 − n₀)ρs + n₀Sw(pw₀)ρw` (`wet_density!`, unsaturated only: a saturated body is
  bit-identical); the grains' capacity `ρs·cs` (`grains_capacity`). The freezing curve is bound by `Physics` to the
  ice and the water (`with_ice(c, ice, water)`: `VanGenuchtenSFCC(; λ, P0)`, its `a = ρc Lf/P₀` and `Tm` theirs).
- The material is fixed for a run: `Continuum` refuses a period's physics with another skeleton, water or ice (a
  soil that wets or thaws changes through its state); the mechanics' conditions stay fixed too until stage 2.
- Case layer: zone values `rho_s` (the grains', shared; `rho0` refused with the new name), `n0`, `cs`, `kappa_s`,
  `beta_s`, `kw`, …; options `water.rho`, `water.Kw`, `water.c`, `water.kappa`, `ice.rho`, `ice.c`, `ice.kappa`,
  `ice.Lf`; `thermal.rho_l`, `cl`, `kappa_l`, `rho_c`, `cc`, `kappa_c`, `Lf`, `hydraulic.rho_w`, `Kw`, `pores.*` refused
  with their new names. Every case file's typed density checked first: all equal to the new rule to the bit (the thaw
  slump's 1990 = 0.6·2650 + 0.4·1000 exactly; the mechanical ones have n₀ = 0). Files rewritten by their generators
  (`make_cases.jl`, `make_th.jl`) or a one-off migration (load, rename, save, the header kept; the slump's renamed as
  text, to keep its inline comments).
- Tests and scripts: `test/period.jl`'s `body(mesh, model, ρs; skeleton=(; n, k, …), water, ice, thermal, hydraulic)`;
  a thermal test's old `Cs` written `Skeleton(; ρs=1.0, cs=Cs)` (the same product). Hidano's script (stopped work)
  builds its body with `Initial(; pw=p0)` (density from `Sw(p0)`) and one skeleton for both periods (its first period's
  `deforming=false` is gone: the material is fixed).
- **Reading older notes:** `Mechanics(; model, ρ, law, …)` is `Skeleton(; model, ρs, law)` + `Mechanics(; sides,
  groups)`; `Thermal(; Cs, κs, cl, …, sfcc, groups)` is `Skeleton(; cs, κs, freezing)` + `Water(; cw)` + `Ice(…)` +
  `Thermal(; groups)`; `Hydraulic(; n, k, Kw, ρw, retention, …)` is `Skeleton(; n, k, retention)` + `Water(; Kw, ρw)` +
  `Hydraulic(; sides, groups)`; `ThermoMechanics(; β, dc, dφ, ηc, χ)`, `ThermoHydraulic(; impedance)` are the
  skeleton's; `Pores` existed only on an uncommitted branch.
**Stage 2, the conditions** (branch `refactor-conditions-part`; the user chose the problem-level list of fields):
- `Conditions(; G, groups, sides)` (`conditions.jl`): the gravity, the groups' conditions (typed by field, one list) and
  the sides' (`"bottom" => Fixed()`, `"top" => Drained()`: a `SideCondition` once per side, or `Drained`; others not
  yet, refused); each field reads its type's (`mechanical_groups`, `thermal_groups`, `hydraulic_groups`,
  `mechanical_sides`, `drained_sides`).
- `Physics(; skeleton, water, ice, conditions, unknowns)`: `Mechanics`, `Thermal`, `Hydraulic` and `Physics.G` are
  gone; the problem's fields are `unknowns` (`Unknowns` or names, `(:u, :T)`; none: `nothing`), each period evolving
  them all by default (the displacement alone in an equilibrium, `period_unknowns`). `get_unknown_fields()` gives each
  field's condition type; `physics_fields(P)`, `has_field(P, n)` (was `field_part`). `Continuum` refuses a condition
  for a field the problem does not have, and a period's physics adding or removing the displacement or changing the
  mechanical conditions (built once into the body until stage 3).
- Case layer: `case_continuum` keeps the conditions of the fields switched on (the window keeps the others,
  `check_case` warns). Tests: `body(mesh, model, ρs; unknowns, drained, groups=targets, active)`.
- **Reading older notes:** `Physics(; G, mechanics=Mechanics(; sides, groups), thermal=Thermal(; groups),
  hydraulic=Hydraulic(; sides, groups))` is `Physics(; unknowns=(:u, :T, :pw), conditions=Conditions(; G, sides=[side =>
  kind…; drained => Drained()…], groups=[…]))`.

**Stage 3, the body: unknowns and state** (branch `refactor-state`; the user's choices: explicit paths, no aliases;
the low-level `Body` removed; `fixed` computed per step). Sub-steps, each digest-identical:
1. **`State`** (`body.jl`): `B.state` holds the history at the quadrature points, `ϵ`, `τ`, `ϵp`, `J`, `ρ₀` and `zone` (the
   material's zone index, carried through a remesh: a new point takes its old element's). `B.cmp` and `B.law` are gone:
   the model at a point is its zone's (`point_models(B)`, a `PointModels <: AbstractMatrix` over `skeleton.model` by
   zone, read not stored), the law the skeleton's (`body_law(B)`); a `Step` reads both once (`S.law`, `S.models`), so the
   element loops stay concretely typed. `Body(D)` is the only constructor (`new_body`, internal); the tests build a
   continuum (`test/period.jl`'s `body(mesh, model, ρs; domain(L; left=Roller())..., groups=[target(…)])`). Plots read a
   `Frame` (`as_frame(B)`: the body's arrays, no copy).
   **Reading older notes:** `B.ϵ`, `B.τ`, `B.ϵp`, `B.J`, `B.ρ₀` are `B.state.…`; `B.cmp[q, e]` is `point_models(B)[q, e]`;
   `Body(mesh, model, ρ₀; fixed=Sides(…))` is `body(mesh, model, ρ₀; domain(…)...)` in the tests.
2. **The conditions read from the physics in force**: `B.fixed`, `B.fixity`, `B.held`, `B.shift`, `B.force`,
   `B.traction` are gone. `B.member` is now each particle's membership of the **space's** groups (bit `g`: the space's
   group `g`, `space_membership`), carried through the remesh as before; the mechanical group conditions in force are
   read on it each time (`mechanical_table(B)`: per condition its members, held components, shift, force, traction flag;
   a roller's direction from the particles' initial positions `x − u`), the sides by `body_sides(B)`. `node_fixed(B)`,
   `node_shift(B)`, `node_force(B)`, `vertex_held`, `vertex_pins` read them; a `Step` computes `fixed` once (`S.fixed`).
   So **a period may change the conditions** (`Continuum` no longer refuses it; tested: q then 2q equals 2q at once,
   a wall freed releases its nodes). A changed **held displacement** in a later period was not applied (its
   increment was `(f − B.factor)·node_shift`, and the factor is already 1): fixed by the 2026-11-17 audit (below); a
   changed force is applied in the period's first load step. **Sides tested at every step:** a side is a wall where the nodes are now (as `Space` says), and the
   held set is now the current one at each step; until then it was taken when the body was made and after each remesh,
   so a side moved by a `guess` kept its nodes held between remeshes. Two scripts pressed a body through its sides that
   way: the adiabatic shear test (`thermal.jl`, `tm_check.jl` (4)) now presses through a roller *group* on its top (a
   group follows its particles), and `test/validation/mechanics/duretz.jl` (its four sides moved each increment) would
   free them after the first increment; it was already stale (`duretz_setup.jl` writes `rho0` and a numeric `remesh`,
   both refused since), the maintained Duretz run is the case file, driven by displacement groups.
   **Reading older notes:** `B.fixed` is `node_fixed(B)`; `B.held`/`shift`/`force`/`traction` are
   `mechanical_table(B)`'s; `B.fixity` is `body_sides(B)`.
3. **The unknowns' subtypes** (`body.jl`): `AbstractUnknowns` (named as `AbstractCondition`: `Unknowns` stays the
   continuum's list of names), `MechanicalUnknowns(u, v)` (nodes), `ThermalUnknowns(T)`, `HydraulicUnknowns(pw)`
   (vertices). The body holds `B.mechanical`, `B.thermal`, `B.hydraulic`, `nothing` for a field its problem has not (a
   rigid body, a dry one): those of every field its continuum's physics or a period's has (`body_fields`; `extend!`
   adds a new period's, `add_unknowns!`). Until then every body had `u`, `v`, `T`, `pw`, zero when unused.
   `initial_positions(B)` (`x − u`, or `x` for a rigid body), `body_displacement(B)` (`nothing` for one); a remesh
   rebuilds the unknowns (immutable) from the particles' fields (`particle_fields` lists `T`, `pw` only when present);
   `relax!(…; thermal | fluid)` refuses a body without that field. Frames keep `u`, `T`, `pw` (zero where absent).
   Tests: a mechanical body solved with a temperature declares it (`unknowns=(:u, :T)`, `withT` in `thermal.jl`,
   `tm_check.jl`). **Reading older notes:** `B.u`, `B.v` are `B.mechanical.u`, `.v`; `B.T` is `B.thermal.T`; `B.pw`
   is `B.hydraulic.pw`.
4. **`Particles` and `Progress`** (`body.jl`): `B.particles` (`spacing`, `member`: what the particles carry of their
   own, rebuilt by a remesh) and `B.progress` (mutable: `solved`, `t`, `gravity`, `factor`, `interrupted`). The body is
   now `mesh`, `state`, `mechanical`, `thermal`, `hydraulic`, `particles`, `physics`, `discretization`, `progress`:
   nothing in it a copy of the problem's description. **Reading older notes:** `B.spacing`, `B.member` are
   `B.particles.…`; `B.solved`, `B.t`, `B.gravity`, `B.factor`, `B.interrupted` are `B.progress.…`.

**Continuum → `discretize` → `Discretum`** (branch `refactor-discretum`, 2026-11-17; the user: "drop Discretization as
an object and use a function instead", "Discretum it is", "more poetic and inspired"). The chain is now
`C = Continuum(space, time, physics)`, `D = discretize(C; element, elements | h, min_angle, mixed, steps)` (or
`discretize(C, mesh; spacing, mixed, steps)`), `solve!(Problem(D))`.
- **No `Discretization` type**: it was the recipe (meshing, `mixed`, steps), whose meshing was read once. Its checks are
  `discretization_plan(C; …)` (internal, `(; meshing, mixed, steps)`), which `discretize` and `check_case` both call, so a
  case is still checked without meshing; `mesh_space(space, meshing)` meshes (`triangulate_zones(space, m::Meshing)`,
  `zone_sizes(space, m::Meshing)`). `case_discretization_plan(case, C)` (was `case_discretization`, no longer exported: it returns the plan, not a discretization); `case_discretum(case)` is
  `discretize(C, plan)`.
- **`Body` is `Discretum`** (the Latin pair *continuum* / *discretum*, Aristotle's continuous and discrete quantity; in
  continuum mechanics the *body* is the material continuum itself, so the old name said the opposite). It holds
  `continuum`, `steps`, `mixed` in place of `discretization`; `extend!` appends to `D.continuum` and `D.steps`.
  `src/solver/discretum.jl` (was `body.jl`). In the source the variable is `D` (was `B`); the tests keep their local
  names (`B`, `Bm`, …: several sit beside `D…` names). Physics terms stay: body force, rigid body, dry body, `body_mass`.
- **Renamed**: `body_law` → `elastic_law`, `body_sides` → `side_fixity(D)` (a method of the existing function),
  `body_fields` → `continuum_fields` (gone since, Phase 3 below), `body_space(B)` → `D.continuum.space`, `body_displacement` → `nodal_displacement`,
  `body_density` → `mixture_density`, `continuum_body` → `make_discretum`, `new_body` → `new_discretum`, `body_groups` →
  `vertex_groups`, `case_body` → `case_discretum`; the step types' and `Problem`'s field `body` → `discretum`
  (`Problem{DT}`); the test helpers `body(…)` → `discretum(…)`, `mesh_body` → `mesh_discretum`.
- **Reading older notes** (all of this file above): a `Body` is a `Discretum`, `B` is `D`; `Body(Discretization(C; …))`
  is `discretize(C; …)`; `B.discretization.continuum` is `D.continuum`, `.steps`, `.mixed` the discretum's; `case_body`
  is `case_discretum`.
- `case_discretization` is `case_discretization_plan` (not exported: it returns the plan, not a discretization).

## Audit of 2026-11-17 (at `8b77872`; plan `~/.claude/plans/audit-2026-11-17.md`)

Seven read-only reviews: five of the code (solver logic, data model, case/remesh/post, tests and docs, readability)
and two of the report (its science against the papers; form and numbers). The user chose to act on all of it in five
phases: S1 bugs, S2 bugs and rules, the data model (design notes first), tests, then the report and docs (with how the
equations are solved, after Chen, Zhao & Yu's §4, and the computational environment, as a paper gives them).

**Phase 1, the S1 bugs** (branch `fix-audit2-s1`), each with a test that fails on the code before:
- **A dynamic step's start force from the stored stress** (`internal_force`, also the dynamic consolidation's): it was
  `residual!` at `Δu = 0`, the law rebuilding τ from the stored strain, which under the mixed formulation holds the
  trial pressure, not the element's pressure the step was in equilibrium with: a mixed block at rest reached 0.081 m/s
  in 0.2 s of dynamics (now 5e-6, the static solve's tolerance). Displacement form: the same to round-off; the slump
  and thaw slump digests moved by it (u ≤ 3e-12 relative, p ≤ 3e-10 at 5 s on the slump, T ≤ 7e-11 K), the reference
  saved again. Liu's and Tang's dynamic consolidations rerun: Liu's column moved by 0.09 % of the peak top displacement and 0.016 % of the peak base pressure (the 0.3 % agreement with their Fig 4a stands); Tang's self-weight P1, P2 by ≤ 6e-5 relative; the strip (6.85 mm script, 6.60 mm case) and the self-weight case (P1 23.2 / 16.7 kPa, P2 5.6) as recorded. Their one-element-wide columns and linear pressures hid it.
- **A particle the alpha shape leaves in no triangle is dropped** (`detached!`, `remesh.jl`): it had no mass and no
  stiffness, a zero Jacobi diagonal, and every later step was refused (`λmax` 0/0), the run ending "no static
  equilibrium … a limit load". `displacement_setup` now refuses a free node in no element with its own message.
- **`D.state.zone` the one source of a point's zone**: `thermal_points`, `hydraulic_points` (their discretum methods
  pass it; the core takes `zone`), `wet_density!`, `initial_state!` (a vertex's zones its elements' points'); after a
  remesh 4 of 2226 points took their model from one zone and κs, k from a lookup at `x − u` giving the other.
  `make_discretum` finds the points' zones from the shape functions (no `FiniteElements`). Digests identical.
- **A later period's held displacements applied**: the discretum records the conditions it reached its load under
  (`Progress.conditions`); under others, the increment is `f U − factor U₀` (`held_increment`), in an equilibrium spread
  over its load steps (`load_held`, so a refused step halves it); an added group's nodes move by its values from where
  they stand. Under the same conditions the old formula, bit-identical. (The plan said a nodal vector of held values
  carried through the remesh; a reference to the conditions needs nothing carried.)
- **A field a later period brings starts from its initial value**: `Continuum` takes `Initial(; T, pw)` for a field
  of any period, and refuses a temperature brought later without one (0 K); `initial_state!(D, C; fields)` evaluates it
  with the physics that has the field; `extend!(D, periods; steps, initial)` gives the new fields theirs (refused for a
  field the discretum has). A first period's field without `Initial` still starts at 0 (tests use differences).

**Phase 2, the S2 bugs and rules** (branch `fix-audit2-s2`), each bug with a test:
- **A node held from a later dynamic period on** starts where it is: the predictor `vₙΔt` masked by the step's fixity
  (it moved by `vₙΔt`, −5 mm in its first step).
- **A mixed step not converged in `outer_max`** is refused, status `:outer` (it was accepted with a warning).
- **One iteration budget per step**: the thermo-flow step's passes, `step!`'s retry from 0 and the thermo-mechanical
  heat predictor draw on the step's `itmax` (up to `2·outer_max·itmax` before).
- **The kernel's options reach every field, their defaults in one place**: the heat, Darcy and thermo-flow steps keep
  the resolved options (`HeatStep.o`, …) and pass `c_cfl`, `c_damp`, `ncheck`; `dyrel!`, `Relaxing`, `operator_field`,
  the three `solve!` methods take them as required keywords (`get_solver_defaults` the only defaults; `iteration_cap`
  reads its `itmax`). Every kind's default equals the old literals: results unchanged.
- **`check_case` and the sides**: a side given a non-side kind (`drained`) is an error with its message (a `MethodError`
  crashed the check before), a side name the domain lacks a warning; `case_sides` throws an `ArgumentError`.
- **Material values in their physical ranges**, checked by the constructors (so listed by `check_case`): the model's
  `G`, `K` positive and finite (E > 0, −1 < ν < ½), `c₀`, `cᵣ` ≥ 0, φ, ψ in [0°, 90°); `ρs`, `cs`, `k` > 0, `κs` ≥ 0
  (0: adiabatic), `n` in [0, 1), `χ` in [0, 1]; `Water`, `Ice` positive; the freezing and retention curves' parameters;
  `Initial` T > 0 K.
- **A dry body's pores are empty**: the density is `(1 − n₀)ρs`, the water counted only when the problem has water in
  its pores (the temperature or the pore pressure; `mixture_density(…; wet)`, one formula with `wet_density!`). No case
  file is a dry body with `n₀ > 0`.
- **`relax!(…; thermal, fluid)` evaluates the discretum's own physics** (`true`, or the points): a `Continuum` given
  there (another material: the tests' ρs = 1, cs = 2e6 on a body of ρs = 1000) is refused; the tests and `tm_check`
  give their discretum its material and held temperature (cs = 2000: the same capacity, results unchanged).
- **`check_case` says a consolidation does not remesh** when `mesh.remesh` is on (it was silently ignored).
- **Tractions** recomputed at every step in a consolidation as in the mechanics (`ConsolidationStep.F` gone): the
  Terzaghi digest moved by ≤ 2e-10 relative (u, pw; below DR's 1e-9), the reference saved again; the others identical.
- **Held water pressures follow the period's load factor, heads the gravity in force** (`hydraulic_points(D, p, t)`:
  `held` = `load_factor`, `gravity` = `ramp_factor`, the surface `water_factor`); a ramp makes the water's held values
  vary (`water_varies`). Unchanged without a ramp (both factors exactly 1).
- **Duplicates removed**: "mixed needs P2+" only in `check_mixed` (the case reader no longer masks `mixed`; `check_case`
  lists the plan's error once); the fixity rule in `held_by` (`node_fixed`, `vertex_held`, `boundary_preview`); the
  boundary edges in `boundary_slots` (`fem/mesh.jl`; `boundary_edges` and `traction_forces!` read it); what can be
  solved in one table, `get_period_kinds()` (`get_solvable_periods`, `time_kind`); the by-zone checks one
  `zone_values(…, V)` and `by_zone(…, V)` for numbers and models; the fields' words from `get_unknown_fields()`
  (`case_unknowns`, `physics_combinations`, the catalog's sections); the catalog's defaults read from `Water()`,
  `Ice()`, the curves and `get_solver_defaults()`, the drained sides' names from `get_side_names()`; `mesher_size`
  beside `element_size`; `max_groups()`; `group_index`; the element gather `element_values`; the plots' P2 functions
  FEMTools' (`p2_shape` gone) and `p1_weights`.
- **Scripts**: `duretz.jl`, `duretz_setup.jl`, `duretz_plot.jl` removed (stale; the case file is the maintained run),
  `duretz_case.jl` sets its plot option, `liakopoulos.jl` and `cases/plot.jl` qualify `Fixed`.
- **Moved to Phase 3** (a design choice, the user's): one meaning for `Conditions.sides` (a mechanical side a wall at
  the current positions, a drained side a face at the initial ones).

**Phase 3, the data model** (branch `refactor-audit2-model`; the user's decisions, 2026-11-18, all as recommended):
- **`Period(; conditions, unknowns)`, no `physics`** (D1): the material and the problem's fields are the continuum's
  `Physics`, given once; a period changes only the conditions (`with_conditions`, `physics_in_force`). `same_data` and
  the material checks are gone (they refused `2000` against `2000.0`); `Continuum` checks a period's conditions as the
  physics' (`check_conditions`). Every field exists from the start: a field "added later" is one that evolves only from
  a later period (`Period(; unknowns)`), so `extend!` lost `initial` (Phase 1's) and `continuum_fields` is gone.
  Tests and scripts: `Period(; physics=P)` → `Period(; conditions=P.conditions)`; `solve_period!(…; conditions)`.
- **`Physics(; fields)`** (D7, was `unknowns`): the problem's fields; `Period(; unknowns)` keeps the word for what
  evolves, the discretum's `AbstractUnknowns` for the values. Tests' `discretum(…; fields)`.
- **`ByZone{V}`** (D2): a property by zone as written (a number, a `Dict`, a vector), numbers as `Float64`, models of
  their concrete type; `Skeleton`'s twelve `::Any` fields and `Initial`'s two typed; `zone_values` resolves it.
  `Problem.after::Union{Function,Nothing}`; the `Solver`'s fields `Union{T,Nothing}`.
- **Two evaluator entry points** (D3): `thermal_points(space, P, mesh; …)` / `(D)`, `hydraulic_points(space, P, mesh;
  …)` / `(D; …)` / `(D, period, t)`; `(C, mesh)` and `(C, D)` gone (the latter read another continuum's material).
- **Checks in the inner constructors** (D4): `Conditions`, `Space` (also a positive tolerance), `TimeSteps`, `Period`
  (also `ramp ≥ 0`), `Skeleton` (the ranges), `Physics` (the freezing curve bound however made); `with_fields` rebuilds
  a struct by field name (`with_ice`; `with_strength` stays positional, a per-point hot path on copied model types).
- **The sides' two meanings stated** (`Conditions`' docstring): a mechanical side a wall at the current positions, a
  drained side a face of the material at its initial positions.
- **Exports** (D8): the solver internals unexported (`Sides`, `vertex_pins`, `node_fixed`, `node_shift`, `node_force`,
  `ThermalPoints`, `HydraulicPoints`, `heat_residual!`, `darcy_residual!`, `th_residual!`, `Temperature`,
  `thermal_step`, `with_ice`, `Dynamic`); tests and scripts write `PFEMlasm.x`.
- **Layers** (D9): `discretize`, `make_discretum`, `wet_density!`, `initial_state!` in `src/solver/discretize.jl` (from
  `evaluate.jl`, `discretize` no longer exported by `fem`); `step_theta`, `get_theta_defaults` in `solver.jl`; the shapes
  (`Zone`, `Block`, …) exported by `continuum/space.jl`; `quasistatic_velocity!` in `relax.jl`.
- **Names** (D7): type parameters `BD` → `DT`, the points' and diagonals' `D` → `HP`, `DG`. **One melting point**:
  `ExponentialSFCC` takes its `Tf` from `Water.Tm` (`with_ice`; its `Tf` keyword gone); the case option `thermal.Tf` is
  `water.Tm` (old key refused), the six TH case files dropped their `Tf = 273.15` (the default).
- **The case layer**: `check_case` split along its phases (`check_values!`, `check_setup!`, `check_legacy!`,
  `check_periods!`, `check_groups!`, `check_sides!`, `check_plan!`, `check_unread!`, `case_size!`); it warns of option
  and zone keys nothing reads, zones naming no layout zone, the groups of any physics switched off, and refuses more
  than 64 groups. Dead code removed: `case_continuum`'s locals, `kind_name`. `record_frames` does not record a later
  period's step 0 again.
- **Not done** (stated): frames recording which fields exist (it changes `Frame`, so every `frames.jld2` written before
  would not load); `D.physics` kept as the physics in force (D5), set only by `solve!`.

**Phase 4, tests for the gaps** (branch `test-audit2`): Drucker–Prager solved on the block, displacement and mixed
(every point on or inside the cone; the toes 0.334 and 0.338 m, 1.0 % apart at h = 2 m), von Mises likewise
(`yield_J2`); the temperature through a remesh (a linear field stays linear, an added particle its edge's mean); the
older formats' keys in `check_case` (numeric `mesh.remesh`, `remesh_angle > 90`, `thermal.rho_l`, `thermal.Tf`, zone
`rho0`, kind `head`). The others the review listed are Phase 1's tests (`state.zone` through a remesh, a later period's
held displacements, a field evolving from a later period).

**Phase 5, the report and the docs** (branch `docs-audit2`):
- **The report's science**: free heating is the plane-strain stretch; the θ-scheme weights only the stresses, the loads at
  the step's end (`f/θ₁`); the dynamic mass term `M/(θ₁θ₂Δt²)`; Popov's Eqs 15 and 18 printed with their brackets
  (also `cap_yield`'s docstring, and the note above); the heavy-ball energy argument and the symmetric analysis limited
  to symmetric tangents (not the non-associated DP/DPC, nor the coupled operators, Popov §3.4); the power iteration's
  value an estimate, not a bound (the `M`-weighted Rayleigh quotient would be); Hencky not well behaved in large
  extension (Bruhns et al. 2001); the DP plane-strain fit the project's own (Huang use the π-plane cone); the step
  tolerance 1e-6 in time; the residual's norm every iteration; the pressures in the law's measure (`J S_w p_w` for
  Hencky); the three plastic-strain measures under one `H_p`; the permafrost quote; T3's locking mesh-dependent; the
  large-strain column's observed order ≈ 0.5; and the S3 list (dissipation per current volume, Stefan 1.1 m, outer
  iterations 23 → 5, Liu's floor stated, Yu's Eqs B1/B2, Re, Darcy's numbers, the storage term, the run-out, the apex).
- **Numbers**: Popov 2.5e-9 Pa, TH2's other codes 1.20–1.46e5 s, Liakopoulos's columns, shear heating 1.2e-10, element
  counts in triangles (20 cells, 40 T7).
- **Notation**: a table in the introduction; `Q` Biot's modulus, `M` the constrained one; `k_i` the intrinsic
  permeability, `κ` the conductivity only, `ϰ` the condition number; `H_p`; `T_m` the melting point, `T̄` the mean surface
  temperature; `w` the freezing curve's width; `χ_B` Bishop's; `ϑ` a slope's angle, `β_h` the inf–sup constant;
  `ε̄ᵖ` and `p_w` throughout.
- **Form**: the chain equation over two lines; Fig. 18's arrow; no overfull line (the layers figure scaled, `\sloppy` in
  Part III); "five lifetimes"; the remesh splits every stretched edge; the date; every float referenced; one Popov figure;
  the bibliography's † from the library's actual files, sorted, entries completed from the papers' first pages
  (`bruhns2001`, `duretz2021` added; `ohare2026` cited in the limitations, a new item: no internal length).
- **Part III and the history**: Phase 3's data model (`Period(; conditions)`, `Physics(; fields)`, `ByZone`, the sides'
  two meanings, `discretize.jl`), eleven fields, `extend!`, the tests; the history's entries for the 2026-11-16 audit,
  the Discretum, this audit.
- **"How the equations are solved"** (`docs/report/pfem/solution.tex`, `\input` at the end of Part II; the user's request
  after Chen, Zhao & Yu's §4): the semi-discrete residuals operator by operator (Table `tab:sol-operators`), the fully
  discrete steps, the secondary variables in order (frozen against evaluated at the iterate), seven algorithms (a period,
  a load step, a step in time, the solve, a DR iteration, the residual, the coupled variants), a flowchart, the step-size
  and stability conditions with their values and sources. Written from the code by a subagent; checked by rendering.
- **Other docs** (a subagent): CLAUDE.md's current-state text (`FiniteElements`, `discretum.jl`, `plot_steps` gone,
  `case_discretum`, `rollers`, the progress bars), `docs/api/case_api.md`'s status block marked superseded,
  `docs/unsaturated/README.md`, stale comments in `src` (`th_flow_operator`'s "every iterate" is per Gauss–Seidel pass).
- **Left to the end of the audit, with the final validation rerun** (it must run at the final code, on an idle machine,
  and the properties plan changes the wet results): the implementation-environment section (software and versions,
  hardware, the cost and settings of every run, reproducibility), the figures redrawn (K on every axis, legible legends
  in Figs 10–11).

## The material at the quadrature points (branch `refactor-properties`, 2026-11-18; plan
`~/.claude/plans/2-material-constants-at-sleepy-shannon.md`)

The user: every constant at the points, so it can vary point by point (a Gaussian random field of cohesion or
permeability, as an MPM material point carries its own); the zones leave the discretum. Two commits:
- **`Properties`** (`discretum.jl`): `model`, `ρs`, `n`, `cs`, `κs`, `β`, `k`, `dc`, `dφ`, `ηc`, `NQ × elements` each
  (`nothing` where the skeleton gives none), beside the `State` (what evolves: `ϵ`, `τ`, `ϵp`, `J`). `discretize`
  copies each zone's value to its points once (`point_properties`; `make_discretum` passes the points' zones to
  `initial_state!`, which runs before any change); the zones are the continuum's only. `State.zone`, `PointModels` and
  the evaluators' per-step zone lookups are gone: `point_models(D)` is `D.properties.model`; `thermal_points(D)`,
  `hydraulic_points(D; …)` read the points' arrays (aliased, never written; `k .* J.^kJ` a new array); the mesh-only
  forms `(space, P, mesh; u, J)` build `point_properties` from the zones. Through a remesh a point keeps its values, a
  new one takes the **nearest old point's** in the element containing it (no fit: a random field keeps its values;
  `map_state` returns the source of each new point, `Properties(p, src)`). Digest-identical (with the first point's
  then, as the zone was).
- **`ρ₀` derived, Sanavia et al. (2002, Eq 67)** (`reference_density(D)`, `evaluate.jl`): `(1 − n₀)ρs + n J Sw ρw`, `n`
  the current porosity, `Sw` from the pore pressure (1 saturated or without), `ρw` the water's when the problem has
  water in its pores (else 0); a `Step` takes it once from the step's start (`S.ρ₀`; the momentum's density one step
  late, as before). `State.ρ₀`, `wet_density!`, `gain_water!` gone; the remesh fits 16 fields (no ρ₀). Digests: the six
  dry or gravity-free ones identical; the thaw slump (water in its pores, under gravity) moved by ≤ 4e-6 m in u
  (0.11 % of its peak), 0.16 % in p, 3e-4 K in T at 20 s (J down to 0.995: its water now leaves with the volume). Tang's
  strip 6.602 mm (was 6.601: its inertia follows the water), the self-weight block's P1, P2 as recorded; Liakopoulos's
  drainage against its 1D reference (small strain, the density not following the water) within 30.3 Pa (was 29) of
  9.24 kPa, settlement within 1.5 % (was 1.1 %), the top at −1.537 mm (was −1.54): the drained water now lightens the
  column.
- **`set_properties!(D; c₀, ϕ₀, E, ν, k, n, …)`** (`discretize.jl`): a number or an `NQ × elements` array per property,
  `property_points(D)` the points' initial positions to sample a field at; a model's parameters rebuilt through its own
  constructor (`with_parameters`, its checks run; `E`, `ν` converted, the other from the point's model; `c₀` alone sets
  `cᵣ`), every value range-checked; refused once the discretum has moved (fixed for a run). The random-field generator
  is left for later (sources in `reference/library/`: Fenton & Vanmarcke 1990, Green et al. 2015, Remmerswaal 2023).
- **Cost** (the slump, h = 0.5 m, 3146 T7straight, 18,876 points, 4 threads; against `828ae89`): a residual 0.93 ms
  (0.96–1.25 before), the static slump's 10 load steps 88.1 s (87.3–87.6 before; a first run gave 96.9, noise); the
  properties 112 B per point (the model and six arrays).
- **Reading older notes:** `point_models(D)[q, e]` is `D.properties.model[q, e]`; `D.state.zone` is gone (the properties
  are at the points); `D.state.ρ₀` is `reference_density(D)`.

## Tests (`test/`)

- `test/runtests.jl` drives `test/testset/<area>.jl`, one file per area (`mesh`, `mechanics`, `dynamics`, `hydro`,
  `thermal`, `cases`), each an `@testset` of the area's testsets; shared values (`K`, `G`, `vm`, `rollers(W)`, `at_z`, `at_x`, `everywhere`)
  in `test/common.jl`. All areas by default; some by name: `julia --project test/runtests.jl hydro thermal` or
  `Pkg.test(test_args=["hydro"])`. A new testset goes into its area's file; a new area into `AREAS` too.
  Until `feat-test-figures` it was one 870-line file, the shared values locals of an outer testset: a testset reassigning
  `K, G` (field recovery's 1 MPa moduli) changed them for every later testset (thermo-mechanics, pure shear ran with
  them; their checks hold for any moduli). Each testset now names its own (`Kr`, `Ku`, `Kh`).
- **Figures, on request:** `PFEMLASM_TEST_FIGURES=1 julia --project=test/validation test/runtests.jl [areas]` draws what
  each testset checks (the computed result against its exact solution or reference) into `test/figures/` (ignored),
  listed with captions in `test/figures/index.html` (`test/figures.jl`: `test_figure(f, name, caption)`, a no-op
  without the variable, so a plain `Pkg.test()` neither slows nor needs a plotting package; CairoMakie comes from the
  validation environment). A failing figure is a warning, not a test failure.
- **Progress bars** (`src/solver/progress.jl`, ProgressMeter): both solver loops draw one (`load!`, and `run!`
  for every kind of step in time; so every period), in thousandths of its load or time, the step's values beneath:
  `iteration` first (`relax`: its DR iterations; `PH`: a consolidation step's Powell–Hestenes iterations of the
  total pressure), then step, load or t, Δt, wall time (ProgressMeter right-aligns the names, so no
  nested block). Asked for by the user after a dynamic HM run showed
  nothing for minutes. `progress=false` turns one call's off; `PFEMLASM_PROGRESS=0` all of them (`show_progress()`),
  which `runtests.jl` sets. `load!`'s and `run!`'s per-step `@info` lines are off by default since (`verbose=true`).
- `test/validation/`: the published comparisons, run by hand (its README); `check.jl` reruns the quick ones and checks
  their numbers against `expected.toml` (each script's `record_result`).
- **No warnings in a passing run:** the full suite printed `darcy!: no convergence after 1000000 iterations`, a sliver
  step: 100 steps of Δt summed fell a few rounding errors short of `t_end`, more than the loops' `eps` margin, so a
  101st step of ~1e-13 Δt ran, which DR does not converge (6 s for nothing). The time loop (`run!`, one for every
  physics since) uses `time_left` (`dynamic.jl`: a step only while more than 1e-6 Δt remains, the consolidation's rule
  since `75dc6a5`, which the other loops of the time lacked). The `load!` testset's three intended `solve!` warnings are asserted (`@test_logs`), not printed. `test/case/`: the case files and their
  generators.

## Results

**Report, the method:** `docs/report/pfem/report.tex` (`report.pdf` beside it; `latexmk -lualatex -outdir=build`), the
numerical implementation: Part I the continuum theory, Part II the numerical methods (with §"The variables: solved,
stored and derived": every variable's symbol, code name, location on the element, lifetime and role, the pressures, and
what a step reads and writes with M, T and H; asked for by the user, who found the pressure and the displacement missing
from the data description: keep it complete when a variable is added), Part III the implementation (the
packages' layers, the data model, `run_case`'s pipeline, a step, the unknowns and the N-field kernel, the drawing window's view/glue/state, its pages and
catalog, as TikZ diagrams in one notation; update them when the structure changes), each scheme traced to its paper, stated choices marked,
and the validation: every case file, coarse, grouped by physics (M; H and M + H; T; T + H; M + T), each group a table
with the literature's values and PFEMlasm's side by side and a figure per case (`fig/cases/`, from
`test/validation/cases/`), then the comparisons without a case file, a table with their references, results and
figures (`fig/validation/` and the Part II figures, refreshed). The fine-resolution results of the old "Comparisons"
section were removed (the user's request). **Whole validation rerun on 2026-11-15** (branch `docs-validation-run`, at
`a335170`): every case file (57 min at 4 threads), `check.jl` (all passed), and every comparison without a case file
(two layers, Liu, Tang's large-strain column at ΔT and ΔT/4, Coombs, the block, Liakopoulos): every recorded number
reproduced (the scripts and their order: `dump/validation/run_all.sh`, git-ignored). Physics combinations are written M + T,
M + H, T + H in the report (the user: "TM or HM are confusing"; THM stays); the code's `"TM"`/`"HM"`/`"TH"` are to be
renamed with the Body/Problem restructure. Update it when a method changes.

**Report:** `docs/report/elastic/report.tex` (LaTeX, `latexmk -pdf -outdir=build`; `build/` ignored), the elastic
results with 7 figures. Its data and figures are reproducible: `dump/results/run.jl` (every case, one session, ~10 min
at 4 threads; bodies and a table to `bodies/`, `results.jls`), `plots.jl` (`fig/`), both `julia --project=../env`;
the figures are copied into `docs/report/elastic/fig/`. New in that run: the column at ν = 0.4999, h = 0.25 does not
converge in 2·10⁶ iterations in the displacement form (mixed: 10,519).

- **Elastic column**, uniaxial strain, `σzz = −ρ₀g(H−Z)` exact for any law (`dump/column/`): L2 error 1.2e-5 / 3.0e-6 /
  7.6e-7 at nz = 8 / 16 / 32, second order.
- **§4.3 block, elastic** (Hencky, E = 1 MPa, g = 10; `dump/elastic/`, figures `elastic_block.png`, `pressure.png`):
  - toe u_x 0.18989 / 0.18975 / 0.18972 m and top-left u_z −0.28866 m at n = 8 / 16 / 32 (10 load steps); DR iterations
    per step ~650 / 1,300 / 2,600;
  - 1, 4 and 10 load steps give the same result to 5 digits (Hencky is hyperelastic, so path-independent);
  - remeshed before every step: toe u_x changes by 5e-5 m (the state mapping's error);
  - ElastoPlasm's DR-MPM (`block()`, h = 0.25, 2×2 points, 10 steps): toe u_x 0.18813 m (0.9% less), top u_z
    −0.28957 m (0.3%); the face and top profiles overlap, base σzz scatters ±1 kPa around PFEM's;
  - ν = 0.49 / 0.499, one load step: displacements converge from n = 8 (0.1%), and the pressure inside an element spreads
    by 0.53ρgh (median) at both ν, against 0.38ρgh at ν = 0.3: no locking, no checkerboard, at least to ν = 0.499. The cost
    is in DR: iterations ×3.7 at ν = 0.49 and ×11.5 at 0.499 against ν = 0.3 (K/G grows). Mixed u–p would remove that,
    and matters for isochoric plastic flow, which these elastic runs do not test.
  - **mixed vs displacement** (`dump/mixed/`, one load step, n = 8; `pressure_mixed.png`):

    | ν | toe u_x displ. / mixed [m] | DR iterations displ. / mixed (outer) | p spread/ρgh median, max (displ. / mixed) |
    |---|---|---|---|
    | 0.3 | 0.18989 / 0.18994 | 667 / 2,671 (8) | 0.38, 0.63 / 0.38, 0.63 |
    | 0.49 | 0.36142 / 0.36175 | 2,449 / 5,277 (10) | 0.53, 1.33 / 0.52, 1.24 |
    | 0.499 | 0.37062 / 0.37101 | 7,635 / 5,824 (11) | 0.54, 1.48 / 0.53, 1.29 |
    | 0.4999 | 0.37154 / 0.37194 | 66,820 / 5,874 (11) | 0.74, 4.59 / 0.54, 1.29 |

    The mixed iterations hardly depend on ν; the displacement form's grow as √(K/G) and its pressure starts to
    oscillate at 0.4999 (element patterns at the toe). At n = 16, ν = 0.499: 15,482 / 11,435. γ at ν = 0.499 (n = 8):
    3G 6,472 (23 outer), 10G 5,824 (11), 30G 6,542 (7), 100G 8,509 (5): 10G kept. Below ν ≈ 0.49 the mixed form costs
    more (each outer iteration restarts the DR's momentum); an inexact inner solve in the early outer iterations could
    cut that, untried. Column (`column_mixed.jl`): σzz error 1.1e-5 (displ. 1.2e-5) at ν = 0.3, 7e-8 at 0.499.
- **Elements, laws, Drucker–Prager mixed** (`dump/elements/run.jl`, ~10 min at 4 threads; `plots.jl`, `fig/fig1–5`;
  the window's screenshots in `dump/draw/`):
  - column σzz error at nz = 4 … 32: T3 first order (0.11 → 0.013); T6, T7, T7straight second order (≈6e-5 → 8e-7,
    within 15% of each other);
  - block toe u_x against T7 at n = 64 (0.189709 m): T3 first order (1e-4 at n = 32); T6 second order and the most
    accurate (1.9e-6); T7 and T7straight equal to 1e-10 m on one load step (an initially straight mesh: only the rule
    differs);
  - ν sweep (n = 8, one step): T3 does not lock on the checkerboard (union-jack) mesh (toe 0.3712 m at ν = 0.4999 against
    0.3715 for T7); its pressure is constant per element and checkerboards between elements. The displacement forms'
    pressure oscillates at 0.4999 (max in-element spread 8.3ρgh T6, 4.6 T7, 4.2 T7straight; mixed 1.3) and their DR
    iterations grow (T7 67k, T7straight 87k; mixed 5.9k for both);
  - curved against straight T7 over 10 load steps: toe u_x 0.189890 / 0.189880 m (n = 8), 0.1897534 / 0.1897490 (n = 16);
  - Hencky against hypoelastic (T7, n = 8, g = 10): Hencky 0.189890 m for 1 … 40 load steps (path-independent);
    hypoelastic 0.19444 (1 step) → 0.19661 (40), converging with the steps, 3.5% above Hencky (a different law at
    3.5% strain, not an error);
  - Drucker–Prager (c₀ = 10 kPa, φ = 20°, a stated choice; n = 8, g = 1 … 5, no remeshing): mixed (trial pressure)
    and displacement agree (toe 0.199 / 0.198 m at g = 5, half the points yielded); at g = 6 neither is accepted
    without remeshing and splitting (`load!` has both).
- **§4.3 block, plastic** (VM, Lode reading c₀ = 20 kPa, Hencky; `dump/block/`), h = 0.5 m:
  - on a fixed mesh, elements invert at the toe from g ≈ 7;
  - with remeshing and splitting, 10 steps → 17 accepted, max u_x 6.03 m, against ElastoPlasm 5.74 m (10 steps),
    the paper ≈ 5.8 m (Fig 17a) and SPH 5.44–5.86 m.
  - same run, ElastoPlasm's DR-MPM: max u_x 6.049 m, against PFEM's 6.035 m.
  - at h = 0.25 m, 10 steps: stopped after 90 min with no step finished (no per-step output); the plastic refinement and
    the load-step series are on hold, while the elastic behaviour is checked first.

## To do (set aside, 2026-11-14)

The user's order: the shared problem description (`docs/api/problem_api.md`, Q1–Q10 decided as recommended) and the
report's cleanup first; then performance, from the survey in `test/validation/perf/README.md` (DR runs at its
theoretical rate, iterations ≈ √κ ln(1/tol)/(2 c_cfl q) within 0–5 %; `residual!`'s element loop is 92–97 % of a run;
Hencky kept as it is, the user's rule). On a branch `perf-dr` from `dev`, each change measured against `dev`
(iterations and wall), results to tolerance, digests regenerated with the reason:
1. **Cheap levers:** `load!` passes the previous `λstart` (a cold power iteration costs 26 residuals, a warm one 3);
   λmax used 8–20 % above the true one, `c_damp = 0.9` costs ~10 %: tighten both (~10–15 % fewer iterations); thread
   the serial loops of an iteration (`update!`, norms, the water operator; whole runs reach 72–84 % at 4 threads
   while `residual!` reaches 85–96 %); run with `-t` = physical cores (8 threads is slower than 4 here).
2. **A better preconditioner than Jacobi** (two-level or aggregation), the real gain: κ ∝ 1/h², so iterations ∝ 1/h;
   estimated 3–10× fewer iterations on fine meshes. Find the published scheme first and add it to
   `../../reference/library/`; prototype on the cantilever (13,500 its/step) and th2_case2.
3. Later: CG/Chebyshev instead of the heavy ball (≤ 15 %), not before 1–2; GPU only long term.

**Open bug (found 2026-11-14, not investigated):** `run_case(block_case())` (h = 0.5, T7, static, remeshed below the
default 20°) stops near g = 6 m/s²: after a remesh, element 566 has `det J < 0` (`fem/geometry.jl:58`). The same at
`a15bfbc`, before the readability refactor. Without remeshing it runs (the report's worked example,
`docs/report/pfem/example/block.jl`).

**Fixed (2026-11-15, `fix-dr-convergence-scale`): a consolidation step whose load vanishes did not converge.** The
coupled solve's scale (`solve!(Δu, B, S, p::PorePressure)`) was the larger of `‖fᵉˣᵗ‖` and the residual at the
starting iterate; with the load near zero (Verruijt's periodic load at `t = t0`) both vanish, the second shrinking with
each Powell–Hestenes iteration (173 → 8 → 0.9 → 0.12 N), while `‖r_u‖` stalls at ~5e-9 N, the round-off of the forces
in balance (the pore pressure's ~400 N on the skeleton). The scale now also takes the pore pressure's force on the
skeleton (`pore_force_norm`); the step then converges in ~5,000 iterations like its neighbours. The 7 digests are
unchanged; `test/testset/hydro.jl` removes Terzaghi's load in one step (without the fix: no convergence).
`hydro/periodic_load.jl` still superposes its constant load (its recorded numbers). The mechanics alone (`relax.jl`)
keeps `‖fᵉˣᵗ‖`: not seen failing there.

**Fixed (2026-11-15, `fix-consolidation-held-displacements`): a consolidation step loaded by held displacements alone
did not converge.** The same cause as the vanishing load's (above): with no force and no pore pressure at the start,
the coupled solve's scale was the residual at the starting iterate, which vanishes after the first Powell–Hestenes
iteration. With the pore pressure's force in the scale it converges (Mandel's undrained step, 8 × 4 T7: 1,447
iterations, `pw = q/2` to 0.02 %). Held displacements now follow a stage's `LoadHistory` in quasi-static consolidation
steps too (`held_increment`, as the mechanics'). Mandel's problem, driven by its plate's settlement, is
`test/validation/hydro/mandel.jl` (20 × 10 T7: ≤ 0.89 % of p0 at c t/a² = 0.01–1, the centre's rise above p0
reproduced); `test/testset/hydro.jl` checks its undrained step.

## Branches

`main` (skeleton) / `dev` (work). Commit only when asked.

## Audit against the papers and FEMTools (2026-11-08)

Read-only audit, each equation matched to a code line (`dump/audit/`). Copies identical to their sources (FEMTools
@ 13837c7, SPHlasm @ 3b154d9). Faithful: Duretz Eqs 14–21 (`dyrel.jl`), Popov Eqs 32, 34 and §3.7 (straight edges,
6-point rule), Zhang 2013 §2.1 (Cremonesi's alpha scheme), Zhang 2017 §5 (UEM steps a–c). Fixed: the mixed pressure
projected the whole pressure, not Popov's increment (Eq 59; von Mises unchanged to round-off, a remeshed Drucker–Prager
block's pressure by up to 34 Pa of 44.5 kPa, positions 5 µm; `dump/audit/mixed_increment.jl`). Documented as stated
choices: α = 1.2 (Zhang used 1.4–1.6), UEM's interpolation (Hu & Randolph 1998 not in `reference/library/`; a linear fit, which
smooths 6/7-point fields), the DR preconditioner (elastic at rest, Duretz: diag ∂r/∂u) and λmax (power iteration,
capped), γ = 10 G_max. Measured: re-straightening T7straight leaves the next step out of balance by 8e-4 (g = 2) to
4e-3 (g = 10) of ‖fᵉˣᵗ‖ on the elastic block (T7 curved: 1e-9; `dump/audit/straighten.jl`); a likely part of the
out-of-balance seen in plastic runs. SPHlasm is no longer a reference for comparisons (the user, 2026-11-08); ElastoPlasm
is, where needed.

## Implicit dynamics (branch `feat-implicit-dynamics`, plan `dump/dynamics/plan.md`)

- **Scheme:** Zhang et al.'s θ-method (2013, Comput Geotech 54:133, §4.1, Eqs 6–9), `Dynamic`, `step!`, `run!`
  (`src/solver/dynamic.jl`): each time step is a static-like problem for `Δu`, `r = fᵉˣᵗ/θ₁ − fⁱⁿᵗ(Δu) −
  ((1 − θ₁)/θ₁)fⁱⁿᵗₙ + M̃(vₙΔt − Δu)/Δt²`, `M̃ = M/(θ₁θ₂)`, solved by the same DR as a load step (`residual!`,
  `solve!`, `relax!` take `dynamic`); `vₙ₊₁ = (Δu/Δt − (1 − θ₂)vₙ)/θ₂`. θ = ½: Newmark average acceleration (no numerical
  damping), the default; θ = 1: backward Euler. Consistent mass (`element_mass`, not lumped: P2 row sums give zero
  corner masses), added to the DR preconditioner and Gershgorin bound. `Body` has a nodal velocity `v`.
- **Time loop:** `run!` holds gravity (ramped over `tg` as ElastoPlasm's `get_spacetime`); adaptive Δt refuses a step
  whose largest nodal increment exceeds `β·h` (Wang & Lei 2023: below the element size; β = 0.1 and `h = √(2·mean area)`
  stated choices), halves it, grows it by 1.25 after easy steps; `relax!(…; admissible)` refuses a converged increment.
  Remesh on the angle criterion as `load!`; velocities through a remesh (`remesh_velocity`): particles keep theirs,
  other nodes take the old field at their position (UEM's nodal counterpart, Zhang 2017 §5); rigid motions exact.
- **Checks:** tests (mass = body mass for every element; θ = 1 with Δt → ∞ equals the static step; free fall exact at
  θ = ½; rigid translation keeps its velocity and kinetic energy; a remesh carries a rigid translation + rotation
  exactly). Column released under gravity (`dump/dynamics/column.jl`, H = 8 m, E = 100 MPa, exact series solution):
  θ = ½ error 6.0 / 1.75 / 0.53% at Δt = T₁/20, /40, /80 (≈ second order), insensitive to nz 8–32, kinetic energy
  conserved; θ = 1 damps (31% at T₁/40). DR iterations per step 54–172, fewer for smaller Δt.
- **Against ElastoPlasm** (`dump/dynamics/compare_column.png`, `compare_slump_h*.png`): the column with GIMP (F-bar off)
  agrees with the exact solution to 3.2% / 1.1% (nz = 16 / 32, against its own material height: MPM fills whole
  sub-cells, 8.125 / 7.969 m); B-splines are wrong on a column one element wide (amplitude 3 vs 4.7 mm) and blow up with
  F-bar (ElastoPlasm's `.claude/bug/known/column-bsmpm-explicit-nan.md`, narrowed). **The elastic slump**
  (`slump_case`, ElastoPlasm's geometry, E = 1 MPa, ρ = 2430, rollers; T7straight h = 1 m; ElastoPlasm 40×10 and 80×20,
  B-splines, std and APIC, no damping, to 20 s): with gravity ramped over 10 s the displacement histories at the toe,
  crest and corner agree in phase and amplitude through the whole run; applied at once, they agree for ~8–10 s and then
  drift in phase (undamped, different resolutions). Static end state (`load!`): toe u_x 1.30 m, corner u_z −1.25 m;
  ElastoPlasm's ramped runs oscillate about it (toe 1.36–1.42, corner −1.25 to −1.35 at 20 s, monitor particles up to
  a sub-cell from the points). PFEMlasm converged in mesh: h = 1 → 0.5 m changes the ramped run's toe at 20 s by
  0.001 m (1.331 → 1.330) and the static toe by 0.001 m; wall time at h = 0.5: 108 s static, 200–220 s ramped, 345 s
  (θ = 1) and 934 s (θ = ½) for the sudden load (adaptive Δt), against ElastoPlasm's 13–28 s at 80×20 (before the cost
  work below).
- **Cost (plan S9, `dump/cost/`, 2026-11-08).** Profile (h = 0.5 m, 9,695 nodes, 1 thread): a residual 4.3 ms at rest,
  ~7 ms moving (the Hencky update's `eigen`/`log`/`exp` dominate); the λmax power iteration restarted from scratch every
  step, 31 residuals, up to 64% of a step at Δt = 0.01. Now: `solve!(…; λstart)`, the power iteration's vector kept
  between steps by `run!` (anew after a remesh); `step!(…; predict=true)`, DR starts from `Δu = vₙΔt` (−15% iterations
  per step), retried from 0 if an iterate inverts an element (the start changes which iterates invert; without the
  retry the plastic slump stalled at t = 0.38 s); `limit = :strain`. Elastic slump, gravity at once, θ = ½, 0–4 s, 8
  threads (`cost_h*.png`, error against Δt = 0.0125 fixed): h = 1 m old code 17.0 s → 10.9 s with the same limit and
  error (0.25%); fixed Δt = 0.05 / 0.025: 1.2% / 0.35% at both h (the error is Δt's, not h's); h = 0.5 m, displacement
  limit 448 steps (old ~880) in 87 s. Some steps near an element close to inverting take thousands of DR iterations.
  On this soft slope (c ≈ 23.5 m/s) the explicit step 0.5h/c is already about the Δt accuracy needs (T/40), so the
  implicit scheme cannot save steps; it stays several times slower than ElastoPlasm (open: see the plan).
- **Cost, option 1 (2026-11-08):** (a) `run!` solves each step to `tol = 1e-6` (`dump/cost/tol.jl`: 1e-9 → 1e-6 cut
  DR iterations 31% and moved the plastic slump's surface by 4e-5 m after 3 s); (b) `residual!` reuses its buffers
  within a solve (3–6%); (c) `stiffness_estimate` and `remesh!`'s mappings threaded, bit-identical (`dump/cost/bitid.jl`;
  a first version raced: the threaded loop assigned `v`, a name the function reassigns later, so the threads shared it);
  (d) `T6StraightElement` (`T6straight`): P2 on straight edges, 3-point rule (exact stiffness and load on a straight
  element, full rank), exact mass (`p2_unit_mass`, the element's mass times the straight P2 matrix). Plastic slump,
  h = 0.5 m, 3 s: T7straight 48 s → T6straight 18 s; 10 s: 448 s (before (a)–(c), T7straight) → 134 s; h = 1 m: 73 →
  20 s; surface against ElastoPlasm 80×20 APIC unchanged (0.27 / 0.28 m at 10 s against 0.26 for T7straight). Tried and
  dropped: carrying the λmax power vector through a remesh (interpolated, it is smooth and the measure came out low: the
  run took twice as long; particle values only: 30 residuals instead of 31). What remains at 8 threads (h = 0.5, flow):
  per remesh (~1 in 3 steps) ~56 ms + a cold power iteration (31 residuals); Delaunay (`triangulate`, ~20 ms for 1,700
  points, serial, no option makes it faster) is 22% of the main thread. ElastoPlasm's 80×20 plastic stage: ~6 s.
- **T6straight and locking** (`dump/block/locking.jl`, `locking_h0.5.png`): the §4.3 von Mises block (isochoric plastic
  flow), quasi-static, 10 load steps, remesh below 20°, h = 0.5 m: run-out 6.044 m (T6straight), 6.033 (T7straight,
  displacement), 6.073 (T7straight mixed, Popov et al.'s); the same shear bands and smooth pressure (element-mean jump
  across edges 12.2–12.6% of the mean in all three, a gradient on coarse elements, no checkerboard). No locking at this
  resolution. Cost, quasi-static: T6straight 351 s, T7straight 136 s, mixed 746 s, though T6straight's accepted steps
  took fewer DR iterations (120k against 164k). The difference is in the load steps not accepted (`verbose_*.log`):
  a step too large for T7straight inverts an element after 900–14,000 iterations and is split at once (one stall to
  `itmax` in the run); on T6straight it rarely inverts (once) and stalls to `itmax` instead (nine times, 200k each,
  ~2M iterations wasted against 120k accepted). Accepted steps take at most 11k (T6straight) and 14k (T7straight)
  iterations, so `itmax = 40_000` splits sooner: same run to the bit (6.044 m, same steps and iterations), 477 → 122 s
  (one run each; the first 200k run took 351 s, so wall times vary by ~30%). Why it stalls (`diag_stall.jl`,
  `diag_hist.jl`): not a hidden inversion (after 30k iterations of the refused step 6 → 7, `det(I + ∇Δu)` ≥ 0.22 on 66
  points per element), but the material sliding: the residual falls to 0.03 of its start, then jumps to ~30 times it
  between 2,000 and 3,000 iterations and stays there, while the accepted half step's falls steadily to 6e-9. T7straight
  overshoots alike but inverts an element first. Hence two defaults in `load!` (stated choices): the cap `stall = 5`
  times the most iterations an accepted step took, and `diverge = 10` (`solve!` stops once `‖r‖` exceeds 10 times its
  start). Same runs to the bit (accepted steps and iterations); refused steps now stop after 700–16,000 iterations.
  Wall time with both (cap 200k before): T6straight 477 → 68 s, T7straight 185 → 90 s, mixed 746 → 345 s.
- **Coombs' elastic column, convergence** (`test/validation/mechanics/coombs_column.jl`, `coombs_figure.jl`, `coombs_convergence.png`; test
  in `runtests.jl`): Coombs et al. (2018, CMAME 333, §4.1), 50 × 2 m, E = 1 MPa, ν = 0, ρ₀ = 80, g = 10 in 50 load steps,
  rollers, one cell across (a stated choice), error Eq 44 over the quadrature points. T3 converges at h¹ and matches
  their Q4 (read off Fig 4(i): 0.139 against ~0.15 at h = 25 m, ~20% below at h = 0.78); T6, T6straight, T7 and
  T7straight at h², 8–9× below their Q8 at every h (same slope; not explained: serendipity Q8 against complete
  quadratics, or where they evaluate the error). Quadrilateral elements were considered and dropped (the user's
  decision): no PFEM reference in `reference/library/articles/pfem/` uses them (Delaunay and alpha shapes give triangles; ESPFEM2D's three quads
  per triangle are smoothing cells).
- **Case files for the tests** (`test/case/`, asked for by the user: reproducible and editable by hand or in the window):
  `slump/slump_case.toml` (`slump_case()`: Drucker–Prager, plots on; its options equal `slump_case()`'s, tested), `column/column_case.toml` (Coombs' column held by its
  sides, T6, ~100 elements) and `column/column_groups_case.toml` (the same held by three roller groups). The tests read
  only the files (written once from code; a comment header says what each is): the column's error 1.74e-6 (128 T6, a
  Delaunay mesh), and sides and groups giving the same held nodes and stresses bit for bit.
- **Groups of nodes** (branch `feat-node-groups`): picked on the Boundaries page (first the Mesh page) of `draw_case` (a click: the nearest vertex,
  `Spot`; a drag: a box, `Block`, or a lasso, `Polygon`), stored as shapes in `Layout.groups` with their kind in
  `Settings.groups` (`[[group]]`, `[settings.groups]`); kinds `free`, `roller`, `fixed` (`get_group_kinds`, the sides'
  kinds and colours; a roller slides along x if its nodes spread wider in x than in z, else along z; first `fixed x`/
  `fixed z`, the user asked for roller/fixed, the direction implied by the nodes; `free` added with the Boundaries page).
  `case_groups` finds the vertices (`PFEMDraw.group_members`, the window's rule); `Body.member` keeps each particle's
  groups (bits) through every remesh (an added particle in the groups both its edge's ends are in), `Body.held` each
  group's components. `node_fixed`: a node in a group takes its groups' components (combined) **instead of** its
  sides', a node in none its sides' (edge and bubble nodes: the groups all their vertices share), so a `free` group
  frees part of a held side (the user's choice, asked with the example of a fixed base freed over x ∈ [0, 4] m). Last
  group wins was proposed and dropped: at the corner of a wall's and a base's roller groups it would free one component.
  Until the Boundaries page groups only added to the sides (OR). The remesh uses the same rule (`vertex_held`) for
  smoothing and for which particle of a close pair stays. Checked by Coombs' column held by three roller groups instead of its sides: the same held nodes and stresses,
  bit for bit (T3, T6, T7). Only boundary nodes can be in a group (`PFEMDraw.boundary_vertices`: a vertex of an edge
  of one triangle; the window and `case_groups` alike, a click takes the nearest boundary node within the snap radius, else clears the pick), asked for by the user:
  a node held inside the material is no boundary condition. That test found the first rule wrong: with pins per particle, the diagonals' middle nodes,
  between the two walls' rollers, were held in x. The user chose that a group follows the material.
  `check_case` refuses an unknown kind, a group missing the values its kind needs (`get_group_values()`: one table, read
  by `check_case` and `case_groups`; until 2026-11-13 a `traction` group without `tx`/`tz` passed the checks) and a
  roller picked by a click (one node), without meshing; a box or lasso
  roller holding one node is found only by `case_groups`, when the body is built (the checks do not mesh). Tested
  through a remesh that adds particles (a strip stretched twice: midpoints between two members join the group, between
  two groups none) and drops one (the survivor keeps its group). Open: a held particle that a remesh leaves inside the
  material stays held; the drop rule keeps the particle with more held components, so on a tie between two groups one
  group loses that particle; a roller's direction from an L-shaped or square pick is arbitrary.
- **Boundaries page** (branch `feat-boundaries-page`, asked for: the conditions were split between Physics (sides) and
  Mesh (groups), "non-trivial to see which node has which bc", no `free`): PFEMDraw's `BoundariesPage`
  (`lib/PFEMDraw/src/pages/boundaries/`), after Mesh, holds the sides' kinds (gone from Physics when the window has
  this page) and the groups (gone from Mesh, whose drag pans again), with its own Generate mesh. The host's hook
  `boundary(case, mesh)` (`boundary_preview`: each vertex's held components by `node_fixed`'s rule) gives every
  boundary node's condition, drawn by symbol with a white halo: free a grey ring, a roller a purple bar along the
  component held (across the boundary: a bar along it vanished into the wall's line), fixed a red square; the panel's
  legend counts each. A side change no longer makes the mesh stale (`case_key(e; sides=false)` for the mesh). Tabs
  sized to their labels (six pages cut them). Checked offscreen and natively (cocoa, dark mode):
  `dump/groups/shots_boundaries.jl`.
- **Physics and stages** (branch `feat-workflow-stages` off `feat-hydro-thermo`, 2026-11-11; asked for: "a problem is a
  mechanical, thermal or hydro one; then it is solved in one or more stages, static or dynamic", the user to compose
  them, and options grouped by meaning). Replaces the run setting `analysis` (below), whose names hid stages
  (`dynamic` = elastic load steps, then dynamics).
  - **The problem's physics** (`case_physics`: letters in the usual order, `M`, `TM`, `HM`, `THM`, `T`, `H`): options
    `mechanical.status` (new, default on; off: a rigid body), `thermal.status`, `hydraulic.status` (renamed from
    `hydro.*`, `mechanics.*`, the user's choice of the THM words; `check_case` refuses the old sections). The **Physics
    page** (asked for: "the Zone, and then Mechanical, Thermal and Hydraulic subsections, that can be simply checked or
    not, with physics unrolling when checked"): the zone and its shared values (ρ₀, n₀: always shown, the user's
    choice), then the catalog's `sections`, each a check box (its `*.status`) unrolling its options (`material.*` under
    Mechanical) and the zone's values of that section (a field's `section`). Which physics may be on together is the
    solvers' (the user: "define possible combination at the solver level, not the interface"):
    `physics_combinations()` derives them from `get_stage_solvers()`, the catalog carries them (`combinations`), the
    page refuses a switch to another set with a message (THM today). `hydraulic.drained` on the **Boundaries page**.
    Options keeps the numerics (`mesh.*`, `solver.*`, `plot.*`).
  - **Periods** (`settings.sequence`, TOML `[[settings.sequence]]`, each with its table `[settings.sequence.steps]`;
    `case_periods`, `period_option(case, p, key)`, `"steps.dt"` for a steps' key), run in order on one body, time
    running on across periods in time; each period an `analysis`: `static` (an equilibrium: load steps, no time: T and
    `pw` unchanged), `quasi-static` (in time, every physics evolves, no inertia), `dynamic` (with inertia); `elastic`
    (plasticity off over it, the slump's start), `duration` (was `t_end`), `ramp` (the first period only); its steps
    `load_steps` or `dt`. None written: one static period. `run.G` stays case-wide. Edited on the window's **Workflow
    page** (a period per box; add, remove, move). Older files (`run.stage`, `run.steps`, `[settings.time]`) are
    refused.
  - **`get_period_drivers()`** (was `get_stage_solvers`; the notes below are of its time), `(physics, analysis)` → a runner `(case, B, stage, t, ctx; kwargs…) -> (result, t)`:
    M static `load!`, quasi-static/dynamic `run!(inertia)`; TM the same (static with T frozen, in time
    `run!(thermal)`); T quasi-static `heat!`; HM quasi-static/dynamic `consolidate!(dynamic)` (then first stage only: it
    applies its load from rest; not checked from a loaded state; allowed after another period since the audit of
    `refactor-evolves`); H quasi-static `darcy!` (wired, untested). Anything
    else `check_case` names as "not yet" (THM, static HM, static T or H: "nothing evolves"). `run_case` runs
    `check_case` first (throws on an error), returns `(B, results)`, one result per stage; `kwargs` go to every
    stage's solver.
  - `check_case` refuses the old `run.analysis` (not silently ignored); every case in `test/case/` and `block_case`/
    `slump_case` rewritten; `boundary_preview` returns `(; held, kinds)`, the other conditions (force, traction,
    temperature, convection, drained) drawn as diamonds on the Boundaries page.
  - PFEMDraw: a catalog `Field` has a `page` (`options`/`physics`/`boundaries`) and a `section`; the catalog has
    `sections` (`key`, `label`, `switch`) and `combinations`; `switch_section!`; `show_if` may list several
    conditions, any of them (`meets`); the catalog's `stage` fields; `Values`' stage edits (like the run settings,
    not undo steps); option rows shared by three pages (`option_groups`, `OptionGroups.qml`, the row calls moved to
    `frame_calls`); option rows follow their `show_if` (they were always listed).
  - Verified: the old analyses run as stages (`dump/workflow/regress.jl old|new|compare`, `-t 1`: every case and
    each old kind incl. heat, thermal, consolidation): all 11 runs bit-identical (every state array) with equal DR
    iteration counts; suite 265/265; PFEMDraw's tests; the pages
    offscreen (`dump/workflow/shots.jl`, `shots/`). Not done: frames tagged with their stage (`Frame` unchanged).
- **Static or dynamic analysis** (superseded by "Physics and stages" above; asked for, run setting `analysis`): `static`, the load steps (`load!`); `dynamic`, the
  load steps elastic, then `run!` from that state for `t_end` from `Δt = dt` (also the largest), adaptive, `limit =
  :strain`, `β = 0.05`, plastic as `material.behaviour` (the plastic slump's recipe; the user chose starting from the
  static state). `run_case` returns `(B, its)` or `(B, (; load, dynamic))`; `plot_steps` titles and names time steps
  (`time_<k>.png`). Tested on a short elastic block (T3, 0.1 s), not yet on a full plastic run from the window.
  `slump_case` (and `test/case/slump/slump_case.toml`) sets `t_end = 5` s, ElastoPlasm's `tep`, and `dt = 0.05` s; the
  catalog's defaults (1 s, 0.05 s) are generic. `slump_case` is plastic Drucker–Prager by default (asked for; it was
  elastic): the `dump/` scripts that relied on the elastic default now pass `plastic=false`. Plastic, its analysis is
  `dynamic` by default (elastic, `static`): statically the slope has no equilibrium under full gravity, so a static
  plastic run stalled near g ≈ 3.4 m/s², splitting steps without end (the user's report, "before, it worked perfectly",
  after the plastic default; the default slump since: 10 elastic load steps of ~1,900 iterations, then flow).
  Demo (`dump/groups/footing.jl`), quasi-static von Mises block (h = 0.5, T7straight), both failed: a fixed footing on
  the top stops converging at g ≈ 8.33, a fixed base patch x ∈ [0, 4] m at g ≈ 6.69 (also with `diverge=Inf` and a
  200k cap, so not the new stop). Not investigated: likely the shear concentrating without bound where pinned and free
  particles meet, so that no quasi-static equilibrium exists there; the implicit dynamics (`run!`) may get through.
- **Plastic slump (`dump/plastic/`)**: `slump_case(; plastic=true)`, Drucker–Prager c₀ = 20 kPa, φ = 20° (base 7.5°), no
  softening (ElastoPlasm's default softens with a nonlocal regularisation PFEMlasm lacks); elastic static state
  (`load!`), then `run!` with plasticity, displacement formulation (mixed took ~5× the DR iterations), remesh below 20°,
  strain limit β = 0.05, θ = ½, 10 s. ElastoPlasm (`ep_slump.jl`): its elastic stage (ramp 10 s, damping 0.1, ends at
  rest), then `elastoplastic!` without damping, Hp = 0, nonlocal off, B-splines + F-bar, std and APIC. Agreement
  (`compare.png`): the surface's RMS difference from ElastoPlasm 80×20 APIC is 0.11 / 0.32 / 0.25 m at 2.5 / 5 / 10 s for
  PFEMlasm h = 1 m, against 0.57–0.73 m for ElastoPlasm's own 40×10; height at the left wall after 10 s 5.58 m (PFEMlasm),
  4.93–5.03 (EP 80×20), 3.98–4.38 (EP 40×10). The outer shape barely changes from h = 1 to 0.5 m; the shear bands
  narrow with h (no length scale), peak ϵp 3.6 → 8.0 (`final_state*_h*.png`). Wall time of the plastic stage: 73 s
  (h = 1, 800 steps), 448 s (h = 0.5, 1,179 steps, 64 DR iterations per step), against ~6 s for ElastoPlasm 80×20.

