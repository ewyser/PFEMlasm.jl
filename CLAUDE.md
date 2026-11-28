# PFEMlasm.jl — notes for Claude

The particle finite element method (PFEM) for geomaterials, solved by dynamic relaxation (DR): Lagrangian particles,
a body-fitted triangle mesh of them, remeshed by Delaunay + alpha shape. Mechanics (M), heat with freezing (T), pore
water (H), and the couplings M + T, M + H, T + H.

This file holds the current state and the rules only. History is in git and in the report
(`docs/report/pfem/report.tex`, Part III and its history section); do not let this file grow into a log.

## Rules

- Commit only when asked; Conventional Commits; `main` (skeleton) / `dev` (work), a branch per change.
- Every numerical choice cites a source; one without a source is marked "a stated choice" (in code and report).
- Papers: `../../reference/library/` (`articles/<topic>/`, `books/<topic>/`, `theses/`, `benchmarks/`;
  `author-etal-year-keywords.pdf`); unsorted ones in `../../reference/raw/`. Look there before citing from memory.
- Conventions (as ElastoPlasm): `T2` the float type; pressure positive in compression; temperatures in K; `T2(…)`
  literals, `function … end`, docstrings with `# Fields`; scratch output under `dump/` (ignored, not reproducible).
- **Copy only**, no dependency on ElastoPlasm, SPHlasm or FEMTools.jl. Copied files keep their first-line provenance
  header and stay verbatim (changes marked `PFEM:`): `src/constitutive/` (SPHlasm @ 3b154d9),
  `src/fem/{elements,shape_functions,integration_points}.jl` (FEMTools.jl @ 13837c7), `lib/PFEMDraw/` (EasyDraw.jl
  @ 7cca3ad, a package of its own, `Pkg.develop`ed by path).
- After a Makie extension change, restart Julia (Revise breaks it).
- Exports: the user's API only (describe, discretize, sequence, solve, look at, cases); tests and scripts import the
  rest by name (`using PFEMlasm: x`). Docstrings: the signature, a short plain paragraph, `# Fields`; no history.

## Checking a change

- Suite: `julia --project -t 4 test/runtests.jl [areas]` (areas: `mesh mechanics dynamics hydro thermal cases docs`;
  `docs`: every field of the data model's types described under its docstring's `# Fields`).
- Digests (whole runs, every frame's arrays): `julia -t 4 --project=test/validation test/validation/digest.jl`; read
  the exit code. A refactor must be digest-identical; a digest that moves is explained (what, how much, why) in the
  commit, and the reference saved again.
- Quick validations: `julia --project=test/validation test/validation/check.jl` (numbers in `expected.toml`).
- Published comparisons: `test/validation/` (its README lists each, its case file and recorded result).
- Test figures: `PFEMLASM_TEST_FIGURES=1 julia --project=test/validation test/runtests.jl` → `test/figures/`.

## The model (where things are)

Load order, a strict stack: `constitutive` → `continuum` → `fem` → `solver` → `pfem`, `post` → `case`.

- What and how (`docs/design/simplify-data-model.md`): the body, `Continuum`, and how it evolves, `Evolution`, each
  described, then made numerical (`discretize`: in space; `sequence`: in time); `solve!(D, S)` runs one on the other.
- `src/continuum/`: no mesh. `Continuum(; space, material, fields)`, `Evolution(periods)`.
  - `Space(; L, zones, tol)`: domain, named zones. Conditions name their own places (`Place`: a side `:bottom`, a
    shape, `Region(f)` in scripts, `Inside(shape)`).
  - `Material(; skeleton, water, ice)`: `Skeleton(; ρs, n, deforming, mechanical, thermal, hydraulic, freezing)` by
    zone via `ByZone`, its parts `MechanicalSkeleton`, `ThermalSkeleton`, `HydraulicSkeleton`, `Freezing` (`nothing`:
    not given; a field present needs its part), `Water`, `Ice`.
  - `Fields(; u=0, T, pw)`: the fields the body has, each its initial value (a number, by zone, `Hydrostatic`, `Linear`,
    a function).
  - `Period(; duration, inertia, plastic, loading=Ramp | History, conditions, evolves)`: no `duration` = an
    equilibrium; `conditions` (`Conditions(place => what…; G)`, typed, `conditions.jl`; on a side `Free`/`Roller`/`Fixed` a wall,
    any other the material that started there) or `nothing`: those before.
- `src/fem/`: elements (`T3`, `T6`, `T6straight`, `T7`, `T7straight`; traits `has_pressure`, `is_straight`),
  `TriMesh`, `FiniteElements` (∇N, dΩ, xq per quadrature point), `discretization.jl` (meshing the zones).
- `src/solver/`: `discretize(C; element, elements | h, min_angle, mixed)` → `Discretum` (the solution, no settings):
  `mesh`, `state` (`ϵ, τ, ϵp, J` at points), `properties` (material per point; `set_properties!`), `unknowns` (a
  `NamedTuple` of the body's fields: `u` a `MechanicalUnknown`, `T` and `pw` vectors), `particles`
  (`spacing`, `member` bits, `places` behind them: a place's bits set when first met, `place_bits!`),
  `continuum`, `mixed`, `progress` (`t`, `load::LoadReached`, `conditions` in force, `interrupted`).
  `sequence(E; steps, options…)` → `Sequence` (a `Solver` per period: its steps and its options by name, those
  not given the kind of step's defaults, resolved by `solve!`, `period_plan`);
  `solve!(D, S; after, from, verbose, progress)` (`monitor(points)`, an `after`): each period with its conditions in force
  (`conditions_in_force`), equilibria by `load!`, periods in time by `run!` (one time loop; a step function per kind,
  `time_step(Val(kind), D, r)`: `mechanics`, `consolidate`, `heat`, `darcy`, `thermo_flow`);
  `after(D, LoadStepReached | TimeStepReached)`. The low-level functions take the conditions (`conditions=`), by
  default those the body stands under (`standing`, `stand_under!`); `relax!`'s `coupled` the physics of the field
  relaxed with the displacement (a `ThermalPoints` or a `HydraulicPoints`). Each step relaxed by `dyrel!(fields)` (Duretz et
  al. DR, Jacobi diagonal, λmax by power iteration); mixed P2+/P1disc by Powell–Hestenes (Popov et al. 2025 trial
  pressure). Defaults: `get_solver_defaults()` only.
- `src/pfem/remesh.jl`: smoothing, removal, insertion, alpha shape (α = 1.2, stated), state mapped by the UEM;
  properties to the nearest old point.
- `src/case/`: case files (TOML, `test/case/`, written by `make_cases.jl`, `make_th.jl`), by part: every key's first
  part (`material.mechanical.E`, `fields.T`, `evolution.G`, `discretization.element`, `sequence.dt`, `output.every`),
  PFEMDraw's file one table per part (`[space]`, `[material.zone.<name>]`, `[[evolution.period]]`, …);
  `test/case/convert.jl` converts a file before 2026-11-20. `case_continuum`, `case_conditions`, `case_evolution`,
  `case_sequence`, `check_case`, `run_case`, `draw_case` (PFEMDraw window), `set_option!`. Strings only at this edge
  (`get_condition_kinds()`).
- Data-model diagrams, by reflection: `PFEMLASM_QUIET=1 julia --project docs/datamodel/make.jl` (`datamodel.md`,
  `datamodel.html`; `reflect.jl` shared with the `docs` tests); the report's data-model figure by
  `docs/datamodel/tikz.jl` (`fig/datamodel.tex`: layout placed there, fields read, every arrow checked to be a field;
  rerun after a data-model change). Report diagrams in the style of its Fig. 15 (`fig:sol-flow`).
- `src/post/`: quantities (`get_quantities`, `available_quantities`), `record_frames` (JLD2 `Frame`s: the discretum's
  mesh, state, unknowns, `t`, gravity, load factor, step), Makie extension (`video_window`, `animate_frames`).

The method, every scheme and its source: `docs/report/pfem/report.tex` (`latexmk -lualatex -outdir=build`), with
"How the equations are solved" in `solution.tex`. Keep its Part III and its variables section current when a
structure changes.

## Open

- **Pending:** the full validation rerun at the final code on an idle machine (with cost per run), the report's
  implementation-environment section (needs: is the code public, licence?), figures redrawn (K on axes, Figs 10–11
  legends); `solution.tex` read line by line against the code.
- **Data model:** conditions per period in case files (a case gives its conditions once, for the first period).
- **Bugs:** `run_case(block_case())` inverts an element after a remesh near g ≈ 6 (fine without remeshing).
- **Cost:** DR iterations ∝ 1/h; a better preconditioner than Jacobi is the main lever (find the published scheme
  first). Cheap levers: warm λmax start across load steps, tighter λmax/`c_damp`, threading the serial loops.
- **Robustness, unexplained:** Juel et al. §5.3 extreme compression; Tang's cyclic box stalls after 0.3 s; Hidano's
  unsaturated slope stops at 340 s (`docs/unsaturated/README.md`); out-of-balance after a remesh of straight elements
  (`straighten!` suspected); element-scale oscillations at a thaw front.
- **Not implemented:** Perzyna viscosity / an internal length (shear bands mesh-dependent; the tension cap stops the
  slump), THM step, remeshing in consolidation, random fields for `set_properties!`.
