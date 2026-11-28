# Simplifying the data model: a design note

Branch `design-simplify-model`, from `dev` at `17a928e`. Decided with the user on 2026-11-18; nothing is changed in the
code yet. The figures, in the report's Fig. 15 style, are in `data-model-before-after.pdf` (from
`data-model-before-after.tex`: `latexmk -lualatex -outdir=build data-model-before-after.tex`):

- **Fig. 1, before**: the report's data-model figure, generated from the code at `17a928e` (`tikz.jl`); what goes in red.
- **Fig. 2, after, the schematic**: the idea. Drawn by hand, valid as long as the design is.
- **Fig. 3, after, in detail**: the fields of Fig. 2's parts. Provisional ("The figures", below).

## What is kept

- Plain data, checked when made. The descriptions (geometry, material, fields, evolution) know no numerical method.
- What is solved is strict: no field that does not exist.
- The material is fixed for a run; a period changes only the conditions (Phase 3 of the 2026-11-17 audit).

## Where the model stands

28 types (`docs/datamodel/datamodel.md`), about 2,900 lines in `src/continuum/` and the solver's model files. Six
problems, each answered by a part below:

1. **The conditions are in four places**: `Physics.conditions` (at the start), `Period.conditions` (a change),
   `D.physics` (a whole `Physics` rebuilt by `with_conditions` to hold those in force, read 33 times, every read
   `.conditions` or something that never changes) and `Progress.conditions` (those the load was reached under,
   compared by identity). Parts 1, 2.
2. **The fields are three things kept apart**: which the body has (`Physics.fields::Unknowns`), their initial values
   (`Time.initial::Initial`, which must agree with the former), which evolve in a period (`Period.unknowns`); their
   values three slots `D.mechanical`, `D.thermal`, `D.hydraulic`, each `Union{…,Nothing}` (42 `=== nothing` tests in
   `src/`). Part 3.
3. **The frames are a second data model**: `Frame` copies the discretum's arrays into fields of its own, kept in step
   by hand, a field the body has not recorded as zeros, the kind of step told by a `NaN`. Part 5.
4. **The numerics are in three places**: the steps given to `discretize` and kept by the discretum, the `Solver`'s 25
   options (each `nothing` until a kind of step resolves it), and the `Problem` pairing solvers to periods, with
   nothing of its own. Part 6.
5. **The material is mixed and in two places**: one `Skeleton` of 17 fields for the three fields' parameters, read
   again after `discretize` (`initial_state!`, `discretize.jl:146–147`), beside the points' `Properties`, which
   repeats ten of its names by hand. Part 7.
6. **A condition on a place is written three times**, joined by a string: a `Group("top", Block(…))` in the `Space`, a
   `GroupCondition("top", …)` in `Conditions.groups`, the sides in a list of their own (`Conditions.sides`); five
   readers sort them back out. Part 8.

A period also says how its load varies in two exclusive ways, `ramp` and `load` (part 4), and the case files mix the
analysis with the numerics (part 9).

## The proposal: what and how

What (the body) and how (its evolution), each described, then made numerical by a function named for what it decides
(Fig. 2):

| | what (the body) | how (its evolution) |
|---|---|---|
| described by | `Continuum(; space, material, fields)` | `Evolution(periods)` |
| it holds | where it is (`Space`), what it is made of (`Material`), the fields it has and their initial values (`Fields`) | the periods: duration, inertia, plastic, loading, conditions, the fields that evolve |
| made numerical by | `discretize(C; element, h, mixed)`: in space | `sequence(E; steps, relaxation, control, remeshing)`: in time |
| into | `Discretum` (refers to `C`): `mesh` ← `space`, `properties` ← `material`, `unknowns` ← `fields` | `Sequence` (refers to `E`): a `Solver` per period |

`solve!(D, S)` runs the one on the other; a run is recorded as `Frame`s, by `after`.

```julia
C = Continuum(; space=Space(; L=[1.0, 1.0], zones=[…]),
                material=Material(; skeleton), fields=Fields(; u=0, T=273.15))
cond(uz) = Conditions(:bottom => Fixed(), :left => Roller(), :top => Displacement(; uz); G=0.0)
E = Evolution([Period(; conditions=cond(-0.01)), Period(; duration=3600.0, conditions=cond(-0.02))])
D = discretize(C; h=0.05, mixed=true)
S = sequence(E; steps=[LoadSteps(10), TimeSteps(; Δt=10.0)])
solve!(D, S; after=record_frames("dump/frames.jld2"))
```

- **The numerics in two places, by when a choice must be made.** The choices in space make the unknowns (`mixed` adds
  the pressure's), so they are fixed with the discretum. Those in time change nothing of what the discretum is: the
  same discretum can be run again with a smaller step or a tighter tolerance.
- **The discretum holds the solution, never settings.** Going on from where a run stopped is another call,
  `solve!(D, sequence(E2))`: no `extend!`, no evolution kept in the discretum (`D.continuum.time` today).
- **Names.** `Discretum`, not `Discretization`: it pairs with `Continuum`, both name the thing (the act is
  `discretize`). `solve!`, with the bang: it changes the discretum.
- **Words.** The continuum has **fields** (what the body is described by); the discretum has **unknowns** (their
  values at the nodes, what a step solves for); **state** is `D.state` only (`ϵ`, `τ`, `ϵp`, `J` at the points, its
  history); the discretum as a whole holds **the solution**.

## The parts, in the order of work

Five branches, each from `dev` and merged before the next; six after them (the digests' tuple, the
frame's progress, one reading of the places, a function as a place, the solver's path, the words). Each is digest-identical ("The method", below).

| branch | parts | what |
|---|---|---|
| 1 | 1–5, and 6's call | the body and its evolution: they rewrite the same constructors (`Physics` → `Material` + `Fields`, `Time` → `Fields` + `Evolution`); apart, every test and the case reader would be rewritten twice. With part 6's call (`sequence`, `Sequence`, `solve!(D, S)`, the steps out of `discretize`; the user, 2026-11-19): without `Time` in the continuum the periods reach the solve only through it |
| 2 | 6, the solver | the `Solver`'s groups (`Relaxation`, `StepControl`, `Remeshing`), resolved at `solve!` (the user, 2026-11-19); the steps into it; output with the call |
| 3 | 7 | the material: `ρs`, `n`, `deforming` the skeleton's own (the user, 2026-11-20); `Properties` kept flat |
| 4 | 8 | places: after part 1, the places resolved where the sequence meets the discretum; `Inside(shape)` for a place's every point, the thermal and hydraulic conditions still picked at x − u, no function places yet (the user, 2026-11-20) |
| 5 | 9 | case files: last, once the structure they mirror is in place; PFEMDraw's keys and file by part, its `Settings` keeping its categories (the user, 2026-11-20) |
| 6 | 5's digest | the digest's frame tuple: the frame's own arrays, the references saved again (the user, 2026-11-20) |
| 7 | 5's frame | the frame's progress: its time, gravity and load factor only (the user, 2026-11-20) |
| 8 | 8's bits | the thermal and hydraulic conditions read the particles' bits, as the mechanical ones (the user, 2026-11-20) |
| 9 | 8's functions | a function as a place, `Region(f)`, in scripts (the user, 2026-11-20) |
| 10 | the solver's path | readability (the user, 2026-11-25): a flat `Solver`, a step function per kind, `T` and `pw` plain vectors, one `coupled` argument |
| 11 | the words | readability (the user, 2026-11-28): docstrings in plain sentences, no history in the code, one name per idea, the exports the user's API |

### 1. The conditions are the evolution's only

- `Continuum(; space, material, fields)` holds nothing that changes. `Time` goes: its initial values into `Fields`
  (part 3), its periods into the `Evolution`.
- A period gives its conditions, or `nothing` (unchanged). An evolution's first period without any keeps those the
  body stands under (part 2), so a later sequence starts where the last one stopped.
- The conditions in force are `conditions_in_force(D, E, k)`, read, not copied.
- The check that a condition is for a field the body has moves from the `Continuum`'s constructor to `solve!`, where
  the sequence meets the discretum.
- Removed: `Physics.conditions`, `Discretum.physics`, `with_conditions`, `physics_in_force`.

### 2. The load the body stands under

- `Progress(; t, load, interrupted)`, with `load = LoadReached(gravity, factor, conditions)`: what the body is in
  equilibrium with, the conditions **by value**, read by the next sequence's ramp and held increments
  (`hold_period_start!`, `held_increment`). It replaces `Progress.conditions`, compared by `===`.
- Facts about the body only: no `solved`. A count of a sequence's periods means something only beside that sequence,
  which the discretum does not hold. `solve!` returns how far it got; going on after an error is
  `solve!(D, S; from=k)`; `interrupted` stays, to refuse a body an error left part way.

### 3. The fields

- The continuum in three parts, one job each:
  - `Space`: where it is (the geometry, the zones).
  - `Material(; skeleton, water, ice)`: what it is made of. `Physics` renamed: without the conditions (part 1) and
    the fields it holds only the material, which its name should say.
  - `Fields(; u=0, T=273.15, pw=Hydrostatic(; surface=5.0))`: the fields the body has, each with its initial value. A
    type of its own, checked when made (only `u`, `T`, `pw`; each value valid). `Initial` goes, and with it the check
    that an initial value is for a field the body has: the one cannot be without the other.
- **Initial values: typed profiles first, a function as the escape** (decided). A number, or by zone, as today;
  `Hydrostatic(; surface, g=9.81)`, `Linear(; at, value, gradient)`: plain data, checked when made, writable in a case
  file, drawn in the figures; a function `x -> …` in scripts for anything else, used once by `discretize`, never kept.
- **The gravity a hydrostatic start assumes.** `G` stays a condition (a load: ramped, can be off), so the continuum
  does not see it. `Hydrostatic` carries its own `g` (the default, 9.81 m/s², a stated choice), and `solve!` refuses a
  hydrostatic start under another first-period `G`.
- The check across the continuum's parts (`pw` needs `Water`; freezing needs `Ice` and the skeleton's freezing curve)
  is the `Continuum` constructor's, the one place that sees all three.
- The fields that evolve over a period: `Period(; evolves=(:T,))`, by default all the body's; a subset of them,
  checked by `solve!`.
- Their values: one container, `D.unknowns`, a `NamedTuple` of the body's fields exactly
  (`(; u=MechanicalUnknown(u, v), T=ThermalUnknown(T))`). No `nothing` slot: the strict rule by construction.
  `haskey(D.unknowns, :pw)`, or dispatch, for the 42 tests.
- **Dispatch on the three concrete types** (decided). They differ in where they live (every node for `u`, the
  vertices for `T` and `pw`), how a remesh carries them, whether they have a rate: each a method beside its type, as
  the elements' traits (`has_pressure`, `is_straight`). `AbstractUnknown` (singular: one each) owns the interface
  (`lives_at`, `remap!`, …) and bounds `D.unknowns`; its constructor checks each key against its type.
- `initial_state!` sets the unknowns' initial values, not `D.state`: renamed `initial_values!`.
- Removed: `Unknowns`, `Initial`, `Physics`, `D.mechanical/thermal/hydraulic`. Cost: every reader of the three slots
  (mechanical changes), the case reader, a type parameter on `Discretum` for its fields.

### 4. One way to say how a load varies

- A `Period` has `ramp` (the gravity and the forces rising over so many seconds) and `load` (a `LoadHistory` factor),
  exclusive of each other: one field, `loading = Ramp(10.0) | History(t, f) | nothing`, says it once.
- `Period.plastic` stays, documented as the one material switch of the evolution (a modelling step: the initial
  stress found elastically, then let yield).

### 5. Frames: a snapshot of the solution

- `Frame(mesh, state, unknowns, progress, step)`: the discretum without its properties, particles, continuum or
  settings, made of its own types (`State`, part 3's unknowns, part 2's `Progress`). A field is added once.
- The quantities read `F.state.τ` and `F.unknowns.T` as `D.state.τ` and `D.unknowns.T`: `as_frame` goes.
  `available_quantities(F)` follows `keys(F.unknowns)`, so a plot or the video window offers `T` only for a body that
  has it (the open item "frames recording which fields exist").
- The step typed, not `NaN`: `after(D, step)`, `step::LoadStepReached | TimeStepReached` (its number; not to be
  confused with part 6's `LoadSteps`, `TimeSteps`, the settings). The time and the load reached come from
  `D.progress`; a frame's title by dispatch on the step's type.
- The unknowns stored whole (`v` and the mixed pressure with `u`): a stated choice, the simplest (one shape), and
  smaller than the arrays at the points (`τ`). If size matters: each unknown's values only, a method per type
  (`values(::MechanicalUnknown) = (; u)`).
- The files depend on more struct layouts (`Progress`, the conditions in `LoadReached`): accepted, since frames are
  scratch output (`dump/`), remade by a rerun; a new field already breaks old files today.
- The digests hash each frame's arrays (`test/validation/digest.jl`: `u`, `τ`, `J`, `ϵp`, `T`, `pw`, `step`, `t`). The
  digest rebuilds that tuple from the new frame (zeros for a field the body has not, `NaN` for a load step's `t`), so
  the references hold; the tuple is simplified afterwards, the references saved again, and the commit says so.
- Removed: `Frame`'s own fields, `as_frame`, the `(; step, t)` given to `after`. Cost: `record.jl`, `field.jl`'s
  quantities, the Makie extension (`frame_title`, the window's quantity list), the digest, the tests and plotting
  scripts that read frames.

### 6. In time: `sequence`

- `sequence(E; steps, relaxation, control, remeshing)` → `Sequence(evolution, solvers)`: one `Solver` per period,
  each option given once (every period) or as a vector (one per period), every default resolved here by the period's
  kind of step (`get_solver_defaults`). A `Solver` is concrete: no `Union{…,Nothing}`, no `solver_options` at run
  time.
- `Solver(; steps, relaxation, control, remeshing)`, four small types for today's 25 flat options:
  - `Relaxation`: `tol`, `itmax`, `c_cfl`, `c_damp`, `ncheck`, `nλ`, `λmax_safety`, `diverge`; the mixed
    formulation's `γ`, `tol_c`, `outer_max`;
  - `StepControl`: `predict`, `adaptive`, `limit`, `β`, `stall`, `split`, `soften`;
  - `Remeshing`: `on`, `angle`, `α`, `smooth`;
  - the steps: `LoadSteps`, `TimeSteps`.
- The grouping is for reading the code, not for writing a script: `sequence(E; tol=1e-8, remesh=true)` takes the
  options flat (each name unique) and puts each in its group; `Relaxation(…)` and the others are written only to
  share a group between calls.
- **Output goes with the call** (decided). `monitor`, `verbose`, `progress` change nothing in the result:
  `solve!(D, S; after, verbose, progress)`, and `monitor` becomes a ready-made `after` (`after=monitor(points)`).
  The `Solver` holds only what decides the solution, what the digests depend on.
- Remeshing stays in time: it acts while a period runs and differs between periods, though `α` and `smooth` are
  spatial in kind.
- Removed: `Problem`, `Discretum.steps`, `extend!`, `PeriodRun`'s copies of the steps and solver.

### 7. The material by field, one source at the points

- The model is split by field everywhere but in the material:

  | | mechanical | thermal | hydraulic |
  |---|---|---|---|
  | the fields (part 3) | `u` | `T` | `pw` |
  | their values (part 3) | `MechanicalUnknown` | `ThermalUnknown` | `HydraulicUnknown` |
  | the conditions | `MechanicalCondition` | `ThermalCondition` | `HydraulicCondition` |
  | the material | `MechanicalSkeleton` | `ThermalSkeleton` | `HydraulicSkeleton` |

- `Skeleton(; mechanical, thermal, hydraulic, freezing)`, each a small type: `MechanicalSkeleton(; model, law, ρs, n,
  deforming)`, `ThermalSkeleton(; cs, κs, β, χ)`, `HydraulicSkeleton(; k, kJ, retention)`, `Freezing(; curve, dc, dφ,
  ηc, impedance)`; `nothing` for a part the body does not need. `Properties` grouped the same way at the points.
- The check across the continuum's parts becomes one rule: each field needs its part of the material (`T` the
  thermal, `pw` the hydraulic and `Water`, freezing `Ice`).
- **One source at the points** (decided, the minimal form). After `discretize` the material is read only from
  `D.properties` and the skeleton's zone-independent parts; `initial_values!` uses the points' `n` and heat capacity.
  A `Skeleton{V}` shared by the zones and the points is deferred: its checks are per zone and `set_properties!` works
  on `Properties`; worth it only if the two lists drift (the `docs` test would show it).
- `set_properties!(D; c₀, k, …)` keeps its flat keywords (each name unique), as `sequence` does.
- Cost: every reader of the skeleton and of `Properties`' fields, the case reader's material table.

### 8. Conditions written where they apply: `place => what`

- One list of pairs, the place given instead of a name: `Conditions(pairs…; G)` holds `G` and `on::Vector{Pair}`.

  | the place | what it means |
  |---|---|
  | a side (`:bottom`, …) with `Free`, `Roller`, `Fixed` | a **wall**: holds what is on it now (today's mechanical side) |
  | a side with any other condition | the material that **started** on it (today's drained side, a group along it) |
  | a shape (`Block`, `Polygon`, `Spot`) | the material it picks at the start (today's `Group`) |
  | a test `x -> …` on the initial position | the same, in scripts only |

- **Walls by the condition's type** (decided). On a side each kind has one sensible meaning: a support is a wall (what
  holds material sliding onto a base; the material that started on a side is a `Block` along it), `Drained` and the
  others the material face (at the current positions, a settling column's top would stop draining). No `Wall(…)`: it
  would add words without removing an ambiguity. `Displacement` on a side is the material, not a wall: surprising,
  so each condition's docstring says what it means on a side, and a test checks one condition of each kind.
- **Tests as places in scripts only** (decided): an escape route; a case file has shapes. A test is resolved once into
  its bits; the discretum keeps a plain-data stand-in, `Nodes(mask; label)`, never the function (`LoadReached`
  compares conditions by value, which a closure cannot be).
- No names. The first time a place meets the discretum it is resolved into the particles' membership bits
  (`Particles.member`, carried through every remesh as today; the T6/T7 nodes' rule and the walls unchanged). The same
  place in a later period is the same target. At most 64 distinct places (one bit each).
- `Particles(spacing, member, places)`: what the particles carry through a remesh besides their unknowns. `spacing`,
  the target size `discretize` set, by zone; `member`, the places' bits (an added particle takes those both its
  edge's ends have, as today); **`places`**, new: `places[g]` the place behind bit `g`. Today bit `g` is the space's
  group `g` and the continuum keeps that table; with places written in the conditions, a place gets its bit when a
  sequence first brings it, so the discretum keeps the table.
- **A place first brought by a later sequence** is resolved against the particles' initial positions `x − u`; for a
  particle a remesh added, that position is interpolated, so it may pick slightly other particles than had it been
  named at the start. Accepted and documented (today's drained side uses the same `x − u` test), with a test
  comparing a place resolved at the start and after remeshing. Requiring every place at `discretize` would bind the
  discretum to its evolution again.
- Removed: `Space.groups`, `Group`, `GroupCondition`, `Conditions.groups/sides`, the side check (the condition's type
  says wall or material), the name-to-group check, the five readers (one filter by the condition's type). Kept: the
  case files' named `[[group]]` tables (the drawing window names what it picks), mapped to shapes by the case reader.

### 9. Case files that mirror the structure

- Today a case's `[[settings.sequence]]` mixes the analysis and the numerics, its groups are joined by name
  (`[[group]]`, `[settings.groups]`), its options one table.
- After: one section per part, `[space]` (with the zones' shapes), `[material]` (by part, by zone), `[fields]`
  (initial values), `[[evolution.period]]` (each its loading and its conditions as places: a side, or a named shape the
  drawing window picked), `[sequence]` (steps and options, once or per period). The reader becomes a near-mechanical
  mapping.
- Old case files are rewritten once (`test/case/make_cases.jl` writes them), or read through a converter.

## Branch 1, as done (`simplify-1-body-evolution`, 2026-11-19)

Parts 1–5 and part 6's call, digest-identical at every stage (the unknowns as a `NamedTuple`; the continuum, the
evolution and the sequence; the frames), the tests rewritten (607 checks). Where it departs from the parts above:

- **Two conditions in `Progress`, not one.** `Progress(t, load::LoadReached, conditions, interrupted)`: the conditions
  the load was reached under (`load.conditions`, which the held increments compare, by value) and those in force over
  the last period gone through (`conditions`, what a later sequence's first period without any keeps). Part 2 had
  them as one, but they differ after a period that changes the conditions without reaching a load under them (heat
  alone, a rigid body): folding them would apply a changed held displacement no more, or leave a rigid body standing
  under no conditions.
- **The low-level functions take the conditions.** `node_fixed(D, c)`, `mechanical_table(D, c)`, `thermal_points(D, c)`,
  `hydraulic_points(D, c; …)`, `relax!(D, g; conditions)`, `step!`, `Step`, `remesh!`, `internal_force`; by default
  those the discretum stands under (`standing(D)`, an error when none). `stand_under!(D, c)` makes a discretum at
  rest stand under conditions, for a script that drives them without a sequence (the tests' helpers).
  `case_discretum(case)` stands under the case's conditions (the window's previews, and a misconfigured roller still
  refused when the discretum is built); its sequence's first period gives the same.
- **`Sequence(evolution, steps, solvers)`.** The steps stay in the sequence until branch 2 moves them into the
  `Solver`; `sequence(E; steps, solver)` takes today's `Solver` (one, or one per period).
- **`loading`: a capability dropped.** `ramp` and `load` were not exclusive in the code: a period could ramp the
  gravity while its forces followed a history. No period, test or case did; `Ramp | History` no longer writes it.
- **The step a frame records:** `LoadStepReached(step)`, `TimeStepReached(step)` (part 5's names), given to
  `after(D, s)`; the time and the load reached are the discretum's, so `run!` now moves `D.progress.t` at every step
  (and `solve!` sets the period's end exactly, `t0 + duration`, as before).
- **`solve!(D, S; from=k)`** starts at period `k`; a discretum an error left part way is still refused.
- **The checks where the evolution meets the discretum** (`period_plan`): the fields evolving, the conditions against
  the body (`check_conditions`), a roller's direction (until then `discretize`'s), a hydrostatic start's gravity.
- **Initial values:** `Fields(; T)` takes no temperature ≤ 0 as a number; the tests' bodies at 0 give it as a function
  (`rest`). A field without an initial value is not given: every field present has one.
- **Not done here:** `InitialValue`, `Loading` named and documented, but `reflect.jl`'s `FAMILIES` lists the abstract
  types only (the named unions in branch 5's diagrams); the digest's frame tuple, to simplify in a commit of its own.

## Branch 2, as done (`simplify-2-solver`, 2026-11-19)

Part 6, digest-identical. Where it departs from part 6 above:

- **The defaults resolved at `solve!`, not by `sequence`** (the user, 2026-11-19). A kind of step's defaults depend on
  the fields that evolve, which a period without `evolves` takes from the body, and `sequence(E)` does not see the
  body. So a `Solver`'s groups keep `nothing` for an option not given, and `period_plan` resolves them: each
  `PeriodRun` holds its `kind` and its `options` (`run_options`), and the drivers read those, resolved once before any
  period runs. One sequence serves bodies of different fields. The concrete objects are the run's, not the user's.
- **`Solver(steps, relaxation, control, remeshing)`**, `steps` `nothing` for a `Solver` given to the low-level
  functions (`relax!`, `step!`); `Sequence(evolution, solvers)` checks each solver's steps against its period.
  `sequence(E; steps, options…)` takes the options flat (the names of `get_solver_options`, the remeshing's `on` and
  `angle` as `remesh` and `remesh_angle`) or as groups, each one value or a vector of one per period; no `solver=`.
- **Output with the call:** `solve!(D, S; after, from, verbose, progress)`, `run_case(case; verbose, progress, …)`;
  `monitor(points)` an `after` (a `Monitor`, its `t` and `u`), and `run!`'s result without `u`. No script used it.
- **Inside, the resolved options stay a flat `NamedTuple`** (`o.tol`, `o.remesh`): the grouping is the user's and the
  reader's; the kernels' reading is unchanged.

## Branch 3, as done (`simplify-3-material`, 2026-11-20)

Part 7, digest-identical. Where it departs from part 7 above:

- **`ρs`, `n` and `deforming` on the `Skeleton` itself, not in `MechanicalSkeleton`** (the user, 2026-11-20). The heat
  reads `ρs` (`ρs·cs`) and `n`, the pore pressure `n`: in the mechanical part, a rigid thermal or hydraulic body would
  give a `MechanicalSkeleton` without a model. So `Skeleton(; ρs, n, deforming, mechanical, thermal, hydraulic,
  freezing)`, and the parts hold what one field reads: `MechanicalSkeleton(; model, law)`, `ThermalSkeleton(; cs, κs,
  β, χ)`, `HydraulicSkeleton(; k, kJ, retention)`, `Freezing(; curve, dc, dφ, ηc, impedance)`. The rule:
  `get_skeleton_needs()`, the displacement `mechanical` and `ρs`, the temperature `thermal` and `ρs`, the pore
  pressure `hydraulic`; no freezing part, no freezing (`freezing_curve`, `ice_impedance`: none).
- **`Properties` kept flat** (a stated choice): one array per name, as `set_properties!` takes them; grouping them at
  the points would only add a level, and a part not given already leaves its arrays `nothing` (the thermal step then
  takes no cementation).
- The case reader builds every part (a case describes its whole material); the tests' `discretum` helper keeps a
  flat `skeleton=(; n, k, cs, …)`, put in the parts by `skeleton_of`.

## Branch 4, as done (`simplify-4-places`, 2026-11-20)

Part 8, digest-identical. Where it departs from part 8 above:

- **`Inside(shape)`** (the user, 2026-11-20): a place for every point a shape picks, inside and on the boundary
  (until then `Group(…; boundary=false)`: a temperature or a pore pressure held everywhere); a bare shape picks among
  the boundary points. `Place = Union{Symbol, AbstractShape, Inside}`, a `Region` (a function) refused. Makie exports
  an `Inside` too, as it does `Fixed`: the scripts that plot write `PFEMlasm.Inside`.
- **The bits for the mechanics only** (the user, 2026-11-20): the thermal and hydraulic conditions pick their vertices
  again from the place at the initial positions `x − u` at every step, as their groups did; reading the bits for every
  field would move the digests of the remeshed T and H cases. A later, digest-moving change.
- **No function places yet** (the user, 2026-11-20): the conditions in force are saved in every frame (JLD2), where
  a closure does not reload; no script needs one. `Nodes(mask; label)` is left for when one does.
- **When a place is met:** `mechanical_table(D, c)` gives a new place its bit (`place_bits!`); `period_plan` checks
  every period's conditions before the first is run (`check_under`), so a sequence's places are all resolved on the
  discretum as it stands then. A case's run resolves them on the mesh `discretize` made, as `space_membership` did.
- **The order of the pairs** is the order a field reads them, a later one setting a vertex's whole condition. The case
  reader puts the walls first, then the drained sides, then the groups, as before (a drained side before a group).
- `Conditions(pairs…; G)` or `Conditions(vector; G)`; `mechanical_on`, `thermal_on`, `hydraulic_on`, `walls` read it.
  The shapes (`Block`, `Polygon`, `Ball`, `Spot`) and `Inside` compare by value (`==`, `isequal`, `hash`).
- The tests' `target(name, shape, c)` and the `continuum`'s `groups` went; `discretum(…; sides, drained, on)`.

## Branch 5, as done (`simplify-5-cases`, 2026-11-20)

Part 9, digest-identical (the digests run from the converted files). Where it departs from part 9 above:

- **PFEMDraw's file by part, its `Settings` keeping its categories** (the user, 2026-11-20: PFEMDraw restructured,
  not a file of PFEMlasm's mapped onto it; and the keys and the file by part, not `Settings` a tree): every key names
  its part, its first part, and `save_settings` writes each value in its part's table: a zone's values under
  `[<part>.zone.<name>]`, the options nested, the sides and the groups' kinds and values under `[evolution]`, each
  sequence entry split into `[[<part>.period]]`, the geometry in `[space]`. In memory nothing moved: the window's
  pages and its undo read the same categories. A key without a dot is in the part `case` (PFEMDraw's own tests).
- **The parts**: `material` (by part again: `material.mechanical.E`, `material.water.Kw`, `material.freezing.sfcc`),
  `fields` (`fields.u`/`T`/`pw` the switches, `fields.T0`), `evolution` (`G`, now an option on the Boundaries page,
  not a run setting; `drained`; a period's `analysis`, `elastic`, `duration`, `ramp`), `discretization` (`element`,
  `sizing`, `h`, `formulation`, a zone's `elements`), `sequence` (a period's `load_steps`, `dt`; `remesh`,
  `remesh_angle`, `alpha`, `gamma`), `output` (`status`, `every`). The leaves keep their names (`kw`, `kappa_s`).
- **The conditions stay the first period's**: a case still gives its conditions once (the walls, the drained sides,
  its groups as places); conditions per period in a case file are not done.
- **The files before**: PFEMDraw still reads `[domain]`/`[settings]`; `check_case` refuses a case whose keys are not
  by part, naming them and `test/case/convert.jl`, which converts a file in place (its header comments kept). The 19
  case files were converted, and `make_cases.jl`, `make_th.jl` rewritten write the same files.
- `Settings(; options, sequence)` take dotted keys and nest them; `set_option!(case, key, value)` for scripts.

## Branch 6, as done (`simplify-6-digest`, 2026-11-20)

The end of part 5: the digest hashes the frame as it is, not the frame before branch 1 rebuilt from it.

- **What is hashed** (`frame_tuple`, `test/validation/digest.jl`): arrays and numbers, no struct but the stress and
  strain types, so renaming a field of a type moves no digest: the mesh's `x` and `e2n`, every array of the state
  (`ϵ`, `τ`, `ϵp`, `J`) and of each unknown the body has, by name (`u` with `v`, `T`, `pw`), the kind of step and its
  number, the time and the load reached (its gravity and factor). Gone: the zeros for a field the body has not, the
  `NaN` for a load step's time. Now also hashed: `ϵ`, `v`, the load.
- **Not hashed:** the conditions in force (structs; they follow from the case file).
- **The references saved again from the same runs:** the frames of the new run hashed with the tuple before gave the
  references before, all seven; so the new references record the same results.

## Branch 7, as done (`simplify-7-frame`, 2026-11-20)

The rest of part 5: a frame held the discretum's whole `Progress` (its time, its load with the conditions it was reached
under, the conditions in force), where a plot reads the time and the gravity.

- **`Frame(mesh, state, unknowns, t, gravity, factor, step)`**: of the progress the time and the load reached, plain
  numbers (a stated choice: what the plots read, the factor with the gravity as the load is both). The conditions
  are not recorded: they follow from the case or the script.
- **Function places unblocked on this side:** a frame holds no condition, so no closure is saved to JLD2 and no frame
  depends on a condition's layout.
- `frame_title(F.step, F)`; the readers `F.t`, `F.gravity`; `load_frames` refuses frames recorded before 2026-11-20.
  Digest-identical: the digest hashed the time, the gravity and the factor already.

## Branch 8, as done (`simplify-8-bits`, 2026-11-20)

What branch 4 left: the thermal and hydraulic conditions picked their vertices anew at every step, at the initial
positions `x − u`; the mechanical ones read the particles' bits.

- **One reading** (`place_picks(D, places)`): `thermal_points(D, c)` and `hydraulic_points(D, c)` give their places
  bits as `mechanical_table` does (`place_bits!`, when first met) and pick the particles whose bits hold them; a place
  follows the material through every remesh, for every field. The low-level forms without a discretum
  (`thermal_points(space, M, c, mesh)`, `hydraulic_points(…)`) still test at `x − u` (`geometric_picks`), or take a
  `pick`.
- **Digest-identical**, against the expectation (branch 4: "digests would move"): in the seven digest cases the bits
  pick what the test at `x − u` picked, step for step. Where the two differ: a particle a remesh adds on a place's
  edge takes the place only if both its edge's ends have it (as for the mechanics), where the test at its
  interpolated `x − u` may have picked it or not; and a shape picks among the boundary vertices once, not among
  each step's.
- Two tests: a particle taken out of a place's bit is no longer drained, nor held at a temperature.

## Branch 9, as done (`simplify-9-function-places`, 2026-11-20)

Part 8's test as a place, which branch 4 left: the frames saved the conditions; since branch 7 they do not.

- **`Region(f)`, not a bare function:** PFEMDraw's shape of a function already is one, so a function place is a shape
  like the others: `Region(f)` the boundary points where `f(x)` holds, `Inside(Region(f))` every point. A bare
  function is refused, naming both (which points it should pick is not obvious). Exported with the other shapes.
- **No `Nodes(mask; label)` stand-in** (departs from part 8): it was for a discretum keeping no closure, needed while
  the frames saved the conditions, and for `LoadReached`'s comparison by value. A `Region` compares by its function's
  identity (Julia's default for an immutable struct), which is what a period's conditions given again are: the same
  place only with the same function; two closures alike are two places (stated in `Place`'s docstring).
- The function is called once on a discretum, when the place is first met (`place_bits!`), at the particles' initial
  positions; then the bits follow the material.
- Tests: a `Region` fixes what the `Block` it stands for fixes, `Inside(Region)` holds the temperature where
  `Inside(Block)` does, the comparison by identity, a bare function refused.

## Branch 10, as done (`simplify-10-solver-path`, 2026-11-25)

A fresh read of the package for readability (2026-11-25) found the description layer simple and the path from
`solve!` to `dyrel!` not: options regrouped four times, a struct per kind of step, wrappers of one vector. Each removed:

- **A flat `Solver`:** its 22 options its fields, by name, `nothing` the kind of step's default. `Relaxation`,
  `StepControl`, `Remeshing`, `OptionGroup`, `get_solver_options`, `set_options` go; `remesh` and `remesh_angle` are
  one name each (not `on` and `angle` in a group). `solver_options(s, kind)` resolves them, as before.
- **A step function per kind:** `time_step(Val(kind), D, r)` makes what the period evaluates once and returns
  `step(t, dt, cap, admissible, λv)`; `MechanicsStep`, `ConsolidationStep`, `DarcyStep`, `HeatStep`,
  `ThermoFlowStep` and `advance!` go.
- **`T` and `pw` plain vectors:** `D.unknowns.T`, not `D.unknowns.T.T`; `AbstractUnknown`, `ThermalUnknown`,
  `HydraulicUnknown`, `lives_at`, `remesh_values`, `with_values` go. `u` keeps `MechanicalUnknown(u, v)`.
- **One `coupled`:** `relax!` and `step!` take the physics of the field relaxed with the displacement, a
  `ThermalPoints` or a `HydraulicPoints`, not `thermal`/`fluid` as `true`, `false`, `nothing` or points; both at once
  can no longer be asked.
- 12 types and 6 exports fewer, about 250 lines fewer in `src/`. Digest-identical (the digest hashes a vector unknown
  as the one-field struct it was).

## Branch 11, as done (`simplify-11-words`, 2026-11-28)

The second half of the readability read: the words.

- **Docstrings and comments** of every file of our own (not the copied ones) rewritten in plain sentences: the
  signature, what it does, the scheme and its source, `# Fields`. A script checked each file: its code, parsed with
  the docstrings and comments removed, the same; its sources and "a stated choice" markers not fewer. 11% fewer
  characters; 30 dated history notes out (the reason kept where one gave it); over thirty docstrings that no longer
  matched their code put right (a missing field, a stale keyword, a wrong default, a claim the code does not keep).
- **One name per idea:** the kind of step `run` is `mechanics` (`run` is `run!` and `run_case` only); `residual!` and
  `internal_force` take `pw=` (not `pore=`); *place* in the code, *group* only for the case file's tables.
- **Exports:** 193 to 126, the user's API (describe, discretize, sequence, solve, look at, cases); tests and scripts
  import the rest by name.
- **Small code fixes the read found:** the water density shown in the window with heat *or* pore water (it needed
  both); `case_option`'s dead "run settings" path out; `step_load` no longer computes a held increment `load!` drops;
  `group_pin` named `place_pin`; a branch of `thermal_points` that could not run out; five numbers without a source
  marked "a stated choice".
- Digest-identical.

## The method

- **The digests through branches 1–4.** The digests run from the case files, which change only in branch 5. So each
  of branches 1–4 changes `src/` and the case reader first, is checked digest-identical, and then rewrites the tests
  and `test/validation/`. Branch 5 converts the case files, and the digests' references are checked against the
  converted ones before they are saved again.
- Each branch brings along the case reader, the tests and `test/validation/`, the report's Part III and variables
  section, and the diagrams (`make.jl`, `tikz.jl`). Each breaks the scripting API (the case files are kept: strings
  only at the edge), so the bulk of the work is in `test/` and `test/validation/`, not `src/`.

## The figures

- Fig. 2, the schematic, goes into the report's Part III, beside the generated figure.
- Fig. 3 is drawn by hand, so provisional. Once the parts are in the code, `tikz.jl` draws it from the code, as it
  draws Fig. 1, and the hand-drawn one goes. What changes is not marked on it: the table "What goes" lists it.
- **The families named.** A family is drawn grey and named by the idea ("Unknown", "Condition", "Place", "Initial
  value", "Loading", "Steps"), its members listed. In the code it is an abstract type (`AbstractUnknown`,
  `AbstractCondition`) or a named union with a docstring (`Place`, `InitialValue`, `Loading`, `Steps`), so
  `reflect.jl`'s `FAMILIES` lists it, the `docs` tests check it and `tikz.jl` draws it.

## What goes

| Gone | Replaced by | Part |
|---|---|---|
| `Time` | `Fields` (initial values), `Evolution(periods)` | 1, 3 |
| `Physics.conditions`, `Discretum.physics`, `with_conditions`, `physics_in_force` | the periods' `conditions`, `conditions_in_force(D, E, k)` | 1 |
| `Progress.conditions` (by identity), `Progress.solved` | `LoadReached(gravity, factor, conditions)`, by value; `solve!` returns how far it got | 2 |
| `Physics`, `Unknowns`, `Initial`, `D.mechanical/thermal/hydraulic` | `Material`, `Fields`, `Period(; evolves)`, `D.unknowns` | 3 |
| `initial_state!` | `initial_values!` | 3 |
| `Period.ramp`, `Period.load` | `Period.loading` (`Ramp`, `History`) | 4 |
| `Frame`'s own fields, `as_frame`, zeros for an absent field, `NaN` for the kind of step | `Frame(mesh, state, unknowns, progress, step)`, `after(D, step)` | 5 |
| `Problem`, `extend!`, `Discretum.steps`, the 25 `Union{…,Nothing}` options | `sequence(E; …)` → `Sequence`, `solve!(D, S)` | 6 |
| the 17 mixed fields of `Skeleton`; the zones read after `discretize` | `Skeleton(; mechanical, thermal, hydraulic, freezing)`; `D.properties` | 7 |
| `Space.groups`, `Group`, `GroupCondition`, `Conditions.groups/sides` | `Conditions(place => what…; G)`, `Particles.places` | 8 |
| a case's `settings.sequence`, groups joined by name | one section per part | 9 |

## Not proposed

- `ByZone`: the right form for a value given by zone.
- The case layer derived from the types (a catalog from the docstrings): a real gain, its own project.
