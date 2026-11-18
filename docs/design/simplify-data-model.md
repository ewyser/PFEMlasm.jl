# Simplifying the data model: a design note

Branch `design-simplify-model`, from `dev` at `17a928e` (2026-11-18). Decided (below); nothing is changed in the code yet.
The figures, in the report's Fig. 15 style, in `data-model-before-after.pdf` (from `data-model-before-after.tex`:
`latexmk -lualatex -outdir=build data-model-before-after.tex`):

- **Fig. 1, before**: the report's data-model figure, generated from the code at `17a928e` (`tikz.jl`), what goes in red.
- **Fig. 2, after, the schematic**: the idea, the body and its evolution, each described and made numerical; drawn by
  hand, valid as long as the design is.
- **Fig. 3, after, in detail**: the fields of Fig. 2's parts; provisional (below, "In detail").

## What is kept (decided before)

- Plain data only, checked when made; the descriptions (geometry, material, fields, evolution) know no numerical method.
- What is solved is strict: no field that does not exist.
- The material is fixed for a run; a period changes only the conditions (Phase 3 of the 2026-11-17 audit).

## Where the model stands

28 types (`docs/datamodel/datamodel.md`), about 2,900 lines in `src/continuum/` and the solver's model files.

1. **The conditions are in four places**: `Physics.conditions` (at the start), `Period.conditions` (a change), the
   discretum's `D.physics` (a whole `Physics` rebuilt by `with_conditions` to hold those in force, read 33 times,
   every read `.conditions` or something that never changes) and `Progress.conditions` (those the load was reached
   under, compared by identity `===`).
2. **A condition on a place is written three times**, joined by a string: a `Group("top", Block(…))` in the
   `Space`, a `GroupCondition("top", …)` in `Conditions.groups`, the sides in a list of their own
   (`Conditions.sides`); five readers sort them back out.
3. **How to solve is in three places**: the steps given to `discretize` and kept by the discretum, the `Solver`'s 25
   options (each `nothing` until a kind of step resolves it), and the `Problem` pairing solvers to periods, with
   nothing of its own.
4. **The material is in two**: the zones' `Skeleton`, read again by `initial_state!` (`discretize.jl:146–147`), and
   the points' `Properties`, which repeats ten of its names by hand.

## The proposal: a body and its evolution

The `Continuum` describes a body (where it is, what it is made of, its fields and their initial values); the
`Evolution` describes what happens to it; the `Discretum` holds the solution. Each
has its numerical form, made by a function named for what it decides, and the one refers to the other (Fig. 2):

| | the body | its evolution |
|---|---|---|
| the description | `Continuum(; space, material, fields)` | `Evolution(periods)` |
| what it holds | where (geometry, zones), what it is made of (`Material`), its fields (`Fields`: the fields it has, their initial values) | the periods: duration, inertia, plastic, loading, conditions, the fields that evolve |
| made numerical by | `discretize(C; element, h, mixed)`: how in space | `sequence(E; steps, relaxation, control, remeshing)`: how in time |
| into | `Discretum` (refers to `C`): `mesh` ← `space`, `properties` ← `material`, `unknowns` ← `fields` | `Sequence` (refers to `E`): a `Solver` per period |

```julia
C = Continuum(; space=Space(; L=[1.0, 1.0], zones=[…]),
                material=Material(; skeleton), fields=Fields(; u=0, T=273.15))
cond(uz) = Conditions(:bottom => Fixed(), :left => Roller(), :top => Displacement(; uz); G=0.0)
E = Evolution([Period(; conditions=cond(-0.01)), Period(; duration=3600.0, conditions=cond(-0.02))])
D = discretize(C; h=0.05, mixed=true)
S = sequence(E; steps=[LoadSteps(10), TimeSteps(; Δt=10.0)])
solve!(D, S)
```

- **Why two places for how to solve, by when a choice must be made.** How in space makes the unknowns (`mixed` adds
  the pressure's), so it is fixed with the discretum. How in time changes nothing of what the discretum is: the same
  discretum can be run again with a smaller step or a tighter tolerance. The discretum holds the solution, never settings.
- **Going on from where a run stopped** is another call, `solve!(D, sequence(E2; …))`: no `extend!`, no history kept in the
  discretum (`D.continuum.time` today).
- **Names.** `Discretum`, not `Discretization`: it pairs with `Continuum`, both name the thing (the act is
  `discretize`). `solve!`, with the bang: it changes the discretum.

### Its parts

**A. The conditions are the evolution's only** (was P1).

- `Continuum(; space, material, fields)`: nothing that changes. `Time` goes, its initial values into the `Fields`
  (E), its periods into the `Evolution`.
- A period gives its conditions, or `nothing`: unchanged. An evolution's first period without any keeps those the
  body stands under, so a later sequence starts where the last one stopped.
- Removed: `Physics.conditions`, `Discretum.physics`, `with_conditions`, `physics_in_force`; the conditions in force
  are `conditions(D, S)`, read, not copied.
- The check that a condition is for a field the body has moves to where the sequence meets the discretum
  (`solve!`), from the `Continuum`'s constructor.
- **H, one way to say how a load varies in time.** A `Period` has `ramp` (the gravity and the forces rising over so
  many seconds) and `load` (a `LoadHistory` factor), exclusive of each other: one field
  `loading = Ramp(10.0) | History(t, f) | nothing` says it once. `Period.plastic` stays, documented as the one
  material switch of the evolution (a modelling step: the initial stress found elastically, then let yield).

**B. The load the body stands under** (was P3).

- `Progress(; t, load, interrupted)` with `load = LoadReached(gravity, factor, conditions)`: the conditions **by
  value**, a fact about the body (what it is in equilibrium with), read by the next sequence's ramp and held
  increments (`hold_period_start!`, `held_increment`). Replaces `Progress.conditions`, compared by `===`.
- `Progress(; t, load, interrupted)`: facts about the body only. No `solved`: a count of a sequence's periods means
  something only beside that sequence, which the discretum does not hold. `solve!` returns how far it got; going on
  after an error is `solve!(D, S; from=k)`; `interrupted` stays, to refuse a body an error left part way.

**C. Conditions written where they apply: `place => what`** (was P4).

- One list of pairs, the place given in place of a name: `Conditions(pairs…; G)` holds `G` and
  `on::Vector{Pair}`.

  | the place | what it means |
  |---|---|
  | a side (`:bottom`, …) with `Free`, `Roller`, `Fixed` | a **wall**: holds what is on it now (today's mechanical side) |
  | a side with any other condition | the material that **started** on it (today's drained side, a group along it) |
  | a shape (`Block`, `Polygon`, `Spot`) | the material it picks at the start (today's `Group`) |
  | a test `x -> …` on the initial position | the same, in scripts only (not plain data; a case file has shapes) |

- No names: the first time a place meets the discretum it is resolved into the particles' membership bits
  (`Particles.member`, carried through every remesh as today; the T6/T7 nodes' rule and the walls unchanged); the
  same place in a later period is the same target. At most 64 distinct places (one bit each).
- `Particles(spacing, member, places)`: what the particles (the vertices) carry through a remesh besides their
  unknowns (their positions are the mesh's). `spacing` is how in space (the target size `discretize` set, by zone;
  the `Solver`'s remeshing says when, `spacing` to what size); `member` the places' bits (an added particle takes
  those both its edge's ends have, as today); **`places`**, new: `places[g]` the place behind bit `g`. Today bit `g`
  is the space's group `g` and the continuum keeps that table; with places written in the conditions a place gets
  its bit when a sequence first brings it, so the discretum keeps the table, and a later sequence finds the same
  place's bit there.
- **A place first brought by a later sequence** is resolved against the particles' initial positions `x − u`; for a
  particle a remesh added, that position is interpolated, so a place resolved late may pick slightly other particles
  than had it been named at the start. Accepted and documented (the same rule as a drained side's `x − u` test
  today), with a test comparing a place resolved at the start and after remeshing on a remeshed body. (Requiring
  every place at `discretize` would bind the discretum to its evolution again.)
- Removed: `Space.groups` and `Group`, `GroupCondition`, `Conditions.groups/sides`, the side check (the condition's
  type says wall or material), the name-to-group check, the five readers (one filter by the condition's type).
- Kept: the case files' named `[[group]]` tables (the drawing window names what it picks), mapped to shapes by the
  case reader.
- To check: a side's material against today's `x − u` test on particles added by remeshing (digest-identical
  otherwise).

**D. How in time: `sequence`** (was P6–P8).

- `sequence(E; steps, relaxation, control, remeshing)` → `Sequence(evolution, solvers)`: one `Solver` per period,
  each option given once (every period) or as a vector (one per period), every default resolved here by the period's
  kind of step (`get_solver_defaults`), so a `Solver` is concrete: no `Union{…,Nothing}`, no `solver_options` at
  run time.
- `Solver(; steps, relaxation, control, remeshing)`, four small types for today's 25 flat options: `Relaxation`
  (`tol`, `itmax`, `c_cfl`, `c_damp`, `ncheck`, `nλ`, `λmax_safety`, `diverge`; the mixed formulation's `γ`,
  `tol_c`, `outer_max`), `StepControl` (`predict`, `adaptive`, `limit`, `β`, `stall`, `split`, `soften`),
  `Remeshing` (`on`, `angle`, `α`, `smooth`), and the steps (`LoadSteps`, `TimeSteps`); `monitor`, `verbose`,
  `progress` with the call (decision 2).
- The grouping is for reading the code, not for writing a script: `sequence(E; tol=1e-8, remesh=true)` takes the
  options flat (each name unique) and puts each in its group; `Relaxation(…)` and the others are written only to
  share a group between calls.
- Removed: `Problem`, `Discretum.steps`, `extend!`, `PeriodRun`'s copies of the steps and solver.
- Remeshing stays in time: it acts while a period runs and differs between periods, though `α` and `smooth` are
  spatial in kind.

**E. The fields: `Fields`, beside `Space` and `Material`** (replaces P5).

- Today "unknowns" is three things kept apart: which fields the body has (`Physics.fields::Unknowns`), their initial
  values (`Time.initial::Initial`, which must agree with the former), which evolve in a period
  (`Period.unknowns::Unknowns`); and their values once discretized are three slots `D.mechanical`, `D.thermal`,
  `D.hydraulic`, each `Union{…,Nothing}` (42 `=== nothing` tests in `src/`).
- The continuum in three parts, one job each: `Continuum(; space, material, fields)`.
  - `Space`: where (the geometry, the zones).
  - `Material(; skeleton, water, ice)`: what it is made of. `Physics` renamed: without the conditions (A) and the
    fields it holds only the material, which its name should say.
  - `Fields(; u=0, T=273.15, pw=Hydrostatic(; surface=5.0))`: the fields the body has, each given its
    initial value (`0`: at rest; a number or by zone; a typed profile, `Hydrostatic`, `Linear`; a function of the
    point in scripts, decision 3). A type of its own, checked when made (only
    `u`, `T`, `pw`; each value valid), documented and checked by the `docs` tests like any other. `Initial` goes, and
    with it the check that an initial value is for a field the body has: the one cannot be without the other.
- The check across the parts (a `pw` needs `Water`; freezing needs `Ice` and the skeleton's freezing curve) is the
  `Continuum` constructor's, the one place that sees both (today inside `Physics`).
- Each part of the discretum is one of the continuum's made numerical: `mesh` from `space`, `properties` from
  `material`, `unknowns` from `fields`.
- The fields that evolve over a period: `Period(; evolves=(:T,))`, all of the body's by default; a subset of them,
  checked by `solve!`.
- The words: the continuum has **fields** (what the body is described by, with their initial values); the
  discretum has **unknowns** (their values at the nodes, what a step solves for). `Fields` is the continuum's only.
- Their values: one container `D.unknowns`, a `NamedTuple` of the body's fields exactly (`(; u=MechanicalUnknown(u,
  v), T=ThermalUnknown(T))`): no `nothing` slot, the strict rule by construction; `haskey(D.unknowns, :pw)` or
  dispatch for the 42 tests. `AbstractUnknowns` → `AbstractUnknown` (`MechanicalUnknown`, `ThermalUnknown`,
  `HydraulicUnknown`: one each, so singular; the user, 2026-11-18: `Fields` too generic for the values).
- Dispatch on the three concrete types (the user, 2026-11-18): they differ in where they live (every node for `u`,
  the vertices for `T`, `pw`), how a remesh carries them, whether they have a rate; each a method beside its type,
  as the elements' traits (`has_pressure`, `is_straight`). `AbstractUnknown` owns the interface (`lives_at`,
  `remap!`, …) and bounds `D.unknowns`; its constructor still checks each key against its type (`u` a
  `MechanicalUnknown`).
- In the diagrams a family is drawn grey and named by the idea ("Unknown", "Condition", "Place", "Initial value",
  "Loading", "Steps"), its members listed; its code name (`AbstractUnknown`, `AbstractCondition`, or a union) is
  the caption's. `tikz.jl` draws the families of `reflect.jl`'s `FAMILIES` that way, none picked by hand.
- Cost: every reader of `D.mechanical/thermal/hydraulic` (mechanical changes), the case reader, a type parameter on
  `Discretum` for its fields. Digest-identical.

**F. Everything by the three fields.** The model is split by field in three of its four parts; the material is
the one left mixed:

| | mechanical | thermal | hydraulic |
|---|---|---|---|
| the fields (E) | `u` | `T` | `pw` |
| their values (E) | `MechanicalUnknown` | `ThermalUnknown` | `HydraulicUnknown` |
| the conditions | `MechanicalCondition` | `ThermalCondition` | `HydraulicCondition` |
| the material, today | one `Skeleton` of 17 fields: `model`, `law`, `ρs`, `n`, `deforming`; `cs`, `κs`, `β`, `χ`; `k`, `kJ`, `retention`; and the freezing (`freezing`, `dc`, `dφ`, `ηc`, `impedance`) | | |

- `Skeleton(; mechanical, thermal, hydraulic, freezing)`, each a small type (`MechanicalSkeleton(; model, law, ρs,
  n, deforming)`, `ThermalSkeleton(; cs, κs, β, χ)`, `HydraulicSkeleton(; k, kJ, retention)`,
  `Freezing(; curve, dc, dφ, ηc, impedance)`), `nothing` for a part the body does not need; `Properties` grouped the
  same way at the points.
- The check across the continuum's parts becomes one rule: each field needs its part of the material (`T` the
  thermal, `pw` the hydraulic and `Water`; freezing `Ice`).
- `set_properties!(D; c₀, k, …)` keeps its flat keywords (each name unique), as `sequence`.
- With **P2** (one source for the material at the points: after `discretize` read only from `D.properties` and
  the skeleton's zone-independent parts; `initial_values!` uses the points' `n` and capacity): both change the
  material and `Properties`, so one step.
- Cost: every reader of the skeleton and of `Properties`' fields, the case reader's material table. Digest-identical.

**G. Case files that mirror the structure** (last).

- Today a case's `[[settings.sequence]]` mixes the physics (the analysis) and the numerics (the steps), its groups
  are joined by name (`[[group]]`, `[settings.groups]`), its options one table.
- After A–F a case has one section per part: `[space]` (with the zones' shapes), `[material]` (by part, by zone),
  `[fields]` (initial values: numbers, by zone, `Hydrostatic`, `Linear`), `[[evolution.period]]` (each its loading,
  its conditions as places: a side, or a named shape the drawing window picked), `[sequence]` (steps and options,
  once or per period). The reader becomes a near-mechanical mapping: half way to the case layer derived from the
  types (not proposed: below).
- Kept: names for what the drawing window picks (it needs them), resolved by the reader to shapes. Old case files
  read through a converter, or rewritten once (`test/case/make_cases.jl` writes them).

**I. Frames: a snapshot of the discretum's solution** (with E).

- Today a `Frame(mesh, u, τ, J, ϵp, T, pw, step, t, g)` copies the discretum's arrays into a flat struct of its own,
  and plots read a discretum through it (`as_frame(D)`, then `get_quantities`). One shape for every reader, but:
  every field twice, kept in step by hand (`Frame(D, s)`, `as_frame`); a field the body has not recorded as zeros
  (a dry, mechanical run shows `T = 0 K` and `pw = 0`, and the video window offers both); `t` or `g` `NaN` to say
  which kind of step, and the gravity only, not the load factor; `after(D, s)` given a loose `(; step, t)` or
  `(; step, g)` that repeats `D.progress`.
- After: `Frame(mesh, state, unknowns, progress, step)`, the discretum without its properties, particles,
  continuum or settings, made of its own types (`State`, the `NamedTuple` of E's unknowns, B's `Progress`). A field
  is added once; the quantities read `F.state.τ`, `F.unknowns.T` as `D.state.τ`, `D.unknowns.T` (`as_frame` goes);
  `available_quantities(F)` follows `keys(F.unknowns)`, so a plot or the window offers `T` only for a body that has
  it (the open item "frames recording which fields exist").
- The step typed, not `NaN`: `after(D, step)` with `step::LoadStep | TimeStep` (its number; one of D's `LoadSteps`, `TimeSteps`); the time and the load
  reached from `D.progress`; the title of a frame by dispatch on the step's type.
- The unknowns stored whole (`v` and the mixed pressure with `u`): a stated choice, the simplest (one shape), the
  arrays at the points (`τ`) larger than them. If size matters, each unknown's values only, a method per type
  (`values(::MechanicalUnknown) = (; u)`).
- The files depend on more struct layouts (`Progress`, the conditions held by `LoadReached`): accepted, frames are
  scratch output (`dump/`, not reproducible), remade by a rerun; today a new field already breaks old files.
- The digests hash each frame's arrays (`test/validation/digest.jl`: `u`, `τ`, `J`, `ϵp`, `T`, `pw`, `step`, `t`):
  the digest rebuilds that tuple from the new frame (zeros for a field the body has not, `NaN` for a load step's
  `t`), so the references hold; the tuple simplified afterwards, the references saved again, said so in the commit.
- Cost: `record.jl`, `field.jl`'s quantities, the Makie extension (`frame_title`, the window's quantity list), the
  digest, the tests and the plotting scripts that read frames. Digest-identical through the shim.

### Consistency (found reviewing the proposal, 2026-11-18)

1. **"State" means `D.state` only.** `State` and `D.state` are kept: in the code the name has one meaning, the
   history at the points (`ϵ`, `τ`, `ϵp`, `J`). The words around it follow: the discretum holds the solution,
   `Fields` gives the fields and their initial values. `initial_state!` sets the unknowns' initial values, not
   `D.state`, so it becomes `initial_values!`.
2. **`Progress` without `solved`** (B above).
3. **The gravity a hydrostatic start assumes.** `G` stays a condition (a load: ramped, can be off), so the
   continuum does not see it; `Hydrostatic(; surface, g=9.81)` carries its own (the default a stated choice), and
   `solve!` checks it against the first period's `G` where both are given (a hydrostatic start under another gravity
   refused).
4. **No function kept in the discretum.** A test given as a place is resolved once into its bits; the discretum
   keeps a plain-data stand-in, `Nodes(mask; label)`, never the function (in `Particles.places` and in
   `LoadReached.conditions`, which B compares by value: a closure cannot be). An initial value given as a function
   is used once by `discretize`. (Today the frames store arrays only, `Frame(D, s)`: not a bug now, but the by-value
   comparison and any saved discretum need it.)
5. **The families named.** The unions drawn as families get a name and a docstring each, `const Place =
   Union{Symbol, AbstractShape, Function}`, `InitialValue`, `Loading`, `Steps`, so `reflect.jl`'s `FAMILIES` lists
   them, the `docs` tests check them and `tikz.jl` draws them as the abstract ones.
6. **What a side means, for every condition.** A support on a side is a wall; any other condition the material
   that started there, `Displacement` included (mechanical, not a support: surprising, so said). Each condition's
   docstring says it; a test checks one condition of each kind on a side.

**The method: the digests through A–F and I.** The digests run from the case files, which change only at G; so each of
A–F and I is changed in `src/` and the case reader first and checked digest-identical, then the tests and
`test/validation/` rewritten. G last, its case files converted and the digests' references checked against the
converted ones before they are saved again.

## In detail

Fig. 3 draws the fields of each part, as the parts below give them: drawn by hand, so provisional. Once A–I are in
the code, `tikz.jl` draws it from the code, as it draws Fig. 1 (the families from `reflect.jl`'s `FAMILIES`,
consistency 5), and the hand-drawn one goes. What changes is not marked on it: the table "What goes" lists it. The
report takes Fig. 2 into Part III, beside the generated figure.

## Not proposed

- `ByZone`: the right form for a value given by zone.
- The case layer derived from the types (catalog from the docstrings): a real gain, its own project.

## What goes

| Gone | Replaced by |
|---|---|
| `Time` | `Fields` (initial values), `Evolution(periods)` |
| `Physics.conditions`, `Discretum.physics`, `with_conditions`, `physics_in_force` | the periods' `conditions`, `conditions(D, S)` |
| `Progress.conditions` (identity compare) | `LoadReached(gravity, factor, conditions)`, by value |
| `Space.groups`, `Group`, `GroupCondition`, `Conditions.groups/sides` | `Conditions(place => what…; G)` |
| `Problem`, `extend!`, `Discretum.steps`, the 25 `Union{…,Nothing}` options | `sequence(E; …)` → `Sequence`, `solve!(D, S)` |
| `Physics` (its conditions, its fields) | `Material(; skeleton, water, ice)` |
| `Unknowns`, `Initial`, `D.mechanical/thermal/hydraulic` (`Union{…,Nothing}`) | `Fields(; u=0, T=…)`, `Period(; evolves)`, `D.unknowns` |
| `Period.ramp`, `Period.load` | `Period.loading` (`Ramp`, `History`) (H) |
| the 17 mixed fields of `Skeleton`; the zones read after `discretize` | `Skeleton(; mechanical, thermal, hydraulic, freezing)`; `D.properties` (F, P2) |
| a case's `settings.sequence` (analysis and steps mixed), groups by name | one section per part (G) |
| `Frame`'s own flat fields, `as_frame`, zeros for an absent field, `NaN` for the kind of step, `after(D, (; step, t))` | `Frame(mesh, state, unknowns, progress, step)`, `after(D, step)` with `LoadStep`/`TimeStep` (I) |

## Decisions (the user, 2026-11-18; F, G, H, I added the same day)

1. **C, walls: by the condition's type.** On a side each kind has one sensible meaning: a support (`Free`,
   `Roller`, `Fixed`) is a wall (what lets material sliding onto a base be held; the material that started on a side
   is a `Block` along it), `Drained` and the others the material face (at the current positions a settling column's
   top stopped draining). No `Wall(…)`: it would add words without removing an ambiguity. The rule is written in each
   condition's docstring ("on a side, a wall") and in `Conditions`'. **Tests** `x -> …` as places: in scripts, an
   escape route; never in case files (shapes).
2. **D, output with the call.** `monitor`, `verbose`, `progress` change nothing in the result: they go with
   `solve!(D, S; after, verbose, progress)`, and `monitor` becomes a ready-made `after` (`after=monitor(points)`).
   The `Solver` holds only what decides the solution, what the digests depend on.
3. **E, initial values: typed profiles first, a function as the escape.** The usual starts as plain data,
   checked when made, writable in a case file and drawn in the figures: `Hydrostatic(; surface)`,
   `Linear(; at, value, gradient)`; a number or by zone as today; a function `x -> …` in scripts for anything else
   (the same rule as C's places).
4. **P2, the minimal form** (with F). After `discretize` the material is read only from the points (and the skeleton's
   zone-independent parts). `Skeleton{V}` deferred: its checks are per zone and `set_properties!` works on
   `Properties`; worth it only if the two lists drift (the `docs` test would show it).
5. **Order.**
   1. **A + B + E + H + I, one branch** (the continuum and its evolution): A and E rewrite the same constructors
      (`Physics` → `Material` + `Fields`, `Time` → `Fields` + `Evolution`); apart, every test and the case reader
      would be rewritten twice. B follows A; H is the period's; I reads E's unknowns and B's progress, and E
      rewrites `as_frame`'s readers anyway.
   2. **D** (`sequence`, `solve!(D, S)`): the solver's side only.
   3. **F + P2** (the material by field, one source at the points).
   4. **C** (places): after A, the places resolved where the sequence meets the discretum.
   5. **G** (case files): last, once the structure it mirrors is in place.

   Each step digest-identical, with the case reader, the tests and `test/validation/`, the report's Part III and
   variables section, and the diagrams (`make.jl`, `tikz.jl`) brought along. Each step breaks the scripting API
   (the case files are kept: strings only at the edge), so the bulk of the work is in `test/` and
   `test/validation/`, not `src/`.
