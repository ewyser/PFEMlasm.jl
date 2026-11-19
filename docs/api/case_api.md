# PFEMlasm: one `Case` that exposes everything, serialised as the API (JSON outside, TOML inside)

> Stored 2026-11-15 from a planning session (plan file `~/.claude/plans/cached-drifting-wall.md`). Not started.
> `refactor-time` is merged into `dev`, so the plan can start whenever it is approved. This note is specific to PFEMlasm.
> The method-neutral note beside it, `problem_api.md`, stays a separate proposal, set aside.


> **Superseded again (2026-11-19):** the data model was simplified (`docs/design/simplify-data-model.md`, branch 1):
> `Continuum(; space, material, fields)` (`Material` for `Physics`, `Fields` for the initial values and the fields),
> `Evolution(periods)` (the conditions the periods', `Period(; loading, evolves)`), `discretize(C; …)` without steps,
> `sequence(E; steps, solver)` → `Sequence`, `solve!(D, S)` (no `Problem`, no `extend!`); the case's
> `case_continuum`, `case_conditions`, `case_evolution`, `case_sequence`. The names below are the code's before.

> **Superseded (2026-11-18):** the status block below was checked against the code of 2026-11-15/16; the restructures
> since (`refactor-material`, `refactor-conditions-part`, `refactor-state`, `refactor-discretum`, the 2026-11-17 audit)
> renamed what it and the proposal name. Read: `Discretization(C; …)` / `Discretization(C, mesh; …)` and `Body(…)` are
> one call, `discretize(C; element, elements | h, min_angle, mixed, steps)` / `discretize(C, mesh; spacing, mixed,
> steps)`, returning a `Discretum` (`D`, was `B`; it holds `continuum`, `steps`, `mixed` itself); the plan's checks are
> `discretization_plan` (internal, `(; meshing, mixed, steps)`), the case's `case_discretization_plan`, and
> `case_discretum(case)` builds it (was `case_body`); `B.physics` is `D.physics`; `Mechanics`, `Thermal`, `Hydraulic`
> and `Physics.G` are gone: `Physics(; skeleton, water, ice, conditions, fields)`, the material in `Skeleton` (by zone),
> `Water`, `Ice`, the conditions in `Conditions(; G, groups, sides)` (typed: `Roller()`, `Drained()`, …), the problem's
> fields in `fields` (was `unknowns`); a `Period` carries `conditions` (was `physics`) and `unknowns` (what evolves).
> The proposal below is left as written.

**Status:** `refactor-time` is merged into PFEMlasm's `dev` (15b446e, 2026-11-15), so the plan is ready to start on
approval. Checked against the merged code:
- **`refactor-evolves`** (after this plan was written, 2026-11-15/16) changed what follows, and the plan below is
  updated to it: `Unknowns` is the continuum's, a `Period` says what evolves over it (`unknowns`, derived by default,
  `period_unknowns`); `Stage` is gone, a `Problem` takes one `Solver` per period or one for all, and solves the periods
  it was made for (`start`); the body holds the physics in force (`B.physics`), the continuum only through its
  discretization; a period's physics keeps the same `Mechanics`; a ramp only on the first period. The drawing files'
  periods are one list, `[[settings.sequence]]`, each period's time discretization in its table `steps`
  (`load_steps`, `dt`), PFEMDraw's generic sequence (its catalog names an entry `"period"`). So the `Case`'s `stages`
  became `solvers`.
- `Period`, `Initial`, `Time`, `LoadHistory` and `Solver` are as assumed. `Initial` still accepts functions
  (`initial_value`). The only test that passes one is `test/testset/mesh.jl:180`.
- `Discretization` is `(continuum, meshing, mixed, steps)`:
  - `meshing`, a `Meshing` (element, elements per zone, min_angle) or a `GivenMesh` (mesh, spacing), the given-mesh
    form `Discretization(C, mesh::TriMesh; spacing, mixed, steps)`, which many tests use (`test/period.jl`,
    `test/testset/*.jl`). Step 4 covers it;
  - `mixed::Bool`, the P2+/P1disc formulation;
  - `steps`, a `Vector{Union{TimeSteps,LoadSteps}}`, where `TimeSteps(Δt; Δt_min, Δt_max, θ₁, θ₂)` (bounds resolved,
    `Δt/1024` and `Δt`; θ by the kind of step, `step_theta`) and `LoadSteps(n)`.
- The drawing layer's readers are `case_continuum`/`case_discretization_plan` (`src/case/read.jl`) and
  `case_periods`/`period_option`/`case_period`/`case_time_steps`/`case_solver` (`src/case/run.jl`).

## Context

PFEMlasm describes a problem in two ways that have drifted apart:
- **The types** (after `refactor-time`): `Continuum(Space, Time, Physics)` → `Discretization` (element, sizing, steps per
  period) → `Body`; a `Solver` per period, or one for all; `solve!(Problem(body, solvers))`. Complete and flexible:
  a model per zone, couplings, retention and freezing curves, `LoadHistory`, a period's own physics.
- **The window's case** (PFEMDraw's `Case(Layout, Settings)`): flat catalog keys (`material.model`, zone `E`, `nu`, …),
  mapped by hand in `src/case/read.jl` (`case_continuum`) and `run.jl` (`case_solver`). It reaches only a subset of
  the types: one model kind for every zone, no load history, no retention curve, no period physics, no `kJ`. Scripts
  and tests therefore build the types by hand, and other programs cannot describe a case.

The user's view, agreed: **a `Case` exposes everything that can be set, and the API exposes the `Case` to the
outside.** The `Case` is PFEMlasm's own type, built from the types; the window's `Layout + Settings` becomes a view
of it, so that PFEMDraw stays independent of PFEMlasm.

Decided (2026-11-15):
- Callers: external programs, as **JSON**. TOML stays the internal file format (standing rule); the two are the same
  tree.
- **Mirror the types**: the `Case` and its parts serialise themselves; the JSON Schema is generated from the same field
  tables.
- Coverage: continuum, discretization, solvers, output. Not parametric families.
- **Written forms are what the types store; convenient forms are accepted on input** (`G`, `K` written; `E`, `nu`
  accepted).
- **PFEMDraw's `Case` is renamed `Drawing`** (PFEMDraw is PFEMlasm's own copy, free to change).
- **The HTTP service is postponed**: library functions, the schema and a command-line script first; a service when a
  real external caller exists.
- The window edits a view of the `Case` (a lens), in a later branch.
- Branch `feat-case-api` off `dev` once `refactor-time` is merged; merged `--no-ff` once validated, never into main.

## Before / after

```
BEFORE                                                   AFTER
┌─ PFEMDraw.Case ──────────────────┐                     ┌─ Case (PFEMlasm) ── everything that can be set ─────┐
│ layout   ::Layout   geometry     │                     │ continuum      ::Continuum     space, time, physics │
│ settings ::Settings flat keys    │                     │ discretization ::Discretization element, steps      │
└────────────────┬─────────────────┘                     │ solvers        ::Vector{Solver} one per period      │
                 │ case_continuum, case_discretization_plan   │ output         ::Output         recording           │
                 │ (by hand, a subset)                   └──────┬────────────────────────────▲─────────────────┘
                 ▼                                   case_dict  │  field tables      Case(d) │
┌─ Continuum ─┐ ┌─ Discretization ─┐ ┌─ Solver[] ┐              ▼                            │
│ space       │ │ continuum        │ │ per period│   ┌─ Dict tree ═ TOML ═ JSON ── the API ─────────────┐
│ time        │ │ element          │ │ (how)     │   │ format, version, continuum, discretization,      │
│ physics     │ │ elements, steps  │ └───────────┘   │ solvers, output      (schema: case.schema.json)  │
└─────────────┘ └──────────────────┘                 └──────────────────────────────────────────────────┘
 scripts: built by hand                                          ▲ Drawing(case) / merge_drawing (step 7)
                                                     ┌─ PFEMDraw.Drawing (was Case) ┐  the window edits a view
                                                     │ layout, settings             │
                                                     └──────────────────────────────┘
```

### `Case` (`src/case/case.jl`; the top of the load stack, after the solver and post)

```
Case(continuum, discretization, solvers, output)
Case(C; discretization=(; element, h | elements, min_angle, steps), solvers=[Solver()], output=Output())
```

- `continuum ::Continuum`: what is modelled (method-agnostic).
- `discretization ::Discretization`: how it is discretized in space and time. Its `continuum` is the case's, which the
  constructor checks (`===`), and the file does not write it twice.
- `solvers ::Vector{Solver}`: one per period (count checked), how each is solved; what each solves for is its
  period's (`unknowns`, in the continuum).
- `output ::Output`: `Output(; record=false, every=nothing)`, `record_frames`' settings. Today these come from the
  catalog's `plot.*`.

`run_case(case::Case; folder, overrides…) -> (B, results)`: `Body(case.discretization)`, `solve!(Problem(B, solvers))`,
recorded per `output`. `run_case(d::Drawing)` is `run_case(Case(d))`.

## The format

```json
{ "format": "pfemlasm-case", "version": "1.0.0",
  "continuum": {
    "space":   { "L": [1.0, 10.0], "tol": 1e-8,
                 "zones":  [{ "name": "soil", "shape": { "type": "block", "lo": [0, 0], "hi": [1, 10] } }],
                 "groups": [{ "name": "load", "shape": { "type": "block", "lo": [0, 10], "hi": [1, 10] }, "boundary": true }] },
    "time":    { "initial": { "pw": { "type": "hydrostatic", "level": 10.0 } },
                 "periods": [{ "duration": 9823.0, "inertia": false, "plastic": false, "ramp": 0.0 }] },
    "physics": { "G": 0.0,
                 "mechanics": { "model": { "soil": { "type": "von_mises", "G": 5.0e6, "K": 1.0e7, "Hp": 0.0, "c0": 3.0e3, "cr": 3.0e3 } },
                                "rho": 2155.0, "law": "hencky",
                                "sides": { "bottom": "fixed", "left": "roller", "right": "roller", "top": "free" },
                                "groups": [{ "group": "load", "kind": "traction", "values": { "tz": -1.0e4 } }] },
                 "hydraulic": { "n": 0.3, "deforming": true, "k": 1e-5, "Kw": 2.2e9, "rho_w": 1000.0,
                                "retention": { "type": "saturated" }, "sides": ["top"] } } },
  "discretization": { "element": "T7", "elements": 80, "min_angle": 25.0, "mixed": true,
                      "steps": [{ "type": "time_steps", "dt": 98.0 }] },
  "solvers": [{ "tol": 1e-9 }],
  "output": { "record": true, "every": 491.0 } }
```

A period's `unknowns` is written only when given (`"unknowns": ["T"]`); omitted, it is derived from its physics, as
here (the displacement and the pore pressure).

Rules:
1. **Keys are field names, ASCII-transliterated** by one fixed map (`ρ` → `rho`, `κs` → `kappa_s`, `γ` → `gamma`,
   `θ₁` → `theta1`, `c₀` → `c0`). SI throughout, angles in radians; each field's unit and meaning are in the schema.
2. **Written = stored; accepted = convenient.** Written: the stored form (`G`/`K`, `elements` per zone; a value per zone
   as one number when every zone shares it, else a map by zone name). Also accepted on input, converted once, never
   written: `E`/`nu`, `h`, a vector in zone order. Writing then reading is exact.
3. **Polymorphic fields are tagged** with `"type"`, a snake_case tag naming the concrete type: shapes, models, elastic
   laws, SFCC, retention, elements, step kinds, initial fields.
4. **Data only.** No input is evaluated as code. `Initial`'s functions (`x -> value`) become field kinds first
   (step 1); a `Region` shape is refused with a message.
5. `Inf` is the string `"Inf"` in JSON (`inf` in TOML); `nothing` (a solver option left to its default) is an omitted
   key.
6. `format` and `version` (semver): a newer major version is refused; older ones are migrated or refused with a
   message.

## One source: the field tables

`get_case_fields()` (`src/case/fields.jl`; a function, per the house rule) gives, per tag, the type, how it is built,
and its fields: `(key, field, kind, unit, doc, accepts)`. `kind` is from a small vocabulary: `number`, `integer`,
`bool`, `string`, `enum(values)`, `by_zone(kind)`, `list(kind)`, `map(kind)`, `tagged(Abstract)`, `optional(kind)`.
Derived from it:
- `case_dict(case)`: walks the fields with `getfield`;
- `Case(d)`: calls the types' constructors, whose own checks stay the only checks, and rethrows each error with its
  path (`continuum.physics.mechanics.model.soil.c0: …`), collecting every error of a level;
- `case_schema()`: JSON Schema 2020-12, committed as `docs/api/case.schema.json`;
- later, the window catalog's fields where they coincide (step 7).

Two guards against drift:
- a test fails when a described type has a field its table does not list;
- a test fails when the committed schema differs from the generated one.

Copied files stay verbatim (the copy-only rule): the models are built positionally from the tables, and `models.jl`
gets no new constructors.

## Sequence diagrams

**1. An external program runs a case (JSON in, results out)**

```
 caller           load_case / Case(d)       field tables              constructors              run_case
   │                     │                        │                          │                       │
   │── case.json ───────▶│                        │                          │                       │
   │                     │ from_json → Dict       │                          │                       │
   │                     │ version checked        │                          │                       │
   │                     │── each section ───────▶│                          │                       │
   │                     │                        │ keys → fields            │                       │
   │                     │                        │ "type" → concrete type   │                       │
   │                     │                        │ E,nu → G,K;  h → counts  │                       │
   │                     │                        │── keyword arguments ────▶│                       │
   │                     │                        │                          │ Space, Time, Physics, │
   │                     │                        │                          │ Continuum,            │
   │                     │                        │                          │ Discretization,       │
   │                     │                        │                          │ Solver (their checks) │
   │                     │                        │◀── ArgumentError ────────│                       │
   │◀── errors, each with its JSON path ──────────│                          │                       │
   │                     │◀──────────────────────────── Case ────────────────│                       │
   │── run_case(case) ──────────────────────────────────────────────────────────────────────────────▶│
   │                     │                        │                          │     Body(discretization)
   │                     │                        │                          │     solve!(Problem(B, solvers))
   │                     │                        │                          │     record_frames (output)
   │◀── results (iterations, time series), frames.jld2 ─────────────────────────────────────────────│
```

**2. Writing a case and its schema**

```
 caller              save_case                  case_dict                 field tables
   │                     │                          │                          │
   │── save_case(f, c) ─▶│                          │                          │
   │                     │── case_dict(c) ─────────▶│                          │
   │                     │                          │── each field of c ──────▶│
   │                     │                          │◀── key, written form ────│  G,K (not E,nu); a number
   │                     │                          │                          │  if one for every zone
   │                     │◀── Dict tree ────────────│                          │
   │                     │ ".json" → to_json        │                          │
   │                     │ ".toml" → TOML           │                          │
   │◀── file ────────────│                          │                          │
   │                     │                          │                          │
   │── case_schema() ───────────────────────────────────────────────────────────▶│  kinds → JSON Schema types
   │◀── schema (units, descriptions, enums, tags) ───────────────────────────────│
```

**3. A window drawing becomes a case (step 6: one way, today's mapping)**

```
 user / test        load_drawing             Case(drawing)              case_continuum & co.
   │                     │                          │                          │
   │── drawing.toml ────▶│                          │                          │
   │◀── Drawing ─────────│                          │                          │
   │── Case(drawing) ──────────────────────────────▶│                          │
   │                     │                          │── layout, settings ─────▶│ catalog keys → types
   │                     │                          │◀── Continuum, steps, ────│ (case_continuum,
   │                     │                          │    solvers, output       │  case_discretization_plan,
   │◀── Case ───────────────────────────────────────│                          │  case_solver)
   │── save_case("case.json", c) ──▶ …diagram 2…
```

**4. The window edits a case (step 7, later: the lens)**

```
 user             draw_case(case)            Drawing(case)            PFEMDraw window         merge_drawing
   │                     │                          │                          │                       │
   │── draw_case(c) ────▶│                          │                          │                       │
   │                     │── view ─────────────────▶│                          │                       │
   │                     │                          │ what the catalog shows;  │                       │
   │                     │                          │ the rest marked "set     │                       │
   │                     │                          │ outside the window"      │                       │
   │                     │◀── Drawing ──────────────│                          │                       │
   │                     │── draw(drawing; catalog, check, …) ────────────────▶│                       │
   │◀──────────────────────────── edits on the canvas and the pages ──────────▶│                       │
   │                     │◀── Drawing′ (Create…) ─────────────────────────────│                       │
   │                     │── merge_drawing(c, drawing′) ──────────────────────────────────────────────▶│
   │                     │                          │                          │  edits put over c;    │
   │                     │                          │                          │  what the view lacks  │
   │                     │                          │                          │  carried unchanged    │
   │◀── Case′ ───────────────────────────────────────────────────────────────────────────────────────│
```

Lens laws, tested on every example:
- `Drawing(merge_drawing(c, d)) == d`: an edit is kept;
- `merge_drawing(c, Drawing(c)) == c`: opening and closing changes nothing.

## Steps (each its own commit, checked)

0. `refactor-time` is merged, so this step is:
   - branch `feat-case-api` off `dev`;
   - add JSON.jl;
   - update `docs/api/case_api.md`, the stored copy (still untracked), to this plan;
   - commit that file as the branch's first `docs:` commit.
1. **Data only**: `Initial`'s functions become field kinds (`Hydrostatic(; level, ρw)`, `LinearProfile(; z0, value,
   gradient)`), evaluated where `initial_state!` reads them; `test/testset/mesh.jl:180` uses `Hydrostatic`. Results
   digest-identical (`test/validation/digest.jl`).
2. **Rename PFEMDraw's `Case` to `Drawing`** (`save_case`/`load_case` → `save_drawing`/`load_drawing`), in PFEMDraw
   and in `src/case/`. Purely mechanical: the drawing files' format is unchanged, tests green, window screenshots
   unchanged.
3. **`Case`, `Output`, the field tables, `case_dict`/`Case(d)` for the continuum**: space, shapes, time, periods,
   `LoadHistory`, physics and its parts, models, laws, SFCC, retention. Round trip: `Case(case_dict(c))` equal to `c`
   for every continuum built in `test/` and `test/validation/`.
4. **The same for `Discretization`, `Solver`, `Output`**:
   - `nothing` fields are omitted; `limit` is a string; `monitor` is a list of points.
   - `mixed` is written.
   - `steps` is a tagged list: `time_steps` (`dt`, `dt_min`, `dt_max`, `theta1`, `theta2`) or `load_steps` (`n`).
   - A given mesh is plain data and is written inline as `"mesh": { "element": …, "vertices": [[x, z], …],
     "triangles": [[i, j, k], …] }`, plus `spacing`. These are the corner vertices `x[1:nv]` and the corner rows
     `e2n[1:3, :]`, and reading rebuilds them with `TriMesh(xv, tri; element)` and then `Discretization(C, mesh; …)`.
     Check that the rebuilt mesh is exact: same `x`, same `e2n`.

   The round-trip tests are the same as in step 3, now for whole cases, including the given-mesh cases in
   `test/period.jl`.
5. **I/O and schema**: `save_case`/`load_case` (`.toml`, `.json`), `to_json`/`from_json`, `Inf`, the version check,
   `validate_case(d) -> errors with paths`, `case_schema()` and the committed schema. Every example validates
   (JSONSchema.jl as a test extra).
6. **Drawings → cases, and the run**: `Case(drawing)`, `run_case(::Case)`, `scripts/run.jl case.json|case.toml`. Every
   `test/case/*.toml` exported to `test/case/*.json`; a run from the JSON is digest-identical to today's
   `run_case(drawing)`. The validation scripts that build types by hand move to `Case`.
7. **(own branch, later) The lens**: `Drawing(case)`, `merge_drawing`, `draw_case(::Case)`; the lens laws on every
   example; catalog fields derived from the field tables where they coincide. Drawing files become an import format.
8. **(later, when a caller exists) HTTP service**: a `PFEMlasmHTTPExt` package extension serving the schema, validate,
   and jobs (one at a time, localhost).

## Verification

- Exact round trips: types → `Case` → dict → JSON → dict → `Case`, and TOML ↔ JSON, for every example.
- Digest-identical runs (`test/validation/digest.jl`, the 7 cases) from JSON, against the current path.
- The schema validates every example. Invalid inputs are refused with the expected paths: an unknown key, a missing
  zone value, an unknown tag, a group naming no group, `Inf` written as a number, a solver count not matching
  the periods, a period evolving a field its physics has no part for.
- Docs: a "Case API" section in `CLAUDE.md`, a format reference in `docs/api/` generated from the tables, and the
  sequence diagrams above kept there.

## Critical files

- New: `src/case/{case,fields,dict,io,schema}.jl`, `scripts/run.jl`, `docs/api/case.schema.json`,
  `test/testset/case_api.jl`.
- Moved or renamed: today's `src/case/{read,run,catalog,check,window,examples}.jl` become the drawing layer
  (`src/case/drawing/`), and PFEMDraw's `case.jl` (`Case` → `Drawing`).
- Changed: `src/continuum/time.jl` (`Initial` field kinds), `src/solver/evaluate.jl` (their evaluation),
  `src/PFEMlasm.jl` (includes, exports), `Project.toml` (JSON; JSONSchema test extra).
- Reused:
  - the keyword constructors and checks of `Space`, `Group`, `Physics` and its parts, `Period`, `Initial`, `Time`,
    `Continuum`, `Discretization`, `Solver`;
  - `zone_values`/`by_zone` (`physics.jl`);
  - `case_continuum`, `case_discretization_plan` (with `case_time_steps`), `case_solver` for `Case(drawing)`;
  - `record_frames` (`src/post/record.jl`).
