# A method-neutral problem description: design note

Status: proposal, nothing implemented; set aside (2026-11-15), kept as a design note. Its *stages* are called
*periods*, and a period's `solve` its `unknowns`, as PFEMlasm names them since `refactor-evolves` (a period of the
continuum's time, what evolves over it, its time discretization in its table `steps`); its facts about PFEMlasm
describe the code after that branch. Paths are relative to `~/Dropbox/Jobs/side-project/git/`.
`EP` = ElastoPlasm.jl, `PF` = PFEMlasm.jl, `ED` = `EP/lib/EasyDraw`, `PD` = `PF/lib/PFEMDraw`.

**The requirement in one sentence.** A problem file says *what* is solved: geometry, fields, materials, initial
state, conditions, loads and periods. It never says *how*. The same file, byte for byte, goes to ElastoPlasm (MPM),
PFEMlasm (PFEM), SPHlasm (SPH), a finite-difference code or a FEM code. Each code's numerics sit in an optional
section named after the code, which the other codes keep without reading.

---

## 1. The problem today

### 1.1 What is shared

EasyDraw has a clean geometric core, and both codes use it:

- **Shapes and zones**: `Polygon`, `Block`, `Ball`, `Region`, `Zone(name, shape)`, with "last zone wins"
  (`ED/src/shapes.jl`, `ED/src/layout.jl:30`, `ED/src/sample.jl:22`, `zone_at`).
- **`Layout`** (`ED/src/layout.jl:83`) has the fields `L`, `nel`, `ni`, `zones` and `folder`. **`Settings`**
  (`:139`) holds plain values by zone name (`zones`), plus `defaults`, `sides`, `options` and `run`. **`Case`**
  (`ED/src/case.jl`) is a layout with its settings, checked against each other. A case is one TOML file
  (`save_case`/`load_case`).
- **`Catalog`** (`ED/src/catalog.jl`): what a host offers, as `Field`s (menu, numeric, integer, list), boundary kinds
  and run fields. A host builds it as a plain `Dict` (EP `src/home/api/solver/catalog.jl`; PF `src/case/case.jl:50`).
- **Window**: separate pages (`ED/src/pages/`), with the host's hooks for checking, saving and loading.
- **Meshing support**: `partition` and `write_geo`, which turn zones into disjoint regions for a mesher. PF uses
  them in `Discretization` (`PF/src/physics/discretization.jl`).

EasyDraw gives values **no meaning**: `Settings` is an untyped bag. That is why it stays independent of any host. It
is also the reason no file can be shared: what the values mean lives in each host (`case_physics` in both codes).

### 1.2 What is duplicated: PFEMDraw

`PD` is a copy of `ED` taken at commit `7cca3ad`, which is still EasyDraw's `HEAD`: EasyDraw has had no commits
since. So the drift goes one way only, and merging it back is a 3-way merge with an empty side. 31 files differ:
`diff -r` gives +692/−164 lines, and four directories exist only in `PD`. Every change is marked `# PFEM:`.

| PFEMDraw addition | Where | Generic or PF's own |
|---|---|---|
| `Layout.groups::Vector{Zone}`: named shapes picking nodes | `PD/src/layout.jl:58,90` | generic: a named boundary or subset (§2) |
| `Spot <: AbstractShape`: the nearest point | `PD/src/shapes.jl` | generic |
| `Settings.groups` (kind per group), `Settings.group_values` | `PD/src/layout.jl:124` | replaced by `Condition` (§3) |
| `group_members(shape, x[, boundary])` | `PD/src/sample.jl` | generic (points in, indices out) |
| `boundary_vertices(triangles, n)` | `PD/src/sample.jl` | mesh-specific: stays PF's |
| `zone_areas(partition, nz)` | `PD/src/partition.jl` | generic geometry |
| `sincospi` in a `Ball`'s outline (exact quarters) | `PD/src/partition.jl` | a bug fix: moves up |
| `Field.show_if` as a list of conditions (OR of ANDs); `Field.page`, `Field.section` | `PD/src/catalog.jl:42` | generic UI: moves up |
| `Catalog.sequence`, `.entry`, `.sections`, `.combinations`, `.groups`, `.group_fields`, `.group_colors` | `PD/src/catalog.jl` | replaced by typed periods, variables, presets (§3, §4) |
| Pages Mesh, Boundaries, Workflow; `OptionGroups.qml` | `PD/src/pages/` | Boundaries → shared *Conditions* page, Workflow → shared *Periods* page, Mesh → shared *Preview* page fed by a host hook |
| `draw(case; mesh, element, boundary)` hooks | `PD/src/draw.jl` | generalised as `preview(case)` (§4) |

### 1.3 Where each code's vocabulary leaks in

Some keys are *method* concepts sitting in shared structures. Others are *physics* words that mean different
things in the two codes. The second kind is worse, because it fails silently.

**Method leaks (a solver's numerics stored as if they were the problem):**

| Key, location | Concept | Problem |
|---|---|---|
| `Layout.nel`, `Layout.ni` (`ED/src/layout.jl:83`) | MPM grid cells; particles per cell and axis | In the geometry type itself. PF ignores both (its `terzaghi_case.toml` writes `nel = [2, 20]`, `ni = 1` to satisfy the type). |
| `mesh.elements` as a **zone property** (`PF/src/case/case.jl:56`) | PFEM mesh density | Stored next to `E` in `[settings.zones.soil]`. |
| `mesh.element` (`T3`…`T7`), `mesh.sizing`, `mesh.h`, `mesh.alpha`, `mesh.remesh` | PF mesher, alpha shape, remeshing | In `[settings.options.mesh]`. |
| `Discretization(layout; element, elements, h, min_angle)` (`PF/src/physics/discretization.jl`) | PF's mesher input | PF's own type: fine. But it wraps the shared `Layout`. |
| `solver.formulation` (displacement or mixed), `solver.gamma` | PF's mixed P2+/P1disc penalty | |
| EP `basis.*`, `stab.*` (incl. `sfrac`, `damping`, `musl`), `nonloc.*`, `dtype`, `backend`, `solution` | MPM basis, transfer, stabilisation, DR | `[settings.options]`, mixed with EP's physics sections `material` and `grf` (`get_physics_sections`, EP `src/boot/needs/types/problem/case.jl:155`). |
| EP `run.workflow` = `"elastodynamic! + elastoplastic!"`, `"elastoquasistatic!"`; `run.lstps` | solver function names; DR load steps | The analysis is spelled as EP function names. |
| PF period `steps.dt`, `steps.load_steps`; the `Solver`'s fields (`PF/src/solver/solver.jl`) | time step, load steps | In `[[settings.sequence]]`, each period's table `steps`, next to the physical `duration` and `analysis`. |
| `run.folder` (EP), `layout.folder` (ED) | where outputs go | Execution, not problem. |
| `plot.*`, `output.*` (both codes) | recording | Execution. |

**Physics leaks (the same word, different meanings, or the same meaning, different words):**

| Concept | EP | PF | Hazard |
|---|---|---|---|
| density | `rho0` = **grain** density; body density `(1−n0)·rho0` (`mpts.s.m`, EP `architecture.md`) | `rho0` = **body** density when dry, the grains' only when saturated (`density(k)`, `PF/src/case/case.jl:328`) | `rho0 = 2700, n0 = 0.1` weighs 2430 kg/m³ in EP and 2700 in PF. **The same file gives different results without any error.** |
| initial temperature | `T` (zone) | `T0` (zone) | |
| thermal conductivity | `k` | `kappa_s` | `k` reads as hydraulic conductivity to a PF user, whose key is `kw`. |
| specific heat | `cp` | `cs` (with `rho_s`) | |
| elastic law | `material.elastic` = `hencky`, `improved_hencky`, `hypoelastic` | `material.law` = `hencky`, `hypoelastic` | |
| plastic model | `material.plastic` = `DP`, `VM` | `material.model` = `VM`, `DP`, `DPC`; `material.behaviour` = elastic or plastic | One global choice, not per zone. |
| Drucker–Prager in 2D | plane-strain Mohr–Coulomb fit (EP `planned-improvements.md`) | to check | `"DP"` may mean two different cones. |
| von Mises `c0` | read as a Lode radius `√(2J₂)` (EP `architecture.md`) | to check | the same, by a factor √2 |
| gravity | **hard-coded 9.81**, ramped by `tg` (EP `src/home/core/solver/explicit/get.jl:94-96`, `workflow.jl:87`) | `run.G` | Gravity is not in EP's case at all. |
| drained sides | — | `hydraulic.drained` (an *option*, `PF/src/case/case.jl:138`), separate from `sides` | A boundary condition stored as an option. |
| roller on a group | — | direction guessed from the nodes' spread (`PF/src/physics/physics.jl:349`) | A stated choice, not a normal. |
| `force` group | — | shared **equally by the nodes** (`node_force`) | Depends on the discretisation. |
| plane strain | implicit | implicit | Never written. |
| when sides and groups apply | sides on fixed grid nodes (`EP/src/home/init/mesh/get_bc.jl`) | at the nodes' **initial** positions, following the material (`case_physics` docstring) | The same `roller` side acts on space in EP and on material in PF. |

---

## 2. A layered model

### 2.1 What may know what

```
            (knows nothing below it)
 ┌──────────────────────────── shared description package ────────────────────────────┐
 │  vocabulary  →  geometry (Layout)  →  problem (Model)  →  Case (+ codes, + draw)     │
 │  TOML ⇄ dict ⇄ JSON, JSON Schema, validate, presets                                  │
 └───────────────▲───────────────────────────▲──────────────────────────▲──────────────┘
                 │                           │                          │
       EasyDraw window (QML)          ElastoPlasm, PFEMlasm,       any non-Julia code
       knows: description,            SPHlasm, FD code: each       (reads the JSON with the schema)
       a host's Catalog (data)        reads Case → its own types
       and hooks (functions)          (host interface, §4)
```

- The geometry knows no problem. A problem refers to zones, sides and groups **by name** only.
- The problem knows no code. `codes.<name>` is opaque data, kept verbatim.
- The window knows the description and *a* catalog. It never knows *which* code the catalog comes from.
- A code knows the description and its own namespace. It never reads another code's namespace.

**Packaging recommendation** (question Q6): put the description in its own small package. It depends on `TOML` and a
JSON library only, with no QML. EasyDraw becomes the window plus the geometry utilities and depends on it. Today a
finite-difference code that wants `Layout` must install QML; it loads lazily, but the install is still required.

### 2.2 Before and after (one notation: `Type`, then `field ::type  meaning [unit]`)

**Before.** `ED` has the parts without `+`. `PD` adds the parts marked `+`.

```
Layout                         Settings                              Catalog
 L      ::Vector{Float64} [m]   zones    ::Dict{String,Dict}           zone     ::Vector{Field}
 nel    ::Vector{Int}   (MPM)   defaults ::Dict{String,Any}            boundary ::Vector{String}
 ni     ::Int           (MPM)   sides    ::Dict{String,String}         colors, side
 zones  ::Vector{Zone}          options  ::Dict{String,Any} (all codes) options  ::Vector{Field}
 folder ::String        (exec)  run      ::Dict{String,Any} (all codes) run      ::Vector{Field}
+groups ::Vector{Zone}         +groups       ::Dict{String,String}    +period, sections, combinations,
                               +group_values ::Dict{String,Dict}       groups, group_fields, group_colors
Case = (layout ::Layout, settings ::Settings)
```

**After** (shared package):

```
Case                                    the file
 format      ::String        "problem-case" (identifies the format)
 version     ::VersionNumber the format's version, e.g. 1.0.0
 title       ::String        a short name
 description ::String        free text (stands in for the TOML comments that JSON cannot hold)
 layout      ::Layout
 model       ::Model
 codes       ::Dict{String,Dict{String,Any}}   per-code options, by code name; opaque, kept verbatim
 draw        ::Dict{String,Any}                window aids only (snap spacing, picture); no solver reads it

Layout                                  geometry only
 L      ::Vector{Float64}  domain size [m], 2 entries (x, z) or 3 (x, y, z), lower corner at 0
 zones  ::Vector{Zone}     named regions; last one wins
 groups ::Vector{Group}    named subsets of the boundary or the body, for conditions

Zone
 name   ::String
 shape  ::AbstractShape    Polygon | Block | Ball | Region (code only)

Group
 name   ::String           unique among groups and side names
 shape  ::AbstractShape    Polygon | Block | Ball | Spot
 on     ::String           "boundary" (the body's boundary inside the shape) | "body" (the body inside it)

Model                                   the physics: what is solved
 planar      ::String               "plane_strain" (2D); "" in 3D. Later "axisymmetric"
 variables   ::Vector{String}       fields that exist: subset of {"u", "T", "pw"} (vocabulary §2.3)
 materials   ::Dict{String,Material} by zone name
 defaults    ::Material             for any property or law a zone does not set
 initial     ::Dict{String,Dict{String,Any}}  by zone name: variable or state → value (T, pw, v, stress)
 body_forces ::Vector{BodyForce}
 conditions  ::Vector{Condition}    in order; later wins (§3.4)
 histories   ::Dict{String,History} named time functions
 periods      ::Vector{Period}        in order; none = no run (a description only, e.g. for FD sampling)

Material
 laws       ::Dict{String,String}   "elastic" => "hencky" | "hypoelastic" | "linear"…,
                                    "plastic" => "none" | "von_mises" | "drucker_prager" | "capped_drucker_prager"
 properties ::Dict{String,Any}      property key → value, SI (vocabulary); "<code>.<key>" for a code's own

BodyForce
 name    ::String       e.g. "gravity"
 kind    ::String       "gravity" (acceleration [m/s²], times the density) | "volume" (force density [N/m³])
 value   ::Vector{Float64}  in global axes, e.g. [0, -9.81]

Condition                               §3
 name       ::String        unique; default "<target>.<variable>"
 target     ::String        a side ("left", …) or a group name
 variable   ::String        "u" | "T" | "pw"
 type       ::String        "held" | "flux" | "exchange" | "one_sided"
 components ::Vector{String} vector variables only: from {"x","y","z"} or {"n","t"}; [] = all
 values     ::Dict{String,Any}   by the type's keys (§3.2); constants or a profile
 attach     ::String        "material" | "space" (default by target: side → "space", group → "material")
 preset     ::String        the preset it came from ("roller", …), for the window and messages; not read by codes

History                                 piecewise linear, held beyond the ends (PF's LoadHistory)
 t ::Vector{Float64}  times [s] of the period's own clock, increasing
 f ::Vector{Float64}  factor

Period
 name     ::String
 unknowns ::Vector{String}    variables that evolve over this period (⊆ model.variables); the others are held as they are
 analysis ::String            "static" | "quasi_static" | "dynamic"
 duration ::Float64           [s]; for "static", the pseudo-time of the load factor (default 1)
 yield    ::Bool              plasticity active (PF's `plastic`, EP's elastic or plastic phase)
 scale    ::Dict{String,String}  condition or body-force name → history name; unlisted = factor 1
 codes    ::Dict{String,Dict{String,Any}}  this period's per-code options (time step, load steps…)
```

What goes away: `Settings` (its untyped `options` and `run` are what leak), `Layout.nel`/`ni`/`folder`, the
group-kind strings (they become presets, §3.3) and the catalog's `period`/`sections`/`combinations`/`groups` (they
become the typed model, with the catalog saying what a host supports, §4).

### 2.3 The vocabulary: one table, everything derived from it

One function per table, never a `const` (EP's house rule). It is the single source of truth for validation, the
schema, the window's labels and the docs:

```julia
get_variables()  # (; u=(; name="displacement", unit="m", rank=:vector),
                 #    T=(; name="temperature", unit="K", rank=:scalar),
                 #    pw=(; name="pore pressure", unit="Pa", rank=:scalar))
get_properties() # (; E=(; name="Young's modulus", unit="Pa", min=0, variables=("u",)),
                 #    nu=(; …, unit="1", min=-1, max=0.5), rho_s=(; "grain density", "kg/m³"), n0=(; "porosity", "1"),
                 #    c0, cr, phi [rad], psi [rad], Hp [Pa], sigma_t [Pa], k_h [m/s], kappa_s [W/(m K)],
                 #    c_s [J/(kg K)], beta_s [1/K], …)
get_laws()       # (; elastic=(; hencky=(; needs=("E","nu")), hypoelastic=…, improved_hencky=…),
                 #    plastic=(; none=(;), von_mises=(; needs=("c0",)), drucker_prager=(; needs=("c0","phi")), …))
get_condition_types(), get_presets(), get_analyses()
```

Two rules settle the leaks in §1.3:

- **One name, one meaning, written down.** `rho_s` is the grain density and `n0` the initial porosity. The bulk
  density `(1−n0)·rho_s` (plus `n0·rho_w` when saturated) is *derived* by each code; it is never a key. `rho0`
  leaves the shared vocabulary. Each law's definition says what its parameters mean (for example, von Mises `c0` =
  `√(2J₂)` at yield; the 2D Drucker–Prager fit), and both codes must implement that definition or refuse it.
- **A property the vocabulary lacks is namespaced**: `"pfemlasm.dc_max"`, `"elastoplasm.cp"`. It is valid and kept
  verbatim. Other codes ignore it, and their `check` warns if it matters to them (it does not). Once two codes share
  a property, it moves into the vocabulary.

Random fields (EP's `grf`) are physics, a heterogeneous property. They can be a property value of the form
`{mean, std, covariance, lengths, seed}`. Each code samples the field at its own points, so two codes give different
realisations; I recommend leaving `grf` in `codes.elastoplasm` until a second code needs it.

### 2.4 Method-neutral or not: the test, and where each current key goes

**The test.** A key belongs to the shared layer only if its value would stay the same whichever method solved the
problem, and refining the discretisation would not change it. Under that test, element counts, particle counts,
time steps, load-step counts, damping used to reach equilibrium, penalties, stabilisation and remeshing all belong to
a code. Durations, loads, laws, properties, conditions and `yield` belong to the problem.

| Today | Moves to | Note |
|---|---|---|
| `Layout.nel` | `codes.elastoplasm.grid.nel` | EP's background grid; other codes do not have it. |
| `Layout.ni` | `codes.elastoplasm.grid.ni` (particles per cell and axis); the window's snap lattice → `draw.snap` | The window snaps to `h/ni` today (`snap_point`). Snapping is a drawing aid, so it goes in `draw`. The points preview comes from the host's `preview` hook (§4.3). |
| `Layout.folder`, `run.folder` | nothing (argument of `solve(case; folder)`) | |
| `mesh.elements` (PF zone property) | `codes.pfemlasm.zones.<zone>.elements` | Per-zone hints are namespaced too. |
| `mesh.element` (`T3`…`T7`), `mesh.sizing`, `mesh.h`, `mesh.alpha`, `mesh.remesh` | `codes.pfemlasm.mesh.*` | |
| `Discretization` (PF type) | unchanged, PF's own; built by PF's reader from `layout` + `codes.pfemlasm` | The shared layer gains `zone_areas` (geometry). |
| `solver.formulation`, `solver.gamma` | `codes.pfemlasm.solver.*` | |
| PF period `steps.dt`, `steps.load_steps` | `periods[i].codes.pfemlasm.{dt, load_steps}` | |
| PF period `duration` | `periods[i].duration` | physical |
| PF period `analysis`, `elastic` | `periods[i].analysis` (`quasi-static` → `quasi_static`), `periods[i].yield = !elastic` | |
| PF `ramp` | a `History` on `gravity`, listed in `periods[i].scale` | |
| PF `run.G` | `model.body_forces = [gravity [0, -G]]` | |
| PF `hydraulic.drained` (option) | conditions: `drained` preset on each listed side | |
| PF `hydraulic.Kw`, `hydraulic.rho_w`, `thermal.*` constants | vocabulary properties in `model.defaults` (`K_w`, `rho_w`, …) | Water and ice are materials, not options. |
| PF `mechanical.status`, `thermal.status`, `hydraulic.status` | `model.variables` | |
| PF `material.law`, `material.model`, `material.behaviour` | `Material.laws` per zone (`behaviour = elastic` → `plastic = "none"`) | |
| EP `material.elastic`, `material.plastic` | `Material.laws` per zone | EP's points carry one law per run (`CM` is one type). EP's `check` refuses mixed laws until it supports them. |
| EP `basis`, `stab`, `nonloc`, `dtype`, `backend`, `solution`, `plot`, `output` | `codes.elastoplasm.*` | `nonloc.ls` is a regularisation length; I recommend the code side for now. |
| EP `run.te`, `tg`, `tep`, `workflow`, `lstps` | periods (§5.3 shows the mapping); `lstps` → `periods[i].codes.elastoplasm.lstps` | `elastodynamic!` with damping to reach equilibrium is EP's *way* to solve a `static` period, not the period itself. |
| EP hard-coded `G = 9.81` | `model.body_forces` | A real code change in EP (`get_g`). |
| EP zone `v`, `T` | `model.initial.<zone>.{v, T}` | |
| EP `cp`, `k` | `c_s`, `kappa_s` | |
| catalog `Field.scale` (display kPa, MPa) | stays in the catalog | Display only. Files are SI. |

---

## 3. A generic condition vocabulary

### 3.1 The shape of every condition

```
Condition = (target, variable, type, components, values, history, attach)
```

- **target**: a side (`left`, `right`, `bottom`, `top`, and `front`, `back` in 3D) or a group.
- **variable**: `u`, `T` or `pw`.
- **type**: one of four.
- **components**: for vector variables only.
- **values**: keyed by the type.
- **history**: through `period.scale`, by the condition's name. A condition no period scales is at factor 1.
- **attach**: `space` (on the places inside the target at the current time, e.g. a wall) or `material` (on the
  material that was inside the target at the start, e.g. a footing glued to the soil). This is a modelling choice,
  not a method choice. Writing it down removes the EP/PF mismatch of §1.3.

### 3.2 The four types

| type | meaning | values (keys) | u | T | pw |
|---|---|---|---|---|---|
| `held` (Dirichlet) | the variable equals a value | `value` (scalar or per component) or `profile` | displacement [m] | T [K] | pw [Pa] |
| `flux` (Neumann) | the conjugate flux is given | `value`: traction [Pa]; or `resultant` [N/m in 2D, N in 3D] spread uniformly over the target | traction | heat flux [W/m²] | water flux [m/s] |
| `exchange` (Robin) | flux = `coefficient · (variable − ambient)` | `coefficient`, `ambient` | spring support [Pa/m] | convection h [W/(m² K)], Ta [K] | leakage [1/s], external pw |
| `one_sided` (unilateral) | an inequality with complementarity | `bound`, `side` (`"max"`/`"min"`), `else` (`"free"` or a flux) | frictionless contact `u_n ≥ 0` | — | seepage face: `pw ≤ 0`; held 0 where `pw ≥ 0`, no flux elsewhere |

**Profiles** cover spatially varying held values, without expressions (plain data). There are two:

- `{"kind": "linear", "at": z₀, "value": v₀, "gradient": [g_x, g_z]}`
- `{"kind": "hydrostatic", "level": h_w, "density": "rho_w"}`: `pw = ρ_w·|g|·(h_w − z)` where `z < h_w`, and not
  held above.

A history scales `value`, `resultant` or `level`, as PF's `load` scales `p` and `hw` today.

### 3.3 Today's kinds as presets

A preset is a function returning one or more `Condition`s, plus a name the window shows. The file stores the
expanded conditions with `preset` set, so a code never needs to know the presets.

| preset (EP side kinds; PF side kinds and group kinds) | variable | type | components | values |
|---|---|---|---|---|
| `free` | u (or any) | — (removes earlier conditions on the target for that variable) | all | — |
| `roller` | u | held | `["n"]` | `value = 0` |
| `fixed` | u | held | all | `value = 0` |
| `displacement(ux, uz)` | u | held | the components given (`["x"]`, `["z"]` or both) | `value = [ux, uz]` |
| `traction(tx, tz)` | u | flux | `["x","z"]` (or `["n"]` for a pressure: `value = −p`) | `value` [Pa] |
| `force(fx, fz)` | u | flux | `["x","z"]` | `resultant` [N/m]; on a `Spot`, a point load |
| `symmetry` (SPHlasm's `MirrorWall`) | u | held | `["n"]` | `value = 0` |
| `drained` | pw | held | — | `value = 0` |
| `pressure(p)` | pw | held | — | `value = p` |
| `head(hw)` | pw | held | — | `profile = hydrostatic(level = hw)` |
| `seepage` | pw | one_sided | — | `bound = 0, side = "max", else = "free"` |
| `impermeable` | pw | flux | — | `value = 0` (the natural default, for clarity) |
| `temperature(T)` | T | held | — | `value = T` |
| `insulated` | T | flux | — | `value = 0` (natural default) |
| `convection(h, Ta)` | T | exchange | — | `coefficient = h, ambient = Ta` |

Today's composites expand into several conditions. For example, a PF side `bottom = "fixed"` plus
`hydraulic.drained` excluding `bottom` gives one `fixed` condition on `bottom` for `u`, and nothing for `pw`
(impermeable, natural).

### 3.4 Components and precedence

- **Axes.** `x`, `y`, `z` are global (`z` up; gravity `[0, -9.81]`). `n`/`t` are the target's local outward normal
  and tangent, computed from the geometry: a side's normal is exact. For a group, the normal of the body's boundary
  at each point. A code unable to compute local normals on a group (PF today, `body_groups`) accepts `n` only when
  the group is straight and axis-aligned, and its `check` raises an error otherwise. It never guesses from the
  nodes' spread.
- **Values per component**: `value` has as many entries as `components`, or one entry broadcast to all.
- **Precedence**: conditions apply in list order. Sides come first, then groups, in the order written. For each
  (point, variable, component), the last condition that covers it wins. `free` removes. This is PF's rule ("a later
  group wins", "a group replaces what the sides give") written as data.
- **Unset means natural**: zero traction, insulated, impermeable.

---

## 4. The host interface

### 4.1 What a code implements

A host is a module that provides functions. The shared package has no registry of hosts, so it depends on none:

```julia
catalog()          -> Dict           # what the code supports, as plain data (TOML/JSON-shaped)
check(case)        -> (; errors, warnings, info)   # after the shared validate
read(case)         -> the code's own problem       # EP: Problem(case, Solver(case)); PF: Problem(Body(D), solvers)
solve(case; folder) -> results (path or object)    # optional: read + run
preview(case)      -> (; points) | (; vertices, triangles)   # optional: for the window
```

**`catalog()`** says what the code supports and its own options, all as data:

```toml
code      = "pfemlasm"
dims      = [2]
variables = [["u"], ["u","T"], ["T"], ["u","pw"], ["pw"], ["T","pw"]]   # sets that can be solved (get_solvable_periods)
analyses  = { "u" = ["static","quasi_static","dynamic"], "u,pw" = ["quasi_static","dynamic"], … }
laws      = { elastic = ["hencky","hypoelastic"], plastic = ["none","von_mises","drucker_prager","capped_drucker_prager"] }
conditions = { u = ["held","flux"], T = ["held","exchange"], pw = ["held","one_sided"] }
components = ["x","z","n"]
attach    = ["material"]
properties = ["E","nu","rho_s","n0","c0","phi","psi","sigma_t","k_h", …, "pfemlasm.dc_max"]
[[options]]          # codes.pfemlasm.*, as today's catalog Fields (key, kind, values, default, show_if)
[[zone_options]]     # codes.pfemlasm.zones.<zone>.*  (elements)
[[period_options]]   # periods[i].codes.pfemlasm.*   (dt, load_steps)
```

The window and `supports` read the catalog. Every key list in it derives from the code's own tables (PF's
`get_solvable_periods`, `get_group_kinds`; EP's `get_option`), as `get_catalog` does today.

### 4.2 Who checks what

| Check | Done by |
|---|---|
| Structure, types, enums, required keys, SI ranges (`nu < 0.5`, `n0 ∈ [0,1)`), version | shared `validate(case)`; the same rules are exported as the JSON Schema |
| References: zones in `materials`, targets, histories in `scale`, `unknowns ⊆ variables`, components vs dimension, a law's required properties present (with `defaults`), histories increasing, unique names | shared `validate` (a JSON Schema cannot express these; a non-Julia reader repeats them or calls the Julia validator) |
| Does this code handle the case: variables, analyses, laws, condition types, components, attach, dimension, properties used but unknown to it | shared `supports(catalog, case)`, driven by the catalog only |
| Its own options (`codes.<code>`), stability, mesh or grid quality, estimated time step, approximations (e.g. EP: one law for all zones) | host `check(case)` |
| Physics feasibility beyond data (e.g. an unconstrained body in a static period) | host `check`, as a warning |

The order is `validate` → `supports` → `check`. All three return issues and never throw. `read` and `solve` throw if
`errors` is not empty.

### 4.3 How the window and scripts stay code-agnostic

- **Window**: `draw(case; host)`, where `host` is a NamedTuple of the functions above
  (`host = (; catalog=PF.catalog(), check=PF.check, preview=PF.preview)`). Its pages:
  - Layout: geometry, zones, groups.
  - Physics: variables as switches; laws and properties per zone; initial state.
  - Conditions: PD's Boundaries page, generalised. It shows presets filtered by `catalog.conditions`.
  - Periods: PD's Workflow page, generalised.
  - Options: `codes.<host>` from `catalog.options`.
  - Preview: whatever `preview` returns, points (MPM, SPH, FD) or triangles (PFEM).
  - Create.

  The page list depends on the case and on what the catalog declares, never on the code's name. One window can also
  show several catalogs: the Options page gets one tab per code, so a case can carry numerics for two codes at once.
- **Scripts**: the same pattern in every code:

  ```julia
  case = load_case("footing.toml")                  # or from_json(read("footing.json", String))
  issues = validate(case); issues = supports(ElastoPlasm.catalog(), case); ElastoPlasm.check(case)
  ElastoPlasm.solve(case; folder="runs/footing_mpm")
  PFEMlasm.solve(case;    folder="runs/footing_pfem")
  ```

- **Examples**: every example is a function returning a `Case` (EP already works this way; PF's `block_case`,
  `slump_case`). The same constructor serves every code, and a code's numerics are an optional keyword
  `codes = Dict("pfemlasm" => …)`.

---

## 5. The API

### 5.1 Julia functions (shared package)

```julia
# build
Layout(; L, zones=[], groups=[])                 # Zone(name, shape), Group(name, shape; on="boundary")
Model(; variables, materials, defaults, initial, body_forces, conditions, histories, periods, planar)
Material(; laws=Dict(), properties...)           # Material(; laws=(; plastic="von_mises"), E=1e7, nu=0.3, c0=2e4)
Period(; name, unknowns, analysis, duration=1.0, yield=false, scale=Dict(), codes=Dict())
History(t, f)
gravity(g=9.81)                                  # BodyForce("gravity", "gravity", [0, -g]) (or 3D)
roller(target), fixed(target), free(target), displacement(target; ux, uz), traction(target; tx, tz),
force(target; fx, fz), drained(target), pressure(target; p), head(target; hw), seepage(target),
temperature(target; T), convection(target; h, Ta)   # presets → Vector{Condition}
Case(layout, model; title="", description="", codes=Dict(), draw=Dict())

# files
save_case(file, case)          # TOML, canonical form (sorted keys, the writer's layout)
load_case(file)                # TOML; refuses a newer major version; an older one via an upgrader
load_case(geometry, problem)   # one geometry, several problems (as today's layout + settings files)
to_dict(case) / from_dict(d)   # the plain-data form both files share: the single conversion point
to_json(case; indent=2) / from_json(str)   # through to_dict/from_dict
toml_to_json(file) / json_to_toml(file)    # file to file, through the dict, not through Case (keeps unknown codes.*)

# checks
validate(case | dict | json_string) -> Vector{Issue}   # Issue(level, path, message), path like "model.periods[2].unknowns"
supports(catalog, case)             -> Vector{Issue}
json_schema()                       -> Dict      # write_schema(file)

# for codes (geometry, method-neutral)
zone_at(case, x), zone_index, property(case, key, xs, zs), group_members(group, x; boundary),
side_of(case, x; tol), normal(case, target, x), partition, write_geo, zone_areas
history_value(h, t), condition_factor(case, period, name, t)
```

`to_dict` is the only place that knows the field layout. TOML and JSON are two serialisations of one dictionary, so
lossless conversion is a property of the dictionary form, not of two converters kept in step by hand.

### 5.2 The JSON shape: two zones, a load period

A clay layer under sand. Period 1 finds the elastic self-weight state (static). Period 2 ramps a footing pressure over
1 s, quasi-static and plastic. Both codes carry their numerics.

```json
{
  "format": "problem-case",
  "version": "1.0.0",
  "title": "footing",
  "description": "Two layers, self-weight then a strip footing ramped over 1 s. SI units, angles in radians.",
  "layout": {
    "L": [20.0, 12.0],
    "zones": [
      { "name": "clay", "shape": "block", "lo": [0.0, 0.0], "hi": [20.0, 6.0] },
      { "name": "sand", "shape": "block", "lo": [0.0, 6.0], "hi": [20.0, 10.0] }
    ],
    "groups": [
      { "name": "footing", "shape": "block", "lo": [9.0, 9.9], "hi": [11.0, 10.1], "on": "boundary" }
    ]
  },
  "model": {
    "planar": "plane_strain",
    "variables": ["u"],
    "defaults": { "laws": { "elastic": "hencky", "plastic": "von_mises" }, "properties": { "nu": 0.3, "n0": 0.0 } },
    "materials": {
      "clay": { "properties": { "E": 1.0e7, "rho_s": 1800.0, "c0": 2.0e4 } },
      "sand": { "properties": { "E": 3.0e7, "rho_s": 2000.0, "c0": 5.0e4 } }
    },
    "initial": {},
    "body_forces": [ { "name": "gravity", "kind": "gravity", "value": [0.0, -9.81] } ],
    "conditions": [
      { "name": "left.u",   "target": "left",   "variable": "u", "type": "held", "components": ["n"], "values": { "value": 0.0 }, "preset": "roller" },
      { "name": "right.u",  "target": "right",  "variable": "u", "type": "held", "components": ["n"], "values": { "value": 0.0 }, "preset": "roller" },
      { "name": "bottom.u", "target": "bottom", "variable": "u", "type": "held", "components": [],    "values": { "value": 0.0 }, "preset": "fixed" },
      { "name": "load", "target": "footing", "variable": "u", "type": "flux", "components": ["z"],
        "values": { "value": -1.0e5 }, "attach": "material", "preset": "traction" }
    ],
    "histories": {
      "off":  { "t": [0.0], "f": [0.0] },
      "ramp": { "t": [0.0, 1.0], "f": [0.0, 1.0] }
    },
    "periods": [
      { "name": "geostatic", "unknowns": ["u"], "analysis": "static", "duration": 1.0, "yield": false,
        "scale": { "gravity": "ramp", "load": "off" },
        "codes": { "elastoplasm": { "lstps": 10 }, "pfemlasm": { "load_steps": 10 } } },
      { "name": "loading", "unknowns": ["u"], "analysis": "quasi_static", "duration": 1.0, "yield": true,
        "scale": { "load": "ramp" },
        "codes": { "pfemlasm": { "dt": 0.01 } } }
    ]
  },
  "codes": {
    "elastoplasm": { "grid": { "nel": [40, 24], "ni": 2 }, "basis": { "which": "gimpm" } },
    "pfemlasm": { "mesh": { "element": "T7", "sizing": "h", "h": 0.5 }, "solver": { "formulation": "mixed" } }
  },
  "draw": { "snap": 0.25 }
}
```

The TOML is the same dictionary:

```toml
format = "problem-case"
version = "1.0.0"
title = "footing"
[layout]
L = [20.0, 12.0]
[[layout.zones]]
name = "clay"
shape = "block"
lo = [0.0, 0.0]
hi = [20.0, 6.0]
# …
[model.materials.clay.properties]
E = 1.0e7
# …
[[model.periods]]
name = "geostatic"
analysis = "static"
# …
[model.periods.codes.elastoplasm]
lstps = 10
[codes.pfemlasm.mesh]
element = "T7"
```

(Nesting the geometry under `[layout]` instead of today's top-level `[domain]`/`[[zone]]` keeps the four parts apart.
`load_case(geometry, problem)` still lets one geometry file serve several problems.)

### 5.3 How today's runs map (proof that the periods are general enough)

- **EP, default workflow** (`te`, `tg`, `tep`; EP `src/home/init/setup_time.jl:8`) becomes two periods. Period 1:
  `dynamic`, `duration = te`, `yield = false`, `scale.gravity = History([0, tg], [0, 1])`, with damping in
  `codes.elastoplasm`. Period 2: `dynamic`, `duration = tep`, `yield = true`. Neutrally, period 1 is better written as
  `static`, `yield = false`, and EP *chooses* damped dynamics or DR to reach it (`codes.elastoplasm.static_by =
  "damped_dynamics" | "dynamic_relaxation"`). That is the cleaner statement of what the elastic phase is for.
- **EP `elastoquasistatic!`** becomes one `static` period, `yield` as chosen, with `codes.elastoplasm.lstps`.
- **PF Terzaghi** (`PF/test/case/terzaghi/terzaghi_case.toml`):
  - `variables = ["u","pw"]`, gravity `[0, 0]`.
  - Conditions: `traction` on `load` (−10 kPa, z), `fixed` bottom, rollers left and right, `drained` top.
  - One period: `quasi_static`, `duration = 9823`, `codes.pfemlasm.dt = 98`.
  - Properties: `E`, `nu`, `n0`, `k_h`, `rho_s`, `K_w`. Plus `codes.pfemlasm.zones.soil.elements = 80`.
- **SPHlasm `collapse`** (`SPHlasm.jl/src/scenario/collapse.jl`): one zone `Block`, `drucker_prager`, `symmetry` on
  `left`, `fixed` on `bottom`, `codes.sphlasm.dp = 0.02`, `hdp = 1.5`. Its dummy particles are its way to implement
  `fixed`.

### 5.4 One source of truth for the schema

Every concept is described once, in a table function. Each entry has a path, a type, `required`, a default, a
description, and the source of its enum (or range and unit):

```julia
function get_format()        # the file's structure, entry by entry
    return [
        (; path="version", type=:string, required=true, doc="the format's version, semver"),
        (; path="layout.L", type=:numbers, length=2:3, min=0, unit="m", doc="the domain's size"),
        (; path="model.periods[].analysis", type=:string, enum=get_analyses, doc="…"),
        (; path="model.materials.*.properties.*", type=:property, enum=get_properties, doc="…"),
        (; path="model.conditions[].type", type=:string, enum=get_condition_types, doc="…"),
        …]
end
```

Everything else derives from these tables:

- `json_schema()` walks `get_format()` into JSON Schema draft 2020-12. Each struct becomes a `$defs` entry, each
  enum function an `enum`, each property its `minimum`/`maximum` and a `description` that carries the unit. `codes`
  and namespaced properties become `additionalProperties: true` under their prefix; elsewhere it is `false`. Schema
  `$id`: `…/problem-case/1.0.0/schema.json`. Conditional rules (`if type == flux then values.value or
  values.resultant`) become `if`/`then` blocks.
- `validate` walks the same table (with the cross-references of §4.2 on top), so the Julia validator and the schema
  cannot disagree. A test validates every example with an independent JSON Schema validator (e.g. Python
  `jsonschema`) and with `validate`, and compares the results.
- The window's labels and units, the docs' reference page, presets' descriptions, and the catalog's shared parts all
  come from the vocabulary tables. A host's catalog lists *which* entries it supports; it does not describe them
  again.

### 5.5 Lossless TOML ⇄ JSON: the traps

- **No `null`** anywhere: TOML has none. An absent key means the default, and the schema says so.
- **`Inf`/`NaN`**: TOML has them, JSON does not. Forbid both in the format (as EP's `option_value` already refuses
  them). An incompressible fluid is the absence of `K_w`, or an explicit `incompressible = true`, never `K_w = inf`
  (PF's `Hydraulic(; Kw=Inf)` is code-level only).
- **Integers vs floats**: `nel = [40, 24]` must come back as integers, `1.0e7` as a float. The JSON writer keeps a
  float's decimal point (`2.0`, not `2`), and the reader takes `2` as an integer and `2.0` as a float. The schema
  types each entry (`integer` vs `number`), and `from_dict` converts by the schema, never by appearance.
- **Datetimes**: TOML has them; forbid them.
- **Key order and comments**: TOML comments do not survive JSON. Hence `description` (PF's case files carry their
  explanation in a comment header today). "Identical round trip" means: equal dictionaries always; byte-identical
  for files in canonical form (written by `save_case`). A hand-written file becomes canonical after one save.
- **Arrays of tables vs dicts**: zones, groups, conditions and periods are ordered (order matters) and therefore
  arrays. Materials, histories and initial are keyed by name and therefore tables.

---

## 6. Consolidation

### 6.1 PFEMDraw back into EasyDraw

`PD` branched at `ED`'s current `HEAD` (`7cca3ad`), so the merge is a replay of `PD`'s `# PFEM:` changes, renamed
back to `EasyDraw`.

**Moves up, as is:** `Spot`, `group_members(shape, x[, boundary])`, `zone_areas`, the `sincospi` fix, the `show_if`
list of conditions (OR of ANDs), `Field.page`/`Field.section`, `OptionGroups.qml`.

**Moves up, generalised:**
- `Layout.groups` becomes `Vector{Group}` (with `on`).
- The Boundaries page becomes Conditions, driven by presets and `catalog.conditions`.
- The Workflow page becomes Periods, driven by the shared `Period`.
- The Mesh page becomes Preview, driven by `preview(case)`.
- `Catalog.sections`/`combinations` become `catalog.variables` (switchable sets).
- `Catalog.sequence` becomes `catalog.period_options`.

**Stays PF's:** `boundary_vertices` (a triangulation's boundary), the mesh, element and boundary-hold hooks'
implementations, `get_catalog`, and everything in `PF/src/case/case.jl` that maps names to PF types.

**Order (so that each step can be checked on its own):**
1. Merge `PD` into `ED` as it is, with the PFEM additions intact and generic names, and no format change. Point PF
   at `ED` (submodule) and delete `PD`. Check: PF's digests and suite, and EP's `test_setup`/`test_easydraw`/
   `test_draw`, unchanged.
2. Only then introduce the new description (§7). Doing both at once would make a regression impossible to place.

### 6.2 Migration of the codes

**PFEMlasm.** `case_physics(case)` becomes `read(case)`: `Model` → `Physics`, `layout` + `codes.pfemlasm` →
`Discretization`, `periods` → `Period`s. PF's own types (`Physics`, `Group`, `Sides`, `LoadHistory`, `Period`,
`Problem`) stay: they are PF's typed, evaluated form. Three changes are needed:
- `rho0` meaning: its dry density becomes `(1−n0)·rho_s`, so a dry file with `n0 = 0` matches today.
- Rollers on groups by normal (refused when not axis-aligned).
- `force` as a resultant spread over the group's length instead of equal shares per node. This changes
  `liu_dynamic`-type results slightly; verify against today's digests and accept deliberately.

**ElastoPlasm.**
- `case_physics(case)`/`Solver(case)` read `Model` and `codes.elastoplasm`.
- Gravity from `body_forces` (removing the hard-coded 9.81 in `get_g`'s callers).
- Periods replace `te`/`tg`/`tep`/`workflow`; `case_workflows` derives the workflow list from periods and
  `codes.elastoplasm`.
- Sides map to `bcs`.
- New capability needed for parity: conditions on groups (held u on grid nodes inside a group; traction on a group,
  which MPM handles less directly), and per-zone laws.
- `check` refuses what is not supported yet, which `supports` reports from EP's catalog.

**SPHlasm and the FD code:** read what they need (`layout` and `materials` for FD, through `zone_index`/`property`;
the full model for SPH), with no window required.

### 6.3 Today's case files

There are two legacy layouts. Both lack `version`: EasyDraw `[domain]` + `[[zone]]` + `[settings.*]` (EP), and the
same plus `[[group]]`, `settings.groups`, `settings.group_values` (PF).

- The shared `load_case` recognises a legacy file and refuses it with a message naming the upgrader, because only a
  host knows what its `settings` meant.
- Each host ships `upgrade_case(file) -> Case`: `PFEMlasm.upgrade_case` maps group kinds to presets,
  `hydraulic.drained` to `drained` conditions, `run.G` to gravity, periods and mesh keys to `codes.pfemlasm`, and
  `rho0` to `rho_s` with the density rule (it refuses a dry file with `n0 > 0` unless told which meaning is
  intended).
- Run once over `PF/test/case/*/*_case.toml` (about 10 files) and commit the rewritten files, checking the digests
  each time. EP's case files are outputs of `setup` (examples are constructors), so they are regenerated rather
  than converted.
- EP's user previously chose no converter for its older format. Here a converter is needed because PF's test cases
  are hand-written files (question Q8).

---

## 7. Scope questions, each with a recommendation

| # | Question | Recommendation |
|---|---|---|
| Q1 | 2D only, or 3D? | **Make the format dimension-general now** (`L` with 2 or 3 entries; `x,y,z` components; `front`/`back` sides; 3D `Block`/`Ball` as EasyDraw has them). Keep the window 2D. A code declares `dims` in its catalog (PF `[2]`, EP `[2,3]`). Adding 3D later would break the format; adding it now costs only `planar` and a few validations. |
| Q2 | Time histories and periods in the shared layer? | **Yes, as data only**: piecewise-linear `History`, period-local time, periods with `analysis`/`duration`/`yield`/`scale`. No expressions or closures (PF's "data only" rule). Without periods, the acceptance test cannot be one file. |
| Q3 | Units? | **SI fixed, radians, no unit strings in values.** Each property's unit lives in the vocabulary; display scaling stays in catalogs. Unit-tagged values ("10 MPa") would force every reader, in every language, to parse units. |
| Q4 | Numerics in the file? | **Yes, optional, under `codes.<code>` and `periods[i].codes.<code>`**, kept verbatim by every tool and read only by that code. Also allow them as a separate file (`load_case(problem; codes=file)`) for numerical studies on one problem. Without them, a code uses its defaults. |
| Q5 | Versioning? | **`format` + semver `version` in every file.** Minor versions add optional keys; a reader accepts any older minor version and refuses a newer major one. Upgraders for the shared format live in the shared package; upgraders from legacy files live in the hosts. The schema's `$id` carries the version. |
| Q6 | One package or two? | **Two**: a lightweight description package (TOML + JSON, the vocabulary, validation, schema, geometry sampling) and EasyDraw (window, partition, Gmsh), which depends on it. A FD or FEM code then needs no QML. The name is yours to choose. |
| Q7 | Who owns the property vocabulary? | **The shared package**, growing when a second code needs a key. Until then, namespaced keys. Resolve now: `rho_s` + `n0` (drop `rho0`), and the exact definitions of `von_mises` `c0` and the 2D `drucker_prager` fit, verified in both codes against `reference/library/`. |
| Q8 | Legacy files: converter or refuse? | **Converter in each host, run once, files committed** (PF's hand-written test cases), then legacy reading removed one minor version later. |
| Q9 | `attach` defaults | **Sides `space`, groups `material`.** This is what EP's walls and PF's footings mean. PF today attaches sides to the material (initial positions); a `check` warning covers that until PF supports `space`. |
| Q10 | One law per zone? | **Yes in the format** (it is physics). EP's `check` refuses mixed laws until its points support them. |

---

## 8. Phased plan

| Phase | Work | Done when |
|---|---|---|
| 0 | Answer Q1–Q10. Verify the VM `c0` and 2D DP definitions in EP and PF against `reference/library/`. | Decisions recorded in both repos' docs. |
| 1 | Merge PFEMDraw into EasyDraw (§6.1 step 1); PF uses EasyDraw; PD deleted. | PF digests and suite unchanged; EP `test_setup` (188/188), `test_easydraw`, `test_draw` unchanged. |
| 2 | Shared description package: vocabulary tables, types, presets, `to_dict`/`from_dict`, TOML, JSON, `validate`, `json_schema`, `supports`. No host changes. | Round-trip tests (below); schema checked by an external validator on every example; `validate` and the schema agree on a corpus of valid and invalid files (one invalid file per rule). |
| 3 | PF host: `catalog`, `check`, `read`, `solve`, `preview`; `upgrade_case`; test cases converted. | The 7 digests identical after conversion (or changed only by the deliberate density, roller and force changes, each explained); suite green. |
| 4 | EP host: same functions; gravity from `body_forces`; periods replace `te`/`tg`/`tep`/`workflow`; examples return the new `Case`. | `test_setup` bit-identical (setup unchanged); a short slump and the §4.3 block bit-identical single-threaded (`-t 1`) against the parent commit. |
| 5 | Window on the new description: Conditions, Periods and Preview pages generic; Options tab per catalog. | `test_easydraw` offscreen screenshots; one case drawn with PF's catalog, then given EP's catalog, keeps both `codes` sections. |
| 6 | EP parity for the acceptance file: held u on groups, traction on groups, per-zone laws (or an explicit refusal by `check`). | Acceptance test B passes. |

### Acceptance tests

**Round trip.** For every example and every converted case file:
1. `toml_to_json` then `json_to_toml` gives a file **byte-identical** to the canonical TOML.
2. `from_json(to_json(case)) == case` (structural equality, unknown `codes.*` included).
3. The JSON passes the external JSON Schema validator, and `validate` returns no errors.
4. A file containing another code's namespace keeps it byte for byte through `load_case` → `save_case`.

**One file, two methods.** The test file is not modified by anything: its SHA-256 is checked before and after both
runs.
- **A (after phase 4, today's capabilities)**: an elastic two-layer oedometric column under self-weight. Rollers on
  left and right, fixed base. Two zones (different `E`, `rho_s`, `n0 = 0`), `planar = "plane_strain"`, one `static`
  period with `yield = false`, gravity ramped. Both codes solve it from the same file: ElastoPlasm (MPM,
  `codes.elastoplasm.grid`) and PFEMlasm (PFEM, `codes.pfemlasm.mesh`). Checks:
  - the vertical stress at the base = `Σ ρ_i g h_i` within 1%;
  - the top settlement against the small-strain closed form `u_top = ∫₀ᴴ σ_v(z)/M(z) dz`, with
    `M = E(1−ν)/((1+ν)(1−2ν))` per layer, within 2% (choose `E` so that strains stay below 1%, where Hencky and the
    closed form agree);
  - the two codes' settlement profiles agree within 2%;
  - the comparison is shown in a figure (both profiles and the closed form).
- **B (after phase 6)**: the §5.2 `footing` file. Self-weight, then the footing pressure ramped with `yield = true`
  (von Mises). Checks:
  - the two codes' load–settlement curves under the footing agree within a stated tolerance (5%) at two
    resolutions, with the gap shrinking on refinement;
  - the limit pressure is compared with Prandtl's `(2+π)·c` for the undrained strip (von Mises with the vocabulary's
    `c0` definition), with the comparison and the figure reported.
  - B also exercises groups, flux conditions, histories and two periods, i.e. every part of the shared layer a
    mechanical code needs.
