# PFEMlasm validation: the published comparisons

The checks of PFEMlasm against exact solutions, other codes and experiments that `CLAUDE.md` reports, as scripts that
anyone with the repository can run. `test/runtests.jl` is the fast suite (`Pkg.test()`); these are run by hand, minutes
to an hour each, and judged by their numbers and figures. Until the audit of 2026-11-11 (finding FX.1) they lived in the
git-ignored `dump/`.

```
julia -t 4 --project=test/validation test/validation/<folder>/<script>.jl [arguments]     # e.g. thermal/flow/th_check.jl
```

Each area folder holds its scripts, `ref/` (digitized curves and the papers' figures, versioned) and `out/` (what a run
writes, git-ignored). Where a case file exists the script reads it from `test/case/` (written by `test/case/make_th.jl`
and `make_cases.jl`). Shared helpers: `common/` (`sample.jl`, point sampling on the mesh; `results.jl`, `record_result`).
The digitized curves in `ref/` are named after the figure they were read from: `nag_figN…` Yu et al. (2024, NAG),
`liu_fig4…` Liu et al. (2024), `tang_figN…` Tang et al. (2025), Fig N.

**Checked automatically:** `check.jl` reruns the quick comparisons (~7 min) and checks their key numbers against
`expected.toml`, so that a change moving a published comparison shows without reading figures:

```
julia --project=test/validation test/validation/check.jl            # every entry: pass/fail per number
julia --project=test/validation test/validation/check.jl terzaghi   # some, by name
```

Each script records its numbers with `record_result` (`common/results.jl`) into `out/<name>.toml`, its output into
`out/<name>.log`. An expectation is an error bound (`max`, about 1.2–2× the value measured) or a value with a relative
tolerance; change one only for an intended change of the result. Covered: the exact checks (`exact`, `darcy_check`,
`terzaghi`, `periodic_load`, `mandel`, `heat_check`, `periodic_heat`, `tm_check`, `th_check`) and Popov's Fig 5 (`two_layers`,
~28 min, is run by hand). The longer comparisons (TH2/TH3 with flow, the
footing, Tang, Liu, the cantilever, Duretz) are still judged by hand.

Kind: **exact** (an exact or series solution: verification), **code** (another code's published result: benchmark),
**experiment** (measurements: validation).

## Every case file, coarse (`cases/`)

Every case file in `test/case/` run as it is through `run_case`, its elements twice as large as validated (time steps
unchanged), its frames recorded, then drawn from the frames: the case's comparison (exact solution, digitized curve or
measurement) and its fields on the mesh at three times, one figure per case (`cases/out/<name>/<name>.png`) and the
numbers in `cases/out/summary.txt`. The table of what each case shows is `get_validation_cases()` in `cases/cases.jl`.

```
julia -t 4 --project=test/validation test/validation/cases/run.jl [names…]    # ~1 h for all 19 at 4 threads
julia --project=test/validation test/validation/cases/plot.jl [names…]
```

The results and figures are the report's section "Validation" (`docs/report/pfem/`, figures copied into
`fig/cases/`).

## Mechanics (`mechanics/`)

| Comparison | Kind | Case file | Scripts | Recorded result |
|---|---|---|---|---|
| Coombs & Augarde (2020) §5.2, cantilever under a tip load | exact (elastica) | `cantilever/` | `cantilever.jl` | tip u/l = 0.5552, v/l = 0.8276 at fl²/EI = 10 (elastica 0.555 / 0.811), h = 0.25 m, ~100 s |
| Coombs et al. (2018) §4.1, self-weight column, convergence | exact | `column/` | `coombs_column.jl`, `coombs_column_plot.jl` | T3 at h¹, the quadratic elements at h² |
| Duretz et al. (2018) Test 1, shear bands in pure shear | code | `duretz/` | `duretz_case.jl` from the file (the hand-built `duretz.jl`, `duretz_setup.jl`, `duretz_plot.jl`, stale since the sides are tested at every step, were removed 2026-11-17) | σ̄ = 27.28 MPa, ϵ̄p = 3.75e-4 at the end (the hand-built run's 27.25 / 3.76e-4) |
| Popov et al. (2025) §4.1, the capped cone's 0D test (Fig 5) | code | — | `popov_fig5.jl` | the extension stops at pT = −0.5 MPa at 12 yr; shear meets the cap at p = 0, τII = 0.85 MPa at 20 yr |

## Hydraulics (`hydro/`)

| Comparison | Kind | Case file | Scripts | Recorded result |
|---|---|---|---|---|
| Darcy flow on a rigid column: diffusion, hydrostatics | exact | `darcy/` | `darcy_check.jl`, `exact.jl` | hydrostatic to 4.5e-7 relative |
| Dry oedometer | exact | `oedometer/` | `exact.jl` | 0.99850 qH/M (Hencky's ε(1 − 1.5ε)) |
| Terzaghi's 1D consolidation | exact (series) | `terzaghi/` | `terzaghi.jl` | isochrones within 0.08–0.41 % (T = 0.05 … 1), settlement 0.3 % (rerun here) |
| Verruijt (2015) §2.6, consolidation of two layers, k₁/k₂ = 100 and 1/100 | exact (series) | — | `two_layers.jl` (series in `verruijt.jl`) | 0.14 % / 0.10 % of q at 0.3 t_slow; 5.6 % / 11 % at 0.003 t_slow (the fronts on 0.1 m elements); ~28 min at 2 threads |
| Verruijt (2015) §2.4, periodic load (on a constant one, Terzaghi's series added) | exact (series) | — | `periodic_load.jl` | 3.1 % of q at Δt = t0/200, first order in Δt (1.11) |
| Verruijt (2015) §3.2, Mandel's problem, driven by the plate's settlement (ν = 0.1) | exact (series, Eq 3.36 with 4η) | Fig 3.3 | `mandel.jl` (series, Talbot's inversion and the plate's strain in `verruijt.jl`) | 0.31 % of p0 at c t/a² = 0.1 (centre 1.1259 against 1.1262: the Mandel–Cryer effect), ≤ 0.89 % at all four times, the later ones the time step's; ~11 min at 4 threads |
| Liu et al. (2024) §4.1, dynamic consolidation | code | — | `liu_dynamic.jl`, `liu_plot.jl` (`ref/liu_fig4_digitized.csv`) | top displacement within 0.3 % to 0.5 s |
| Tang et al. (2025) §4.2 strip load, §4.4 self-weight | code | `tang/` | `tang_cases.jl` (from the files); `tang_strip.jl`, `tang_selfweight.jl`, `tang_selfweight_plot.jl` (structured meshes, `common.jl`) | strip 6.60 mm (theirs 6.737); self-weight P1 23.2 kPa at 0.1 s (21), 16.7 at 0.5 s (17.2) |
| Tang et al. (2025) §4.1 column, against Xie & Leo | exact | — | `tang_column.jl` | settlement within 0.35 % (large strain, k ∝ λ²) |
| Liakopoulos's drainage (unsaturated) | code | — | `docs/unsaturated/liakopoulos.jl` | see `docs/unsaturated/README.md` |

## Heat without water flow (`thermal/no_flow/`): thermal and thermo-mechanics, Yu et al. (2024)

| Comparison | Kind | Case file | Scripts | Recorded result |
|---|---|---|---|---|
| Heat: conduction series, steady convection, energy with latent heat | exact | — | `heat_check.jl` | first order in Δt; steady 8e-8 K; energy 3.3e-8 (rerun here) |
| Periodic surface temperature (Verruijt 2015 §2.4 by the heat analogy) | exact (series) | — | `periodic_heat.jl` | 0.047 K of a 10 K swing at Δt = t0/200, first order (0.90) |
| Thermo-mechanics: free heating, rollers, heated column, shear heating | exact | — | `tm_check.jl` | exp((1+ν)βΔT) to 7e-9; p = 3KβΔT to 4e-16 |
| TH2 frozen inclusion, Case 1 (Figs 4a, 10) | code | `th2/th2_case1` | `th2.jl`, `th2_plot.jl`, `th2_maps.jl` | thaw at 1.268e5 s from the case file (h = 0.04), 1.246e5 (0.02); theirs 1.27e5 |
| TH3 talik, Case 1 (Figs 8a, 9a) | code | `th3/th3_case1` | `th3.jl`, `th3_plot.jl` | as their Figs 8a, 9a |
| Footing, thermal only (Fig 24) | code | `footing/` | `footing_heat.jl`, `nag_heat_plot.jl` | h = 0.2, from the case file: T_A 279.43 K (279.46), T_B 273.28 K (273.26), thaw depth 4.43 m (~4.45) |
| Rock freezing (Fig 17a–b) | experiment, code | `rock/` | `rock.jl`, `nag_heat_plot.jl` | T_A 263.5 K at 5e4 s (their MPM 263.42 K) |
| Thaw slump (Figs 20–21) | experiment (shape) | `thaw_slump/` | `slump.jl`, `slump_plot.jl` | no failure without pore pressure (theirs fails) |

## Heat carried by water flow (`thermal/flow/`): thermo-hydraulics, Yu et al. (2024) §5.1

| Comparison | Kind | Case file | Scripts | Recorded result |
|---|---|---|---|---|
| Advection–diffusion, no flow, uniform flow | exact | — | `th_check.jl` | Ogata–Banks first order; pw linear to 4e-6 Pa |
| TH2, ∇h = 3 %, 9 % (Figs 5, 10) | code | `th2/th2_case2`, `th2_case3` | `th2_flow.jl k [h]`, `th_plot.jl` | T_min crosses 274.15 K at 6.79e4 s / 4.19e4 s (theirs 6.47e4 / 3.88e4; other codes 6.4–7.5e4 / 3.8–4.6e4) |
| TH3, ∇h = 3 %, 9 % (Fig 11) | code | `th3/th3_case2`, `th3_case3` | `th3_flow.jl k [h]`, `th_plot.jl` | 9 %: T_A and k_eq within 1–3 % of theirs; 3 % closes slightly early |

## Not here

Exploration and measurements behind the code's stated choices (`dump/perf/`, `dump/cost/`, `dump/limit/`,
`dump/audit/`, …) stay in the ignored `dump/`: their numbers in `CLAUDE.md` are local measurements, not reproducible from
the repository. Not reproduced: Tang et al.'s cyclic box (the solver stalls), Juel et al.'s Morris column.

## Whole-run digests (`digest.jl`)

Seven case files run coarse (every solver: static, dynamic with remeshing, consolidation, flow, heat, thermo-mechanics),
every recorded frame hashed bit for bit (its arrays: the mesh's, the state's, each unknown's; the kind of step, the time
and the load reached) and compared with `digest_reference.txt`: the check that a refactor leaves
results unchanged, which the test suite cannot make (a round-off change passes every test). `julia -t 4
--project=test/validation test/validation/digest.jl` compares (exit 1 on a difference), `… digest.jl save` writes the
reference after a deliberate change, `… digest.jl terzaghi` runs some cases only. About 6 minutes for all seven.
