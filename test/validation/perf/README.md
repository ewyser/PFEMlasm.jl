# PFEMlasm.jl performance survey (read-only; Hencky excluded by the user)

Machine: Intel i5-1038NG7 (4 cores / 8 threads), Julia 1.10.5, PFEMlasm `dev`. Coarse validation cases, plotting off, after a compile
run. Run-to-run noise on this laptop is ~15-25% in wall time (slump 1-thread: 5.9 s, 7.6 s in two runs; tang_selfweight 89.8 s, 103.9 s).
"µs/(it·el)" = wall / (DR iterations x elements) (includes all per-step work and other fields).

Scripts (this folder, run from the repository root with `julia -t 1 --project=test/validation test/validation/perf/<script>.jl`): `common.jl` (harness), `survey.jl` (table 1), `micro.jl` (table 3), `theory.jl` (table 2),
`resid.jl` + `threads.jl` (table 4), `profile.jl`, `profile2.jl` (table 5). Raw outputs, in `results/`: `survey_1t.log/.out`, `micro.out`,
`theory.out`, `resid.out`, `threads.out`, `profile.out`, `profile2.out`.

## 1. Per case (1 thread)

| case | elements | wall s | alloc GB | GC s | steps | total its | mean its/step | max | µs/(it·el) |
|---|---|---|---|---|---|---|---|---|---|
| column | 32 | 3.4 | 0.086 | 0 | 50 | 40,509 | 810 | 874 | 2.61 |
| oedometer | 16 | 0.03 | 0.014 | 0 | 1 | 403 | 403 | 403 | 4.73 |
| cantilever | 151 | 217 | 1.14 | 0.20 | 50 | 678,024 | 13,560 | 22,512 | 2.12 |
| terzaghi | 16 | 12.2 | 0.37 | 0.01 | 101 | 161,794 | 1,602 | 2,761 | 4.72 |
| tang_selfweight | 141 | 89.8 | 0.78 | 0.04 | 200 | 169,457 | 847 | 1,694 | 3.76 |
| rock (heat only) | 4,169 | 77.2 | 0.54 | 0.03 | 500 | 66,250 | 132 | 160 | 0.28 |
| th2_case2 (heat+flow) | 3,767 | 815 | 1.54 | 0.06 | 1000 | 573,058 | 573 | 1,995 | 0.38 |
| thaw_slump (2 stages) | 277 | 73.8 | 0.92 | 0.07 | 410 | 66,596 | 162 | 299 | 4.00 |
| slump (2 stages) | 184 | 5.9 | 0.22 | 0.01 | 120 | 13,933 | 116 | 986 | 2.29 |

Wall time follows total iterations (cantilever, th2_case2 dominate). GC <= 0.1% of wall everywhere.

## 2. Iterations against the spectrum (theory.jl; first load step, elastic start, tol = 1e-9, c_cfl = 0.98, c_damp = 0.9)

κ = λmax/λmin of the Jacobi-preconditioned tangent M⁻¹K at rest (M = the code's `stiffness_estimate` diagonal), assembled by central
finite differences of `residual!` and solved densely (free DOFs; no negative eigenvalues). N_half = ½√κ ln(1/tol);
N_sharp = √κ ln(1/tol)/(2 c_cfl q), q = 0.9. λg = Gershgorin bound, λp = power iteration, λused = min(λg, 1.2 λp) (what sets Δτ).
λmin_est = median over the checks of ((Rayleigh damping at c_damp=1)/2)², the code's own estimate.

| case | coarsen | elements | free DOFs | λmin | λmax (true) | κ | N measured | N_half | meas/half | N_sharp | meas/sharp | λmin_est/true |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| column | 2 | 32 | 129 | 4.34e-4 | 2.313 | 5.3e3 | 874 | 756 | 1.16 | 858 | 1.02 | 1.01 |
| column | 1 | 128 | 513 | 1.24e-4 | 2.244 | 1.8e4 | 1603 | 1392 | 1.15 | 1578 | 1.02 | 1.01 |
| column | 0.5 | 450 | 1803 | 3.24e-5 | 2.242 | 6.9e4 | 3092 | 2726 | 1.13 | 3090 | 1.00 | 1.01 |
| column | 0.25 | 1579 | 6323 | 8.67e-6 | 2.417 | 2.8e5 | 6177 | 5473 | 1.13 | 6205 | 1.00 | 1.01 |
| slump | 3 | 96 | 611 | 8.96e-4 | 2.575 | 2.9e3 | 658 | 555 | 1.18 | 630 | 1.04 | 1.01 |
| slump | 2 | 184 | 1161 | 4.28e-4 | 2.706 | 6.3e3 | 986 | 824 | 1.20 | 935 | 1.05 | 1.02 |
| slump | 1.5 | 357 | 2209 | 2.33e-4 | 2.788 | 1.2e4 | 1324 | 1132 | 1.17 | 1284 | 1.03 | 1.02 |
| slump | 1 | 774 | 4755 | 1.04e-4 | 2.842 | 2.7e4 | 2014 | 1714 | 1.18 | 1943 | 1.04 | 1.02 |

(oedometer: spectrum computed — κ 1.1e3, 4.0e3, 1.6e4 at 16/64/260 elements — but its step ran 0 iterations (no load at the first step's
scale), so no iteration comparison.)

λmax estimates against the truth (ratios to true λmax): Gershgorin 1.66-1.73 (column 2) up to 3.1 (slump 1: 8.90/2.84); power iteration
0.92-0.98 (a lower bound, 30 iterations, warm 3); used (1.2 x power, under Gershgorin) 1.08-1.20.

Findings: (a) the measured count equals the sharper formula within 0-5% over a 50x range of κ, so DR is running at the heavy-ball
rate and there is no hidden inefficiency in the iteration; (b) the Rayleigh λmin estimate is within 1-2% of the true value; (c) κ grows
~1/h² (column: 5.3e3 -> 2.8e5 for 49x the elements), so iterations grow ~1/h; (d) the used λmax is 8-20% above the true one and
c_damp = 0.9 costs a further ~10%: together about 15% extra iterations against an ideal heavy-ball/CG at the same κ (estimate: CG or optimal Chebyshev
need ~½√κ ln(2/tol) = 1.0 x N_half).

## 3. Per-step pieces (micro.jl; slump final body, 184 T7straight elements, 1 thread)

residual! 371 us with plasticity (2.0 us/element), 282 us elastic; 976 B alloc/call. stiffness_estimate 435 us, Geometry 34 us, Step 69 us, external_norm 22 us per step.
Power iteration: cold 26 residuals = 11.2 ms, warm 3 residuals. `load!` passes no `λstart` (cold every load step; `run!` warm). remesh! 10.9 ms steady
(incl. deepcopy). thermal_points 1.07 us/element (4.0 ms on 3767 el), hydraulic_points 0.71 us/element (2.7 ms): <1% of a step in every case.
Allocation per DR iteration 1.7-3.2 KB, GC <= 0.1%. code_warntype: no ::Any/::Union{ lines in residual!, power_λmax, update!,
stiffness_estimate, elastic_step, plastic_step, solve! (dyrel! and the time_step closure not checked; `Solver` fields and `Body.physics` are untyped but read once per step).
(The "elastic_step only (loop)" line in micro.out is invalid: untyped globals.)

## 4. Threads

residual! alone (resid.jl, slump meshes, plastic, speed-up vs 1 thread / efficiency):

| elements | 1 t (us) | 2 t | 4 t | 8 t (4 physical cores) | serial tail (fill+scatter+mask) |
|---|---|---|---|---|---|
| 184 | 331 | 1.99x / 100% | 3.39x / 85% | 4.35x / 54% | 2.1 us = 1% (3% at 4-8 t) |
| 774 | 1365 | 2.01x / 100% | 3.84x / 96% | 4.76x / 60% | 9.2 us = 1% |
| 3143 | 5323 | 1.92x / 96% | 3.74x / 94% | 4.57x / 57% | 38 us = 1% |
| 12718 | 20890 | 1.83x / 91% | 3.55x / 89% | 4.39x / 55% | 179 us = 1% (3-4% at 4-8 t) |

Whole runs (threads.jl):

| case | 1 t | 2 t | 4 t | 8 t |
|---|---|---|---|---|
| slump wall s | 7.59 | 3.66 (2.07x, 104%) | 2.26 (3.36x, 84%) | 2.67 (2.84x, 36%) |
| tang_selfweight wall s | 103.9 | 50.0 (2.08x, 104%) | 35.9 (2.89x, 72%) | 46.7 (2.23x, 28%) |
| tang alloc GB | 0.78 | 0.97 | 1.37 | 2.15 |

Where it stalls: (i) `residual!` itself is not the problem: the element loop scales to 85-96% at 4 threads, even at 184 elements; the serial
scatter is 1% of a call (3-4% of the parallel time at 4-8 threads), the `@threads` closure allocation grows 0.98 -> 7.4 KB/call but is
~microseconds; small meshes are fine. (ii) The whole-run shortfall (tang 72% at 4 threads, Amdahl serial fraction ~13%; slump ~6%) is therefore outside
`residual!`'s element loop: the unthreaded parts of the DR loop (`update!`, `field_norm`, damping, the pore-pressure flow operator in hydro.jl and
`continuity_error` are single-threaded loops). That attribution is an inference from Amdahl, not a profile of the multithreaded run.
(iii) 8 threads on 4 physical cores is slower than 4 for whole runs: use `-t` = physical cores.

## 5. Profile (1 thread; profile2.jl, by source file; and the 43% mystery)

Samples "outside run!/load!" (45-48% of terzaghi and tang_selfweight, 83% of slump) are the `@threads` task frames: their stacks do not link to `run!`, and
their leaves are float arithmetic inside static.jl / elasticity.jl. Corrected inclusive shares (stack contains a frame from the file):

| case | static.jl (residual! element loop etc.) | hydro.jl (pore operator, incl. its residual calls) | elasticity.jl (Hencky; excluded) | dyrel.jl |
|---|---|---|---|---|
| slump | 91.8% | - | 52.4% | 14.2% |
| terzaghi | 92.3% | 53.4% | 21.6% | 50.7% |
| tang_selfweight | 96.8% | 56.3% | 22.3% | 53.8% |

So ~92-97% of every mechanical or hydro-mechanical run is the element loop of `residual!`; Hencky is 52% (slump) / 22% (coupled). The rest of the
element loop (return map, mixed_pressure, pore_law, ∇N ΔF⁻¹, force assembly): ~40% of slump, ~70% of the coupled cases. (Earlier name-based
profile.out undercounts residual! for the same closure reason; use profile2.out.)

## 6. Ranking of levers (Hencky excluded)

| # | lever | evidence | expected gain (baseline: current wall time, same case, same tolerance) | effort / risk |
|---|---|---|---|---|
| 1 | Lower κ: better preconditioner than Jacobi (coarse-grid/aggregation correction, or a block-Jacobi per node-with-edges for T7) | iterations = √κ-rate exactly (table 2); κ ∝ 1/h²; cantilever 13.5k its/step, 217 s | measured: none yet. Estimate: iterations ∝ √κ, a two-level method could make them nearly mesh-independent: 3-10x fewer iterations on fine meshes, minus the cost of the coarse cycle | high; changes the iteration path (results equal to tolerance, not bits) |
| 2 | Warm-start and tighten λmax; c_damp toward 1 | used λmax is 1.08-1.20 x true; c_damp 0.9 costs ~10% (table 2); `load!` cold power iteration 26 vs 3 residuals (11.2 ms/step on slump) | iterations -10 to -15% (estimate from the sharp formula; stability margin must be re-checked on Hencky at J≈0.3, see dyrel docs); `load!` warm start: up to ~20% on ~100-iteration static steps, nothing on long ones | low; iteration path changes |
| 3 | CG / Chebyshev instead of heavy-ball | heavy-ball already within 1.02-1.05 of the sharper formula; CG's ideal is ~1.0 x N_half vs N_half x 1.15 measured | <= ~15% iterations (estimate); not worth it before 1 and 2 | medium |
| 4 | Threads: use `-t` = physical cores; thread the remaining serial parts of the DR loop (update!, field_norm, flow operator, continuity_error) | residual! 85-96% efficient at 4 t; whole runs 72-84% at 4 t; 8 t slower than 4 t | tang_selfweight 4 t: 2.89x -> up to ~3.5x (Amdahl, estimate); a one-line doc/default change for the 8 t slowdown | low |
| 5 | Cheaper residual! element loop outside Hencky (return map, mixed_pressure, pore_law, force assembly) | ~40% (slump) to ~70% (coupled) of samples in the element loop outside elasticity.jl | each 10% shaved = ~4-7% wall (estimate); needs bit/digest checks | medium |
| 6 | Mixed formulation where nearly incompressible | not measured here | unknown | - |
| 7 | GPU via KernelAbstractions | element loop with an atomic or coloured scatter fits; sizes in the suite (<5k elements) are far too small; `Solver` fields and `Body.physics` untyped | no gain at these sizes; long term only | high |
| - | Not worth effort (measured): type stability in hot functions, GC/allocation (<= 0.1%), Geometry/Step/stiffness_estimate/external_norm (<2 ms per step), thermal_points/hydraulic_points (<1% of a step), remesh! (11 ms) | table 3 | < 1% | - |

Caveats: gains marked "estimate" are derived from the formulas and Amdahl, not from an implemented change. Lever 1 was not prototyped.
