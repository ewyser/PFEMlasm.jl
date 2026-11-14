# PFEMlasm audit, working notes (2026-11-11, branch feat-workflow-stages @ cf46a3a)

Asked for: "a major audit of what has been done so far, from the beginning of the project": physics against the papers,
code quality, tests and validation, CLAUDE.md; a LaTeX PDF report (docs/report/audit/report.tex); done area by area,
read-only (findings, no fixes, no runs unless agreed).

Method (the standing rule for audits): every numbered equation of each paper the code implements is transcribed from
the paper itself (reference/library/), in the paper's numbering, and matched to a code line, or recorded as absent; a match without a
line reference is "not verified". Every "stated choice" is checked to be one (no source exists, or a source is
contradicted). Earlier "verified" claims in CLAUDE.md are treated as unverified.

Severity: S1 wrong result or crash possible on a supported input; S2 departs from the paper or the docs without saying
so; S3 code quality, docs, tests (no effect on results).

Areas (in the order the project built them):
1. Elements, quadrature, geometry (src/fem/; FEMTools copy)
2. Constitutive models (src/constitutive/; SPHlasm/ElastoPlasm copy; Popov et al. 2025 capped DP; Huang et al. 2015)
3. Static solver: DR, residual, mixed formulation, load steps (src/solver/{dyrel,static}.jl; Duretz et al. 2026)
4. Remeshing and the alpha shape (src/pfem/; Zhang et al. 2013/2017, Berlie & Kaus 2025)
5. Implicit dynamics (src/solver/dynamic.jl)
6. Hydraulics (src/solver/{hydro,retention}.jl; Duretz §7.2, Liu et al. 2024, Tang et al. 2025, Celia 1990, Yamaguchi 2023)
7. Thermal and thermo-mechanics (src/solver/thermal.jl; Yu et al. 2024, 2025)
8. Thermo-hydraulics (src/solver/thermohydro.jl; Yu et al. 2024)
9. Case layer, window, recording (src/case/, lib/PFEMDraw/, src/post/, ext/)
X. Cross-cutting: code quality, tests and validation, CLAUDE.md

## Area 1: elements, quadrature, geometry (src/fem/)

Checked line by line (no paper: textbook FE; the copies' provenance headers present):
- Quadrature (integration_points.jl): T3 3-point degree 2 (weights 1/6); 6-point Dunavant degree 4 (a = 0.816847572980459,
  b = 0.091576213509771, w = 0.109951743655322/2; c = 0.108103018168070, d = 0.445948490915965, w = 0.223381589678011/2);
  7-point Dunavant degree 5 (a1 = 0.101286507323456, w = 0.125939180544827/2; a2 = 0.470142064105115,
  w = 0.132394152788506/2; centroid 9/80). All match Dunavant (1985), the weights halved for the reference area 1/2. ✓
- Shape functions (shape_functions.jl): T3, T6 standard; T7 = T6 + cubic bubble 27 L1 L2 L3 with corners +b/9 and edges
  −4b/9 (Kronecker at the centroid: T6 corner value −1/9, edge 4/9), gradients of the bubble 27η(1−2ξ−η),
  27ξ(1−ξ−2η). ✓
- Quadrature degrees against integrands, straight elements: T6straight 3 points exact for the stiffness (∇N linear,
  degree 2) and gravity (N degree 2), the mass (degree 4) integrated separately (element_mass); T7straight 6 points
  exact for the stiffness (∇N of the cubic bubble degree 2 → degree 4) and the mixed div–pressure term (degree 3). ✓
  Curved (isoparametric) elements: rational integrands, not exact (T6 6 points, T7 7 points): standard.
- Geometry (geometry.jl): J = Xᵀ ∂N/∂ξ, ∇N = ∂N/∂ξ J⁻¹, dΩ = det J ω, straight elements from the corners' linear map
  with the quadratic ∇N (subparametric). det J ≤ 0 throws. ✓
- Mesh (mesh.jl): triangles reoriented anticlockwise; exact-zero area refused (near-zero allowed, caught later by
  Geometry); edge nodes shared through a Dict on the sorted vertex pair. ✓
- Stated choice, documented and measured: straight elements are straightened after each step (`straighten!`), so the
  next step starts out of balance by ‖r‖/‖fᵉˣᵗ‖ 8e-4 (g = 2) to 4e-3 (g = 10) on the §4.3 block (CLAUDE.md, docstring).
  The next step's DR removes it (the residual is the total out-of-balance). Popov et al. keep edges straight on a mesh
  that does not follow the material, so this is the code's extension, said so. **F1.1 (S3)**: the measurement script
  `dump/audit/straighten.jl` is not in git (dump is ignored), so the number cannot be reproduced from the repository.

Findings: none S1/S2. F1.1 S3.

## Area 2: constitutive models (src/constitutive/)

Transcribed from the papers and matched:
- Popov, Berlie & Kaus (2025, GMD 18:7035; pages 7039–7044 read as images): Eq 13 k = sin φ, kq = sin ψ, c = c_MC cos φ
  → `cap_geometry` lines k, kq, cd ✓; Eq 14 a = √(1+k²), b = √(1+kq²) ✓; Eq 15 py = (pT + c/a)(1 − k/a)⁻¹,
  Ry = py − pT ✓; Eq 16 pd = py − Ry k/a, τd = k pd + c ✓; Eq 17 pq = pd + kq τd ✓; Eq 18 F (cone τII − kp − c where
  τII(py − pd) ≥ τd(py − p), else a(R̂y − Ry)) → `cap_yield` ✓; Eq 19/43 Q and (Aτ, Ap) = (½, kq) or
  (bτII/(2R̂q), −b(p − pq)/R̂q) → `cap_flow` ✓ (derivatives A9/A16 rederived by hand: ✓); Eq 20 R̂ ✓; Eq 42 residual
  rows ×2GΔt and ×KΔt with A_L = 1/(2GΔt), A_N = A_D = 0, η^vp = 0 → `capped_return` residual ✓; Eq 44–45 Newton with
  back-tracking, γ = 0.9, α_min = 0.1 ✓ (halving: stated); Eq 46 x₀ = (τII^ve, p*, 0) ✓; Eq 47 Jacobian (rows scaled
  alike; column-major SMatrix) ✓; Eq 48–49 deviator along the trial direction ✓; Eq 50 Δκ = λ̇AτΔt → ϵp ✓; Eq 24
  softening between steps, cohesion only (friction softening H_φ absent: stated in the docstring) ✓; Eq 25/51 χ not
  stored (stated) ✓.
- Huang et al. (2015, Comput Geosci 19:951) for the inherited `drucker_prager`: Eq 43 dλ = f/(G + K qφ qψ) ✓; Eq 45
  σm update ✓; Eq 46 τ = kφ − qφ σm ✓; Eq 48 Δε_eqv = dλ √(1/3 + 2/9 qψ²) ✓; Eq 19 σt = kφ/qφ (the apex) with Eq 54
  dλt = (σm* − σt)/K and Eq 56 √2/3 dλt ✓. With ψ = 0 the code's "P ≥ σm → apex" equals Huang's domain test (Eq 22).
- Hencky (`_trial_elastic_strain`): bᵉ = ΔF exp(2ϵ) ΔFᵀ, ϵ = ½ ln bᵉ, the 2×2 eigen by the rotation angle ✓; τ = K tr ϵ I
  + 2G dev ϵ (Kirchhoff) ✓. Hypoelastic (`hypoelastic_update`): σ + Δω σ − σ Δω + D:Δε from σ̊ = σ̇ − Wσ + σW ✓.
  Tensor storage (`tensor.jl`): engineering shears doubled in, halved out; J₂ = ½(s1²+s2²+s3²) + s4²+s5²+s6² ✓.

Findings:
- **F2.1 (S3)** `cap_yield`'s docstring says Eq 18 prints `a R̂y − Ry` and corrects it; the paper prints `a(R̂y − Ry)`
  (p. 7040). The claim came from the PDF's text extraction; the code is right, the docstring wrong (also CLAUDE.md?).
- **F2.2 (S2)** Three different "plastic strain" measures drive softening and are plotted as `ϵp`: von Mises adds
  Δλ = ‖Δεᵖ‖ (Frobenius norm of the plastic strain, `n̂` unit); Drucker–Prager Huang's Δε_eqv = Δλ√(1/3 + 2/9 qψ²)
  (= √(2/3)‖Δεᵖ‖ for ψ = 0); the capped model Popov's Δκ = λ̇ Aτ Δt = Δε_II^vp (√J₂ of the plastic strain rate,
  = ‖Δεᵖ‖/√2 on the cone). The same `Hp` therefore softens the three models at rates differing by √2 and √3/√2, and
  `ϵp` plotted for one model is not comparable with another's. Not stated anywhere.
- **F2.3 (S2, inherited)** `DruckerPrager` in 2D uses the plane-strain Mohr–Coulomb fit η = 3tan φ/√(9 + 12tan²φ)
  (FLAC's), not in reference/library/ (ElastoPlasm's open item); the dilation angle is hard-coded ψ = 0 in
  `_druckerprager_return_map` (the struct has no ψ; the catalog offers ψ only for DPC, so consistent, but the DP
  docstring does not say non-dilatant).
- **F2.4 (S3)** Dead copied code (verbatim-copy rule): `ImprovedHenckySolid`, `_trial_elastic_stress_improved`,
  `StressStrainStiffness`, `get_Del` are used nowhere; docstrings still speak of ElastoPlasm's `mpts.s`, `elast.jl`,
  `setup_cmp`, `material.plastic` (not PFEMlasm's names).
- **F2.5 (S3)** `_vonmises_return_map`'s `ftol = 1e-9` is absolute [Pa]: with softening, at κ ~ 1e7 Pa round-off
  exceeds it and the loop may run its 20 iterations (harmless, the result exact to round-off).

## Area 3: static solver (src/solver/{dyrel,static}.jl)

Transcribed and matched:
- Duretz et al. (2026, GMD 19:5343, pp. 5346–5348 read as images): Eqs 14–17 (p ← βp + M⁻¹r, u ← u + αp, α = aΔτ,
  a = 2Δτ/(2 + cΔτ), b = (2 − cΔτ)/(2 + cΔτ)) → `dyrel!` (its `a` is aΔτ = 2Δτ²/(2 + cΔτ), so `x += a p` is the
  paper's u += Δτ·v) ✓; Eq 18 Δτ = c_CFL 2/√λmax ✓; Eq 19 c = c_damp 2√λmin ✓; Eq 21 λmin = |ΔuᵀΔr/ΔuᵀMΔu| from the
  last update, zero before the first ✓; Eq 22 M = diag(∂r/∂u): replaced by the elastic stiffness at rest
  (`stiffness_estimate`, stated) ✓; Eq 20 Gershgorin: used as a cap with a power iteration (stated, measured) ✓;
  §7.3 re-evaluation of λmax (every `nλ` = 500, theirs 100: stated) ✓. Algorithm 1 (PH/DR) → `relax!` (outer) +
  `solve!` (inner) ✓ in structure.
- Popov, Berlie & Kaus (2025) trial-pressure scheme: Eq 30–31 (τ, p, θ̇ᵛᵖ functions of ε̇ and p*), Eq 34 continuity with
  p*, Eq 59 p* = pₙ + N_p Δp* (pₙ kept per point) → `mixed_pressure` ✓; Eq 62 r_p = −∫N_pᵀΔθ − ∫N_pᵀΔp*/K → the outer
  fixed point Π(pₜ − pₙ) = Δp*, tested by `relax!`'s `max|Π(pₜ − p*)/K| < tol_c` ✓; Eq 60 ε̇_II with ε̇zz (plane
  strain in the 3D deviator) ✓; P2+/P1disc, 6-point rule, subparametric (§3.7, Fig 4) ✓.
- `residual!`: fⁱⁿᵗ = ∫ σ ∇ₓN dΩ on the current configuration (∇ₓN = ∇N ΔF⁻¹, dΩ = det ΔF dΩₙ, σ = τ/J) ✓;
  fᵉˣᵗ = ∫ ρ g N dΩ with ρ = ρ₀/J (mass exact: ρ₀/J · det ΔF · dΩₙ = ρ₀ dΩ₀) ✓; held components r = 0 ✓; an inverted
  point gives NaN and `inverted` ✓.

Findings:
- **F3.1 (S3)** `mixed_pressure`'s docstring calls `s = (π + (γ/K)pₜ)/(1 + γ/K)` "the Powell–Hestenes pressure of
  the inner solve (Duretz et al. 2026, Algorithm 1)". Algorithm 1 (and Eq 27) updates P^{k+1} = P^k + γ r_cont with
  r_cont = −β ΔP^k/Δt − ∇·v, the compressibility term at the *old* pressure; the code solves P = π + γ(pₜ − P)/K, the
  term at the *new* pressure (a semi-implicit variant). Same fixed point (P = pₜ), different iterates and γ-sensitivity.
  Should be stated as a variant, derived, not attributed.
- **F3.2 (S3)** Stale text after the stages refactor: `load!`'s docstring (static.jl:739), its warning (801) and its
  error (818) tell the user to use the case's `analysis = "dynamic"`, a key `check_case` now refuses; should say "a
  dynamic stage".
- **F3.3 (S3)** `node_force`/`traction_forces!`: a traction's nodal forces use each edge's current length (recomputed
  every load step in `load!`), so the total force grows as the loaded surface stretches; only its direction is fixed,
  yet the docstring says "dead loads". A dead traction on a reference area would use the reference length. Negligible
  in the cases run (Terzaghi's top does not stretch; Tang's strip little), but the wording is wrong.
- Stated choices verified as stated (no source exists or the source differs, and the docstring says so): γ = 10 G_max
  (Duretz: 15⟨η⟩); the elastic Jacobi diagonal at rest; λmax min(Gershgorin, 1.2·power) and the power-exceeds-bound
  switch (measured, Juel §5.3); `stall` cap and `diverge` refusal (measured); the load-increment halving/doubling.

## Area 4: remeshing (src/pfem/remesh.jl)

Matched: Zhang et al. (2013, §2.1): Delaunay, triangles with circumradius > αh deleted (Cremonesi et al.'s scheme) →
`alpha_triangles` (R = abc/(4·area)) ✓; h is the zone's element size per particle, not their mean particle distance
(stated); α = 1.2 stated with the slope it was chosen on ✓. `min_angle` (ESPFEM2D's criterion): asin(2A/(bc)) is exact
for the minimum (an obtuse angle's acute reading is never the smallest) ✓. UEM mapping (Zhang et al. 2017 §5, Hu &
Randolph not in refs): (a)–(c) as described; same-vertex elements keep their state point by point; new ones a P1
least-squares fit of the containing old element (stated, with its measured motivation) ✓. Added/removed particles,
smoothing: ESPFEM2D's thresholds, stated ✓.

Findings:
- **F4.1 (S3)** Laplacian smoothing (step 1) moves particles but their vertex fields (`T`, `pw`, `u`) are carried
  unchanged to the new position: an O(smooth·h·∇T) shift per remesh, not stated (the docstring says the fields "follow
  the particles"). Likewise a removed particle's `T`/`pw` is dropped, an added one's is its edge's mean: heat and water
  are not conserved by a remesh, nor is mass (`body_mass`, said); heat and water not said.
- **F4.2 (S3)** New elements' strain and Kirchhoff stress are fitted independently, so in them τ ≠ law(ϵ) after a
  remesh. Hencky recomputes τ from ϵ at the next step (harmless); the hypoelastic law and the mixed formulation's start
  pressure (`π0 = law_pressure(B.τ)`) read the fitted τ. Not stated.
- **F4.3 (S3)** `inside` (containment) uses the old element's straight triangle also for curved (isoparametric)
  elements; the docstring says "the curvature neglected" only for the velocity mapping, not for the state mapping.

## Area 5: implicit dynamics (src/solver/dynamic.jl)

Matched: Zhang et al. (2013, Comput Geotech 54:133, §4.1): Eq 6 θ₁-weighted momentum, Eq 7–8 ρ̃ = ρ/(θ₁θ₂),
b̃ = b/θ₁ + ρ̃vₙ/Δt − ((1 − θ₁)/θ₁)∇ᵀσₙ, Eq 9 vₙ₊₁ = (Δu/Δt − (1 − θ₂)vₙ)/θ₂, Eq 12 t/θ₁ → `residual!`
(r = fᵉˣᵗ/θ₁ − fⁱⁿᵗ − ((1 − θ₁)/θ₁)fⁱⁿᵗₙ + M̃(vₙΔt − Δu)/Δt², derived again by hand) and `relax!`'s velocity update ✓;
stability θ ≥ ½ ✓; consistent mass (`element_mass`) ✓. Adaptive Δt (β limits, ×1.25 growth, halving) stated ✓.

Findings:
- **F5.1 (S2)** A quasi-static stage in time (`run!(…; inertia=false)`, the stages' `quasi-static` with M or TM)
  calls `relax!` without `dynamic`, which leaves `B.v` untouched: after a dynamic stage, the quasi-static stage keeps
  the last dynamic velocities (its reported kinetic energy is then stale), and a later dynamic stage starts from them,
  not from the state the quasi-static stage reached. Composed workflows (dynamic → quasi-static → dynamic, now offered
  by the Workflow page) are affected. The new three-stage test does not catch it: its dynamic stage starts in
  equilibrium, Δu = 0 exactly, v = 0. Fix: set `B.v` to zero (or Δu/Δt) in a step without inertia.
- **F5.2 (S3)** `run!`'s gravity ramp `tg` uses the absolute time `tn`, so in a stage starting at t > 0 it is not a
  ramp from the stage's start (unused by `run_case`, which passes no `tg`).

## Area 6: hydraulics (src/solver/{hydro,retention}.jl)

Matched: Duretz et al. (2026) §7.2 (pp. 5351–5352, Eqs 30–32, poro-viscous): the structure (total pressure in
Powell–Hestenes, the fluid pressure relaxed inside DR with its own pseudo-time step and damping) → `consolidate!` +
`dyrel2!` ✓, poro-elastic analogue (stated). Water balance (`darcy_residual!` + `hydro_residual!`): storage
(n/K_w)(p − pₙ) (or n ΔSw + n Sw Δp/K_w, Celia's conservative form, not in refs) + skeleton volume change
Δε_v = −[(P − Pₙ) − (p_f − p_fₙ)]/K (elastic volumetric law at the augmented trial pressure, Biot 1) + Δt ∇·q, signs
rechecked through `darcy_residual!`'s convention ✓; mobility k/(ρw g₀), g₀ = 9.81 whatever G (stated) ✓. θ-scheme
momentum with the total stress (Zhang Eqs 6–9 as area 5) ✓; θ = 0.6 stated with its measurement ✓. Liu et al. (2024,
CMAME 427:117013, pp. 5–6): Eq 25 van Genuchten with s = −pw ✓; Eq 26 k_rel = k_s^(pw/pws), rewritten in Sw
(equivalent) ✓; Eq 27 Mualem, in Se instead of Sw (stated) ✓; Eq 20 Bishop χ = Sw ✓; Eq 60 Liakopoulos fits
(Sw = 1 − 1.9722e-11 s^2.4279, kr = 1 − 2.207(1 − Sw)^1.0121) ✓.

Findings:
- **F6.1 (S3)** Liu et al.'s Eq 24 prints Sw = S_max − a_v p_w for 0 ≥ p_w ≥ p_ws (p_w ≤ 0 the suction side), which
  would put Sw above S_max; the code takes S_max + a_v p_w = S_max − a_v s (the physical reading), but the docstring
  presents it as Liu's without saying the printed sign differs.
- **F6.2 (S3)** `hydro_penalty` is presented as "measured, a stated choice", but Duretz et al. give a rule for exactly
  this (§7.1–7.2: γ = (1/γ_phys + 1/γ_num)⁻¹, γ_phys the physical bulk term, γ_num a multiple of the mean shear
  viscosity; with γ equal to the physical bulk term PH/DR needs one PH iteration). The code's choice may well be
  better, but it is a departure from a source, not a choice without one; it should be compared with theirs.
- **F6.3 (S3)** `consolidate!` never remeshes (no `remesh!` call), so a hydro-mechanical stage silently ignores
  `mesh.remesh`; the case layer does not say so (nor do the heat/TH stages, rigid by design).
- **F6.4 (S3)** `consolidate!` without `dynamic` (quasi-static) leaves `B.v` untouched, as `run!` without inertia
  (F5.1); harmless while a consolidation must be the first stage.

## Area 7: thermal and thermo-mechanics (src/solver/thermal.jl)

Matched (Yu et al. 2024 NAG; Yu et al. 2025 JMPS Eq 27): Eq 15/17 energy in enthalpy form, latent heat
ρ_c L_f n ΔS_l over the step (exact, stated), lumped (stated, measured) ✓; Eq 16 κ_m arithmetic ✓; Eq 24 Robin
h(T_a − T), half an edge per vertex ✓; Eq B15 exponential SFCC (piecewise reading stated) ✓; Eq 25 van Genuchten with
p_l = 0 ✓; Eq 29 thermal strain: Hencky F = FᵉFᶿ, Fᶿ = exp(βΔT)I, each normal of the elastic log strain −βΔT (zz too,
plane strain holding total F_zz = 1) ✓, hypoelastic p += Kθv ✓; Eq 36 c = c′ + Δc_max[1 − exp(−η_c s_c)], likewise φ
✓; Eq 37 s_c = [(1 − S_c)^(−1/λ) − 1]^(1−λ), which with Eq 25 (p_l = 0) is X = −(ρ_c L_f/P₀) ln((T + 273.15)/273.15)
(rederived) ✓; JMPS Eq 27 χ σ:ε̇ᵖ with Δεᵖ = C⁻¹(τtr − τ), the pressure term p(p_tr − p)/K (signs rederived) and
the Voigt shears doubled ✓. Stated departures, as stated: Menetrey–Willam MC replaced by the code's models; cementation
for Eq 25 only; monolithic (both papers stagger).

Findings: none beyond the open items CLAUDE.md lists (the thaw slump's front oscillations, uninvestigated; cementation
for the exponential curve).

## Area 8: thermo-hydraulics (src/solver/thermohydro.jl, this session's)

Matched (Yu et al. 2024, Eq 7 without β_m, Eq 17 with its convective term, Eq B16): storage n S_l/K_w (p − pₙ),
ζ n ΔS_l lumped, Δt ∇·q, k_r = max(10^(−nΩ(1 − S_l)), 1e-6), source −Δt ρ_l c_l q·∇T ✓; checks in `dump/th/` and the
tests (no flow = heat! exactly; uniform flow pw linear, Ogata–Banks first order; steady profile at Pe 4.1) ✓.

Findings:
- **F8.1 (S3)** The water's density appears twice, `thermal.rho_l` (heat, latent heat, convected heat) and
  `hydraulic.rho_w` (the Darcy flux and storage), with separate defaults (1000 each) and nothing tying them; a case
  changing one and not the other is inconsistent without a warning. Likewise `thermal.cl` is the water's heat capacity
  in the convected heat.
- **F8.2 (S3)** Plain Galerkin needs the cell Péclet number below ~1 (2.3 at h = 0.1 m, 9 %, overshoot to 5.25 °C);
  `check_case` does not estimate or warn about it (CLAUDE.md says so).
- Stated choice with its evidence: the block Gauss–Seidel within a step (the joint DR diverged twice, recorded).

## Area 9: case layer, window, recording (src/case/, lib/PFEMDraw/, src/post/)

Reviewed during this session's work (stages, sections, combinations): tested (PFEMDraw's suite and PFEMlasm's).
Findings:
- **F9.1 (S3)** `run_case(case; kwargs...)` passes `kwargs` to every stage's solver, but the solvers take different
  keywords (`heat!` has no `plastic`, `load!` no `inertia`, `thermo_flow!` no `G`): a keyword meant for one stage
  errors in another (a MethodError on an unknown keyword). Not documented.

## X. Cross-cutting: tests and validation, CLAUDE.md, code quality

- **FX.1 (S2) The validation evidence is not in the repository.** `.gitignore` excludes `dump/`, and `CLAUDE.md` cites
  64 distinct `dump/` paths for its results (scripts, digitized curves, figures): the Duretz shear bands, the slump
  against ElastoPlasm, Tang's examples, Coombs' cantilever, every thermal reproduction, the TH comparisons, the
  measurements behind stated choices (`dump/audit/straighten.jl`, `dump/perf/`, `dump/limit/`). One is already gone
  (`dump/unsat/liakopoulos.jl`; it lives in `docs/unsaturated/` now). Only `docs/unsaturated/` and the tests are
  versioned. A clone cannot reproduce any figure or number in CLAUDE.md outside the tests. The case files
  (`test/case/`) are a first step; the scripts that read them and the digitized reference data would need a versioned
  home (e.g. `validation/`, as `docs/unsaturated/`).
- **FX.2 (S3) What the 30 testsets prove.** Exact or published checks: elements (patch test, column convergence),
  Coombs' column rates, Darcy diffusion and hydrostatics, Terzaghi (series), Liu's dynamic column, heat (series, steady
  convection, energy), thermo-mechanics (free heating, rollers, column), TH (no flow, uniform flow, steady advection),
  Popov's capped cone (closed form at ψ = 0), implicit dynamics (mass, static limit, free fall, rigid motion),
  unsaturated drainage. Plasticity is thin in the tests: `DruckerPrager` and `VonMises` returns are exercised by two
  plastic runs without a check of the returned state against a closed form (the Duretz and slump validations are
  scripts in `dump/`); `power_λmax`, `straighten!` and the hypoelastic law's plastic path have no direct test.
- **FX.3 (S3) CLAUDE.md.** 1008 lines, chronological (each feature's history, measurements and dead ends in place),
  which makes the current state hard to find; its plan pointer (`~/.claude/plans/i-remembered-that-we-woolly-cook.md`)
  now holds a later plan (the file was reused); the Eq 18 claim (F2.1) repeats the docstring's error. The superseded
  sections are marked as such (the analysis → stages change), good practice to keep.
- **FX.4 (S3) Code quality.**
  - `src/case/case.jl` (1061 lines) holds the catalog, the case reading (body, thermal, fluid, groups), the stages and
    their solvers, the checks, the previews and the constructors: several concerns that could be files.
  - Four near-identical Jacobi/Gershgorin builders (`heat_operator`, `darcy_operator`, `hydro_operator`,
    `th_flow_operator`) and their element loops; a shared helper (element matrix → dg, rs, λmax) would remove ~80 lines.
  - Copied files keep ElastoPlasm's names in their docstrings (`mpts.s`, `setup_cmp`, `material.plastic`, `elast.jl`):
    the verbatim rule keeps re-syncs diffable, at the cost of docstrings that do not describe PFEMlasm (F2.4).
  - 17 one-line definitions in `case.jl` (local helpers mostly), against the house preference for `function … end`
    blocks; a few added this session (`stage_time_span`, the `header` helper in the dump scripts).
