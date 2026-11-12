# Micropolar elastoplasticity after O'Hare, Coombs, Gourgiotis & Augarde (2026)

Transcription of the equations PFEMlasm implements, in the paper's numbering (CMAME 449:118516,
`../refs/PFEM/regularization/1-s2.0-S0045782525007881-main.pdf`; equations read from the PDF pages, Appendix B as images
because the text extraction loses its indices). Each entry names the code it becomes. Not transcribed: the consistent
global tangent (Eqs 116–144, Appendices C–D) and ghost penalisation (§3.5) — dynamic relaxation needs residuals only, and
a PFEM mesh fits the body (no small cuts).

## Conventions (theirs → PFEMlasm)

- Tensors are 3×3 throughout the point routine (their plane-strain runs are their 3D code one element thick). PFEMlasm's
  in-plane indices are 1, 2 (its x and "z", stored first and second) and the out-of-plane index is 3, as in
  `src/constitutive/tensor.jl`; the microrotation is about e₃.
- `t = σn` (Eq 11): σᵢⱼnⱼ, a transpose against Steinmann's convention; `m = µn` (Eq 12).
- Their `p = tr τ / 3` is **positive in tension** (Eq 69); PFEMlasm's `p` is positive in compression. The point routine
  works in theirs; only the stored `KirchhoffStress` (the symmetric part, for plots) uses PFEMlasm's.
- `θ̂ = −ϵθ` (Eq 10), so for θ = θe₃: `Q = [cos θ  −sin θ  0; sin θ  cos θ  0; 0 0 1]` (counter-clockwise positive).

## Kinematics (§2.1–2.5)

- (2–3) `F = ∂x/∂X = I + ∂u/∂X`, `J = det F`.
- (17) `F = QU`; (18) `E = U − I = QᵀF − I` (non-symmetric).
- (19) `Γ = −½ ϵ : (Qᵀ ∂Q/∂X)`. Plane strain, Q about e₃: `Qᵀ∂Q/∂X_J = θ,_J [0 −1 0; 1 0 0; 0 0 0]`, so
  **Γ₃J = ∂θ/∂X_J** (J = 1, 2), all other components zero for the total wryness.
- (28) `F = FᵉFᵖ`; (29–31) `Uᵉ = QᵀFᵉ`, `Eᵉ = Uᵉ − I`; (32) `Γ = Γᵉ + Γᵖ` (additive; Q itself is never split).
- Updated Lagrangian (85–88): `ΔF = I + ∂Δu/∂x̃`, `F = ΔF F̃`, `∂S/∂x = ∂S/∂x̃ ΔF⁻¹`, `v = det(ΔF) ṽ`.
- (91) `Γ_K = Γ_{K−1} + Q_Kᵀ H ∂(δϕ)/∂X`, H of Eq 92. About a fixed axis `H δϕ = δϕ` and `Qᵀ e₃ = e₃`, so the update
  is additive and exact: **Γ₃J = Γ̃₃J + ∂Δθ/∂X_J = Γ̃₃J + (∇ₙΔθ)ₖ F̃ₖJ** (∇ₙ the step-start gradient, F̃ the step-start total
  F). → `src/solver/micropolar.jl`
- (82) `δϕ_p ≈ Σ S_vp δϕ_v`; (84) `Q_K = exp(δϕ̂_K) Q_{K−1}`: about e₃, `θ_p = Σ N_a θ_a` and `Q_p = Q(θ_p)`.
- (89) trial `Fᵉtr = ΔF F̃ᵉ`; (90) `Eᵉtr = QᵀFᵉtr − I`; (93) `Γᵉtr = Γ − Γ̃ᵖ`; (94) `χtr = χ̃`.

## Stresses and balance (§2.2, §3)

- (15) `τ = Jσ`, (16) `ν = Jµ`. (50) `B = Qᵀ τ Fᵉ⁻ᵀ` (Biot), (51) `S = Qᵀ ν F⁻ᵀ` (Biot couple stress), hence
  **τ = Q B Fᵉᵀ, ν = Q S Fᵀ** (Algorithm 1, step 6).
- (13) `div σ + p = 0`, (14) `div µ − ϵ:σ + q = 0`, `(ϵ:σ)ᵢ = ϵᵢⱼₖσⱼₖ`; about e₃: `(ϵ:σ)₃ = σ₁₂ − σ₂₁`.
- Weak forms (75–76), internal parts: `∫ σᵢⱼ ∂N/∂xⱼ dΩ` (forces) and `∫ (µ₃ⱼ ∂N/∂xⱼ + N (σ₁₂ − σ₂₁)) dΩ` (couples
  about e₃). Residual = external − internal. → `src/solver/micropolar.jl`

## Elastic law (§2.7.1)

- (53) `ρ₀W = ½ Eᵉ:D:Eᵉ + ½ Γᵉ:Ď:Γᵉ`.
- (56) `B = λ tr(Eᵉ) I + (μ + κ) Eᵉ + (μ − κ) Eᵉᵀ`.
- (57) `S = α tr(Γᵉ) I + (γ + β) Γᵉ + (γ − β) Γᵉᵀ`.
- (58) `ℓb = √((γ + β)/4μ)`, (59) `ℓt = √(γ/μ)`; bounded stiffness (62–63): `β = 0`, `γ = 4ℓb²μ`, `α = −2γ/3`.
- (61) coupling number `n = √(κ/(μ + κ))`. Their examples: `κ = μ/10` (§4.1, §4.2), `ℓb = ℓp`.

## Plasticity (§2.7.2–2.7.3, §3.2–3.3)

- (68) `q = √(3/2 (s:s + ν:ν/(ℓᵖ)²))`; (69) `s = ½(τ + τᵀ) − pI`, `p = tr(τ)/3`.
- (70) `f = q + α_DP p − (k + Λ)`, (71) `g = q + β_DP p − Λ`, `Λ = Hχ` (§2.6).
- (72) `α_DP = 6 sin φ/(3 − sin φ)`, (73) `β_DP = 6 sin ψ/(3 − sin ψ)`, (74) `k = 6c cos φ/(3 − sin φ)`.
- (103) `∂g/∂τ = 3s/(2q) + β_DP I/3` (symmetric), (104) `∂g/∂ν = 3ν/(2(ℓᵖ)²q)`, (105) `∂g/∂Λ = −1`.
- Residuals (106–109), unknowns 𝒳 = {Uᵉ, Γᵉ, χ, Δγᵖ} (110), 9 + 9 + 1 + 1 = 20:
  - `rᵁ = Uᵉ − Qᵀ exp(−Δγᵖ ∂g/∂τ) Fᵉtr`
  - `rᴳ = Γᵉ + Δγᵖ Qᵀ (∂g/∂ν) F − Γᵉtr`
  - `rᵡ = χ − χ̃ + Δγᵖ ∂g/∂Λ = χ − χ̃ − Δγᵖ`
  - `f = 0`
- Newton (111–112), converged when `p̄ = √(‖rᵁ‖² + ‖rᴳ‖² + (rᵡ)²) < p̄_tol` and `f < k p̄_tol`, `p̄_tol = 1e-9` (113).
- Algorithm 1: elastic predictor (steps 2–7); if `f > k p̄_tol`, plastic corrector: Newton, after each update
  `Fᵉ = QUᵉ`, `Eᵉ = Uᵉ − I`, stresses (step 6), Λ and f (step 7), residuals (step 10).
- Appendix B (B.1–B.16), the Jacobian C: `𝔼ᵢⱼₖₗ = ∂exp(A)ᵢⱼ/∂Aₖₗ` at `A = −Δγᵖ ∂g/∂τ` (B.1–B.2, symmetric A); (B.3)
  `∂rᵁ/∂Uᵉ`, with 𝒟₁ (B.4) and 𝒟₂ (B.5); (B.6) `∂rᵁ/∂Γᵉ` with 𝒟₃ (B.7); (B.8) `∂rᵁ/∂Δγ`; (B.9–B.11) the wryness
  rows; (B.12–B.13) the hardening row; (B.14–B.16) the yield row. → `src/constitutive/micropolar.jl`
  (`micropolar_jacobian`). Their `DP.m` builds the same blocks (C11 … C41).

## Stated choices (no value in the paper)

- `𝔼` (B.1) by the Daleckii–Krein formula on the eigen-decomposition of the symmetric argument,
  `d exp(A)[H] = Σₐ,ᵦ f[λₐ, λᵦ] Pₐ H Pᵦ` with the divided difference `f[λₐ, λᵦ] = (e^λₐ − e^λᵦ)/(λₐ − λᵦ)` (`e^λₐ`
  when equal); the paper points to Miehe's implementation, which computes the same derivative.
- θ on every displacement node (equal order with u, as the paper's GIMPM weights); displacement formulation only.
- The DR diagonals and spectral bounds for θ from the small-strain elastic Cosserat element stiffness (γ and κ blocks).
- Appendix B's Jacobian computed column by column as the exact directional derivative of the residuals (the chain rule
  B.3–B.16 write out), not index by index; checked against central finite differences (6e-10 relative).

## Elastic check: the Cosserat shear layer in closed form (derived here)

From the paper's own equations, linearised (small strain, `Q ≈ I + θ̂`): a layer 0 < z < H, `u_x(z)`, θ(z), z held.
`Eᵉ = ∇u − θ̂` gives `E₁₂ = u′ + θ`, `E₂₁ = −θ`; Eq 56: `B₁₂ = (μ + κ)u′ + 2κθ`, `B₂₁ = (μ − κ)u′ − 2κθ`; Eq 57 with
bounded stiffness: `µ₃₂ = γθ′`. Eq 13: `B₁₂ = t` constant; Eq 14: `γθ″ − (σ₁₂ − σ₂₁) = 0`, `σ₁₂ − σ₂₁ = 2κu′ + 4κθ`.
Eliminating `u′ = (t − 2κθ)/(μ + κ)`: `γθ″ − 4κμ/(μ + κ) θ = 2κt/(μ + κ)`. With θ held at z = 0 and H:
**θ = −t/(2μ) [1 − cosh λ(z − H/2)/cosh(λH/2)]**, `λ² = 4κμ/(γ(μ + κ)) = n²/ℓ²` (bounded stiffness), and the shear from
the top displacement U: `t = U(μ + κ)/[H + κ/μ (H − 2 tanh(λH/2)/λ)]`. Reproduced (`test/testset/mechanics.jl`): θ within
1.6e-4 (20 T6) and 3.5e-5 (40) of the maximum, t to 3e-5; 3 % stiffer than a classical layer (μU/H) at ℓ = H/20.

## Their code (github.com/TedOHare/Micropolar-MPM @ 2a85e28, 2025-10-28, MIT; read, not run)

The authors' MATLAB implementation, read to settle what the text leaves open:
- `constitutive/DP.m` matches the transcription above (Biot law, q, f, flow directions); the plastic length is set to
  the bending length, `ℓp = √((β + γ)/4μ)`; the local Newton stops at 8 iterations.
- **Shear layer** (`setup/setupGrid_shearLayer.m`): every node's vertical displacement held (and the out-of-plane
  components); the base held horizontally, the top displaced 20 mm; the column's sides free (no tie needed). The
  material is a 10 × 100 mm column, `aMesh` = 1, 2, 4 elements wide and 9, 19, 39 tall (the paper's "9 × 5" counts the
  background grid); 4 points per cell per direction; the yield strength k = 100 MPa (c from Eq 74); 20 load steps in the
  file (the text says 200).
- **Biaxial** (`setup/setupGrid_biaxial.m`): the quarter specimen is 25 × 50 mm in a 50 mm wide grid; base: vertical
  held; left: horizontal held; **top: horizontal held** (a rough platen; the text does not say) and vertical displaced
  by 20 % of the height; θ free; 2 points per cell per direction in the file (the text says 3); 20 load steps with
  adaptive halving.

## Validation targets (2D)

- §4.1 shear layer: 100 × 10 mm, λ = μ = 4 GPa (ν = 0.25), k = 100 MPa, H = 0, φ = 8.6°, ψ = 2°, κ = μ/10,
  ℓb = ℓp = 5 mm; base pinned, top displaced 20 mm in 200 steps; no vertical motion; central row's yield strength −10 %;
  grids 9×5, 19×10, 39×20 (4 points per cell per direction in AMPLE). Figs 5 (force–displacement), 6 (χ), 7 (ℓ = 2.5,
  5, 10 mm). Classical comparison: γ_g = 10E, f̄_tol = 1e-5, adaptive steps.
- §4.2 biaxial: quarter of 50 × 100 mm, symmetric BCs (base: vertical held; left: horizontal held), top displaced 10 mm
  (20 % axial strain), right free, θ free, weightless, no cell pressure; λ = μ = 8 MPa, c = 100 kPa, φ = 30°, ψ = 10°
  (also 0°, 20°), κ = μ/10, ℓb = ℓp = 2 mm, H = 0; h = 5, 2.5, 1.67, 1.25 mm (3 points per direction). Results: one band
  from the bottom-left, width → ≈ 21 mm, χ_max → 1.1, inclination ≈ 50° (Roscoe 45° + ψ/2), Figs 10–15.
