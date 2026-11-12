# PFEM: new in PFEMlasm. Micropolar (Cosserat) hyperelastoplasticity at finite strain after O'Hare, Coombs, Gourgiotis &
# Augarde (2026, CMAME 449:118516): the point routine, in full 3×3 form. Equations in the paper's numbering; the
# transcription is docs/notes/micropolar_ohare2026.md. Conventions there: p = tr τ/3 is positive in tension here, the
# microrotation is about e₃ (PFEMlasm's out-of-plane axis).

export MicropolarDruckerPrager, micropolar_stress, micropolar_return, microrotation

"""
    MicropolarDruckerPrager{T2}(; E, ν, κ, ℓ, c, φ, ψ, H=0, ℓp=ℓ)

A micropolar continuum with a Saint-Venant–Kirchhoff law on the Biot strain and couple stress (Eqs 53–57, the bounded
stiffness of Eqs 62–63) and a Drucker–Prager yield function and plastic potential on the generalised invariant q
(Eqs 68–74), after O'Hare et al. (2026).

# Fields
- `Gc ::T2`: shear modulus [Pa] (the paper's μ)
- `Kc ::T2`: bulk modulus [Pa]; the paper's Lamé λ is `Kc − 2Gc/3` (`lame`)
- `κ  ::T2`: Cosserat coupling modulus [Pa] (> 0 for a regularisation; the paper's examples take μ/10)
- `α  ::T2`, `β ::T2`, `γ ::T2`: Cosserat twist coefficients [N]; bounded stiffness: `β = 0`, `γ = 4ℓ²Gc`, `α = −2γ/3`
- `ℓp ::T2`: plastic characteristic length [m] (Eq 68)
- `k  ::T2`: yield strength `6c cos φ/(3 − sin φ)` [Pa] (Eq 74)
- `αdp::T2`, `βdp::T2`: `6 sin φ/(3 − sin φ)`, `6 sin ψ/(3 − sin ψ)` (Eqs 72–73)
- `H  ::T2`: hardening modulus [Pa] (`Λ = Hχ`; negative softens)

# Constructors
- `MicropolarDruckerPrager{T2}(; E, ν, κ, ℓ, c, φ, ψ, H=0, ℓp=ℓ)`: from Young's modulus, Poisson's ratio, the coupling
  modulus, the bending length `ℓ` (`ℓb`), the cohesion and the friction and dilatancy angles [rad]. `ℓ = ℓp = 0` is
  the classical counterpart, the same law and yield function without microrotation: a body of it holds every node's θ
  and takes `Q` as the rotation of the elastic deformation's polar decomposition (`polar_rotation`), so the Biot strain
  is symmetric, `κ` drops out and the couple stress is zero (a stated choice: O'Hare et al.'s classical runs are another
  code, Coombs' GIMPM).
"""
struct MicropolarDruckerPrager{T2}
    Gc  ::T2
    Kc  ::T2
    κ   ::T2
    α   ::T2
    β   ::T2
    γ   ::T2
    ℓp  ::T2
    k   ::T2
    αdp ::T2
    βdp ::T2
    H   ::T2
end
function MicropolarDruckerPrager{T2}(; E::Real, ν::Real, κ::Real, ℓ::Real, c::Real, φ::Real, ψ::Real, H::Real=0, ℓp::Real=ℓ) where {T2}
    Gc = E / (2(1 + ν))
    Kc = E / (3(1 - 2ν))
    γ  = 4ℓ^2 * Gc                                          # bounded stiffness (Eq 62)
    return MicropolarDruckerPrager{T2}(Gc, Kc, κ, -2γ / 3, 0, γ, ℓp, 6c * cos(φ) / (3 - sin(φ)),
                                       6sin(φ) / (3 - sin(φ)), 6sin(ψ) / (3 - sin(ψ)), H)
end

# the paper's Lamé λ (Eq 56) from the bulk and shear moduli
@inline function lame(m::MicropolarDruckerPrager)
    return m.Kc - 2m.Gc / 3
end

"""
    MicropolarState{T2}

What a micropolar body (`Body.mp`) holds beside the classical fields: the microrotation at the nodes and, at each
quadrature point, the deformation and plastic history of O'Hare et al.'s model (all 3×3; the plane is 1–2, e₃ out of
it).

# Fields
- `θ  ::Vector{T2}`: the microrotation about e₃ at every displacement node [rad], counter-clockwise.
- `held ::Vector{Bool}`: per node, whether its θ is held (none by default: both of the paper's 2D examples leave θ free;
  all for the classical counterpart, `ℓ = 0`).
- `F  ::Matrix{SMatrix{3,3,T2,9}}`: the total deformation gradient (from the initial configuration), `NQ × elements`.
- `Fe ::Matrix{SMatrix{3,3,T2,9}}`: the elastic deformation gradient Fᵉ (Eq 28).
- `Γ  ::Matrix{SMatrix{3,3,T2,9}}`: the total wryness (Eq 19; plane strain: Γ₃J = ∂θ/∂X_J).
- `Γp ::Matrix{SMatrix{3,3,T2,9}}`: the plastic wryness Γᵖ (Eq 32).
- `τ  ::Matrix{SMatrix{3,3,T2,9}}`: the Kirchhoff stress, non-symmetric [Pa] (`Body.τ` holds its symmetric part).
- `ν  ::Matrix{SMatrix{3,3,T2,9}}`: the Kirchhoff couple stress [Pa m].

The hardening variable χ is `Body.ϵp`, the classical models' plastic strain's place, so that plots show it.
"""
mutable struct MicropolarState{T2}
    θ    ::Vector{T2}
    held ::Vector{Bool}
    F    ::Matrix{SMatrix{3,3,T2,9}}
    Fe   ::Matrix{SMatrix{3,3,T2,9}}
    Γ    ::Matrix{SMatrix{3,3,T2,9}}
    Γp   ::Matrix{SMatrix{3,3,T2,9}}
    τ    ::Matrix{SMatrix{3,3,T2,9}}
    ν    ::Matrix{SMatrix{3,3,T2,9}}
end
function MicropolarState{T2}(nn::Int, sz) where {T2}
    I3, Z3 = SMatrix{3,3,T2,9}(I), zero(SMatrix{3,3,T2,9})
    return MicropolarState{T2}(zeros(T2, nn), falses(nn), fill(I3, sz), fill(I3, sz), fill(Z3, sz), fill(Z3, sz),
                               fill(Z3, sz), fill(Z3, sz))
end

"""
    polar_rotation(F) -> SMatrix{3,3}

The rotation `R` of the polar decomposition `F = RU` of a plane deformation gradient (in the 1–2 block, e₃ unrotated):
the angle `atan(F₂₁ − F₁₂, F₁₁ + F₂₂)`. The classical counterpart's `Q` (`MicropolarDruckerPrager` with `ℓ = 0`).
"""
function polar_rotation(F::SMatrix{3,3,T2,9}) where {T2}
    return microrotation(atan(F[2, 1] - F[1, 2], F[1, 1] + F[2, 2]))
end

"""
    microrotation(θ) -> SMatrix{3,3}

The microrotation tensor about e₃ (Eqs 9–10 with `θ̂ = −ϵθ`): counter-clockwise positive in the plane.
"""
function microrotation(θ::T2) where {T2}
    c, s = cos(θ), sin(θ)
    return SMatrix{3,3,T2}(c, s, 0, -s, c, 0, 0, 0, 1)
end

const M3{T2} = SMatrix{3,3,T2,9}

"""
    micropolar_stress(m, Q, Uᵉ, Γᵉ, F) -> (τ, ν)

The Kirchhoff stress and couple stress (Algorithm 1, step 6): the Biot stress `B = λ tr(Eᵉ) I + (μ + κ) Eᵉ + (μ − κ) Eᵉᵀ`
(Eq 56) on `Eᵉ = Uᵉ − I`, the Biot couple stress `S = α tr(Γᵉ) I + (γ + β) Γᵉ + (γ − β) Γᵉᵀ` (Eq 57), `τ = Q B Fᵉᵀ`
with `Fᵉ = QUᵉ`, `ν = Q S Fᵀ` (Eqs 50–51).
"""
function micropolar_stress(m::MicropolarDruckerPrager{T2}, Q::M3{T2}, Uᵉ::M3{T2}, Γᵉ::M3{T2}, F::M3{T2}) where {T2}
    E = Uᵉ - I
    B = lame(m) * tr(E) * I + (m.Gc + m.κ) * E + (m.Gc - m.κ) * E'
    S = m.α * tr(Γᵉ) * I + (m.γ + m.β) * Γᵉ + (m.γ - m.β) * Γᵉ'
    return Q * B * Uᵉ' * Q', Q * S * F'
end

# 1/ℓp², zero for the classical counterpart (ℓ = 0: no couple stress, so its term in q is absent rather than 0/0)
function inv_ℓp²(m::MicropolarDruckerPrager{T2}) where {T2}
    return iszero(m.ℓp) ? zero(T2) : inv(m.ℓp^2)
end

# the invariants and flow directions of a stress state (Eqs 68–71, 103–104): p (tension positive), s, q, f, ∂g/∂τ, ∂g/∂ν
function micropolar_invariants(m::MicropolarDruckerPrager{T2}, τ::M3{T2}, ν::M3{T2}, χ::T2) where {T2}
    p = tr(τ) / 3
    s = (τ + τ') / 2 - p * I
    q = sqrt(T2(1.5) * (sum(abs2, s) + sum(abs2, ν) * inv_ℓp²(m)))
    f = q + m.αdp * p - (m.k + m.H * χ)
    Nτ = q > 0 ? T2(1.5) / q * s + m.βdp / 3 * I : m.βdp / 3 * one(M3{T2})
    Nν = q > 0 ? T2(1.5) * inv_ℓp²(m) / q * ν : zero(M3{T2})
    return (; p, s, q, f, Nτ, Nν)
end

# exp of a symmetric 3×3 and its directional derivative (the Daleckii–Krein formula on its eigen-decomposition; B.1)
function sym_exp(A::M3{T2}) where {T2}
    λ, V = eigen(Symmetric(A))
    return V * Diagonal(exp.(λ)) * V'
end
function sym_exp_derivative(A::M3{T2}, dA::M3{T2}) where {T2}
    λ, V = eigen(Symmetric(A))
    return sym_exp_derivative(λ, V, dA)
end
function sym_exp_derivative(λ, V, dA::M3{T2}) where {T2}
    e    = exp.(λ)
    G    = MMatrix{3,3,T2}(undef)
    for a ∈ 1:3, b ∈ 1:3                                    # divided differences of exp at the eigenvalues
        close   = abs(λ[a] - λ[b]) ≤ T2(1.0e-10) * max(one(T2), abs(λ[a]))
        G[a, b] = close ? (e[a] + e[b]) / 2 : (e[a] - e[b]) / (λ[a] - λ[b])
    end
    return V * (SMatrix(G) .* (V' * dA * V)) * V'
end

# the local unknowns 𝒳 = {Uᵉ, Γᵉ, χ, Δγ} (Eq 110) as one vector of 20 and back
function pack(Uᵉ::M3{T2}, Γᵉ::M3{T2}, χ::T2, Δγ::T2) where {T2}
    return SVector{20,T2}(Uᵉ..., Γᵉ..., χ, Δγ)
end
function unpack(x::AbstractVector{T2}) where {T2}
    return M3{T2}(ntuple(i -> x[i], Val(9))), M3{T2}(ntuple(i -> x[9 + i], Val(9))), x[19], x[20]
end

"""
    micropolar_residual(m, x, F, Q, Fᵉtr, Γᵉtr, χ̃) -> Vector (20)

The local residuals (Eqs 106–109): `rᵁ = Uᵉ − Qᵀ exp(−Δγ ∂g/∂τ) Fᵉtr`, `rᴳ = Γᵉ + Δγ Qᵀ (∂g/∂ν) F − Γᵉtr`,
`rᵡ = χ − χ̃ − Δγ` and `f`, at the unknowns `x` (`pack`).
"""
function micropolar_residual(m::MicropolarDruckerPrager{T2}, x, F, Q, Fᵉtr, Γᵉtr, χ̃) where {T2}
    Uᵉ, Γᵉ, χ, Δγ = unpack(x)
    τ, ν = micropolar_stress(m, Q, Uᵉ, Γᵉ, F)
    v    = micropolar_invariants(m, τ, ν, χ)
    rU   = Uᵉ - Q' * sym_exp(-Δγ * v.Nτ) * Fᵉtr
    rΓ   = Γᵉ + Δγ * Q' * v.Nν * F - Γᵉtr
    return pack(rU, rΓ, χ - χ̃ - Δγ, v.f)
end

"""
    micropolar_jacobian(m, x, F, Q, Fᵉtr, Γᵉtr) -> Matrix (20×20)

The Jacobian C = ∂r/∂𝒳 of the local residuals (Eq 111), Appendix B's components computed column by column as the exact
directional derivative of `micropolar_residual` along each unknown: the chain rule B.3–B.16 write out (𝒟₁ = ∂s/∂Uᵉ,
𝒟₂ = ∂q/∂Uᵉ, 𝒟₃ = ∂q/∂Γᵉ, 𝔼 the derivative of the exponential).
"""
function micropolar_jacobian(m::MicropolarDruckerPrager{T2}, x, F, Q, Fᵉtr, Γᵉtr) where {T2}
    Uᵉ, Γᵉ, χ, Δγ = unpack(x)
    τ, ν = micropolar_stress(m, Q, Uᵉ, Γᵉ, F)
    v    = micropolar_invariants(m, τ, ν, χ)
    E    = Uᵉ - I
    B    = lame(m) * tr(E) * I + (m.Gc + m.κ) * E + (m.Gc - m.κ) * E'
    A    = -Δγ * v.Nτ
    λA, VA = eigen(Symmetric(A))                             # 𝔼's eigen-decomposition, once for the 20 columns
    function column(j)
        dU, dΓ, dχ, dΔγ = unpack(SVector{20,T2}(ntuple(i -> T2(i == j), Val(20))))
        dB  = lame(m) * tr(dU) * I + (m.Gc + m.κ) * dU + (m.Gc - m.κ) * dU'
        dτ  = Q * (dB * Uᵉ' + B * dU') * Q'
        dS  = m.α * tr(dΓ) * I + (m.γ + m.β) * dΓ + (m.γ - m.β) * dΓ'
        dν  = Q * dS * F'
        dp  = tr(dτ) / 3
        ds  = (dτ + dτ') / 2 - dp * I
        dq  = T2(1.5) * (sum(v.s .* ds) + sum(ν .* dν) * inv_ℓp²(m)) / v.q
        df  = dq + m.αdp * dp - m.H * dχ
        dNτ = T2(1.5) * (ds / v.q - v.s * dq / v.q^2)
        dNν = T2(1.5) * inv_ℓp²(m) * (dν / v.q - ν * dq / v.q^2)
        dA  = -dΔγ * v.Nτ - Δγ * dNτ
        drU = dU - Q' * sym_exp_derivative(λA, VA, dA) * Fᵉtr
        drΓ = dΓ + dΔγ * Q' * v.Nν * F + Δγ * Q' * dNν * F
        return pack(drU, drΓ, dχ - dΔγ, df)
    end
    return hcat(ntuple(column, Val(20))...)
end

"""
    micropolar_return(m, F, Q, Fᵉtr, Γᵉtr, χ̃; tol=1e-9, itmax=50) -> (; Fᵉ, Γᵉ, χ, Δγ, τ, ν, it)

Algorithm 1 at one point: the elastic predictor (`Uᵉ = QᵀFᵉtr`, `Γᵉ = Γᵉtr`, `χ = χ̃`) and, when `f > k·tol`, the plastic
corrector: Newton on the residuals (Eqs 106–109) with their Jacobian (`micropolar_jacobian`) until
`√(‖rᵁ‖² + ‖rᴳ‖² + rᵡ²) < tol` and `f < k·tol` (Eq 113). A trial beyond the cone's apex, where the cone return
cannot converge, returns to the apex (`micropolar_apex`, a stated choice). `it` is the number of Newton iterations (0: elastic; −1: not
converged in `itmax`, from `start` nor from the trial state, the trial state returned: `micropolar_residual!` then
refuses the iterate, as an inverted element, and `load!` splits the step; their code flags it alike).
"""
function micropolar_return(m::MicropolarDruckerPrager{T2}, F::M3{T2}, Q::M3{T2}, Fᵉtr::M3{T2}, Γᵉtr::M3{T2}, χ̃::T2;
                           tol::Real=1.0e-9, itmax::Int=50, start=nothing) where {T2}
    Uᵉ = Q' * Fᵉtr
    τ, ν = micropolar_stress(m, Q, Uᵉ, Γᵉtr, F)
    v = micropolar_invariants(m, τ, ν, χ̃)
    v.f ≤ m.k * tol && return (; Fᵉ=Fᵉtr, Γᵉ=Γᵉtr, χ=χ̃, Δγ=zero(T2), τ, ν, it=0, x=pack(Uᵉ, Γᵉtr, χ̃, zero(T2)))
    trial = pack(Uᵉ, Γᵉtr, χ̃, zero(T2))
    for x₀ ∈ (start === nothing || !(start[20] > 0) ? (trial,) : (SVector{20,T2}(start), trial))
        x = x₀                                               # a nearby converged state first, if given (a stated choice:
        r = micropolar_residual(m, x, F, Q, Fᵉtr, Γᵉtr, χ̃)   # the solution is unique), else Algorithm 1's trial start
        for it ∈ 1:itmax
            Jx = micropolar_jacobian(m, x, F, Q, Fᵉtr, Γᵉtr)
            all(isfinite, Jx) || break                       # a non-finite or singular Jacobian: this start fails
            dx = try
                Jx \ r
            catch err
                err isa SingularException || rethrow()
                break
            end
            x -= dx
            r  = micropolar_residual(m, x, F, Q, Fᵉtr, Γᵉtr, χ̃)
            all(isfinite, r) || break
            if sqrt(sum(abs2, r) - r[20]^2) < tol && abs(r[20]) < m.k * tol && x[20] > 0
                Uᵉ, Γᵉ, χ, Δγ = unpack(x)
                τ, ν = micropolar_stress(m, Q, Uᵉ, Γᵉ, F)
                return (; Fᵉ=Q * Uᵉ, Γᵉ, χ, Δγ, τ, ν, it, x)
            end
        end
    end
    if m.αdp > 0 && v.p > (m.k + m.H * χ̃) / m.αdp            # the trial beyond the cone's apex: no cone point to return
        r = micropolar_apex(m, F, Q, Fᵉtr, Γᵉtr, χ̃; tol, itmax)   # to, the return to the apex instead
        r === nothing || return r
    end
    return (; Fᵉ=Fᵉtr, Γᵉ=Γᵉtr, χ=χ̃, Δγ=zero(T2), τ, ν, it=-1, x=trial)   # not converged: the caller refuses the iterate
end

# the six independent components of a symmetric 3×3 tensor, and the basis they multiply
function sym_components(M::M3{T2}) where {T2}
    return SVector{6,T2}(M[1, 1], M[2, 2], M[3, 3], M[1, 2], M[1, 3], M[2, 3])
end
function sym_basis(::Type{T2}) where {T2}
    E(i, j) = M3{T2}(ntuple(n -> T2(((n - 1) % 3 + 1, (n - 1) ÷ 3 + 1) ∈ ((i, j), (j, i))), Val(9)))
    return (E(1, 1), E(2, 2), E(3, 3), E(1, 2), E(1, 3), E(2, 3))
end

"""
    micropolar_apex(m, F, Q, Fᵉtr, Γᵉtr, χ̃; tol, itmax) -> NamedTuple or nothing

The return to the Drucker–Prager cone's apex, for a trial state beyond it (`p > (k + Hχ)/α_DP`, no point of the cone
to return to; O'Hare et al.'s Algorithm 1 has no such case, so this is a stated choice, after the classical apex return
of de Souza Neto et al. 2008, §8.3.1). At the apex `q = 0`: the symmetric deviatoric stress and the couple stress vanish,
`sym τ = p_a I` with `p_a = (k + Hχ)/α_DP`; the skew stress (`κ`) does not enter `f` and stays elastic.
- Couple stress: with the bounded stiffness (`β = 0`, `α = −2γ/3`, as the constructor sets) `S = 2γ dev sym Γᵉ`, so
  `Γᵉ = Γᵉtr − dev sym Γᵉtr`, the removed part plastic.
- Stress: `Fᵉ = exp(A) Fᵉtr` with `A` symmetric (the flow's exponential map, Eq 103), the six components of `A` solved
  by Newton's method on `sym τ(A) − p_a I = 0` with the exact derivative (`sym_exp_derivative`).
- `Δγ = −tr A/β_DP` (the flow's volumetric part, `tr ∂g/∂τ = β_DP`), `χ = χ̃ + Δγ` (Eq 108).
Valid when the flow lies in the plastic potential's normal cone at its apex, `|dev A|² + ℓp²|Q ΔΓᵖ F⁻¹|² ≤ (3/2) Δγ²`
(the deviatoric flow at most that of a cone point), and `Δγ > 0`; otherwise, or for `β_DP = 0` (no dilatancy: the
apex cannot be reached), `nothing`.
"""
function micropolar_apex(m::MicropolarDruckerPrager{T2}, F::M3{T2}, Q::M3{T2}, Fᵉtr::M3{T2}, Γᵉtr::M3{T2}, χ̃::T2;
                         tol::Real=1.0e-9, itmax::Int=50) where {T2}
    m.βdp > 0 || return nothing
    I3  = one(M3{T2})
    Gs  = (Γᵉtr + Γᵉtr') / 2
    Γᵉ  = Γᵉtr - (Gs - tr(Gs) / 3 * I3)                    # dev sym removed: no couple stress
    Bs  = sym_basis(T2)
    K   = m.Kc
    τtr = first(micropolar_stress(m, Q, Q' * Fᵉtr, Γᵉ, F))
    a₀  = -(tr(τtr) / 3 - (m.k + m.H * χ̃) / m.αdp) / (3K) # the volumetric contraction a linear law would need
    a   = SVector{6,T2}(a₀, a₀, a₀, 0, 0, 0)
    for it ∈ 1:itmax
        A      = sum(a[i] * Bs[i] for i ∈ 1:6)
        λA, VA = eigen(Symmetric(A))
        Uᵉ     = Q' * (VA * Diagonal(exp.(λA)) * VA') * Fᵉtr
        E      = Uᵉ - I3
        B      = lame(m) * tr(E) * I3 + (m.Gc + m.κ) * E + (m.Gc - m.κ) * E'
        τ      = Q * B * Uᵉ' * Q'
        Δγ     = -tr(A) / m.βdp
        pa     = (m.k + m.H * (χ̃ + Δγ)) / m.αdp
        R      = sym_components((τ + τ') / 2 - pa * I3)
        if sqrt(sum(abs2, R)) < tol * m.k
            dA  = A - tr(A) / 3 * I3
            ΔΓᵖ = Γᵉtr - Γᵉ
            Nν  = Q * ΔΓᵖ * inv(F)
            (Δγ > 0 && sum(abs2, dA) + m.ℓp^2 * sum(abs2, Nν) ≤ T2(1.5) * Δγ^2 * (1 + T2(1.0e-9))) || return nothing
            ν = last(micropolar_stress(m, Q, Uᵉ, Γᵉ, F))
            χ = χ̃ + Δγ
            return (; Fᵉ=Q * Uᵉ, Γᵉ, χ, Δγ, τ, ν, it, x=pack(Uᵉ, Γᵉ, χ, Δγ))
        end
        J = hcat(ntuple(Val(6)) do i
            dU  = Q' * sym_exp_derivative(λA, VA, Bs[i]) * Fᵉtr
            dB  = lame(m) * tr(dU) * I3 + (m.Gc + m.κ) * dU + (m.Gc - m.κ) * dU'
            dτ  = Q * (dB * Uᵉ' + B * dU') * Q'
            dpa = -m.H * tr(Bs[i]) / m.βdp / m.αdp
            sym_components((dτ + dτ') / 2 - dpa * I3)
        end...)
        a -= J \ R
        all(isfinite, a) || return nothing
    end
    return nothing
end
