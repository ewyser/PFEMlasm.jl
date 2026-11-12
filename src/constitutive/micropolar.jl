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
- `λ  ::T2`: Lamé's first parameter [Pa]
- `μ  ::T2`: shear modulus [Pa]
- `κ  ::T2`: Cosserat coupling modulus [Pa] (> 0 for a regularisation; the paper's examples take μ/10)
- `α  ::T2`, `β ::T2`, `γ ::T2`: Cosserat twist coefficients [N]; bounded stiffness: `β = 0`, `γ = 4ℓ²μ`, `α = −2γ/3`
- `ℓp ::T2`: plastic characteristic length [m] (Eq 68)
- `k  ::T2`: yield strength `6c cos φ/(3 − sin φ)` [Pa] (Eq 74)
- `αdp::T2`, `βdp::T2`: `6 sin φ/(3 − sin φ)`, `6 sin ψ/(3 − sin ψ)` (Eqs 72–73)
- `H  ::T2`: hardening modulus [Pa] (`Λ = Hχ`; negative softens)

# Constructors
- `MicropolarDruckerPrager{T2}(; E, ν, κ, ℓ, c, φ, ψ, H=0, ℓp=ℓ)`: from Young's modulus, Poisson's ratio, the coupling
  modulus, the bending length `ℓ` (`ℓb`), the cohesion and the friction and dilatancy angles [rad].
"""
struct MicropolarDruckerPrager{T2}
    λ   ::T2
    μ   ::T2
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
    λ = E * ν / ((1 + ν) * (1 - 2ν))
    μ = E / (2(1 + ν))
    γ = 4ℓ^2 * μ                                            # bounded stiffness (Eq 62)
    return MicropolarDruckerPrager{T2}(λ, μ, κ, -2γ / 3, 0, γ, ℓp, 6c * cos(φ) / (3 - sin(φ)),
                                       6sin(φ) / (3 - sin(φ)), 6sin(ψ) / (3 - sin(ψ)), H)
end

"""
    MicropolarState{T2}

What a micropolar body (`Body.mp`) holds beside the classical fields: the microrotation at the nodes and, at each
quadrature point, the deformation and plastic history of O'Hare et al.'s model (all 3×3; the plane is 1–2, e₃ out of
it).

# Fields
- `θ  ::Vector{T2}`: the microrotation about e₃ at every displacement node [rad], counter-clockwise.
- `held ::Vector{Bool}`: per node, whether its θ is held (none by default: both of the paper's 2D examples leave θ free).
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
    B = m.λ * tr(E) * I + (m.μ + m.κ) * E + (m.μ - m.κ) * E'
    S = m.α * tr(Γᵉ) * I + (m.γ + m.β) * Γᵉ + (m.γ - m.β) * Γᵉ'
    return Q * B * Uᵉ' * Q', Q * S * F'
end

# the invariants and flow directions of a stress state (Eqs 68–71, 103–104): p (tension positive), s, q, f, ∂g/∂τ, ∂g/∂ν
function micropolar_invariants(m::MicropolarDruckerPrager{T2}, τ::M3{T2}, ν::M3{T2}, χ::T2) where {T2}
    p = tr(τ) / 3
    s = (τ + τ') / 2 - p * I
    q = sqrt(T2(1.5) * (sum(abs2, s) + sum(abs2, ν) / m.ℓp^2))
    f = q + m.αdp * p - (m.k + m.H * χ)
    Nτ = q > 0 ? T2(1.5) / q * s + m.βdp / 3 * I : m.βdp / 3 * one(M3{T2})
    Nν = q > 0 ? T2(1.5) / (m.ℓp^2 * q) * ν : zero(M3{T2})
    return (; p, s, q, f, Nτ, Nν)
end

# exp of a symmetric 3×3 and its directional derivative (the Daleckii–Krein formula on its eigen-decomposition; B.1)
function sym_exp(A::M3{T2}) where {T2}
    λ, V = eigen(Symmetric(A))
    return V * Diagonal(exp.(λ)) * V'
end
function sym_exp_derivative(A::M3{T2}, dA::M3{T2}) where {T2}
    λ, V = eigen(Symmetric(A))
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
    return vcat(vec(Uᵉ), vec(Γᵉ), χ, Δγ)
end
function unpack(x::AbstractVector{T2}) where {T2}
    return M3{T2}(x[1:9]), M3{T2}(x[10:18]), x[19], x[20]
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
    return vcat(vec(rU), vec(rΓ), χ - χ̃ - Δγ, v.f)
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
    B    = m.λ * tr(E) * I + (m.μ + m.κ) * E + (m.μ - m.κ) * E'
    A    = -Δγ * v.Nτ
    C    = zeros(T2, 20, 20)
    for j ∈ 1:20
        dx = zeros(T2, 20); dx[j] = 1
        dU, dΓ, dχ, dΔγ = unpack(dx)
        dB  = m.λ * tr(dU) * I + (m.μ + m.κ) * dU + (m.μ - m.κ) * dU'
        dτ  = Q * (dB * Uᵉ' + B * dU') * Q'
        dS  = m.α * tr(dΓ) * I + (m.γ + m.β) * dΓ + (m.γ - m.β) * dΓ'
        dν  = Q * dS * F'
        dp  = tr(dτ) / 3
        ds  = (dτ + dτ') / 2 - dp * I
        dq  = T2(1.5) * (sum(v.s .* ds) + sum(ν .* dν) / m.ℓp^2) / v.q
        df  = dq + m.αdp * dp - m.H * dχ
        dNτ = T2(1.5) * (ds / v.q - v.s * dq / v.q^2)
        dNν = T2(1.5) / m.ℓp^2 * (dν / v.q - ν * dq / v.q^2)
        dA  = -dΔγ * v.Nτ - Δγ * dNτ
        drU = dU - Q' * sym_exp_derivative(A, dA) * Fᵉtr
        drΓ = dΓ + dΔγ * Q' * v.Nν * F + Δγ * Q' * dNν * F
        C[:, j] = vcat(vec(drU), vec(drΓ), dχ - dΔγ, df)
    end
    return C
end

"""
    micropolar_return(m, F, Q, Fᵉtr, Γᵉtr, χ̃; tol=1e-9, itmax=50) -> (; Fᵉ, Γᵉ, χ, Δγ, τ, ν, it)

Algorithm 1 at one point: the elastic predictor (`Uᵉ = QᵀFᵉtr`, `Γᵉ = Γᵉtr`, `χ = χ̃`) and, when `f > k·tol`, the plastic
corrector: Newton on the residuals (Eqs 106–109) with their Jacobian (`micropolar_jacobian`) until
`√(‖rᵁ‖² + ‖rᴳ‖² + rᵡ²) < tol` and `f < k·tol` (Eq 113). `it` is the number of Newton iterations (0: elastic).

# Throws
- `ErrorException` when the corrector does not converge in `itmax` iterations.
"""
function micropolar_return(m::MicropolarDruckerPrager{T2}, F::M3{T2}, Q::M3{T2}, Fᵉtr::M3{T2}, Γᵉtr::M3{T2}, χ̃::T2;
                           tol::Real=1.0e-9, itmax::Int=50) where {T2}
    Uᵉ = Q' * Fᵉtr
    τ, ν = micropolar_stress(m, Q, Uᵉ, Γᵉtr, F)
    v = micropolar_invariants(m, τ, ν, χ̃)
    v.f ≤ m.k * tol && return (; Fᵉ=Fᵉtr, Γᵉ=Γᵉtr, χ=χ̃, Δγ=zero(T2), τ, ν, it=0)
    x = pack(Uᵉ, Γᵉtr, χ̃, zero(T2))
    for it ∈ 1:itmax
        x -= micropolar_jacobian(m, x, F, Q, Fᵉtr, Γᵉtr) \ micropolar_residual(m, x, F, Q, Fᵉtr, Γᵉtr, χ̃)
        r  = micropolar_residual(m, x, F, Q, Fᵉtr, Γᵉtr, χ̃)
        if sqrt(sum(abs2, @view r[1:19])) < tol && abs(r[20]) < m.k * tol
            Uᵉ, Γᵉ, χ, Δγ = unpack(x)
            τ, ν = micropolar_stress(m, Q, Uᵉ, Γᵉ, F)
            return (; Fᵉ=Q * Uᵉ, Γᵉ, χ, Δγ, τ, ν, it)
        end
    end
    error("micropolar_return: no convergence in $itmax Newton iterations")
end
