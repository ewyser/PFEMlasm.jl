# PFEM: new in PFEMlasm. The micropolar body's load step: the displacement and the microrotation θ (about e₃, one per
# node) relaxed together (dyrel2!), the residuals of O'Hare et al.'s (2026) balance laws (Eqs 13–14, 75–76) evaluated
# with their point routine (src/constitutive/micropolar.jl). Plane strain, quasi-static, displacement formulation.

export micropolar_relax!

# the symmetric part of a 3×3 Kirchhoff stress as PFEMlasm stores it (p positive in compression), for plots and frames
function symmetric_stress(τ::SMatrix{3,3,T2,9}) where {T2}
    S   = (τ + τ') / 2
    tr3 = (S[1, 1] + S[2, 2] + S[3, 3]) / 3
    return KirchhoffStress(-tr3, SVector{6,T2}(S[1, 1] - tr3, S[2, 2] - tr3, S[3, 3] - tr3, S[2, 3], S[1, 3], S[1, 2]))
end

# a plane 2×2 deformation gradient embedded in 3×3 (the out-of-plane stretch is 1)
function embed3(A::SMatrix{2,2,T2}) where {T2}
    return SMatrix{3,3,T2,9}(A[1, 1], A[2, 1], 0, A[1, 2], A[2, 2], 0, 0, 0, 1)
end

"""
    micropolar_residual!(ru, rθ, B, geo, Δu, Δθ, g, buf; plastic, inverted, force) -> (ru, rθ)

The load step's out-of-balance forces `ru` and couples `rθ` at the increments `Δu`, `Δθ` (external minus internal; zero
on held components), and in `buf` the state of each point. At each quadrature point: `ΔF = I + ∇ₙΔu`, `F = ΔF Fₙ`
(Eqs 85–86), θ interpolated and `Q = Q(θ)` (Eqs 82, 84; the classical counterpart, `ℓ = 0`: `Fᵉ`'s polar rotation), the wryness `Γ₃J = Γₙ₃J + (∇ₙΔθ)ₖ Fₙ,kJ` (Eq 91 about e₃),
the trial `Fᵉ = ΔF Fᵉₙ`, `Γᵉ = Γ − Γᵖₙ` (Eqs 89, 93) and, if `plastic`, the return (`micropolar_return`; else its
elastic predictor; a return that does not converge refuses the iterate, as an inverted point). Then, on the current configuration (`σ = τ/J`, `µ = ν/J`, `∇ₓN = ∇ₙN ΔF⁻¹`,
`dΩ = det ΔF dΩₙ`; Eqs 75–76): forces `∫ σᵢⱼ ∂N/∂xⱼ`, couples `∫ µ₃ⱼ ∂N/∂xⱼ + N (σ₁₂ − σ₂₁)`. An inverted point
(`det ΔF ≤ 0`) sets `inverted[]` and fills the residuals with NaN.
"""
function micropolar_residual!(ru::Vector{SVector{2,T2}}, rθ::Vector{T2}, B::Body{T2}, geo::Geometry{T2,NN,NQ}, Δu, Δθ,
                              g::SVector{2,T2}, buf; plastic::Bool=false, inverted::Base.RefValue{Bool}=Ref(false),
                              force=nothing) where {T2,NN,NQ}
    mp, e2n = B.mp, B.mesh.e2n
    ne  = size(e2n, 2)
    fu  = Matrix{SVector{2,T2}}(undef, NN, ne)
    fθ  = Matrix{T2}(undef, NN, ne)
    bad = zeros(Bool, ne)
    Threads.@threads for e ∈ 1:ne
        nodes = ntuple(a -> e2n[a, e], Val(NN))
        fa, ma = zeros(MVector{NN,SVector{2,T2}}), zeros(MVector{NN,T2})
        for q ∈ 1:NQ
            ∇N  = geo.∇N[q, e]                                # NN × 2, at the step's start
            Nq  = geo.N[q]
            ΔF2 = SMatrix{2,2,T2}(I) + sum(Δu[nodes[a]] * ∇N[a, :]' for a ∈ 1:NN)
            Jd  = det(ΔF2)
            if !(Jd > 0)
                bad[e] = true
                break
            end
            ΔF  = embed3(ΔF2)
            Fn  = mp.F[q, e]
            F   = ΔF * Fn
            Fet = ΔF * mp.Fe[q, e]
            m   = B.cmp[q, e]
            Q   = if iszero(m.ℓp)                             # the classical counterpart: Fᵉ's polar rotation
                polar_rotation(Fet)
            else
                microrotation(sum(Nq[a] * (mp.θ[nodes[a]] + Δθ[nodes[a]]) for a ∈ 1:NN))
            end
            gθ  = sum(Δθ[nodes[a]] * ∇N[a, :] for a ∈ 1:NN)    # ∇ₙΔθ
            dX  = SVector(gθ[1] * Fn[1, 1] + gθ[2] * Fn[2, 1], gθ[1] * Fn[1, 2] + gθ[2] * Fn[2, 2])   # ∂Δθ/∂X_J
            Γn  = mp.Γ[q, e]
            Γ   = SMatrix{3,3,T2,9}(Γn[1, 1], Γn[2, 1], Γn[3, 1] + dX[1], Γn[1, 2], Γn[2, 2], Γn[3, 2] + dX[2],
                                    Γn[1, 3], Γn[2, 3], Γn[3, 3])
            Γet = Γ - mp.Γp[q, e]
            χn  = B.ϵp[q, e]
            r   = if plastic                                  # from the point's last state, a warm start
                micropolar_return(m, F, Q, Fet, Γet, χn; start=buf.x[q, e])
            else
                τe, νe = micropolar_stress(m, Q, Q' * Fet, Γet, F)
                (; Fᵉ=Fet, Γᵉ=Γet, χ=χn, Δγ=zero(T2), τ=τe, ν=νe, it=0, x=zero(SVector{20,T2}))
            end
            if r.it < 0                                       # a return that did not converge: refused as an inversion
                bad[e] = true
                break
            end
            buf.F[q, e], buf.Fe[q, e], buf.Γ[q, e], buf.Γp[q, e] = F, r.Fᵉ, Γ, Γ - r.Γᵉ
            buf.τ[q, e], buf.ν[q, e], buf.χ[q, e], buf.J[q, e] = r.τ, r.ν, r.χ, det(F)
            plastic && (buf.x[q, e] = r.x)
            Jn  = B.J[q, e]                                   # the step's start: dΩ = det ΔF dΩₙ, σ = τ/J, J = det ΔF Jₙ
            ∇x  = ∇N * inv(ΔF2)                               # NN × 2, current gradients
            w   = geo.dΩ[q, e] / Jn                           # σ dΩ = τ dΩₙ / Jₙ
            τ2  = SMatrix{2,2,T2}(r.τ[1, 1], r.τ[2, 1], r.τ[1, 2], r.τ[2, 2])
            sk  = r.τ[1, 2] - r.τ[2, 1]
            ν3  = SVector(r.ν[3, 1], r.ν[3, 2])
            for a ∈ 1:NN
                ga     = SVector(∇x[a, 1], ∇x[a, 2])
                fa[a] += (τ2 * ga) * w
                ma[a] += (dot(ν3, ga) + Nq[a] * sk) * w
            end
        end
        for a ∈ 1:NN
            fu[a, e], fθ[a, e] = fa[a], ma[a]
        end
    end
    inverted[] = any(bad)
    if inverted[]
        fill!(ru, SVector{2,T2}(NaN, NaN)); fill!(rθ, T2(NaN))
        return ru, rθ
    end
    fill!(ru, zero(SVector{2,T2})); fill!(rθ, zero(T2))
    for e ∈ 1:ne, q ∈ 1:NQ                                   # gravity on the step's start configuration (ρ₀ dΩ₀)
        ρ = B.ρ₀[q, e] / B.J[q, e]
        for a ∈ 1:NN
            ru[e2n[a, e]] += geo.N[q][a] * ρ * g * geo.dΩ[q, e]
        end
    end
    force === nothing || (ru .+= force)
    for e ∈ 1:ne, a ∈ 1:NN
        n      = e2n[a, e]
        ru[n] -= fu[a, e]
        rθ[n] -= fθ[a, e]
    end
    for n ∈ eachindex(ru)
        ru[n] = ru[n] .* .!B.fixed[n]
        mp.held[n] && (rθ[n] = zero(T2))
    end
    return ru, rθ
end

"""
    micropolar_estimate(B, geo) -> (dgu, rsu, dgθ, rsθ)

The Jacobi diagonals and Gershgorin row sums of the small-strain elastic Cosserat element stiffness, a stated choice
(`stiffness_estimate`'s for a micropolar body): the displacement block with the classical plane-strain moduli, the shear
modulus raised to `Gc + κ` (the Biot stress's coupling), the microrotation block
`∫ γ ∇Nₐ·∇N_b + 4κ NₐN_b` (the couple stress `µ₃ⱼ ≈ γ θ,ⱼ`; the skew stress `σ₁₂ − σ₂₁ ≈ 4κ θ` per radian).
"""
function micropolar_estimate(B::Body{T2}, geo::Geometry{T2,NN,NQ}) where {T2,NN,NQ}
    e2n, nn = B.mesh.e2n, length(B.mesh.x)
    dgu, rsu = zeros(SVector{2,T2}, nn), zeros(SVector{2,T2}, nn)
    dgθ, rsθ = zeros(T2, nn), zeros(T2, nn)
    for e ∈ axes(e2n, 2)
        Ke = zero(SMatrix{2NN,2NN,T2,4NN * NN})
        Kθ = zero(SMatrix{NN,NN,T2,NN * NN})
        for q ∈ 1:NQ
            m  = B.cmp[q, e]
            G  = m.Gc + m.κ
            M  = lame(m) + 2m.Gc
            C  = SMatrix{3,3,T2}(M, lame(m), 0, lame(m), M, 0, 0, 0, G)
            ∂x, ∂z = geo.∇N[q, e][:, 1], geo.∇N[q, e][:, 2]
            Bq = vcat(hcat(∂x', zero(∂z')), hcat(zero(∂x'), ∂z'), hcat(∂z', ∂x'))
            Ke += Bq' * C * Bq * geo.dΩ[q, e]
            Nq = geo.N[q]
            Kθ += (m.γ * (∂x * ∂x' + ∂z * ∂z') + 4m.κ * Nq * Nq') * geo.dΩ[q, e]
        end
        for a ∈ 1:NN
            n = e2n[a, e]
            dgu[n] += SVector(Ke[a, a], Ke[NN + a, NN + a])
            rsu[n] += SVector(sum(abs, Ke[a, :]), sum(abs, Ke[NN + a, :]))
            dgθ[n] += Kθ[a, a]
            rsθ[n] += sum(abs, Kθ[a, :])
        end
    end
    for n ∈ 1:nn
        fx     = B.fixed[n]
        dgu[n] = SVector(fx[1] ? one(T2) : dgu[n][1], fx[2] ? one(T2) : dgu[n][2])
        rsu[n] = rsu[n] .* .!fx
        if B.mp.held[n]
            dgθ[n], rsθ[n] = one(T2), zero(T2)
        end
    end
    return dgu, rsu, dgθ, rsθ
end

"""
    micropolar_relax!(B, g; plastic=false, guess=nothing, Δt=nothing, tol=1e-9, itmax=1_000_000, diverge=Inf,
                      diverged=Ref(false), force=nothing, nλ=500, λmax_safety=1.2) -> (iterations, accepted, 1)

One load step of a micropolar body (`relax!` hands it here): the displacement increment and the microrotation increment
relaxed together (`dyrel2!`, each its own pseudo-time step and damping) until both relative residuals are below `tol`,
the forces' against the external force (or, loaded by held displacements only, the force those need, as `solve!`), the
couples' against that scale times the mean element size, a stated choice. The displacement's `λmax` is re-measured every
`nλ` iterations (`power_λmax`, capped by the Gershgorin bound as `solve!`); the microrotation's is its Gershgorin bound.
Accepted (`B` updated: the points' state, θ, the nodes moved, `B.u`) unless an iterate inverted an element, the residual
diverged or the iteration hit `itmax`.
"""
function micropolar_relax!(B::Body{T2}, g::SVector{2,T2}; plastic::Bool=false, guess=nothing, Δt=nothing, tol::Real=1.0e-9,
                           itmax::Int=1_000_000, diverge::Real=Inf, diverged::Base.RefValue{Bool}=Ref(false), force=nothing,
                           nλ::Int=500, λmax_safety::Real=1.2, kwargs...) where {T2}
    geo  = Geometry(B.mesh)
    nn   = length(B.mesh.x)
    mp   = B.mp
    Δu   = guess === nothing ? zeros(SVector{2,T2}, nn) : copy(guess)
    Δθ   = zeros(T2, nn)
    sz   = size(B.J)
    buf  = (; F=similar(mp.F), Fe=similar(mp.Fe), Γ=similar(mp.Γ), Γp=similar(mp.Γp), τ=similar(mp.τ), ν=similar(mp.ν),
            χ=similar(B.ϵp), J=similar(B.J), x=fill(zero(SVector{20,T2}), sz))
    inv  = Ref(false)
    res! = (ru, rθ, x, θ) -> micropolar_residual!(ru, rθ, B, geo, x, θ, g, buf; plastic, inverted=inv, force)
    ru, rθ = similar(Δu), similar(Δθ)
    nu   = external_norm(B, geo, g; force)
    if iszero(nu)                                            # loaded by held displacements only: the force they need
        res!(ru, rθ, [Δu[n] .* B.fixed[n] for n ∈ 1:nn], Δθ)
        nu = sqrt(sum(y -> sum(abs2, y), ru))
    end
    iszero(nu) && (nu = one(T2))
    h    = sqrt(sum(geo.dΩ) / size(geo.dΩ, 2))
    nθ   = nu * h
    dgu, rsu, dgθ, rsθ = micropolar_estimate(B, geo)
    λgu  = maximum(n -> maximum(rsu[n] ./ dgu[n]), 1:nn)
    λθ   = maximum(n -> rsθ[n] / dgθ[n], 1:nn)
    iszero(λθ) && (λθ = one(T2))                             # every θ held (the classical counterpart): any finite step
    rmax = T2(Inf)
    if isfinite(diverge)
        res!(ru, rθ, Δu, Δθ)
        rmax = T2(diverge) * sqrt(sum(y -> sum(abs2, y), ru) / nu^2 + sum(abs2, rθ) / nθ^2)
    end
    stop = function (x)
        diverged[] = sqrt(sum(y -> sum(abs2, y), ru) / nu^2 + sum(abs2, rθ) / nθ^2) > rmax
        return inv[] || diverged[]
    end
    v    = power_start(SVector{2,T2}, nn)
    resu! = (r, x) -> res!(r, rθ, x, Δθ)                     # the displacement block at the current θ
    function λnow(x)
        λp = power_λmax(x, resu!, dgu, h; start=v)
        return λp > λgu ? T2(λmax_safety) * λp : min(λgu, T2(λmax_safety) * λp)
    end
    it = dyrel2!(Δu, Δθ, res!, ru, rθ, dgu, dgθ, λnow(Δu), λθ, nu, nθ; tol=T2(tol), itmax, λu_update=λnow, nλ, stop)
    (inv[] || diverged[] || it ≥ itmax) && return it, false, 1
    res!(ru, rθ, Δu, Δθ)                                     # the state of the converged increments
    copyto!(mp.F, buf.F); copyto!(mp.Fe, buf.Fe); copyto!(mp.Γ, buf.Γ); copyto!(mp.Γp, buf.Γp)
    copyto!(mp.τ, buf.τ); copyto!(mp.ν, buf.ν); copyto!(B.ϵp, buf.χ); copyto!(B.J, buf.J)
    B.τ .= symmetric_stress.(mp.τ)
    mp.θ   .+= Δθ
    quasistatic_velocity!(B, Δu, Δt)
    B.mesh.x .+= Δu
    straighten!(B.mesh)
    B.u      .+= Δu
    return it, true, 1
end
