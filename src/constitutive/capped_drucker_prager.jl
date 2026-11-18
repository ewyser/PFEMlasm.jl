# PFEM: new in PFEMlasm (not in ElastoPlasm). The return map of Popov, Berlie & Kaus (2025, Geosci. Model Dev.
# 18:7035–7058, reference/library/articles/plasticity/return_mapping/popov-etal-2025-dilatant-visco-elasto-viscoplasticity.pdf): a Drucker–Prager cone with a circular tensile cap, joined smoothly
# (§2.4), returned by the local Newton iteration of §3.6 with its line search, in the rate-independent limit
# (ηᵛᵖ = 0) and without creep (A_D = A_N = 0). Equation numbers are the paper's. Stress invariants as theirs:
# τII = √J₂ (Eq 2), p = −tr σ/3, positive in compression (Eq 3).

export cap_geometry, cap_yield, cap_flow, capped_return, capped_drucker_prager

"""
    cap_geometry(ϕ, ψ, c, pT) -> NamedTuple

The constants of the composite surface and potential for friction angle `ϕ`, dilation angle `ψ` [rad], Mohr–Coulomb
cohesion `c` and tensile strength `pT` [Pa] (≤ 0):
- `k = sin ϕ`, `kq = sin ψ`, the cone's cohesion `cd = c cos ϕ` (Eq 13): `τII = k p + cd`, which in plane strain is
  Mohr–Coulomb's own limit for zero dilation;
- `a = √(1+k²)`, `b = √(1+kq²)` (Eq 14), which scale the cap's yield function and potential so that they continue the
  cone's beyond the surface;
- the cap's centre `py = (pT + cd/a)/(1 − k/a)` and radius `Ry = py − pT` (Eq 15, the circle through `pT` tangent to
  the cone; the PDF's text extraction loses the bracket around `pT + cd/a`);
- the delimiter point `pd = py − Ry k/a`, `τd = k pd + cd` (Eq 16), where they touch;
- the potential cap's centre `pq = pd + kq τd` (Eq 17), so that the potentials' boundary also passes through it.
"""
function cap_geometry(ϕ::T2, ψ::T2, c::T2, pT::T2) where {T2}
    k  = sin(ϕ)
    kq = sin(ψ)
    cd = c * cos(ϕ)
    a  = sqrt(one(T2) + k^2)
    b  = sqrt(one(T2) + kq^2)
    py = (pT + cd / a) / (one(T2) - k / a)
    Ry = py - pT
    pd = py - Ry * k / a
    τd = k * pd + cd
    pq = pd + kq * τd
    return (; k, kq, cd, a, b, py, Ry, pd, τd, pq)
end

"""
    cap_yield(g, τII, p) -> (F, ∂F/∂τII, ∂F/∂p)

The yield function (Eq 18) and its derivatives (Eq A18) for `cap_geometry` `g`: the cone, `τII − k p − cd`, beyond the
line from the cap's centre through the delimiter point (`τII (py − pd) ≥ τd (py − p)`), else the scaled cap
`a (R̂y − Ry)`, `R̂y = √(τII² + (p − py)²)` (Eq 20), as Eq 18 prints it (with its bracket: a text extraction of the
PDF loses it, which an earlier note here took for a misprint): zero on the circle, equal to the cone's value along that
line, its derivatives Eq A18's.
"""
function cap_yield(g, τII::T2, p::T2) where {T2}
    if τII * (g.py - g.pd) ≥ g.τd * (g.py - p)
        return τII - g.k * p - g.cd, one(T2), -g.k
    end
    R = sqrt(τII^2 + (p - g.py)^2)
    return g.a * (R - g.Ry), g.a * τII / R, g.a * (p - g.py) / R
end

"""
    cap_flow(g, τII, p) -> (Aτ, Ap, ∂Aτ/∂τII, ∂Aτ/∂p, ∂Ap/∂τII, ∂Ap/∂p)

The deviatoric and volumetric plastic constants of the flow potential (Eqs 19, 22; `Aτ`, Eq A8; `Ap`, Eq A15) and
their derivatives (Eqs A9, A16) for `cap_geometry` `g`: on the cone's side of the line from `pq` through the delimiter
point (`τII (pq − pd) ≥ τd (pq − p)`), `(½, kq)`, else, with `R̂q = √(τII² + (p − pq)²)`,
`(b τII/(2R̂q), −b (p − pq)/R̂q)`. A plastic increment `Δλ` changes the deviator's norm by `−2G Δλ Aτ` and the
pressure by `K Δλ Ap` (Eqs A7, A14): `Ap > 0` dilates, which raises the pressure when the strain is held.
"""
function cap_flow(g, τII::T2, p::T2) where {T2}
    if τII * (g.pq - g.pd) ≥ g.τd * (g.pq - p)
        z = zero(T2)
        return T2(0.5), g.kq, z, z, z, z
    end
    R  = sqrt(τII^2 + (p - g.pq)^2)
    R3 = R^3
    Aτ = g.b * τII / (2R)
    Ap = -g.b * (p - g.pq) / R
    return Aτ, Ap, g.b * (R^2 - τII^2) / (2R3), -g.b * τII * (p - g.pq) / (2R3),
           g.b * τII * (p - g.pq) / R3, -g.b * (R^2 - (p - g.pq)^2) / R3
end

"""
    capped_return(τtr, ptr, G, K, g; tol=1e-12, itmax=50, γ=0.9, αmin=0.1) -> (; τII, p, Δλ, it)

The return of a trial stress (deviator norm `τtr = √J₂`, pressure `ptr`) onto the surface of `cap_geometry` `g`, for
shear and bulk moduli `G`, `K`: Newton's method on `x = (τII, p, Δλ)` (Eqs 42, 44, 47, in the rate-independent limit
and without creep), from the trial state (Eq 46), the residual's rows

    τtr − τII − 2G Δλ Aτ        (Eq A7 times 2GΔt)
    p − ptr − K Δλ Ap           (Eq A14 times KΔt)
    F(τII, p)                   (Eq A17 with ηᵛᵖ = 0)

all in pascals, so that their norm weighs them alike (the paper's rows mix rates and stresses; scaling a row does not
change Newton's step, only the line search and the stopping test, a stated choice). Each step is shortened by
back-tracking (halving, a stated choice) until `‖r‖` falls to `γ` times its value (Eq 45, `γ = 0.9`), but not below
`αmin = 0.1` (their values). Stops when `‖r‖ ≤ tol·s`, `s` the larger of `τtr`, `|ptr|`, `cd` and `|pT|`. `τII` is
kept ≥ 0 (a safeguard, not in the paper: the cap's tip is reached at `τII = 0`). An elastic trial
(`F(τtr, ptr) ≤ 0`) is returned as it is, with `it = 0`; `it = itmax + 1` reports no convergence.
"""
function capped_return(τtr::T2, ptr::T2, G::T2, K::T2, g; tol::Real=1.0e-12, itmax::Int=50, γ::Real=0.9,
                       αmin::Real=0.1) where {T2}
    F, = cap_yield(g, τtr, ptr)
    F ≤ 0 && return (; τII=τtr, p=ptr, Δλ=zero(T2), it=0)
    function residual(x)
        τ, p, Δλ = x
        Aτ, Ap = cap_flow(g, τ, p)
        return SVector{3,T2}(τtr - τ - 2G * Δλ * Aτ, p - ptr - K * Δλ * Ap, first(cap_yield(g, τ, p)))
    end
    function jacobian(x)                                     # Eq 47, its rows scaled as the residual's
        τ, p, Δλ = x
        Aτ, Ap, dAτ_dτ, dAτ_dp, dAp_dτ, dAp_dp = cap_flow(g, τ, p)
        _, dF_dτ, dF_dp = cap_yield(g, τ, p)
        return SMatrix{3,3,T2}(-1 - 2G * Δλ * dAτ_dτ, -K * Δλ * dAp_dτ, dF_dτ,
                               -2G * Δλ * dAτ_dp, 1 - K * Δλ * dAp_dp, dF_dp,
                               -2G * Aτ, -K * Ap, zero(T2))
    end
    s = max(τtr, abs(ptr), g.cd, abs(g.py - g.Ry))
    x = SVector{3,T2}(τtr, ptr, zero(T2))
    r = residual(x)
    for it ∈ 1:itmax
        δ = jacobian(x) \ r
        α = one(T2)
        xn, rn = x, r
        while true
            xn = x - α * δ
            xn = SVector{3,T2}(max(xn[1], zero(T2)), xn[2], xn[3])
            rn = residual(xn)
            (norm(rn) ≤ γ * norm(r) || α ≤ αmin) && break
            α = max(α / 2, T2(αmin))
        end
        x, r = xn, rn
        norm(r) ≤ tol * s && return (; τII=x[1], p=x[2], Δλ=x[3], it)
    end
    return (; τII=x[1], p=x[2], Δλ=x[3], it=itmax + 1)
end

"""
    _capped_return_map(σ::AbstractStress, ϵpII::MVector{2,T2}, cmp::CappedDruckerPrager) -> (Δλ, p, dev)

`capped_return` on a stored stress: the cohesion softened from the step's plastic strain `ϵpII[2]` (Eq 24, cohesion
only: there is no friction softening), the deviator scaled along its own direction (Eqs 48–49), and `ϵpII[1]`
increased by `Δκ = Δλ Aτ` at the returned state (Eq 50), the accumulated deviatoric plastic strain (as √J₂ of the
strain). The volumetric one (`χ`, Eqs 25, 51) is not kept: the state stores one plastic strain.
"""
@inline function _capped_return_map(σ::AbstractStress{T2}, ϵpII::MVector{2,T2}, cmp::CappedDruckerPrager{T2}) where {T2}
    c   = max(cmp.cᵣ, cmp.c₀ + cmp.Hp * ϵpII[2])
    g   = cap_geometry(cmp.ϕ₀, cmp.ψ₀, c, cmp.pT)
    τtr = get_τII(σ)
    ret = capped_return(τtr, σ.p, cmp.Gc, cmp.Kc, g)
    ret.it == 0 && return zero(T2), σ.p, σ.dev
    dev = τtr > 0 ? σ.dev * (ret.τII / τtr) : σ.dev
    ϵpII[1] += ret.Δλ * first(cap_flow(g, ret.τII, ret.p))
    return ret.Δλ, ret.p, dev
end

"""
    capped_drucker_prager(τᵢ::KirchhoffStress, ϵᵢ::LogarithmicStrain, ϵpII, cmp) -> (ϵᵢ, τᵢ, Δλ, ϵpII)
    capped_drucker_prager(σᵢ::CauchyStress, ϵᵢ::InfinitesimalStrain, ϵpII, cmp) -> (ϵᵢ, σᵢ, Δλ, ϵpII)

The return map of `CappedDruckerPrager`, as `drucker_prager`'s: on the Kirchhoff stress with the elastic logarithmic
strain rebuilt from it (`_elastic_strain`) for Hencky (the paper is small-strain: the same return on Kirchhoff stress
and logarithmic strain is the usual finite-strain form for an isotropic model, a stated choice), on the Cauchy stress
for the hypoelastic law.
"""
@inline function capped_drucker_prager(τᵢ::KirchhoffStress{T2}, ϵᵢ::LogarithmicStrain{T2}, ϵpII::MVector{2,T2},
                                       cmp::CappedDruckerPrager) where {T2}
    Δλ, p, dev = _capped_return_map(τᵢ, ϵpII, cmp)
    if Δλ > 0
        τᵢ = KirchhoffStress(p, dev)
        ϵᵢ = _elastic_strain(τᵢ, cmp)
    end
    return ϵᵢ, τᵢ, Δλ, ϵpII
end
@inline function capped_drucker_prager(σᵢ::CauchyStress{T2}, ϵᵢ::InfinitesimalStrain{T2}, ϵpII::MVector{2,T2},
                                       cmp::CappedDruckerPrager) where {T2}
    Δλ, p, dev = _capped_return_map(σᵢ, ϵpII, cmp)
    if Δλ > 0
        σᵢ = CauchyStress(p, dev)
    end
    return ϵᵢ, σᵢ, Δλ, ϵpII
end
