# PFEM: new in PFEMlasm. Hydro-mechanics: transient Darcy flow on a rigid skeleton (`darcy_step!`) and the
# coupled consolidation (`iterate_step!` with a `PorePressure`), saturated or not (`retention`). The pore pressure
# lives on the vertices (PFEM's particles) and is linear in each element (P1, Taylor–Hood with the quadratic
# displacement). Each step is solved by DR, the pore pressure with its own pseudo-time step and damping (Duretz et al.
# 2026, GMD 19:5343, §7.2).


"""
    HydraulicPoints{T2}

The pore water of a porous body: what its mass balance needs at the quadrature points, and its boundary conditions at
the vertices (`darcy_residual!`, `hydro_residual!`). Built by `hydraulic_points` from the material and the hydraulic
conditions, on a mesh.

# Fields
- `n ::Matrix{T2}`: the porosity at each quadrature point (`NQ × elements`).
- `k ::Matrix{T2}`: the hydraulic conductivity at each quadrature point [m/s]. The mobility (permeability over
  viscosity) is `k/(ρw g₀)`, with the standard gravity `g₀ = 9.81` m/s² whatever the body force (a stated choice: the
  usual definition of a conductivity).
- `Kw ::T2`: the water's bulk modulus (`Inf`: incompressible) [Pa].
- `ρw ::T2`: the water's density [kg/m³].
- `held ::Vector{Bool}`: per vertex, whether its pore pressure is held at `value` (a drained boundary). The other
  boundaries are impermeable.
- `value ::Vector{T2}`: per vertex, the pore pressure a held vertex is held at: 0 by default (free drainage, a seepage
  face), or a given or hydrostatic pressure [Pa].
- `retention ::R`: the soil–water retention (`retention.jl`), `Saturated()` by default. Another model makes the body
  unsaturated where the pore pressure is negative: its storage is then `n ΔSw`, its conductivity `k kr(Sw)` and its
  stress Bishop's `σ' − Sw pw I`.
"""
struct HydraulicPoints{T2,R<:Retention}
    n         ::Matrix{T2}
    k         ::Matrix{T2}
    Kw        ::T2
    ρw        ::T2
    held      ::Vector{Bool}
    value     ::Vector{T2}
    retention ::R
end
function HydraulicPoints{T2}(n, k, Kw, ρw, held, retention::Retention=Saturated(); value=zeros(T2, length(held))) where {T2}
    return HydraulicPoints{T2,typeof(retention)}(n, k, T2(Kw), T2(ρw), held, value, retention)
end
const G0 = 9.81                                              # the standard gravity of a hydraulic conductivity [m/s²]

"""
    darcy_residual!(r, mesh, geo, d, pw, pwn, Δt, g) -> r

The out-of-balance of the water's mass at each vertex of a rigid skeleton, for the pore pressure `pw` [Pa] at the end
of a step `Δt` from `pwn` (backward Euler):
`rᵢ = −∫ N̂ᵢ (n/Kw)(pw − pwn) dΩ − Δt ∫ ∇N̂ᵢ · λ (∇pw − ρw g) dΩ`, with the mobility `λ = k/(ρw g₀)`.
It is the weak form of `(n/Kw) ∂pw/∂t = ∇·[λ (∇pw − ρw g)]`, impermeable where no pressure is held. The sign makes
relaxing `pw` along `r` converge. A held vertex gets `r = 0`.

Unsaturated (`d.retention` not `Saturated`), the storage is `n (Sw − Swn) + n Sw (pw − pwn)/Kw` and the mobility
`λ kr(Sw)`, with `Sw` at the step's end. The change of saturation is a difference, not the moisture capacity times the
change of pressure, so the water's mass is conserved whatever the step: Celia et al.'s (1990) mass-conservative form of
Richards's equation.
"""
function darcy_residual!(r::AbstractVector{T2}, mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, d::HydraulicPoints{T2}, pw, pwn, Δt::T2,
                         g::SVector{2,T2}) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    fill!(r, zero(T2))
    s = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    for e ∈ axes(mesh.e2n, 2)
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = corners(pw, mesh.e2n, e)
        Pn = corners(pwn, mesh.e2n, e)
        re = zero(SVector{3,T2})
        for q ∈ 1:NQ
            Nh = W * geo.N[q]                                # the three P1 functions at the point
            Gh = W * geo.∇N[q, e]                            # their gradients, 3 × 2
            Sw = saturation(d.retention, dot(Nh, P))
            λ  = d.k[q, e] / (d.ρw * T2(G0)) * relative_conductivity(d.retention, Sw)
            re += (Nh * storage(d.retention, d.n[q, e], s, Nh, P, Pn) + Δt * λ * (Gh * (Gh' * P - d.ρw * g))) *
                  geo.dΩ[q, e]
        end
        for a ∈ 1:3
            r[v[a]] -= re[a]
        end
    end
    release!(r, d.held)
    return r
end

# the Jacobi diagonal of the flow operator (linear, symmetric) and a Gershgorin bound on its largest eigenvalue once
# preconditioned, over the free vertices (`jacobi_bound!`). The storage is n (Sw/Kw + dSw/dpw) and the conductivity
# k kr, linearised at `pw` (the step's start). With the skeleton's moduli `cmp` (a consolidation), the skeleton's
# storage Sw²/K is added; with `floor`, the diagonal never falls below it
function flow_operator(mesh::TriMesh, geo::FiniteElements{T2}, d::HydraulicPoints{T2}, Δt::T2, pw; cmp=nothing,
                       floor=nothing) where {T2}
    s  = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    dg, rs = flow_rows(mesh, geo, d, Δt) do e, q, Nh
        p     = dot(Nh, corners(pw, mesh.e2n, e))
        Sw, C = saturation(d.retention, p), moisture_capacity(d.retention, p)
        S     = d.n[q, e] * (Sw * s + C)
        cmp === nothing || (S += Sw^2 / cmp[q, e].Kc)
        return S, relative_conductivity(d.retention, Sw)
    end
    floor === nothing || (dg .= max.(dg, floor))
    return jacobi_bound!(dg, rs, d.held)
end

# the flow operator's diagonal `dg` and absolute row sums `rs` per vertex, from the element matrices
# `∫ (S N̂N̂ᵀ + Δt λ k_r ∇N̂∇N̂ᵀ) dΩ`, `λ = k/(ρw g₀)`. `coeffs(e, q, N̂)` gives each point's storage `S` and relative
# conductivity `k_r`: the retention's (`flow_operator`) or the ice's (`th_flow_operator`)
function flow_rows(coeffs, mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, d::HydraulicPoints{T2}, Δt::T2) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        A = zero(SMatrix{3,3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            S, kr  = coeffs(e, q, Nh)
            λ  = d.k[q, e] / (d.ρw * T2(G0)) * kr
            A += (S * Nh * Nh' + Δt * λ * Gh * Gh') * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            i = mesh.e2n[a, e]
            dg[i] += A[a, a]
            rs[i] += sum(abs, A[a, :])
        end
    end
    return dg, rs
end

"""
    darcy_step!(pw, mesh, geo, d, dt, g; tol, itmax, ncheck, c_cfl, c_damp) -> iterations

Advances the pore pressure `pw` [Pa] at the vertices of the rigid porous body `mesh` by one step `dt` of transient
Darcy flow (`darcy_residual!`, backward Euler), with the water `d` (`HydraulicPoints`) and the body force `g`. Returns
the DR iterations. A period of the pore pressure alone (`unknowns = (:pw,)`) takes these steps.

DR (`dyrel!`) relaxes it with the operator's Jacobi diagonal and Gershgorin bound (`flow_operator`), evaluated once:
the operator is linear and does not change within the step. The step starts from `pw` as it is and then holds the
drained vertices at `d.value`, so a held vertex's change over the step counts as any other's (`hold_period_start!`). The
residual's scale is its value at the start, at least the residual of 1 Pa over the free vertices (`scalar_scale`,
`unit_floor`: a stated choice).
"""
function darcy_step!(pw::Vector{T2}, mesh::TriMesh{T2}, geo, d::HydraulicPoints{T2}, dt::T2, g::SVector{2,T2};
                     tol, itmax, ncheck, c_cfl, c_damp) where {T2}
    pwn = copy(pw)                                            # the step's start, before the held values
    hold!(pw, d.held, d.value)
    r   = similar(pw)
    res! = (r, x) -> darcy_residual!(r, mesh, geo, d, x, pwn, dt, g)
    dg, λmax = flow_operator(mesh, geo, d, dt, pw)
    res!(r, pw)
    nf  = scalar_scale(r, unit_floor(dg, d.held))         # at least the residual of 1 Pa over the free vertices
    return dyrel!((Relaxing(pw, r, dg, λmax, nf; c_cfl=T2(c_cfl)),), F -> res!(r, pw); tol, itmax, ncheck, c_cfl, c_damp,
                  name="darcy_step!")
end
# a step of a period of the pore pressure alone, through the rigid body (`darcy_step!`; see `time_step` in
# `dynamic.jl`). The water's points are evaluated once, or at each step when their held values change in time
# (`water_varies`). The body force is the conditions' gravity, ramped as the period says (`ramp_factor`). The options
# are the period's (`run_options`, the `darcy` defaults)
function time_step(::Val{:darcy}, D::Discretum{T2}, r::PeriodRun) where {T2}
    o, c, p = r.options, r.conditions, r.period
    d   = Ref(hydraulic_points(D, c))
    geo = FiniteElements(D.mesh)
    return function (t, dt, cap, admissible, λv)
        pw = copy(D.unknowns.pw)                              # a copy: a refused step leaves D as it was
        water_varies(D, c, p) && (d[] = hydraulic_points(D, c, p, t + dt))   # the held values at the step's end
        g  = SVector(zero(T2), -T2(c.G * ramp_factor(p, t + dt)))
        it = darcy_step!(pw, D.mesh, geo, d[], dt, g; o.tol, itmax=cap, o.ncheck, o.c_cfl, o.c_damp)
        status = step_status(false, false, it ≥ cap)
        status === :converged && copyto!(D.unknowns.pw, pw)
        return it, status, "relax $it"
    end
end

# ---- the coupled problem (consolidation), as Duretz et al. (2026, §7.2): the skeleton's displacement, the total
# pressure (the mixed formulation's element pressure, by Powell–Hestenes, `Mixed`) and the pore pressure, relaxed with
# the displacement inside DR. The total pressure is needed: relaxing only the displacement and the pore pressure works
# for a compressible water (Kw ≈ M, ~300 DR iterations per step) but slows 10× at Kw = 10M and fails for an
# incompressible one, whose pore pressure is the multiplier of a volume constraint.


# the pore pressure the skeleton feels at quadrature point q of element e (Bishop's Sw pw), in the law's pressure
# measure (Kirchhoff for Hencky: J Sw pw)
@inline function pore_law(law, pw, e2n, geo::FiniteElements{T2,NN}, e, q, J, ret::Retention=Saturated()) where {T2,NN}
    Pw = corners(pw, e2n, e)                               # written out, not point_value (muladd fusion)
    pf = bishop(ret, dot(p1_weights(Val(NN), T2) * geo.N[q], Pw))
    return law_pressure(law, KirchhoffStress(J * pf, zero(SVector{6,T2})), J)
end

# the water stored at a point over the step: n (Sw − Swn) + n Sw (pw − pwn)/Kw; saturated, n (pw − pwn)/Kw
@inline function storage(::Saturated, n::T2, s::T2, Nh, P, Pn) where {T2}
    return n * s * dot(Nh, P - Pn)
end
@inline function storage(m::Retention, n::T2, s::T2, Nh, P, Pn) where {T2}
    p, pn = dot(Nh, P), dot(Nh, Pn)
    Sw    = saturation(m, p)
    return n * (Sw - saturation(m, pn) + Sw * s * (p - pn))
end

# the water's mass balance with the skeleton deforming: `darcy_residual!` plus the skeleton's volume change through its
# volumetric law, Δεv = −[(P − Pₙ) − (pf − pfₙ)]/K, so +∫ N̂ᵢ Sw [(P − Pₙ) − (pf − pfₙ)]/K dΩ. P is the augmented total
# pressure (`mixed.ps`), which the momentum sees too, so the water feels the skeleton's compression within DR (with the
# outer iterate `mixed.π`, a nearly undrained step converged sublinearly: Liu et al.'s column, 1000 outer iterations
# short of 1e-9). pf is the pore pressure in the law's measure. Its −pf/K part, the skeleton's compressibility as a
# storage, keeps the pore pressure's block well conditioned for an incompressible water (Duretz et al.'s
# (P − Pf)/((1 − φ)ηφ) term, here elastic).
function hydro_residual!(r::AbstractVector{T2}, D, S::Step, geo::FiniteElements{T2,NN,NQ}, d::HydraulicPoints{T2}, mx, J, pw, pwn, Jn, Δt::T2,
                         g::SVector{2,T2}) where {T2,NN,NQ}
    mesh = D.mesh
    darcy_residual!(r, mesh, geo, d, pw, pwn, Δt, g)
    W = p1_weights(Val(NN), T2)
    for e ∈ axes(mesh.e2n, 2)
        re = zero(SVector{3,T2})
        for q ∈ 1:NQ
            ret = d.retention
            pf  = pore_law(S.law, pw, mesh.e2n, geo, e, q, J[q, e], ret)
            pfn = pore_law(S.law, pwn, mesh.e2n, geo, e, q, Jn[q, e], ret)
            Sw  = saturation(ret, dot(W * geo.N[q], corners(pw, mesh.e2n, e)))
            re += W * geo.N[q] * (Sw * (((mx.ps[q, e] - mx.pn[q, e]) - (pf - pfn)) / S.models[q, e].Kc)) * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            r[mesh.e2n[a, e]] += re[a]
        end
    end
    release!(r, d.held)
    return r
end

"""
    hydro_penalty(D, d, dynamic) -> γ

The Powell–Hestenes penalty of a consolidation step, a stated choice found by measurement (as `relax!`'s `10 G_max`).
The outer loop contracts by about `K_u/(K_u + γ)`, `K_u` the stiffness resisting the step's volume change: the
undrained `K + K_w/n` when the step is short against the consolidation time. But the water reads the augmented
pressure, so a large `γ` also weakens its storage to `1/(K + γ)`, and without inertia the relaxation of both fields
then diverged. Why inertia helps is not known: a dynamic run converges at the large `γ` even where its inertia is
negligible against the stiffness (Tang et al.'s cyclic box).
- quasi-static: `2 M_max`, `M = K + 4G/3` (Terzaghi with `K_w = ∞`: 1,568–3,659 DR iterations per step at 1–3 M, NaN
  at 5 M; Liu et al.'s column without inertia: NaN at 6.3e10 Pa);
- dynamic: `10 max(G, K + K_w/n)` (Liu et al.'s column: 2 outer iterations per step, against no convergence in 500 at
  1–3 M; Tang et al.'s (2025) cyclic box, strip load and self-weight block converge at it); with `K_w = ∞`, the
  quasi-static value.
"""
function hydro_penalty(D::Discretum{T2}, d::HydraulicPoints{T2}, dynamic::Bool) where {T2}
    cm = point_models(D)
    M = maximum(c -> c.Kc + T2(4 / 3) * c.Gc, cm)
    (dynamic && isfinite(d.Kw)) || return T2(2) * M
    γ = T2(10) * maximum(c -> c.Gc, cm)
    for e ∈ axes(d.n, 2), q ∈ axes(d.n, 1)
        γ = max(γ, T2(10) * (cm[q, e].Kc + d.Kw / d.n[q, e]))
    end
    return γ
end

"""
    PorePressure(D, geo, d, Δt)

The pore pressure as an unknown of a consolidation step of the discretum `D`, relaxed with the displacement increment
(`iterate_step!(Δu, D, S, p)`) and accepted into `D.unknowns.pw` with it. `relax!` builds it when its `coupled` is a
`HydraulicPoints` (a period solving `(:u, :pw)`).

# Fields
- `d ::HP`: the pore water (`HydraulicPoints`).
- `x ::Vector{T2}`: the iterate per vertex, the drained vertices at their values [Pa].
- `pwn ::Vector{T2}`: the pore pressure at the step's start, the discretum's (`D.unknowns.pw`) [Pa]. Only the period's
  start holds it (`hold_period_start!`), so a held value that changes within the period counts its change over the
  step as any other vertex's, in the storage and in the skeleton's volume change (as `Temperature`).
- `Δt ::T2`: the step's duration [s].
- `dg ::Vector{T2}`: the flow's Jacobi diagonal at the step's start (`flow_operator`). Unsaturated, it is rebuilt
  during the iterations and kept from one Powell–Hestenes iteration to the next.
- `λ ::T2`: its Gershgorin bound at the step's start.
"""
struct PorePressure{T2,HP}
    d   ::HP
    x   ::Vector{T2}
    pwn ::Vector{T2}
    Δt  ::T2
    dg  ::Vector{T2}
    λ   ::T2
end
function PorePressure(D::Discretum{T2}, geo, d::HydraulicPoints{T2}, Δt::Real) where {T2}
    pwn = copy(D.unknowns.pw)                                          # the step's start, before the held values
    dg, λ = flow_operator(D.mesh, geo, d, T2(Δt), pwn; cmp=point_models(D))
    return PorePressure(d, hold!(copy(pwn), d.held, d.value), pwn, T2(Δt), dg, λ)
end

# what the momentum's residual reads of the pore pressure (`residual!`'s `pw`, for the total stress); the pore pressure
# accepted with the step; its part of the mixed formulation's total pressure at the step's start
function coupling(p::PorePressure)
    return (; pw=p.x, retention=p.d.retention)
end
function accept!(p::PorePressure, D, S)
    D.unknowns.pw .= p.x
    return D
end
function start_pressure!(π0, p::PorePressure, D, geo)
    law = elastic_law(D)
    for e ∈ axes(π0, 2), q ∈ axes(π0, 1)
        π0[q, e] += pore_law(law, p.pwn, D.mesh.e2n, geo, e, q, D.state.J[q, e], p.d.retention)
    end
    return π0
end

"""
    iterate_step!(Δu, D, S, p::PorePressure; tol, itmax, c_cfl, c_damp, ncheck, nλ, λmax_safety, diverge, diverged,
           λstart) -> iterations

`iterate_step!` with the pore pressure `p.x` relaxed together with the displacement increment by `dyrel!`, each field
with its own pseudo-time step and damping (Duretz et al. 2026, §7.2). The momentum takes the total stress
(`residual!`'s `pw`), the water its mass balance (`hydro_residual!`). The displacement relaxes as in every
`iterate_step!` (`displacement_setup`). Unsaturated, the water's diagonal is rebuilt at every iterate, never below its
value at the start of this solve.

The displacement's scale is the larger of `‖fᵉˣᵗ‖` and the pore pressure's force on the skeleton (`pore_force_norm`),
so it stays above the round-off of the forces in balance where the load vanishes (a periodic load at its zeros). The
pore pressure's scale is the larger of its residual at the start and the volume change the load can cause, `nf h/M`
[m²] (a stated choice).
"""
function iterate_step!(Δu::Vector{SVector{2,T2}}, D::Discretum{T2}, S::Step, p::PorePressure{T2}; tol::Real,
                itmax::Int, c_cfl::Real, c_damp::Real, ncheck::Int, nλ::Int,
                λmax_safety::Real, diverge::Real, diverged::Base.RefValue{Bool}=Ref(false), λstart=nothing) where {T2}
    geo, d, dt = S.geo, p.d, p.Δt
    ret   = d.retention
    ru    = similar(Δu)
    rp    = similar(p.x)
    resu! = (r, u, pw) -> residual!(r, D, S, u; pw, retention=ret)
    momentum! = (r, u) -> resu!(r, u, p.x)                   # at the pore pressure's iterate
    nf    = max(external_norm(D, S), pore_force_norm(resu!, Δu, p.x))
    dgu, nu, λu, stop = displacement_setup(D, S, Δu, momentum!, ru, nf; λstart, λmax_safety, diverge, diverged)
    res!  = (ru, rp, u, pw) -> (resu!(ru, u, pw); hydro_residual!(rp, D, S, geo, d, S.mixed, S.J, pw, p.pwn, D.state.J, dt, S.g))
    res!(ru, rp, Δu, p.x)
    M̄     = sum(c -> c.Kc + T2(4 / 3) * c.Gc, S.models) / length(S.models)
    np    = scalar_scale(rp, nu * element_size(geo) / M̄)
    dg₀   = copy(p.dg)                                   # unsaturated: the diagonal at the iterate, never below
    rebuild = ret isa Saturated ? nothing : Rebuild(x -> flow_operator(D.mesh, geo, d, dt, x; cmp=S.models, floor=dg₀), 1)
    fu    = Relaxing(Δu, ru, dgu, λu(Δu), nu; c_cfl=T2(c_cfl), refresh=Remeasure(λu, nλ))
    fp    = Relaxing(p.x, rp, p.dg, p.λ, np; c_cfl=T2(c_cfl), refresh=rebuild)
    return dyrel!((fu, fp), F -> res!(ru, rp, Δu, p.x); tol=T2(tol), itmax, c_cfl, c_damp, ncheck,
                  stop=F -> stop(Δu), name="solve!")
end

# the force the pore pressure `pw` puts on the skeleton: its share of the momentum residual at `Δu = 0`, over the free
# components. It scales the forces in balance however small the load
function pore_force_norm(resu!, Δu, pw)
    z = zero(Δu)
    a = similar(Δu)
    b = similar(Δu)
    resu!(a, z, pw)
    resu!(b, z, zero(pw))
    return field_norm(a .- b)
end

"""
    time_step(Val(:consolidate), D, r) -> step

The step of a consolidation period (`unknowns = (:u, :pw)`): the displacement and the pore pressure of the discretum
`D`, which needs a mixed element (`T7Element`, `T7StraightElement`). The water's points are evaluated on `D` at each
step (`hydraulic_points`), so the porosity follows the volume change. See `time_step` (`dynamic.jl`) for the function
it returns. The options are the period's (`run_options`, the `consolidate` defaults).

Three fields, as Duretz et al. (2026, §7.2): the displacement, the total pressure (the mixed element pressure, by
Powell–Hestenes with the penalty `γ`, `hydro_penalty` by default) and the pore pressure. Each step is one `relax!` with
the pore pressure as an unknown (`PorePressure`, `iterate_step!(Δu, D, S, p)`), by backward Euler. Its iterations are
the DR iterations summed over its Powell–Hestenes iterations. A step that does not converge is refused (`run!`).

The load is the conditions' gravity `G` and the places' forces (`node_force`, tractions on the current edges), ramped
linearly over the period's `Ramp` and then held (no ramp: all in the first step, Terzaghi's step load). Under a
`History` (a cyclic load) the forces follow it and the gravity is in full.

With the period's inertia, the mixture's inertia enters in the u–p form (the water's relative acceleration neglected,
Zienkiewicz's low-frequency form): the momentum takes a θ-scheme step (`Dynamic`), the water's balance stays backward
Euler. `θ = 0.6` is a stated choice: with the mechanics' ½, the two schemes grew a step-to-step oscillation
(Liu et al.'s column, 1 MPa at 0.53 s under a 1 kPa load); 0.55 and 0.6 are stable and agree to 0.4%.
Zienkiewicz et al.'s u–p schemes are unconditionally stable for θ ≥ ½, a value above ½ damping the spurious modes.

Biot's coefficient is 1 (incompressible grains). Unsaturated (`HydraulicPoints`' `retention`), the skeleton's volume
change is weighted by `Sw` (Liu et al. 2024, Eq 11; Yamaguchi et al. 2023, Eq 4) and the mixture's density follows the
water in the pores (`reference_density`, Sanavia et al. 2002, Eq 67). With the period `plastic`, the return map acts on
the effective stress; Popov et al.'s trial-pressure scheme then makes the water's volume change include the plastic
part (their Eq 31).
"""
function time_step(::Val{:consolidate}, D::Discretum{T2}, r::PeriodRun) where {T2}
    has_pressure(D.mesh.element) ||
        throw(ArgumentError("run!: a consolidation's total pressure needs a mixed element (T7Element, T7StraightElement), not $(D.mesh.element)"))
    p, c, o = r.period, r.conditions, r.options
    dynamic = p.inertia
    return function (t, dt, cap, admissible, λv)
        tn   = t + dt
        θ₁, θ₂, γ = o.θ₁, o.θ₂, o.γ
        d    = hydraulic_points(D, c, p, tn)
        γm   = γ === nothing ? hydro_penalty(D, d, dynamic) : T2(γ)
        gravity, f = c.G * ramp_factor(p, tn), load_factor(p, tn)
        ld   = step_load(D, c, gravity, f)                      # tractions on the current edges, as the mechanics
        held = held_increment(D, c, f)
        dynamic && no_held_change(held)
        dyn  = nothing
        if dynamic                                               # the start's velocities and total internal force
            fₙ  = T2(θ₁) < 1 ? internal_force(D; conditions=c, pw=D.unknowns.pw, d.retention) : SVector{2,T2}[]
            dyn = Dynamic{T2}(dt, T2(θ₁), T2(θ₂), copy(D.unknowns.u.v), fₙ)
        end
        λs   = power_start(SVector{2,T2}, length(D.mesh.x))       # the power iteration's start, kept over the step
        # always mixed: the total pressure is an unknown, whatever the discretization's `mixed` (the mechanics')
        it, status, outer = relax!(D, ld.g; conditions=c, mixed=true, options=merge(o, (; γ=γm, itmax=cap)), dynamic=dyn,
                                   ld.force, plastic=p.plastic, Δt=dt, coupled=d, λstart=λs, admissible, guess=held)
        status === :converged && reached!(D, c, gravity, f)
        return it, status, "relax $it, PH $outer"
    end
end
