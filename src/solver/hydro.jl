# PFEM: new in PFEMlasm. Hydro-mechanics: transient Darcy flow on a rigid skeleton (`darcy_step!`, `DarcyStep`) and the
# coupled consolidation (`ConsolidationStep`, `solve!` with a `PorePressure`), saturated or not (`retention`). The pore
# pressure lives on the vertices (PFEM's particles), linear in each element (P1, Taylor–Hood with the quadratic
# displacement); each step solved by DR (Duretz et al. 2026, GMD 19:5343, §7.2: the fluid pressure relaxed with its own
# pseudo-time step and damping).


"""
    HydraulicPoints{T2}

A saturated porous body's fluid, for Darcy flow through it (`darcy_step!`): what the mass balance of the pore fluid needs at
the quadrature points, and its boundary conditions at the vertices.

# Fields
- `n ::Matrix{T2}`: the porosity at each quadrature point (`NQ × elements`).
- `k ::Matrix{T2}`: the hydraulic conductivity [m/s] at each quadrature point; the mobility (permeability over
  viscosity) is `k/(ρw g₀)` with the standard gravity `g₀ = 9.81` m/s², whatever the body force (a stated choice: the
  usual definition of a conductivity).
- `Kw ::T2`: the fluid's bulk modulus [Pa] (`Inf`: incompressible).
- `ρw ::T2`: the fluid's density [kg/m³].
- `held ::Vector{Bool}`: per vertex, whether its pore pressure is held (at `value`: a drained boundary, a held pressure);
  the others are impermeable. The same names as `ThermalPoints`' (`held`, `value`; until 2026-11-16 `drained`, `held`).
- `value ::Vector{T2}`: per vertex, the pore pressure [Pa] a held vertex is held at: 0 by default (free drainage,
  a seepage face), a held pressure, free water's hydrostatic pressure.
- `retention ::R`: the soil–water retention (`retention.jl`): `Saturated()` by default; another model makes the discretum
  unsaturated where the pore pressure is negative (a suction), its storage `n ΔSw`, its conductivity `k kr(Sw)` and
  Bishop's stress `σ' − Sw pw I`.

Built by `hydraulic_points` from a `Physics` (the hydraulic conditions; the skeleton's and the water's properties), evaluated on a mesh.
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

The fluid mass balance's out-of-balance at each vertex for the pore pressure `pw` [Pa] at the step's end, from `pwn`
at its start, over `Δt` (backward Euler), on a rigid skeleton:
`rᵢ = −∫ N̂ᵢ (n/Kw)(pw − pwn) dΩ − Δt ∫ ∇N̂ᵢ · λ (∇pw − ρw g) dΩ`, `λ = k/(ρw g₀)` the mobility, the weak form of
`(n/Kw) ∂pw/∂t = ∇·[λ (∇pw − ρw g)]` with impermeable boundaries (natural); the sign is the pseudo-transient one, so
that relaxing `pw` along `r` converges. A drained vertex gets `r = 0`. Unsaturated (`d.retention` not `Saturated`), the
storage is `n (Sw − Swn) + n Sw (pw − pwn)/Kw` (the saturation's change written as a difference, not with the moisture
capacity: the water's mass is conserved whatever the step, as Celia et al.'s (1990) mass-conservative form of Richards's
equation) and the mobility `λ kr(Sw)`, `Sw` at the point's pressure at the step's end (backward Euler).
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

# the Jacobi diagonal of the (linear, symmetric) flow operator and a Gershgorin bound on its largest eigenvalue once
# preconditioned: the sum of the element matrices' absolute values over the diagonal (an upper bound), free vertices.
# Storage n/Kw and the flow; unsaturated, n (Sw/Kw + dSw/dpw) and the flow's kr, linearised at the pore pressure `pw`
# (the step's start). With the skeleton's moduli `cmp` (coupled, a consolidation) its storage Sw²/K is added, and with
# `floor` the diagonal never falls below it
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

# the flow operator's diagonal `dg` and absolute row sums `rs` per vertex: the element matrices
# `∫ (S N̂N̂ᵀ + Δt λ k_r ∇N̂∇N̂ᵀ) dΩ`, `λ = k/(ρw g₀)`, with each point's storage `S` and relative conductivity `k_r`
# from `coeffs(e, q, N̂)`: the retention's (`flow_operator`) or the ice's (`th_flow_operator`)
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

One step of transient Darcy flow through the rigid porous body `mesh` with fluid `d` (`HydraulicPoints`): the pore
pressure `pw` [Pa] at its vertices advanced by `dt` by backward Euler (`darcy_residual!`) solved by DR (`dyrel!`) with
the operator's Jacobi diagonal and a Gershgorin bound on its spectrum (exact enough: the operator is linear and does
not change within a step), the drained vertices held at `d.value` (zero by default): the step starts from `pw` as it
is and holds them (the convention of every field: a held vertex's change over the step counted as any other's, as
backward Euler from the state reached);
the convergence measured against the step's residual at its start, at least the water 1 Pa moves over the free
vertices through the operator's diagonal (`scalar_scale`, `unit_floor`: a stated choice; the start residual alone until
2026-11-16). A period solving the pore pressure alone takes these
(`run!`, `unknowns = (:pw,)`, its `darcy` defaults; the body force `g` the physics' gravity).
"""
function darcy_step!(pw::Vector{T2}, mesh::TriMesh{T2}, geo, d::HydraulicPoints{T2}, dt::T2, g::SVector{2,T2};
                     tol, itmax, ncheck, c_cfl, c_damp) where {T2}
    pwn = copy(pw)                                            # the start: the discretum's state, then the held values set
    hold!(pw, d.held, d.value)
    r   = similar(pw)
    res! = (r, x) -> darcy_residual!(r, mesh, geo, d, x, pwn, dt, g)
    dg, λmax = flow_operator(mesh, geo, d, dt, pw)
    res!(r, pw)
    nf  = scalar_scale(r, unit_floor(dg, d.held))         # at least the water of 1 Pa over the free vertices
    return dyrel!((Relaxing(pw, r, dg, λmax, nf; c_cfl=T2(c_cfl)),), F -> res!(r, pw); tol, itmax, ncheck, c_cfl, c_damp,
                  name="darcy_step!")
end
"""
    DarcyStep

A time step of a period solving the pore pressure alone, through the rigid body (`darcy_step!`): its physics evaluated
once, or at each step when its held values change in time (`water_varies`), the drained vertices held from the discretum's
state; the period's start holds them on the discretum (`hold_period_start!`, `run!`).

# Fields
- `discretum ::DT`, `run ::R`: the discretum and its period run (a `PeriodRun`).
- `d ::HP`: the pore pressure's physics evaluated on the discretum (`hydraulic_points`), replaced when it varies.
- `geo ::G`: the rigid mesh's geometry.
- `o ::O`: the period's options, resolved (`run_options`, its `darcy` defaults): the relaxation's.

The body force is the physics' gravity, ramped as the period says (`ramp_factor`).
"""
mutable struct DarcyStep{DT,R,HP,G,O}
    discretum ::DT
    run       ::R
    d         ::HP
    geo       ::G
    o         ::O
end
function time_step(::Val{:darcy}, D::Discretum{T2}, r::PeriodRun, o) where {T2}
    return DarcyStep(D, r, hydraulic_points(D), FiniteElements(D.mesh), o)
end
function advance!(k::DarcyStep{<:Discretum{T2}}, t, dt, cap, admissible, λv) where {T2}
    D, r = k.discretum, k.run
    pw   = copy(D.hydraulic.pw)                                        # the discretum's only once accepted (a refused step leaves it)
    water_varies(D.physics, r.period) &&                     # its held values at the step's end
        (k.d = hydraulic_points(D, r.period, t + dt))
    g  = SVector(zero(T2), -T2(D.physics.conditions.G * ramp_factor(r.period, t + dt)))
    it = darcy_step!(pw, D.mesh, k.geo, k.d, dt, g; k.o.tol, itmax=cap, k.o.ncheck, k.o.c_cfl, k.o.c_damp)
    status = step_status(false, false, it ≥ cap)
    status === :converged && copyto!(D.hydraulic.pw, pw)
    return it, status, "relax $it"
end

# ---- step 2: the coupled problem (consolidation): the skeleton's displacement, the total pressure and the pore
# pressure, as Duretz et al. (2026, §7.2): the total pressure the mixed formulation's element pressure (Powell–Hestenes,
# `Mixed`), the pore pressure relaxed with the displacement inside DR. A first version relaxing the displacement and
# the pore pressure alone converged for a compressible fluid (Kw ≈ M: ~300 DR iterations per step) but slowed 10× at
# Kw = 10M and failed for an incompressible one: the pore pressure is then the multiplier of a volume constraint.


# the pore pressure at quadrature point q of element e as the skeleton feels it (Bishop's Sw pw), in the law's pressure
# measure (Kirchhoff for Hencky: J·Sw pw)
@inline function pore_law(law, pore, e2n, geo::FiniteElements{T2,NN}, e, q, J, ret::Retention=Saturated()) where {T2,NN}
    Pw = corners(pore, e2n, e)                               # written out, not point_value (muladd fusion)
    pf = bishop(ret, dot(p1_weights(Val(NN), T2) * geo.N[q], Pw))
    return law_pressure(law, KirchhoffStress(J * pf, zero(SVector{6,T2})), J)
end

# the fluid's storage at a point over the step, n (Sw − Swn) + n Sw (pw − pwn)/Kw; saturated, n (pw − pwn)/Kw as before
@inline function storage(::Saturated, n::T2, s::T2, Nh, P, Pn) where {T2}
    return n * s * dot(Nh, P - Pn)
end
@inline function storage(m::Retention, n::T2, s::T2, Nh, P, Pn) where {T2}
    p, pn = dot(Nh, P), dot(Nh, Pn)
    Sw    = saturation(m, p)
    return n * (Sw - saturation(m, pn) + Sw * s * (p - pn))
end

# the fluid mass balance with the skeleton deforming: darcy_residual!'s terms, the skeleton's volume change written
# with its volumetric law, Δεv = −[(P − Pₙ) − (pf − pfₙ)]/K (P the total pressure, the augmented `mixed.ps`, which the
# momentum sees too; pf the pore pressure, in the law's measure): +∫ N̂ᵢ [(P − Pₙ) − (pf − pfₙ)]/K dΩ. It was the outer
# iterate `mixed.π`, frozen during DR: the fluid then felt the skeleton's compression only once per outer iteration,
# which converged sublinearly when a step is nearly undrained (Liu et al.'s column: |r_c| ~ 1/outer, 1000 outer
# iterations short of 1e-9). The −pf/K part is the
# skeleton's compressibility as a storage, which keeps the pore pressure's block well conditioned for an
# incompressible fluid (Duretz et al.'s (P − Pf)/((1 − φ)ηφ) term, here elastic).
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

The Powell–Hestenes penalty of a consolidation, measured, a stated choice (as `relax!`'s `10 G_max`). The outer loop's
contraction is about `K_u/(K_u + γ)`, `K_u` the stiffness resisting a step's volume change: the undrained one,
`K + K_w/n`, when the step is short against the consolidation time. The fluid reads the augmented pressure, so a large
`γ` also weakens its storage `1/(K + γ)`; without inertia the relaxation of both fields then diverged. Measured, not
explained (a dynamic run converges at the large `γ` also where inertia is negligible against the stiffness, Tang et al.'s
cyclic box, so inertia's stiffness alone is not why):
- quasi-static: `2 M_max`, `M = K + 4G/3` (Terzaghi, `K_w = ∞`: 1,568–3,659 DR iterations per step at 1–3 M, NaN at
  5 M; Liu et al.'s column without inertia: NaN at 6.3e10 Pa);
- dynamic: `10·max(G, K + K_w/n)` (Liu et al.'s column: 2 outer iterations per step, against no convergence in 500 at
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

# the water a step's saturation change brings into the mixture, ρ₀ += ρw n J (Sw − Swn) per reference volume (ρ = ρ₀/J):
# the mixture's density (1 − n)ρs + n Sw ρw follows the saturation, one step late in the momentum (a stated choice). The
# water a porosity change brings is not counted, as in the saturated body, whose density is constant.
function gain_water!(D::Discretum{T2}, geo::FiniteElements{T2,NN,NQ}, d::HydraulicPoints{T2}, pwn, pw, J) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    for e ∈ axes(D.state.ρ₀, 2), q ∈ 1:NQ
        Nh = W * geo.N[q]
        p  = dot(Nh, corners(pw, D.mesh.e2n, e))
        pn = dot(Nh, corners(pwn, D.mesh.e2n, e))
        D.state.ρ₀[q, e] += d.ρw * d.n[q, e] * J[q, e] * (saturation(d.retention, p) - saturation(d.retention, pn))
    end
    return D
end

"""
    PorePressure(D, geo, d, Δt)

The pore pressure as an unknown of a consolidation step of the discretum `D` (a period solving `(:u, :pw)`, built by `relax!` from its `fluid`), relaxed with the
displacement increment (`solve!(Δu, D, S, p)`) and accepted into `D.hydraulic.pw` with it.

# Fields
- `d ::HP`: the pore fluid (`HydraulicPoints`).
- `x ::Vector{T2}`: the iterate per vertex [Pa], the drained vertices at their values.
- `pwn ::Vector{T2}`: the pore pressure at the step's start [Pa], the discretum's (`D.hydraulic.pw`, held at the period's start,
  `hold_period_start!`): a drained vertex whose held value changes within the period counts its change over the step
  as any other vertex (until 2026-11-16 every step's start was held, so that change was not seen by the storage nor
  the skeleton's volume change), the convention of every field (`Temperature`).
- `Δt ::T2`: the step's duration [s].
- `dg ::Vector{T2}`: the flow's Jacobi diagonal (`flow_operator`) at the step's start; unsaturated, rebuilt during the
  iterations and kept from one Powell–Hestenes iteration to the next.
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
    pwn = copy(D.hydraulic.pw)                                          # the start: the discretum's state, then the held values set
    dg, λ = flow_operator(D.mesh, geo, d, T2(Δt), pwn; cmp=point_models(D))
    return PorePressure(d, hold!(copy(pwn), d.held, d.value), pwn, T2(Δt), dg, λ)
end

# what the momentum's residual reads of the pore pressure (the total stress, `residual!`'s `pore`); the pore pressure
# accepted with the step (unsaturated: the water the step gained, `gain_water!`); its part of the mixed formulation's
# total pressure at the step's start
function coupling(p::PorePressure)
    return (; pore=p.x, retention=p.d.retention)
end
function accept!(p::PorePressure, D, S)
    p.d.retention isa Saturated || gain_water!(D, S.geo, p.d, p.pwn, p.x, S.J)
    D.hydraulic.pw .= p.x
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
    solve!(Δu, D, S, p::PorePressure; tol, itmax, c_cfl, c_damp, ncheck, nλ, λmax_safety, diverge, diverged,
           λstart) -> iterations

`solve!` with the pore pressure (`p.x`) relaxed together with the displacement increment by `dyrel!` (Duretz et al.
2026, §7.2: each field its own pseudo-time step and damping): the momentum with the total stress (`residual!`'s
`pore`), the fluid's mass balance (`hydro_residual!`). The displacement relaxes as in every `solve!`
(`displacement_setup`: its preconditioner, `λmax` capped by the Gershgorin bound at rest and measured again every `nλ`
iterations, the stop on an inverted element or a diverging residual), its scale the larger of `‖fᵉˣᵗ‖` and the pore
pressure's force on the skeleton (`pore_force_norm`), with `displacement_setup`'s rules besides (the inertia of `vₙ`, the
held displacements' force); the pore pressure's, the larger of its residual at the start and the volume change the
load can cause, `nf h/M` [m²] (a stated choice). The pore pressure's force keeps the scale where the load vanishes (a
periodic load at its zeros), while the residual cannot fall below the round-off of the forces in balance. Until
2026-11-16 the displacement had its own setup here: `λmax` 1.2 times the power iteration, uncapped, and the residual
at the starting iterate in its scale. Unsaturated, the fluid's diagonal is rebuilt at every iterate, never below its
value at the start of this solve.
"""
function solve!(Δu::Vector{SVector{2,T2}}, D::Discretum{T2}, S::Step, p::PorePressure{T2}; tol::Real,
                itmax::Int, c_cfl::Real, c_damp::Real, ncheck::Int, nλ::Int,
                λmax_safety::Real, diverge::Real, diverged::Base.RefValue{Bool}=Ref(false), λstart=nothing) where {T2}
    geo, d, dt = S.geo, p.d, p.Δt
    ret   = d.retention
    ru    = similar(Δu)
    rp    = similar(p.x)
    resu! = (r, u, pw) -> residual!(r, D, S, u; pore=pw, retention=ret)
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

# the pore pressure `pw`'s share of the momentum residual at `Δu = 0`, over the free components: the force it puts on
# the skeleton, the scale of the forces in balance however small the load
function pore_force_norm(resu!, Δu, pw)
    z = zero(Δu)
    a = similar(Δu)
    b = similar(Δu)
    resu!(a, z, pw)
    resu!(b, z, zero(pw))
    return field_norm(a .- b)
end

"""
    ConsolidationStep

A time step of a period evolving the displacement and the pore pressure (`run!`, `unknowns = (:u, :pw)`; the options `θ₁`, `θ₂`
0.6, `γ`, `tol`, `tol_c`, `outer_max`, `itmax` the period's solver's, its `consolidate` defaults in
`get_solver_defaults`): the consolidation of the saturated discretum `D` (a mixed element, `T7Element` or
`T7StraightElement`) with its physics' pore pressure, evaluated on it at each step (`hydraulic_points`: the porosity
follows the volume change), its pore pressure `D.hydraulic.pw` [Pa] on the vertices, each step by backward Euler. Three fields, as Duretz et al. (2026, §7.2): the displacement, the total pressure (the mixed
formulation's element pressure, P1disc, a Powell–Hestenes variable with penalty `γ`, default `hydro_penalty`)
and the pore pressure. Each step is one `relax!` with the pore pressure as an unknown (`PorePressure`, `solve!(Δu, D,
S, p)`): within each Powell–Hestenes iteration the displacement and the pore pressure are relaxed together by `dyrel!` (the momentum with the total stress, `residual!`'s `mixed` and `pore`; the fluid mass balance with
the skeleton's volume change written through its volumetric law at the augmented pressure `p*`, `hydro_residual!`, so
that both see the same pressure), then the total pressure updated, until the element continuity residual
`max|Π(pₜ − π)/K| < tol_c`. The load: the physics' gravity `G` and the groups' forces
(`node_force`, at each step: a traction on the current edges, as the mechanics'), ramped linearly over the period's `ramp` seconds (0: in the first step,
Terzaghi's step load), then held; the forces scaled instead by the period's `load` if it has one (a `LoadHistory`: a
cyclic load), gravity still ramped (Tang et al.'s cyclic test: gravity over 0.1 s, then the cyclic load). Dynamic
(the period's inertia), the mixture's
inertia (u–p: the fluid's relative acceleration neglected, Zienkiewicz's low-frequency form): each step is one of the
θ-scheme's (`Dynamic`, as the mechanics'), its internal force at the start the total one (with `D.hydraulic.pw`), `D.mechanical.v` updated as
`relax!` does; the fluid's mass balance stays backward Euler. `θ = 0.6`, not `run!`'s ½: with ½ the trapezoidal
momentum and the backward-Euler fluid balance grew a step-to-step oscillation (Liu et al.'s column, from ~0.3 s to
1 MPa at 0.53 s under a 1 kPa load); 0.55 and 0.6 are stable and agree to 0.4% (Δt = 1 ms too), a stated choice
(Zienkiewicz et al.'s u–p schemes are unconditionally stable for θ ≥ ½, a value above ½ damping the spurious modes). Biot coefficient 1, incompressible grains. Unsaturated where `pw < 0` if the fluid's
`retention` is not `Saturated` (`retention.jl`): Bishop's stress `σ' − Sw pw I` (the total pressure's pore part
`Sw pw`), the fluid's storage `n ΔSw`, its conductivity `k kr(Sw)` and the skeleton's volume change weighted by `Sw`
(Liu et al. 2024, Eq 11; Yamaguchi et al. 2023, Eq 4); the mixture's density follows the water gained (`gain_water!`).
With the period `plastic`, the return map on
the effective stress (`residual!`): Popov et al.'s trial-pressure scheme makes the total pressure `mixed.π` the trial
one, so the fluid's volume change `−[(P − Pₙ) − (pf − pfₙ)]/K` includes the plastic part (their Eq 31). A step that does not converge (an element inverted,
`itmax` iterations) is refused: an error at a fixed step, the step halved with `adaptive` (`run!`; until 2026-11-13 it
was accepted after a warning). Its iterations are the DR
iterations summed over its Powell–Hestenes iterations.

# Fields
- `discretum ::DT`, `run ::R`: the discretum and its period run (a `PeriodRun`).
- `dynamic ::Bool`: with the mixture's inertia (the period's `inertia`).
- `o ::O`: the period's options, resolved (`run_options`, its `consolidate` defaults; `γ` `nothing`: `hydro_penalty`).

`DT`, `R`, `O` (the options' NamedTuple) are the types.
"""
struct ConsolidationStep{DT,R,O}
    discretum    ::DT
    run     ::R
    dynamic ::Bool
    o       ::O
end
function time_step(::Val{:consolidate}, D::Discretum{T2}, r::PeriodRun, o) where {T2}
    has_pressure(D.mesh.element) ||
        throw(ArgumentError("run!: a consolidation's total pressure needs a mixed element (T7Element, T7StraightElement), not $(D.mesh.element)"))
    return ConsolidationStep(D, r, r.period.inertia, o)
end
function advance!(k::ConsolidationStep{<:Discretum{T2}}, t, dt, cap, admissible, λv) where {T2}
    D, r, dynamic = k.discretum, k.run, k.dynamic
    p  = r.period
    tn = t + dt
    θ₁, θ₂, γ = k.o.θ₁, k.o.θ₂, k.o.γ
    d    = hydraulic_points(D, p, tn)
    γm   = γ === nothing ? hydro_penalty(D, d, dynamic) : T2(γ)
    gravity, f = D.physics.conditions.G * ramp_factor(p, tn), load_factor(p, tn)
    ld   = step_load(D, gravity, f)                          # the groups' forces at each step, tractions on the current
                                                             # edges (until 2026-11-17 the period's start's, unlike the mechanics')
    dynamic && no_held_change(ld.held)
    dyn  = nothing
    if dynamic                                               # the step's start: velocities, the total internal force
        fₙ  = T2(θ₁) < 1 ? internal_force(D; pore=D.hydraulic.pw, d.retention) : SVector{2,T2}[]
        dyn = Dynamic{T2}(dt, T2(θ₁), T2(θ₂), copy(D.mechanical.v), fₙ)
    end
    λs   = power_start(SVector{2,T2}, length(D.mesh.x))       # the power iteration's start, kept over the step
    # mixed always: the consolidation's total pressure is an unknown (a P2+ element, `time_step`), whatever the
    # discretization's `mixed`, which is the mechanics' periods'
    it, status, outer = relax!(D, ld.g; mixed=true, options=merge(k.o, (; γ=γm, itmax=cap)), dynamic=dyn, ld.force,
                               plastic=p.plastic, Δt=dt, fluid=d, λstart=λs, admissible, guess=ld.held)
    status === :converged && reached!(D, gravity, f)
    return it, status, "relax $it, PH $outer"
end
