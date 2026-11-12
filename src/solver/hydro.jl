# PFEM: new in PFEMlasm. Saturated hydro-mechanics, step 1: transient Darcy flow on a rigid skeleton. The pore pressure
# lives on the vertices (PFEM's particles), linear in each element (P1, Taylor–Hood with the quadratic displacement of
# step 2); each step solved by DR, as the coupled problem will be (Duretz et al. 2026, GMD 19:5343, §7.2: the fluid
# pressure relaxed with its own pseudo-time step and damping).

export Darcy, darcy!, darcy_residual!, p1_weights

"""
    Darcy{T2}

A saturated porous body's fluid, for Darcy flow through it (`darcy!`): what the mass balance of the pore fluid needs at
the quadrature points, and its boundary conditions at the vertices.

# Fields
- `n ::Matrix{T2}`: the porosity at each quadrature point (`NQ × elements`).
- `k ::Matrix{T2}`: the hydraulic conductivity [m/s] at each quadrature point; the mobility (permeability over
  viscosity) is `k/(ρw g₀)` with the standard gravity `g₀ = 9.81` m/s², whatever the body force (a stated choice: the
  usual definition of a conductivity).
- `Kw ::T2`: the fluid's bulk modulus [Pa] (`Inf`: incompressible).
- `ρw ::T2`: the fluid's density [kg/m³].
- `drained ::Vector{Bool}`: per vertex, whether its pore pressure is held (at `held`: a drained boundary); the others are
  impermeable unless drained.
- `held ::Vector{T2}`: per vertex, the pore pressure [Pa] a drained vertex is held at: 0 by default (free drainage,
  a seepage face), a water level's hydrostatic pressure, an inflow's head.
- `retention ::R`: the soil–water retention (`retention.jl`): `Saturated()` by default; another model makes the body
  unsaturated where the pore pressure is negative (a suction), its storage `n ΔSw`, its conductivity `k kr(Sw)` and
  Bishop's stress `σ' − Sw pw I`.

# Constructors
    Darcy(mesh; n, k, Kw=2.2e9, ρw=1000.0, drained=x -> false, held=x -> 0.0, retention=Saturated())

`n` and `k` are values, or functions of a quadrature point's position; `drained(x)` and `held(x)` of a vertex's.
"""
struct Darcy{T2,R<:Retention}
    n         ::Matrix{T2}
    k         ::Matrix{T2}
    Kw        ::T2
    ρw        ::T2
    drained   ::Vector{Bool}
    held      ::Vector{T2}
    retention ::R
end
function Darcy{T2}(n, k, Kw, ρw, drained, retention::Retention=Saturated(); held=zeros(T2, length(drained))) where {T2}
    return Darcy{T2,typeof(retention)}(n, k, T2(Kw), T2(ρw), drained, held, retention)
end
function Darcy(mesh::TriMesh{T2}; n, k, Kw::Real=2.2e9, ρw::Real=1000.0, drained=x -> false, held=x -> 0.0,
               retention::Retention=Saturated()) where {T2}
    geo = Geometry(mesh)
    at(v, x) = v isa Function ? T2(v(x)) : T2(v)
    return Darcy{T2}([at(n, x) for x ∈ geo.xq], [at(k, x) for x ∈ geo.xq], T2(Kw), T2(ρw),
                     Bool[drained(mesh.x[i]) for i ∈ 1:mesh.nv], retention; held=T2[held(mesh.x[i]) for i ∈ 1:mesh.nv])
end

"""
    p1_weights(Val(NN), T2) -> SMatrix{3,NN,T2}

The values of the three corner linear functions `Lᵢ` at an element's `NN` nodes (corners 1–3, then the edge nodes
4 = (1,2), 5 = (2,3), 6 = (3,1), then the bubble 7): `N̂ = W * N` interpolates `Lᵢ` by the element's own nodal basis,
which reproduces it exactly (it lies in the element's space), on straight and curved elements alike, and `∇N̂ = W * ∇N`.
"""
function p1_weights(::Val{3}, ::Type{T2}) where {T2}
    return SMatrix{3,3,T2}(I)
end
function p1_weights(::Val{6}, ::Type{T2}) where {T2}
    h, z, o = T2(0.5), zero(T2), one(T2)
    return SMatrix{3,6,T2}(o, z, z, z, o, z, z, z, o, h, h, z, z, h, h, h, z, h)
end
function p1_weights(::Val{7}, ::Type{T2}) where {T2}
    t = T2(1 / 3)
    return hcat(p1_weights(Val(6), T2), SVector{3,T2}(t, t, t))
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
function darcy_residual!(r::AbstractVector{T2}, mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, pw, pwn, Δt::T2,
                         g::SVector{2,T2}) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    fill!(r, zero(T2))
    s = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    for e ∈ axes(mesh.e2n, 2)
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = SVector{3,T2}(pw[v[1]], pw[v[2]], pw[v[3]])
        Pn = SVector{3,T2}(pwn[v[1]], pwn[v[2]], pwn[v[3]])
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
    for i ∈ eachindex(r)
        d.drained[i] && (r[i] = zero(T2))
    end
    return r
end

# the Jacobi diagonal of the (linear, symmetric) flow operator and a Gershgorin bound on its largest eigenvalue once
# preconditioned: the sum of the element matrices' absolute values over the diagonal (an upper bound), free vertices;
# unsaturated, linearised at the pore pressure `pw` (the step's start: the moisture capacity, the conductivity)
function darcy_operator(mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, Δt::T2, pw) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    s  = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        A = zero(SMatrix{3,3,T2})
        P = SVector{3,T2}(pw[mesh.e2n[1, e]], pw[mesh.e2n[2, e]], pw[mesh.e2n[3, e]])
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            Sw, C  = saturation(d.retention, dot(Nh, P)), moisture_capacity(d.retention, dot(Nh, P))
            λ = d.k[q, e] / (d.ρw * T2(G0)) * relative_conductivity(d.retention, Sw)
            A += (d.n[q, e] * (Sw * s + C) * Nh * Nh' + Δt * λ * Gh * Gh') * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            i = mesh.e2n[a, e]
            dg[i] += A[a, a]
            rs[i] += sum(abs, A[a, :])
        end
    end
    λmax = zero(T2)
    for i ∈ eachindex(dg)
        if d.drained[i] || !(dg[i] > 0)
            dg[i] = one(T2)
        else
            λmax = max(λmax, rs[i] / dg[i])
        end
    end
    return dg, max(λmax, eps(T2))
end

"""
    darcy!(pw, mesh, d; t_end, Δt, g=(0, −9.81), tol=1e-9, itmax=1_000_000, after=nothing, progress=show_progress()) -> Vector{Int}

Transient Darcy flow through the rigid porous body `mesh` with fluid `d` (`Darcy`), the pore pressure `pw` [Pa] at its
vertices advanced from its current values to `t_end` in steps of `Δt` (the last shortened to land on it), each by
backward Euler (`darcy_residual!`) solved by DR (`dyrel!`) with the operator's Jacobi diagonal and a Gershgorin bound
on its spectrum (exact enough: the operator is linear and does not change within a step), the drained vertices held at `d.held`
(zero by default); the convergence measured against the step's residual at its start. `after(pw, (; step, t))`, if given, after
each step. Returns the DR iterations of each step.
"""
function darcy!(pw::Vector{T2}, mesh::TriMesh{T2}, d::Darcy{T2}; t_end::Real, Δt::Real,
                g=SVector{2,T2}(0, -9.81), tol::Real=1.0e-9, itmax::Int=1_000_000, after=nothing,
                progress::Bool=show_progress()) where {T2}
    length(pw) == mesh.nv || throw(ArgumentError("darcy!: one pore pressure per vertex ($(mesh.nv)), got $(length(pw))"))
    geo = Geometry(mesh)
    g   = SVector{2,T2}(g)
    its = Int[]
    t   = zero(T2)
    for i ∈ eachindex(pw)
        d.drained[i] && (pw[i] = d.held[i])
    end
    bar = progress_bar("darcy!", progress)
    while time_left(t, t_end, Δt)
        dt  = min(T2(Δt), T2(t_end) - t)
        pwn = copy(pw)
        r   = similar(pw)
        res! = (r, x) -> darcy_residual!(r, mesh, geo, d, x, pwn, dt, g)
        dg, λmax = darcy_operator(mesh, geo, d, dt, pw)
        res!(r, pw)
        nf  = sqrt(sum(abs2, r))
        iszero(nf) && (nf = one(T2))
        it  = dyrel!(pw, res!, r, dg, λmax, nf; tol=T2(tol), itmax, c_cfl=T2(0.98), c_damp=T2(0.9), ncheck=10,
                     name="darcy!")
        t  += dt
        push!(its, it)
        progress!(bar, t / T2(t_end), ["iteration" => "relax $it", "step" => length(its), "t" => "$(round(t, sigdigits=4)) s"])
        isnothing(after) || after(pw, (; step=length(its), t))
    end
    progress_done!(bar)
    return its
end

# ---- step 2: the coupled problem (consolidation): the skeleton's displacement, the total pressure and the pore
# pressure, as Duretz et al. (2026, §7.2): the total pressure the mixed formulation's element pressure (Powell–Hestenes,
# `Mixed`), the pore pressure relaxed with the displacement inside DR. A first version relaxing the displacement and
# the pore pressure alone converged for a compressible fluid (Kw ≈ M: ~300 DR iterations per step) but slowed 10× at
# Kw = 10M and failed for an incompressible one: the pore pressure is then the multiplier of a volume constraint.

export consolidate!

# the pore pressure at quadrature point q of element e as the skeleton feels it (Bishop's Sw pw), in the law's pressure
# measure (Kirchhoff for Hencky: J·Sw pw)
@inline function pore_law(law, pore, e2n, geo::Geometry{T2,NN}, e, q, J, ret::Retention=Saturated()) where {T2,NN}
    Pw = SVector{3,T2}(pore[e2n[1, e]], pore[e2n[2, e]], pore[e2n[3, e]])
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
function hydro_residual!(r::AbstractVector{T2}, B, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, mx, J, pw, pwn, Jn, Δt::T2,
                         g::SVector{2,T2}) where {T2,NN,NQ}
    mesh = B.mesh
    darcy_residual!(r, mesh, geo, d, pw, pwn, Δt, g)
    W = p1_weights(Val(NN), T2)
    for e ∈ axes(mesh.e2n, 2)
        re = zero(SVector{3,T2})
        for q ∈ 1:NQ
            ret = d.retention
            pf  = pore_law(B.law, pw, mesh.e2n, geo, e, q, J[q, e], ret)
            pfn = pore_law(B.law, pwn, mesh.e2n, geo, e, q, Jn[q, e], ret)
            Sw  = saturation(ret, dot(W * geo.N[q], SVector{3,T2}(pw[mesh.e2n[1, e]], pw[mesh.e2n[2, e]],
                                                                 pw[mesh.e2n[3, e]])))
            re += W * geo.N[q] * (Sw * (((mx.ps[q, e] - mx.pn[q, e]) - (pf - pfn)) / B.cmp[q, e].Kc)) * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            r[mesh.e2n[a, e]] += re[a]
        end
    end
    for i ∈ eachindex(r)
        d.drained[i] && (r[i] = zero(T2))
    end
    return r
end

# the pore pressure's Jacobi diagonal and Gershgorin bound: storage n/Kw plus the skeleton's 1/K, and the flow;
# unsaturated, n (Sw/Kw + dSw/dpw) + Sw²/K and the flow's kr, linearised at `pw` (the step's start)
function hydro_operator(B, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, Δt::T2, pw; floor=nothing) where {T2,NN,NQ}
    mesh = B.mesh
    W  = p1_weights(Val(NN), T2)
    s  = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        A = zero(SMatrix{3,3,T2})
        P = SVector{3,T2}(pw[mesh.e2n[1, e]], pw[mesh.e2n[2, e]], pw[mesh.e2n[3, e]])
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            Sw, C  = saturation(d.retention, dot(Nh, P)), moisture_capacity(d.retention, dot(Nh, P))
            λ = d.k[q, e] / (d.ρw * T2(G0)) * relative_conductivity(d.retention, Sw)
            A += ((d.n[q, e] * (Sw * s + C) + Sw^2 / B.cmp[q, e].Kc) * Nh * Nh' + Δt * λ * Gh * Gh') * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            i = mesh.e2n[a, e]
            dg[i] += A[a, a]
            rs[i] += sum(abs, A[a, :])
        end
    end
    floor === nothing || (dg .= max.(dg, floor))
    λmax = zero(T2)
    for i ∈ eachindex(dg)
        if d.drained[i] || !(dg[i] > 0)
            dg[i] = one(T2)
        else
            λmax = max(λmax, rs[i] / dg[i])
        end
    end
    return dg, max(λmax, eps(T2))
end
# one field's damping from the Rayleigh quotient of its last update (dyrel!'s, per field)
function field_damping(a::T2, p, r, r₀, dg, Δτ::T2, c_damp::T2) where {T2}
    num, den = zero(T2), zero(T2)
    for i ∈ eachindex(p)
        Δx   = a * p[i]
        num += dot(Δx, r[i] - r₀[i])
        den += dot(Δx, dg[i] .* Δx)
    end
    c = den > 0 ? c_damp * T2(2) * sqrt(abs(num) / den) : zero(T2)
    return T2(2) * Δτ^2 / (T2(2) + c * Δτ), (T2(2) - c * Δτ) / (T2(2) + c * Δτ)
end

"""
    dyrel2!(u, p, res!, ru, rp, dgu, dgp, λu, λp, nu, np; tol, itmax, c_cfl=0.98, c_damp=0.9, ncheck=10,
            λu_update=nothing, λp_update=nothing, nλ=500, nλp=nλ, stop=nothing, nfloor=20000, floor=10, diverge=1e6,
            p_update=nothing, np_update=1) -> iterations

`dyrel!` for two fields relaxed together (Duretz et al. 2026, §7.2: the fluid pressure inside the DR iterations, each
field with its own pseudo-time step and damping): `res!(ru, rp, u, p)` evaluates both residuals at once, each field
moves with its own step `c_cfl·2/√λ` and its own damping from its own Rayleigh quotient; converged when both
`‖ru‖/nu` and `‖rp‖/np` are below `tol`. `λu_update(u)` re-measures the first field's spectrum every `nλ` iterations;
`λp_update(p)` likewise the second's, every `nλp` (it may also refresh `dgp` in place: the heat equation's preconditioner where the
latent heat makes it nonlinear, `solve_thermo!`). `stop(u)`, checked every `ncheck` iterations, ends the iteration when
true (as `dyrel!`'s: an iterate that inverted an element, a diverging residual).
A residual that is not finite, or grown `diverge` times beyond its first (1e6, a stated choice), is a `panic!`, unless
`stop(u)` ends the iteration first.
`p_update(p) -> (dgp, λp)`, if given, rebuilds the second field's diagonal and spectral bound at the iterate every
`np_update` (1) iterations (every 10 was too late: an unsaturated fluid: the conductivity grows ~1000-fold as the soil wets, and a bound from the
step's start let the pore pressure diverge within 3 iterations at an inflow; `consolidate!` keeps the diagonal at
least its value at the step's start, since a diagonal rebuilt where the soil dries shrinks with the vanishing moisture
capacity and conductivity, and the pore pressure then ran away to −1e9 Pa, felt by the skeleton through Bishop's
stress; a larger Jacobi diagonal is only slower, a stated choice). Also
accepted at a round-off floor (a stated choice): when the larger of the two relative residuals has not improved by
10% over `nfloor` iterations and is below `floor·tol`. Tang et al.'s cyclic box (2025, §4.3: E = 600 MPa, real water,
0.05 m cells) sat at `‖ru‖/nu` ≈ 1.75e-9 for 140k iterations in its first step, where the gravity just ramped on is a
small external force against internal forces made of large cancelling terms (effective stress, pore pressure, γ).
"""
function dyrel2!(u::AbstractVector, p::AbstractVector, res!, ru, rp, dgu, dgp, λu::T2, λp::T2, nu::T2, np::T2; tol::T2,
                 itmax::Int, c_cfl::T2=T2(0.98), c_damp::T2=T2(0.9), ncheck::Int=10, λu_update=nothing,
                 λp_update=nothing, nλ::Int=500, nλp::Int=nλ, stop=nothing, nfloor::Int=20000, floor::T2=T2(10),
                 diverge::T2=T2(1.0e6), p_update=nothing, np_update::Int=1) where {T2}
    Δτu, Δτp = c_cfl * T2(2) / sqrt(λu), c_cfl * T2(2) / sqrt(λp)
    pu, pp   = zero(u), zero(p)
    ru₀, rp₀ = similar(ru), similar(rp)
    au, bu, ap, bp = Δτu^2, one(T2), Δτp^2, one(T2)
    it = 0
    best, since = T2(Inf), 0                         # the round-off floor's watch
    e₀ = T2(NaN)                                     # the first residual, the divergence's scale
    while true
        res!(ru, rp, u, p)
        eu = sqrt(sum(y -> sum(abs2, y), ru)) / nu
        ep = sqrt(sum(abs2, rp)) / np
        (eu < tol && ep < tol) && break
        e = max(eu, ep)
        isnan(e₀) && isfinite(e) && (e₀ = e)
        if !isfinite(e) || e > diverge * e₀                  # the caller's stop first (a refused, retried step)
            stop !== nothing && stop(u) && break
        end
        isfinite(e) || panic!("dyrel2!: the residual is not finite after $it iterations (‖ru‖ $eu, ‖rp‖ $ep): an " *
                              "element inverted or the iterations diverged")
        e > diverge * e₀ && panic!("dyrel2!: the residual grew $(round(e / e₀, sigdigits=3)) times its start after " *
                                   "$it iterations (‖ru‖ $eu, ‖rp‖ $ep): the iterations diverge")
        if e < T2(0.9) * best
            best, since = e, it
        elseif it - since ≥ nfloor && best < floor * tol
            @debug "dyrel2!: accepted at a round-off floor after $it iterations (‖ru‖ $eu, ‖rp‖ $ep)"
            break
        end
        it ≥ itmax && (@warn "dyrel2!: no convergence after $itmax iterations (‖ru‖ $eu, ‖rp‖ $ep)"; break)
        if λu_update !== nothing && it > 0 && it % nλ == 0
            Δτu = c_cfl * T2(2) / sqrt(λu_update(u))
            au, bu = Δτu^2, one(T2)
            res!(ru, rp, u, p)
        end
        if λp_update !== nothing && it > 0 && it % nλp == 0
            Δτp = c_cfl * T2(2) / sqrt(λp_update(p))
        end
        if p_update !== nothing && it > 0 && it % np_update == 0   # the second field's operator at the iterate
            dgn, λp = p_update(p)
            for i ∈ eachindex(pp)                          # the momentum kept in the new scaling
                pp[i] *= dgp[i] / dgn[i]
            end
            copyto!(dgp, dgn)
            Δτn = c_cfl * T2(2) / sqrt(λp)
            ap, Δτp = ap * (Δτn / Δτp)^2, Δτn
        end
        if it > 0 && it % ncheck == 0
            stop !== nothing && stop(u) && break
            au, bu = field_damping(au, pu, ru, ru₀, dgu, Δτu, c_damp)
            ap, bp = field_damping(ap, pp, rp, rp₀, dgp, Δτp, c_damp)
        end
        copyto!(ru₀, ru); copyto!(rp₀, rp)
        for i ∈ eachindex(u)
            pu[i] = bu * pu[i] + ru[i] ./ dgu[i]
            u[i] += au * pu[i]
        end
        for i ∈ eachindex(p)
            pp[i] = bp * pp[i] + rp[i] / dgp[i]
            p[i] += ap * pp[i]
        end
        it += 1
    end
    return it
end

"""
    hydro_penalty(B, d, dynamic) -> γ

The Powell–Hestenes penalty of `consolidate!`, measured, a stated choice (as `relax!`'s `10 G_max`). The outer loop's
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
function hydro_penalty(B::Body{T2}, d::Darcy{T2}, dynamic::Bool) where {T2}
    M = maximum(c -> c.Kc + T2(4 / 3) * c.Gc, B.cmp)
    (dynamic && isfinite(d.Kw)) || return T2(2) * M
    γ = T2(10) * maximum(c -> c.Gc, B.cmp)
    for e ∈ axes(d.n, 2), q ∈ axes(d.n, 1)
        γ = max(γ, T2(10) * (B.cmp[q, e].Kc + d.Kw / d.n[q, e]))
    end
    return γ
end

# the water a step's saturation change brings into the mixture, ρ₀ += ρw n J (Sw − Swn) per reference volume (ρ = ρ₀/J):
# the mixture's density (1 − n)ρs + n Sw ρw follows the saturation, one step late in the momentum (a stated choice). The
# water a porosity change brings is not counted, as in the saturated body, whose density is constant.
function gain_water!(B::Body{T2}, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, pwn, pw, J) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    for e ∈ axes(B.ρ₀, 2), q ∈ 1:NQ
        Nh = W * geo.N[q]
        v  = (B.mesh.e2n[1, e], B.mesh.e2n[2, e], B.mesh.e2n[3, e])
        p  = dot(Nh, SVector{3,T2}(pw[v[1]], pw[v[2]], pw[v[3]]))
        pn = dot(Nh, SVector{3,T2}(pwn[v[1]], pwn[v[2]], pwn[v[3]]))
        B.ρ₀[q, e] += d.ρw * d.n[q, e] * J[q, e] * (saturation(d.retention, p) - saturation(d.retention, pn))
    end
    return B
end

"""
    consolidate!(B, fluid; t_end, Δt, G=0, force=nothing, ramp=0, load=nothing, dynamic=false, θ₁=0.6, θ₂=0.6,
                 plastic=false, γ=nothing, tol=1e-9, tol_c=1e-9, outer_max=200, itmax=1_000_000, after=nothing, progress=show_progress()) -> Vector{Int}

Quasi-static consolidation of the saturated body `B` (a mixed element, `T7Element` or `T7StraightElement`) with its
pore fluid `fluid` (a `Darcy`, or a function of the body returning one, called at each step: the porosity follows the
volume change, a remeshed body needs its own), its pore pressure `B.pw` [Pa] on the vertices, from time 0 to `t_end`
in steps of `Δt`, each by backward Euler. Three fields, as Duretz et al. (2026, §7.2): the displacement, the total pressure (the mixed
formulation's element pressure, P1disc, a Powell–Hestenes variable with penalty `γ`, default `hydro_penalty`)
and the pore pressure; within each Powell–Hestenes iteration the displacement and the pore pressure are relaxed
together by `dyrel2!` (the momentum with the total stress, `residual!`'s `mixed` and `pore`; the fluid mass balance with
the skeleton's volume change written through its volumetric law at the augmented pressure `p*`, `hydro_residual!`, so
that both see the same pressure), then the total pressure updated, until the element continuity residual
`max|Π(pₜ − π)/K| < tol_c`. The load: gravity `G` and the nodal forces `force`
(by default the groups', `node_force`), ramped linearly over `ramp` seconds (0: in the first step, Terzaghi's step
load), then held; the forces scaled instead by `load(t)` if given (a function of time: a cyclic load), gravity still
ramped (Tang et al.'s cyclic test: gravity over 0.1 s, then the cyclic load). With `dynamic`, the mixture's
inertia (u–p: the fluid's relative acceleration neglected, Zienkiewicz's low-frequency form): each step is one of the
θ-scheme's (`Dynamic`, as `run!`), its internal force at the start the total one (with `B.pw`), `B.v` updated as
`relax!` does; the fluid's mass balance stays backward Euler. `θ = 0.6`, not `run!`'s ½: with ½ the trapezoidal
momentum and the backward-Euler fluid balance grew a step-to-step oscillation (Liu et al.'s column, from ~0.3 s to
1 MPa at 0.53 s under a 1 kPa load); 0.55 and 0.6 are stable and agree to 0.4% (Δt = 1 ms too), a stated choice
(Zienkiewicz et al.'s u–p schemes are unconditionally stable for θ ≥ ½, a value above ½ damping the spurious modes). Biot coefficient 1, incompressible grains. Unsaturated where `pw < 0` if the fluid's
`retention` is not `Saturated` (`retention.jl`): Bishop's stress `σ' − Sw pw I` (the total pressure's pore part
`Sw pw`), the fluid's storage `n ΔSw`, its conductivity `k kr(Sw)` and the skeleton's volume change weighted by `Sw`
(Liu et al. 2024, Eq 11; Yamaguchi et al. 2023, Eq 4); the mixture's density follows the water gained (`gain_water!`).
With `plastic`, the return map on
the effective stress (`residual!`): Popov et al.'s trial-pressure scheme makes the total pressure `mixed.π` the trial
one, so the fluid's volume change `−[(P − Pₙ) − (pf − pfₙ)]/K` includes the plastic part (their Eq 31). `after(B,
(; step, t))` after each step (`record_frames` is one). Returns the DR iterations of each step (summed over its
Powell–Hestenes iterations).
"""
function consolidate!(B::Body{T2}, fluid; t_end::Real, Δt::Real, G::Real=0, force=nothing, ramp::Real=0,
                      load=nothing, dynamic::Bool=false, θ₁::Real=0.6, θ₂::Real=0.6, plastic::Bool=false, γ=nothing, tol::Real=1.0e-9, tol_c::Real=1.0e-9, outer_max::Int=200,
                      itmax::Int=1_000_000, after=nothing, progress::Bool=show_progress()) where {T2}
    has_pressure(B.mesh.element) ||
        throw(ArgumentError("consolidate!: the total pressure needs a mixed element (T7Element, T7StraightElement), not $(B.mesh.element)"))
    F   = something(force, node_force(B))
    its = Int[]
    t   = zero(T2)
    isnothing(after) || after(B, (; step=0, t))
    bar = progress_bar("consolidate!", progress)
    while time_left(t, t_end, Δt)                           # no sliver step from a rounding remainder (its pressure
                                                             # system has neither flow nor projection: singular)
        d    = fluid isa Darcy ? fluid : fluid(B)
        γm   = γ === nothing ? hydro_penalty(B, d, dynamic) : T2(γ)
        pw   = B.pw
        for i ∈ eachindex(pw)
            d.drained[i] && (pw[i] = d.held[i])
        end
        dt   = min(T2(Δt), T2(t_end) - t)
        fg   = ramp > 0 ? min((t + dt) / T2(ramp), one(T2)) : one(T2)
        f    = load !== nothing ? T2(load(t + dt)) : fg
        g    = SVector(zero(T2), -T2(G) * fg)
        geo  = Geometry(B.mesh)
        e2n  = B.mesh.e2n
        ϵ, τ, ϵp, J = copy(B.ϵ), copy(B.τ), copy(B.ϵp), copy(B.J)
        Δu   = zeros(SVector{2,T2}, length(B.mesh.x))
        pwn  = copy(pw)
        x    = copy(pw)
        ret  = d.retention
        π0   = [law_pressure(B.law, B.τ[q, e], B.J[q, e]) + pore_law(B.law, pwn, e2n, geo, e, q, B.J[q, e], ret)
                for q ∈ axes(B.τ, 1), e ∈ axes(B.τ, 2)]       # the total pressure at the step's start
        mx   = Mixed(π0, γm, similar(π0), similar(π0), copy(π0))
        Fs   = f .* F
        ru, rp = similar(Δu), similar(x)
        work = residual_work(geo, size(e2n, 2))
        dyn  = nothing
        if dynamic                                           # the step's start: velocities, the total internal force
            fₙ = zeros(SVector{2,T2}, length(Δu))
            T2(θ₁) < 1 && (residual!(fₙ, B, geo, zero(Δu), zero(SVector{2,T2}), copy(B.ϵ), copy(B.τ), copy(B.ϵp),
                                     copy(B.J); pore=pwn, retention=ret); fₙ .= .-fₙ)
            dyn = Dynamic{T2}(dt, T2(θ₁), T2(θ₂), copy(B.v), fₙ)
        end
        resu! = (r, u, p) -> residual!(r, B, geo, u, g, ϵ, τ, ϵp, J; plastic, work, force=Fs, pore=p, mixed=mx, dynamic=dyn,
                                       retention=ret)
        res!  = (ru, rp, u, p) -> (resu!(ru, u, p); hydro_residual!(rp, B, geo, d, mx, J, p, pwn, B.J, dt, g))
        dgu, _  = stiffness_estimate(B, geo; γ=γm, dynamic=dyn)
        dgp, λp = hydro_operator(B, geo, d, dt, pwn)
        h    = sqrt(sum(geo.dΩ) / size(geo.dΩ, 2))
        v    = power_start(SVector{2,T2}, length(Δu))
        λu   = u -> T2(1.2) * power_λmax(u, (r, y) -> resu!(r, y, x), dgu, h; start=v)
        it, outer = 0, 0
        while true
            res!(ru, rp, Δu, x)
            nu = max(external_norm(B, geo, g; force=Fs), sqrt(sum(y -> sum(abs2, y), ru)))
            iszero(nu) && (nu = one(T2))
            M̄  = sum(c -> c.Kc + T2(4 / 3) * c.Gc, B.cmp) / length(B.cmp)
            np = max(sqrt(sum(abs2, rp)), nu * h / M̄)        # the pore pressure's scale: its start, or the volume change
                                                             # the load can cause, ‖f‖ h/M [m²] (a stated choice)
            dgp₀ = copy(dgp)                                 # unsaturated: the diagonal at the iterate, never below
            it += dyrel2!(Δu, x, res!, ru, rp, dgu, dgp, λu(Δu), λp, nu, np; tol=T2(tol), itmax, λu_update=λu,
                          p_update=ret isa Saturated ? nothing : (p -> hydro_operator(B, geo, d, dt, p; floor=dgp₀)))
            res!(ru, rp, Δu, x)                              # the converged iterate's trial pressures
            outer += 1
            rc = zero(T2)                                    # the continuity error Π(pₜ − π)/K, before the update: not
            NQ = size(mx.π, 1)                               # (pₜ − p*)/K = (pₜ − π)/(K + γ), which a large γ hides
            for e ∈ axes(mx.π, 2)
                c  = project_p1(geo, e, ntuple(q -> (mx.pt[q, e] - mx.π[q, e]) / B.cmp[q, e].Kc, Val(NQ)))
                rc = max(rc, maximum(abs, c))
            end
            copyto!(mx.π, mx.ps)
            rc < tol_c && break
            outer ≥ outer_max && (@warn "consolidate!: max|r_c| = $rc after $outer_max outer iterations"; break)
        end
        ret isa Saturated || gain_water!(B, geo, d, pwn, x, J)  # the mixture's density: the water the step gained
        copyto!(B.ϵ, ϵ); copyto!(B.τ, τ); copyto!(B.ϵp, ϵp); copyto!(B.J, J)
        if dyn !== nothing                                   # vₙ₊₁ = (Δu/Δt − (1 − θ₂)vₙ)/θ₂ (Zhang et al. Eq 9)
            for n ∈ eachindex(B.v)
                B.v[n] = ((Δu[n] / dt - (one(T2) - dyn.θ₂) * dyn.v[n]) / dyn.θ₂) .* .!B.fixed[n]
            end
        else                                                 # quasi-static: the step's rate (relax!'s rule)
            quasistatic_velocity!(B, Δu, dt)
        end
        B.mesh.x .+= Δu
        straighten!(B.mesh)
        B.u .+= Δu
        B.pw .= x
        t += dt
        push!(its, it)
        progress!(bar, t / T2(t_end), ["iteration" => "relax $it, PH $outer", "step" => length(its),
                                       "t" => "$(round(t, sigdigits=4)) s"])
        isnothing(after) || after(B, (; step=length(its), t))
    end
    progress_done!(bar)
    return its
end
