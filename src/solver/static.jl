export Body, relax!, load!

"""
    Body{T2,CM,EL,R,FX}

A solid discretised by T7 triangles, its state stored at the quadrature points, solved quasi-statically in load steps
(updated Lagrangian: each step's configuration is the reference of the next).

# Fields
- `mesh ::TriMesh{T2}`: the current configuration.
- `ref ::ReferenceElement`: the T7 reference element (shape functions, 7-point rule).
- `ϵ ::Matrix{LogarithmicStrain{T2}}`: the elastic strain at each quadrature point, `NQ × elements`.
- `τ ::Matrix{KirchhoffStress{T2}}`: the Kirchhoff stress [Pa].
- `ϵp ::Matrix{T2}`: the equivalent plastic strain.
- `J ::Matrix{T2}`: `det F`, from the initial configuration.
- `ρ₀ ::Matrix{T2}`: the initial density [kg/m³].
- `cmp ::Matrix{CM}`: the constitutive model (moduli, strength).
- `law ::EL`: the elastic law (`HenckySolid()`; the hypoelastic law is untested here).
- `fixed ::Vector{SVector{2,Bool}}`: per node, whether each displacement component is held at zero.
- `u ::Vector{SVector{2,T2}}`: the total displacement of each node [m].
- `fixity ::FX`: `x -> SVector{2,Bool}`, a node's fixed components from its position; applied again after a remesh.

Mutable: a remesh (`remesh!`) replaces the mesh and the quadrature-point arrays. `T2` is the float type, `CM` the
constitutive model's type, `EL` the elastic law's, `R` the reference element's, `FX` the fixity function's.

# Constructors
- `Body(mesh, model, ρ₀; law=HenckySolid(), fixed=x -> SVector(false, false))`: `model` and `ρ₀` are values, or
  functions of a quadrature point's position (zones); `fixed(x)` gives a node's fixed components.
"""
mutable struct Body{T2,CM,EL,R,FX}
    mesh  ::TriMesh{T2}
    ref   ::R
    ϵ     ::Matrix{LogarithmicStrain{T2}}
    τ     ::Matrix{KirchhoffStress{T2}}
    ϵp    ::Matrix{T2}
    J     ::Matrix{T2}
    ρ₀    ::Matrix{T2}
    cmp   ::Matrix{CM}
    law   ::EL
    fixed ::Vector{SVector{2,Bool}}
    u     ::Vector{SVector{2,T2}}
    fixity::FX
end

function Body(mesh::TriMesh{T2}, model, ρ₀; law=HenckySolid(), fixed=x -> SVector(false, false)) where {T2}
    ref  = ReferenceElement(QuadraticElement{2,7,T2})
    geo  = Geometry(mesh, ref)
    function at(v, x)
        return v isa Function ? v(x) : v
    end
    cmp  = [at(model, x) for x ∈ geo.xq]
    ρ    = T2[at(ρ₀, x) for x ∈ geo.xq]
    sz   = size(geo.dΩ)
    ϵ    = fill(zero(LogarithmicStrain{T2}), sz)
    τ    = fill(zero(KirchhoffStress{T2}), sz)
    fx   = SVector{2,Bool}[fixed(x) for x ∈ mesh.x]
    return Body(mesh, ref, ϵ, τ, zeros(T2, sz), ones(T2, sz), ρ, cmp, law, fx, zeros(SVector{2,T2}, length(mesh.x)), fixed)
end

"""
    residual!(r, B, geo, Δu, g, ϵ, τ, ϵp, J; plastic=false, inverted=Ref(false), π=nothing, γ=Inf) -> r

The out-of-balance force `r = fᵉˣᵗ − fⁱⁿᵗ` of each node for the displacement increment `Δu` over the load step, on the
step's start configuration `geo`. At each quadrature point: `ΔF = I + Σₐ Δuₐ ⊗ ∇Nₐ`, the elastic step from the step's
start (`elastic_step`: the Hencky push-forward of the stored strain) and, if `plastic`, the return map from the step's
plastic strain (`plastic_step`), written into `ϵ`, `τ`, `ϵp` and `J` (`det F`); `fⁱⁿᵗₐ = ∫ P̂ ∇Nₐ dΩ` with the relative
first Piola–Kirchhoff stress `P̂ = τ ΔF⁻ᵀ / Jₙ` (as SPHlasm and ElastoPlasm's `dr_fint`), `fᵉˣᵗₐ = ∫ ρ g Nₐ dΩ` with
`ρ = ρ₀/Jₙ`. Components held fixed get `r = 0`. If `Δu` inverts a quadrature point (`det ΔF ≤ 0`, where the Hencky
strain has no logarithm), `inverted[]` is set and `r` is NaN: the increment is too large for the step's start mesh.
With `π` (`NQ × elements`, linear in each element), the mixed formulation: the stress's pressure is the element's
`mixed_pressure` for `π` and the penalty `γ` instead of the elastic law's.
"""
function residual!(r::Vector{SVector{2,T2}}, B::Body{T2}, geo::Geometry{T2,NQ}, Δu, g::SVector{2,T2}, ϵ, τ, ϵp, J;
                   plastic::Bool=false, inverted::Base.RefValue{Bool}=Ref(false), π=nothing, γ::Real=Inf) where {T2,NQ}
    e2n = B.mesh.e2n
    ne  = size(e2n, 2)
    fe  = Matrix{SVector{2,T2}}(undef, 7, ne)
    bad = zeros(Bool, ne)
    Threads.@threads for e ∈ 1:ne
        f = zero(SMatrix{7,2,T2,14})
        U  = SMatrix{7,2,T2,14}(ntuple(k -> Δu[e2n[(k - 1) % 7 + 1, e]][(k - 1) ÷ 7 + 1], Val(14)))
        ΔFs = ntuple(q -> SMatrix{2,2,T2}(I) + U' * geo.∇N[q, e], Val(NQ))
        for q ∈ 1:NQ                                         # the state at each point
            ΔF = ΔFs[q]
            Jₙ = B.J[q, e]
            if !(det(ΔF) > 0)
                bad[e] = true
                break
            end
            ϵq, τq = elastic_step(B.law, ΔF, B.ϵ[q, e], B.τ[q, e], B.cmp[q, e], Jₙ)
            ϵpq    = B.ϵp[q, e]
            if plastic
                ϵq, τq, ϵpq = plastic_step(B.law, ϵq, τq, B.ϵp[q, e], B.cmp[q, e], Jₙ * det(ΔF))
            end
            ϵ[q, e], τ[q, e], ϵp[q, e], J[q, e] = ϵq, τq, ϵpq, Jₙ * det(ΔF)
        end
        bad[e] && continue
        if π !== nothing                                     # mixed: the element's pressure, P1disc (`mixed_pressure`)
            pe = mixed_pressure(geo, e, ntuple(q -> π[q, e], Val(NQ)), ntuple(q -> ϵ[q, e].vol, Val(NQ)),
                                ntuple(q -> B.cmp[q, e].Kc, Val(NQ)), T2(γ))
            for q ∈ 1:NQ
                τ[q, e] = KirchhoffStress(pe[q], τ[q, e].dev)
            end
        end
        for q ∈ 1:NQ                                         # the element's forces
            Jₙ = B.J[q, e]
            P̂  = get_tensor(τ[q, e], Val(2)) * inv(ΔFs[q])' / Jₙ
            ρ  = B.ρ₀[q, e] / Jₙ
            f += (geo.N[q] * (ρ * g)' - geo.∇N[q, e] * P̂') * geo.dΩ[q, e]
        end
        for a ∈ 1:7
            fe[a, e] = SVector(f[a, 1], f[a, 2])
        end
    end
    inverted[] = any(bad)
    if inverted[]
        fill!(r, SVector{2,T2}(NaN, NaN))
        return r
    end
    fill!(r, zero(SVector{2,T2}))
    for e ∈ 1:ne, a ∈ 1:7
        n     = e2n[a, e]
        r[n] += fe[a, e]
    end
    for n ∈ eachindex(r)
        r[n] = r[n] .* .!B.fixed[n]
    end
    return r
end

"""
    mixed_pressure(geo, e, π, θ, K, γ) -> NTuple{NQ,T2}

The Kirchhoff pressure (positive in compression) at element `e`'s quadrature points in the mixed formulation's inner
solve: the L2 projection onto the linear functions of the element (P1disc, `project_p1`) of SPHlasm's implicit
Powell–Hestenes pressure `(π − γθ)/(1 + γ/K)` (`augmented_pressure` there), `θ = ln Jₑ` the elastic volumetric strain,
`π` the element's pressure unknown. At the outer fixed point `π = Π(−Kθ)` (`K` constant in the element): the mixed T7/P1disc
element, Crouzeix & Raviart's stable pair (P2 plus bubble / discontinuous P1; Crouzeix & Raviart 1973, RAIRO R-3:33; LBB-stable, as Popov et al. 2025,
GMD 18:7035, use it for nearly incompressible plasticity), for any `γ`. `γ = Inf` gives that element in one solve (`p = Π(−Kθ)`), with the conditioning of the displacement form.
"""
function mixed_pressure(geo::Geometry{T2,NQ}, e::Int, π::NTuple{NQ,T2}, θ::NTuple{NQ,T2}, K::NTuple{NQ,T2}, γ::T2) where {T2,NQ}
    s = ntuple(q -> isinf(γ) ? -K[q] * θ[q] : (π[q] - γ * θ[q]) / (one(T2) + γ / K[q]), Val(NQ))
    return project_p1(geo, e, s)
end

"""
    p1_fit(geo, e, V) -> (C, xc)

The least-squares fit, weighted by `dΩ`, of the quadrature-point values `V` (`NQ × fields`, a matrix or one column as
an `SVector{NQ}`) of element `e` by linear functions `c₁ + c₂(x − x_c) + c₃(z − z_c)` about the element's centroid
`x_c`: the coefficients `C` (`3 × fields`) and `x_c`. The L2 projection onto P1 (the 7-point rule integrates the
products exactly); used by the mixed pressure (`project_p1`) and the remesh's state mapping (`remesh!`).
"""
function p1_fit(geo::Geometry{T2,NQ}, e::Int, V) where {T2,NQ}
    w  = SVector{NQ,T2}(ntuple(q -> geo.dΩ[q, e], Val(NQ)))
    xc = sum(q -> w[q] * geo.xq[q, e], 1:NQ) / sum(w)
    A  = SMatrix{NQ,3,T2}(ntuple(k -> k ≤ NQ ? one(T2) : geo.xq[(k - 1) % NQ + 1, e][(k - 1) ÷ NQ] - xc[(k - 1) ÷ NQ], Val(3NQ)))
    W  = Diagonal(w)
    return (A' * W * A) \ (A' * W * V), xc
end

"""
    project_p1(geo, e, s) -> NTuple{NQ,T2}

The L2 projection of element `e`'s quadrature-point values `s` onto its linear functions (`p1_fit`), evaluated at the
quadrature points.
"""
function project_p1(geo::Geometry{T2,NQ}, e::Int, s::NTuple{NQ,T2}) where {T2,NQ}
    c, xc = p1_fit(geo, e, SVector{NQ,T2}(s))
    return ntuple(q -> c[1] + c[2] * (geo.xq[q, e][1] - xc[1]) + c[3] * (geo.xq[q, e][2] - xc[2]), Val(NQ))
end

"""
    stiffness_estimate(B, geo) -> (dg, rs)

The diagonal `dg` and the absolute row sums `rs` of the small-strain elastic stiffness on `geo`, per node and component
(the element stiffness `Σ_q Bᵀ C B dΩ`, plane strain, with the quadrature points' `K`, `G`; the row sums element by
element, so an upper bound). `dg` is
the dynamic relaxation's Jacobi preconditioner, `max(rs/dg)` its Gershgorin bound on `λmax(M⁻¹K)` (Duretz et al. 2026,
Eq 20). Exact for the linear elastic tangent at rest; the nonlinear tangent is followed by re-measuring λmax
(`solve!`). A component held fixed gets `dg = 1`, `rs = 0`. With a finite `γ`, the bulk modulus is the mixed inner
solve's `Kγ/(K + γ)` (`mixed_pressure`), taken pointwise: the projection only lowers the stiffness, so the row sums
stay a bound.
"""
function stiffness_estimate(B::Body{T2}, geo::Geometry{T2,NQ}; γ::Real=Inf) where {T2,NQ}
    e2n = B.mesh.e2n
    nn  = length(B.mesh.x)
    dg  = zeros(SVector{2,T2}, nn)
    rs  = zeros(SVector{2,T2}, nn)
    for e ∈ axes(e2n, 2)
        Ke = zero(SMatrix{14,14,T2,196})                     # dofs: u_x of nodes 1–7, then u_z
        for q ∈ 1:NQ
            c  = B.cmp[q, e]
            K  = isinf(γ) ? c.Kc : c.Kc * T2(γ) / (c.Kc + T2(γ))   # the mixed inner solve's volumetric stiffness
            M, λ, G = K + T2(4.0) / 3 * c.Gc, K - T2(2.0) / 3 * c.Gc, c.Gc
            C  = SMatrix{3,3,T2}(M, λ, 0, λ, M, 0, 0, 0, G)  # (ϵxx, ϵzz, γxz) → (σxx, σzz, σxz)
            ∂x, ∂z = geo.∇N[q, e][:, 1], geo.∇N[q, e][:, 2]
            Bq = vcat(hcat(∂x', zero(∂z')), hcat(zero(∂x'), ∂z'), hcat(∂z', ∂x'))
            Ke += Bq' * C * Bq * geo.dΩ[q, e]
        end
        for a ∈ 1:7
            n      = e2n[a, e]
            dg[n] += SVector(Ke[a, a], Ke[7 + a, 7 + a])
            rs[n] += SVector(sum(abs, Ke[a, :]), sum(abs, Ke[7 + a, :]))
        end
    end
    for n ∈ 1:nn
        fx    = B.fixed[n]
        dg[n] = SVector(fx[1] ? one(T2) : dg[n][1], fx[2] ? one(T2) : dg[n][2])
        rs[n] = rs[n] .* .!fx
    end
    return dg, rs
end

"""
    solve!(Δu, B, geo, g, ϵ, τ, ϵp, J; tol=1e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500,
           λmax_safety=1.2, plastic=false, inverted=Ref(false), π=nothing, γ=Inf) -> Int

Iterate the load step's displacement increment `Δu` until `‖r‖/‖fᵉˣᵗ‖ < tol` by Duretz et al.'s dynamic relaxation
(`dyrel!`, copied from SPHlasm): Jacobi preconditioner `dg` (`stiffness_estimate`), the pseudo-time step from `λmax`,
the smaller of the Gershgorin bound and `λmax_safety` times a power iteration (`power_λmax`), measured again every
`nλ` iterations at the current `Δu`, as Duretz et al. re-evaluate it for plasticity (§7.3; SPHlasm's plastic steps
stalled with a fixed one). Returns the number of iterations; stops early with `inverted[]` set if an iterate inverts a
quadrature point (`residual!`). With `π`, the mixed formulation's inner solve at that pressure (`residual!`).
"""
function solve!(Δu::Vector{SVector{2,T2}}, B::Body{T2}, geo::Geometry{T2}, g::SVector{2,T2}, ϵ, τ, ϵp, J;
                tol::Real=1.0e-9, itmax::Int=1_000_000, c_cfl::Real=0.98, c_damp::Real=0.9, ncheck::Int=10, nλ::Int=500,
                λmax_safety::Real=1.2, plastic::Bool=false, inverted::Base.RefValue{Bool}=Ref(false), π=nothing,
                γ::Real=Inf) where {T2}
    dg, rs = stiffness_estimate(B, geo; γ=π === nothing ? Inf : γ)
    nn     = length(Δu)
    r      = similar(Δu)
    nf     = external_norm(B, geo, g)
    h      = sqrt(sum(geo.dΩ) / size(geo.dΩ, 2))             # a typical element size, for power_λmax's finite difference
    res!   = (r, x) -> residual!(r, B, geo, x, g, ϵ, τ, ϵp, J; plastic, inverted, π, γ)
    λg     = maximum(n -> maximum(rs[n] ./ dg[n]), 1:nn)
    v      = [SVector{2,T2}(sin(T2(1.3) * n + 1), sin(T2(1.3) * n + 2)) for n ∈ 1:nn]
    λnow   = x -> min(λg, T2(λmax_safety) * power_λmax(x, res!, dg, h; start=v))
    return dyrel!(Δu, res!, r, dg, λnow(Δu), nf; tol=T2(tol), itmax, c_cfl=T2(c_cfl), c_damp=T2(c_damp), ncheck,
                  name="solve!", λmax_update=λnow, nλ, stop=x -> inverted[])
end

# ‖fᵉˣᵗ‖ over the free components, the residual's scale
function external_norm(B::Body{T2}, geo::Geometry{T2,NQ}, g::SVector{2,T2}) where {T2,NQ}
    f = zeros(SVector{2,T2}, length(B.mesh.x))
    for e ∈ axes(B.mesh.e2n, 2), q ∈ 1:NQ
        ρ = B.ρ₀[q, e] / B.J[q, e]
        for a ∈ 1:7
            n     = B.mesh.e2n[a, e]
            f[n] += geo.N[q][a] * ρ * g * geo.dΩ[q, e]
        end
    end
    return sqrt(sum(n -> sum(abs2, f[n] .* .!B.fixed[n]), eachindex(f)))
end

"""
    relax!(B, g; mixed=false, γ=nothing, tol_c=1e-9, outer_max=200, kwargs...) -> (iterations, accepted, outer)

Solve one load step under gravity `g` (`solve!`, `kwargs` passed on) and accept it: the state at the quadrature points,
the nodes moved by `Δu` (the step's end is the next step's reference), `B.u` accumulated. Not accepted, `B` unchanged,
if an iterate inverted a quadrature point (the increment too large for the step's start mesh) or the iteration did not
converge within `itmax`.

With `mixed`, the T7/P1disc mixed formulation (`mixed_pressure`): the Kirchhoff pressure `π`, linear in each element, is
an unknown, starting from the step's start; Powell–Hestenes iterations around the DR solve (Duretz et al. 2026,
Algorithm 1, as SPHlasm's `relax_mixed!`): `solve!` the displacement at `π`, then `π ←` the inner solve's pressure,
until the projected continuity residual `max|Π(−θ − π/K)| < tol_c` (`θ = ln Jₑ`). `γ` defaults to `10G` (SPHlasm's
choice). Hencky only (`θ` is its elastic strain's trace), and a pressure-independent yield surface (von Mises): the
return map runs before the pressure is replaced. `iterations` sums the inner DR iterations; `outer` counts the
Powell–Hestenes iterations (1 without `mixed`).
"""
function relax!(B::Body{T2}, g::SVector{2,T2}; mixed::Bool=false, γ=nothing, tol_c::Real=1.0e-9, outer_max::Int=200,
                kwargs...) where {T2}
    geo     = Geometry(B.mesh, B.ref)
    Δu      = zeros(SVector{2,T2}, length(B.mesh.x))
    ϵ, τ, ϵp, J = copy(B.ϵ), copy(B.τ), copy(B.ϵp), copy(B.J)
    inv     = Ref(false)
    itmax   = get(kwargs, :itmax, 1_000_000)
    plastic = get(kwargs, :plastic, false)
    r       = similar(Δu)
    if mixed
        B.law isa HenckySolid || throw(ArgumentError("relax!: the mixed formulation needs the Hencky law"))
        all(c -> c isa VonMises, B.cmp) || !plastic ||
            throw(ArgumentError("relax!: the mixed formulation replaces the pressure after the return map: von Mises only"))
    end
    γm = !mixed ? T2(Inf) : γ === nothing ? T2(10.0) * maximum(c -> c.Gc, B.cmp) : T2(γ)
    π  = mixed ? [B.τ[i].p for i ∈ CartesianIndices(B.τ)] : nothing
    it, outer = 0, 0
    while true
        n   = solve!(Δu, B, geo, g, ϵ, τ, ϵp, J; inverted=inv, π, γ=γm, kwargs...)
        it += n
        (inv[] || n ≥ itmax) && return it, false, outer
        residual!(r, B, geo, Δu, g, ϵ, τ, ϵp, J; plastic, π, γ=γm)   # the state of Δu; mixed: its pressure updates π
        outer += 1
        mixed || break
        rc = zero(T2)
        for e ∈ axes(π, 2)
            c  = project_p1(geo, e, ntuple(q -> -ϵ[q, e].vol - τ[q, e].p / B.cmp[q, e].Kc, Val(size(π, 1))))
            rc = max(rc, maximum(abs, c))
        end
        for i ∈ eachindex(π)
            π[i] = τ[i].p
        end
        rc < tol_c && break
        outer ≥ outer_max && (@warn "relax!: max|r_c| = $rc after $outer_max outer iterations"; break)
    end
    copyto!(B.ϵ, ϵ); copyto!(B.τ, τ); copyto!(B.ϵp, ϵp); copyto!(B.J, J)
    B.mesh.x .+= Δu
    B.u      .+= Δu
    return it, true, outer
end

"""
    load!(B; G=9.81, lstps=10, split=8, remesh_angle=0, α=1.5, h=0, smooth=0.2, kwargs...) -> Vector{Int}

Self-weight in `lstps` uniform load steps, `g = (k/lstps)·G` downwards along z, as ElastoPlasm's
`elastoquasistatic!`; the iterations of each accepted step (`relax!`, `kwargs` passed on). Before each step, PFEM's
remesh (`remesh!`, with `α`, `h` the particles' initial spacing and `smooth`) when the smallest element angle is below
`remesh_angle` degrees (ESPFEM2D's criterion, 20° there; 0 = never, 90 = every step). A step that `relax!` does not
accept (an iterate inverted an element, or no convergence within `itmax`) is discarded and split in two, at most
`split` times in a row (then an `ErrorException`): near the collapse load a small load increment can slide material
by more than an element within one step on the step's start mesh. `mixed`, `γ`, `tol_c` (the mixed formulation) and the
solver's options pass through `kwargs` to `relax!`.
"""
function load!(B::Body{T2}; G::Real=9.81, lstps::Int=10, split::Int=8, remesh_angle::Real=0, α::Real=1.5, h::Real=0,
               smooth::Real=0.2, kwargs...) where {T2}
    remesh_angle > 0 && h ≤ 0 && throw(ArgumentError("load!: remeshing needs the particle spacing h"))
    targets = collect(T2, (1:lstps) ./ lstps)
    its     = Int[]
    done, depth = zero(T2), 0
    while !isempty(targets)
        f = first(targets)
        min_angle(B.mesh) < remesh_angle && remesh!(B; α, h, smooth)
        it, ok = relax!(B, SVector(zero(T2), -T2(G * f)); kwargs...)
        if ok
            push!(its, it)
            popfirst!(targets)
            done, depth = f, 0
        else
            depth ≥ split && error("load!: step to g = $(round(f * G, sigdigits=4)) not accepted after $split splits")
            @info "load!: step to g = $(round(f * G, sigdigits=4)) not accepted; split"
            pushfirst!(targets, (done + f) / 2)
            depth += 1
        end
    end
    return its
end
