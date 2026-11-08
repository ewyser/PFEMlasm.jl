export Dynamic, step!, run!, kinetic_energy, internal_force

"""
    Dynamic{T2}

One implicit time step of Zhang, Krabbenhøft, Pedroso, Lyamin, Sheng, Vicente da Silva & Wang's θ-scheme (2013, Comput
Geotech 54:133, §4.1, Eqs 6–9):

    ∇ᵀ[θ₁σₙ₊₁ + (1 − θ₁)σₙ] + b = ρ (vₙ₊₁ − vₙ)/Δt,     θ₂vₙ₊₁ + (1 − θ₂)vₙ = Δu/Δt,

solved for `Δu` as a static-like problem (their Eq 7, `ρ̃ = ρ/(θ₁θ₂)`) by the same dynamic relaxation as a load step
(`residual!`, `relax!`). Unconditionally stable for `θ₁, θ₂ ≥ ½`; `θ₁ = θ₂ = ½` is Newmark's average acceleration (no
numerical damping), `θ₁ = θ₂ = 1` backward Euler (strongly damping, as Wang & Lei 2023 and Sutcliffe et al. 2026 §2.2).

# Fields
- `Δt ::T2`: the time step [s].
- `θ₁ ::T2`, `θ₂ ::T2`: the scheme's parameters.
- `v ::Vector{SVector{2,T2}}`: each node's velocity at the step's start [m/s].
- `fₙ ::Vector{SVector{2,T2}}`: each node's internal force at the step's start [N/m] (`internal_force`), read only if
  `θ₁ < 1`; empty otherwise.
"""
struct Dynamic{T2}
    Δt ::T2
    θ₁ ::T2
    θ₂ ::T2
    v  ::Vector{SVector{2,T2}}
    fₙ ::Vector{SVector{2,T2}}
end

"""
    internal_force(B) -> Vector{SVector{2,T2}}

Each node's internal force `fⁱⁿᵗ = ∫ σ ∇ₓN dΩ` in the body's current state (its stored stress on its current mesh),
zero on fixed components: the residual at `Δu = 0` without gravity, with the sign changed.
"""
function internal_force(B::Body{T2}) where {T2}
    geo = Geometry(B.mesh)
    r   = zeros(SVector{2,T2}, length(B.mesh.x))
    residual!(r, B, geo, zero(r), zero(SVector{2,T2}), copy(B.ϵ), copy(B.τ), copy(B.ϵp), copy(B.J))
    return -r
end

"""
    kinetic_energy(B) -> T2

`½ vᵀMv` with the consistent mass on the current mesh [J/m].
"""
function kinetic_energy(B::Body{T2}) where {T2}
    geo = Geometry(B.mesh)
    e2n = B.mesh.e2n
    NN  = size(e2n, 1)
    E   = zero(T2)
    for e ∈ axes(e2n, 2)
        M = element_mass(B, geo, e)
        for a ∈ 1:NN, b ∈ 1:NN
            E += M[a, b] * dot(B.v[e2n[a, e]], B.v[e2n[b, e]])
        end
    end
    return E / 2
end

"""
    step!(B, g, Δt; θ₁=0.5, θ₂=0.5, admissible=nothing, kwargs...) -> (iterations, accepted, outer)

One implicit time step of length `Δt` under gravity `g` (`Dynamic`, `relax!`, `kwargs` passed on): the state accepted,
the nodes moved by `Δu`, `B.v` updated; `B` unchanged if not accepted.
"""
function step!(B::Body{T2}, g::SVector{2,T2}, Δt::Real; θ₁::Real=0.5, θ₂::Real=0.5, admissible=nothing,
               kwargs...) where {T2}
    fₙ  = θ₁ < 1 ? internal_force(B) : SVector{2,T2}[]
    dyn = Dynamic{T2}(T2(Δt), T2(θ₁), T2(θ₂), copy(B.v), fₙ)
    return relax!(B, g; dynamic=dyn, admissible, kwargs...)
end

"""
    run!(B; t_end, Δt, θ₁=0.5, θ₂=0.5, G=9.81, tg=0, t=0, adaptive=true, β=0.1, Δt_max=Δt, Δt_min=Δt/1024,
         monitor=SVector{2,Float64}[], remesh_angle=0, α=1.2, smooth=0.2, after=nothing, verbose=false, kwargs...)
        -> NamedTuple

Implicit dynamics from time `t` to `t_end` (`step!`, `kwargs` passed on to `relax!`): gravity `G` downwards, ramped
linearly over `tg` as ElastoPlasm's explicit solver ramps it (`get_spacetime`: `G·t/tg` until `tg`; `tg = 0` applies it
at once), evaluated at each step's end.

The step size: with `adaptive`, a step whose largest nodal increment exceeds `β` times the element size is refused and
halved (Wang & Lei 2023: the incremental displacement smaller than the element size; `β = 0.1` a stated choice), as is
one the solver does not accept (an element inverted, no convergence); after an accepted step with an increment below
`β/2` of it, `Δt` grows by 1.25, up to `Δt_max`; below `Δt_min`, an error. The element size is `√(2·mean area)`, a stated
choice. Without `adaptive`, `Δt` fixed and a refused step an error.

Before each step, a remesh (`remesh!`) when the smallest element angle is below `remesh_angle` degrees (0 = never), as
`load!`. `after(B, (; step, t))` is called on the initial state and after each step.

Returns the time series `(; t, Δt, iterations, kinetic, vmax, u)`: time [s], step [s], DR iterations, kinetic energy
[J/m], the largest node speed [m/s], and the displacement [m] of the vertex nearest each `monitor` point (one vector of
`SVector{2}` per point, found at the start and again after a remesh).
"""
function run!(B::Body{T2}; t_end::Real, Δt::Real, θ₁::Real=0.5, θ₂::Real=0.5, G::Real=9.81, tg::Real=0, t::Real=0,
              adaptive::Bool=true, β::Real=0.1, Δt_max::Real=Δt, Δt_min::Real=Δt / 1024,
              monitor=SVector{2,Float64}[], remesh_angle::Real=0, α::Real=1.2, smooth::Real=0.2, after=nothing,
              verbose::Bool=false, kwargs...) where {T2}
    remesh_angle > 0 && !all(isfinite, B.spacing) &&
        throw(ArgumentError("run!: remeshing needs the particles' spacing (a body from case_body)"))
    nearest(p) = argmin([norm(B.mesh.x[i] - p) for i ∈ 1:B.mesh.nv])
    mon  = [nearest(p) for p ∈ monitor]
    pos  = [B.mesh.x[i] for i ∈ mon]                         # the monitored vertices' positions, to find them again
    out  = (; t=T2[t], Δt=T2[], iterations=Int[], kinetic=T2[kinetic_energy(B)],
              vmax=T2[maximum(norm, B.v; init=zero(T2))], u=[[B.u[i]] for i ∈ mon])
    t, dt = T2(t), T2(Δt)
    hsize() = sqrt(2 * sum(Geometry(B.mesh).dΩ) / size(B.mesh.e2n, 2))
    isnothing(after) || after(B, (; step=0, t))
    while t < t_end - eps(T2) * max(one(T2), abs(t_end))
        if remesh_angle > 0 && min_angle(B.mesh) < remesh_angle
            remesh!(B; α, smooth)
            mon = [nearest(p) for p ∈ pos]
        end
        dt  = min(dt, T2(t_end) - t)
        tn  = t + dt
        g   = SVector(zero(T2), -T2(G) * (tg > 0 ? min(tn / T2(tg), one(T2)) : one(T2)))
        h   = hsize()
        big = Ref(zero(T2))
        ok_size(Δu) = (big[] = maximum(norm, Δu) / h; !adaptive || big[] ≤ β)
        it, ok = step!(B, g, dt; θ₁, θ₂, admissible=ok_size, kwargs...)
        if !ok
            adaptive || error("run!: step at t = $tn not accepted with Δt = $dt (fixed)")
            dt /= 2
            dt < Δt_min && error("run!: Δt below Δt_min = $Δt_min at t = $t")
            verbose && @info "run!: step refused at t = $(round(tn, sigdigits=4)); Δt → $dt"
            continue
        end
        t = tn
        push!(out.t, t); push!(out.Δt, dt); push!(out.iterations, it)
        push!(out.kinetic, kinetic_energy(B)); push!(out.vmax, maximum(norm, B.v; init=zero(T2)))
        for (k, i) ∈ enumerate(mon)
            push!(out.u[k], B.u[i]); pos[k] = B.mesh.x[i]
        end
        verbose && @info "run!: t = $(round(t, sigdigits=5)) s, Δt = $(round(dt, sigdigits=3)), $it iterations"
        isnothing(after) || after(B, (; step=length(out.Δt), t))
        adaptive && big[] < β / 2 && (dt = min(dt * T2(1.25), T2(Δt_max)))
    end
    return out
end
