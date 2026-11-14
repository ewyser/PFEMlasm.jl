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
    r   = zeros(SVector{2,T2}, length(B.mesh.x))
    residual!(r, B, Step(B), zero(r))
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
    step!(B, g, Δt; admissible=nothing, solver=Solver(), kwargs...) -> (iterations, accepted, outer)

One implicit time step of length `Δt` under gravity `g` (`Dynamic`, `relax!`; `θ₁`, `θ₂`, `predict` and the step's
options `solver`'s, its `step` defaults, or keywords beside it; the other keywords passed on to `relax!`): the state accepted,
the nodes moved by `Δu`, `B.v` updated; `B` unchanged if not accepted. With `predict`, the iteration starts from
`Δu = vₙΔt` (the step at constant velocity) instead of 0: a starting iterate only, the solution is the same to the
tolerance; it starts closer than 0 whenever the body moves (a stated choice; Newmark's predictor would add `Δt²aₙ/4`,
`aₙ` not kept). One that inverts an element is not used (the iteration then starts from 0), and a step whose iteration
from it fails before converging (an iterate inverted an element: which iterates do depends on the start; seen on the
plastic slump) is solved again from 0 before it is refused.
"""
function step!(B::Body{T2}, g::SVector{2,T2}, Δt::Real; admissible=nothing, solver::Solver=Solver(), kwargs...) where {T2}
    options, rest = split_options(kwargs)
    s = isempty(options) ? solver : with(solver; options...)
    o = solver_options(s, :step)
    θ₁, θ₂, predict = o.θ₁, o.θ₂, o.predict
    fₙ  = θ₁ < 1 ? internal_force(B) : SVector{2,T2}[]
    dyn = Dynamic{T2}(T2(Δt), T2(θ₁), T2(θ₂), copy(B.v), fₙ)
    guess = predict ? dyn.v .* T2(Δt) : nothing
    if guess !== nothing && strain_increment(Geometry(B.mesh), B.mesh.e2n, guess) === nothing
        guess = nothing                                      # the predictor inverts an element
    end
    checked = Ref(false)                                     # whether the iteration converged (admissible was asked)
    adm(Δu, geo) = (checked[] = true; admissible === nothing || admissible(Δu, geo))
    it, ok, outer = relax!(B, g; dynamic=dyn, admissible=adm, guess, solver=s, rest...)
    if !ok && !checked[] && guess !== nothing                # failed from the predictor: once more from 0
        it₀, ok, outer = relax!(B, g; dynamic=dyn, admissible=adm, solver=s, rest...)
        it += it₀
    end
    return it, ok, outer
end

"""
    strain_increment(geo, e2n, Δu) -> Union{T2,Nothing}

The largest displacement-gradient increment `‖∇Δu‖` (Frobenius norm, on the step's start configuration `geo`) over the
quadrature points, or `nothing` if `Δu` inverts one (`det(I + ∇Δu) ≤ 0`).
"""
function strain_increment(geo::Geometry{T2,NN,NQ,L}, e2n::Matrix{Int}, Δu) where {T2,NN,NQ,L}
    big = zero(T2)
    for e ∈ axes(e2n, 2)
        U = SMatrix{NN,2,T2,L}(ntuple(k -> Δu[e2n[(k - 1) % NN + 1, e]][(k - 1) ÷ NN + 1], Val(L)))
        for q ∈ 1:NQ
            H = U' * geo.∇N[q, e]
            det(SMatrix{2,2,T2}(I) + H) > 0 || return nothing
            big = max(big, norm(H))
        end
    end
    return big
end

# whether a time loop takes another step: more than a millionth of the step `Δt` remains to `t_end`. Summing Δt can land
# a few rounding errors short of `t_end`; that sliver of a step (~1e-13 Δt) has a near-singular system that DR does
# not converge (darcy! spent its 1e6 iterations on one in the tests). Every time loop's guard (`run!`, `consolidate!`,
# `darcy!`, `heat!`, `thermo_flow!`).
function time_left(t::T2, t_end, Δt) where {T2}
    return T2(t_end) - t > T2(1.0e-6) * T2(Δt)
end

"""
    run!(B; G=9.81, tg=0, thermal=nothing, solver=Solver(), kwargs...) -> NamedTuple

The options (`t_end`, `Δt` needed; `θ₁`, `θ₂` 0.5, `t` 0, `adaptive`, `limit` `:displacement`, `β` 0.1 (0.02 for
`:strain`), `Δt_max` `Δt`, `Δt_min` `Δt/1024`, `tol` 1e-6, `monitor`, `remesh_angle`, `α`, `smooth`, `after`,
`verbose`, `stall`, `itmax`, `inertia`, `progress`) are `solver`'s (`Solver`, its `run` defaults in
`get_solver_defaults`), or keywords beside it; the other keywords (`plastic`, …) are passed on to `relax!`.

Implicit dynamics from time `t` to `t_end` (`step!`, `kwargs` passed on to `relax!`): gravity `G` downwards, ramped
linearly over `tg` as ElastoPlasm's explicit solver ramps it (`get_spacetime`: `G·t/tg` until `tg`; `tg = 0` applies it
at once), evaluated at each step's end.

The step size: with `adaptive`, a step whose increment exceeds `β` is refused and halved, as is one the solver does not
accept (an element inverted, no convergence); after an accepted step with an increment below `β/2`, `Δt` grows by 1.25,
up to `Δt_max`; below `Δt_min`, an error. Without `adaptive`, `Δt` fixed and a refused step an error. The increment:
- `limit = :displacement`: the largest nodal `|Δu|` over the element size `√(2·mean area)` (Wang & Lei 2023: the
  incremental displacement smaller than the element size); `β = 0.1`, a stated choice. It also limits a rigid motion,
  so a body moving at speed `v` gets `Δt ≤ βh/v`, smaller as the mesh is refined;
- `limit = :strain`: the largest `‖∇Δu‖` over the quadrature points (`strain_increment`, on the step's start
  configuration, against which the step is solved); `β = 0.02`, a stated choice. Only the deformation, not a rigid
  translation, is limited; the accuracy in time is then `Δt_max`'s.

The power iteration measuring `λmax` (`solve!`) starts from the previous step's last vector (anew after a remesh).
A step that does not converge runs to its iteration cap before it is refused: without `itmax`, `stall` times the most
iterations an accepted step has taken so far, at least 20,000 (a body starting at rest takes a few iterations per step
at first; 1e6 before the first step), as `load!` does. Both numbers are stated choices. Before, the cap was 1e6: the
capped plastic slump (`dump/popov/`) once spent over 20 min (300k+ iterations) on one step, where accepted steps took ~30.

With `thermal` (a `ThermalPoints`, or a `Physics` with a thermal part, evaluated on the body at each step,
`thermal_points`: the porosity follows the volume change, and a remeshed body needs its own), each step is thermo-mechanical (`relax!`'s `thermal`, `B.unknowns` solving `:T`: the temperature `B.T` relaxed with the displacement, the step's
`Δt` its time step). Without `inertia`, the steps are quasi-static in time (`relax!` without inertia: a body heated or
cooled slowly, its velocity zero), with the same step control.

`tol` is the DR tolerance of each step (`solve!`'s, 1e-9 for a load step): 1e-6 here, a stated choice, far below the
time discretisation's error (on the plastic slump, `dump/cost/tol.jl`: 1e-9 → 1e-6 moved the surface by 4e-5 m after
3 s, against 1e-3 from halving Δt, and cut the iterations by 31%).

Before each step, a remesh (`remesh!`) when the smallest element angle is below `remesh_angle` degrees (0 = never), as
`load!`. `after(B, (; step, t))` is called on the initial state and after each step. A progress bar shows the
time reached, the step, `Δt`, its DR iterations (`iteration: relax`) and wall time (`progress`, `show_progress()` by default). With `verbose`, also
one line per step (the time reached, `Δt`, iterations, wall time, the largest node speed), per refused step and per
remesh.

Returns the time series `(; t, Δt, iterations, kinetic, vmax, u)`: time [s], step [s], DR iterations, kinetic energy
[J/m], the largest node speed [m/s], and the displacement [m] of the vertex nearest each `monitor` point (one vector of
`SVector{2}` per point, found at the start and again after a remesh).
"""
function run!(B::Body{T2}; G::Real=9.81, tg::Real=0, thermal=nothing, solver::Solver=Solver(), kwargs...) where {T2}
    options, rest = split_options(kwargs)
    s = isempty(options) ? solver : with(solver; options...)
    o = solver_options(s, :run)
    t_end, Δt = run_span(o, "run!")
    θ₁, θ₂, t, adaptive, limit, tol, stall, itmax, inertia = o.θ₁, o.θ₂, o.t, o.adaptive, o.limit, o.tol, o.stall, o.itmax, o.inertia
    β      = something(o.β, limit === :strain ? 0.02 : 0.1)
    Δt_max = something(o.Δt_max, Δt)
    Δt_min = something(o.Δt_min, Δt / 1024)
    monitor, remesh_angle, α, smooth, after, verbose, progress = o.monitor, o.remesh_angle, o.α, o.smooth, o.after, o.verbose, o.progress
    limit ∈ (:displacement, :strain) || throw(ArgumentError("run!: limit is :displacement or :strain, not :$limit"))
    remesh_angle > 0 && !all(isfinite, B.spacing) &&
        throw(ArgumentError("run!: remeshing needs the particles' spacing (a body from case_body)"))
    nearest(p) = argmin([norm(B.mesh.x[i] - p) for i ∈ 1:B.mesh.nv])
    mon  = [nearest(p) for p ∈ monitor]
    pos  = [B.mesh.x[i] for i ∈ mon]                         # the monitored vertices' positions, to find them again
    out  = (; t=T2[t], Δt=T2[], iterations=Int[], kinetic=T2[kinetic_energy(B)],
              vmax=T2[maximum(norm, B.v; init=zero(T2))], u=[[B.u[i]] for i ∈ mon])
    t, dt = T2(t), T2(Δt)
    hsize() = sqrt(2 * sum(Geometry(B.mesh).dΩ) / size(B.mesh.e2n, 2))
    λv   = power_start(SVector{2,T2}, length(B.mesh.x))     # the power iteration's start, kept between steps
    isnothing(after) || after(B, (; step=0, t))
    t₀, bar = t, progress_bar("run!", progress)
    while time_left(t, t_end, Δt)
        if remesh_angle > 0 && min_angle(B.mesh) < remesh_angle
            remesh!(B; α, smooth)
            verbose && @info "run!: remeshed at t = $(round(t, sigdigits=4)) s: $(B.mesh.nv) particles, $(size(B.mesh.e2n, 2)) elements"
            mon = [nearest(p) for p ∈ pos]
            λv  = power_start(SVector{2,T2}, length(B.mesh.x))     # anew: a vector interpolated through the remesh is
                                                                    # smooth, and the measure then came out low (the
                                                                    # plastic slump took twice as long)
        end
        dt  = min(dt, T2(t_end) - t)
        tn  = t + dt
        g   = SVector(zero(T2), -T2(G) * (tg > 0 ? min(tn / T2(tg), one(T2)) : one(T2)))
        h   = hsize()
        big = Ref(zero(T2))
        function ok_size(Δu, geo)
            big[] = limit === :strain ? something(strain_increment(geo, B.mesh.e2n, Δu), T2(Inf)) : maximum(norm, Δu) / h
            return !adaptive || big[] ≤ β
        end
        wall   = time()
        cap    = something(itmax, isempty(out.iterations) ? 1_000_000 : max(20_000, ceil(Int, stall * maximum(out.iterations))))
        F      = node_force(B)                               # the groups' forces, at their full value
        th     = thermal isa Physics ? thermal_points(thermal, B) : thermal
        sk     = with(s; tol, itmax=cap)
        it, ok = inertia ? step!(B, g, dt; solver=sk, admissible=ok_size, λstart=λv,
                                 force=any(!iszero, F) ? F : nothing, thermal=th, rest...) :
                           relax!(B, g; solver=sk, admissible=ok_size, λstart=λv,
                                  force=any(!iszero, F) ? F : nothing, thermal=th, Δt=dt, rest...)
        wall   = time() - wall
        if !ok
            adaptive || error("run!: step at t = $tn not accepted with Δt = $dt (fixed)")
            dt /= 2
            dt < Δt_min && error("run!: Δt below Δt_min = $Δt_min at t = $t")
            verbose && @info "run!: step to t = $(round(tn, sigdigits=4)) s refused ($it iterations, $(round(wall, digits=1)) s); Δt → $(round(dt, sigdigits=3)) s"
            continue
        end
        t = tn
        push!(out.t, t); push!(out.Δt, dt); push!(out.iterations, it)
        push!(out.kinetic, kinetic_energy(B)); push!(out.vmax, maximum(norm, B.v; init=zero(T2)))
        for (k, i) ∈ enumerate(mon)
            push!(out.u[k], B.u[i]); pos[k] = B.mesh.x[i]
        end
        verbose && @info "run!: step $(length(out.Δt)) to t = $(round(t, sigdigits=4)) of $(t_end) s, Δt = $(round(dt, sigdigits=3)) s: " *
                         "$it iterations, $(round(wall, digits=1)) s, vmax = $(round(out.vmax[end], sigdigits=3)) m/s"
        progress!(bar, (t - t₀) / (T2(t_end) - t₀), ["iteration" => "relax $it", "step" => length(out.Δt),
                                                    "t" => "$(round(t, sigdigits=4)) s", "Δt" => "$(round(dt, sigdigits=3)) s",
                                                    "time" => "$(round(wall, digits=1)) s"])
        isnothing(after) || after(B, (; step=length(out.Δt), t))
        adaptive && big[] < β / 2 && (dt = min(dt * T2(1.25), T2(Δt_max)))
    end
    progress_done!(bar)
    return out
end
