export kinetic_energy, internal_force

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
    internal_force(D; geo, pore=nothing, retention=Saturated()) -> Vector{SVector{2,T2}}

Each node's internal force `fⁱⁿᵗ = ∫ σ ∇ₓN dΩ` in the discretum's current state, zero on fixed components: its stored
(converged) stress `σ = τ/J` on its current mesh, with a pore pressure `pore` (per vertex) the total stress
`σ' − S_w p_w I` (Bishop, `retention`). The stress is the stored one, not rebuilt by the law from the stored strain:
under the mixed formulation the strain carries the step's trial pressure, not the element's pressure the step was in
equilibrium with (until 2026-11-17 it was rebuilt, and a mixed discretum at rest started moving in a dynamic period).
"""
function internal_force(D::Discretum{T2}; geo::FiniteElements{T2,NN,NQ,L}=FiniteElements(D.mesh), pore=nothing,
                        retention::Retention=Saturated()) where {T2,NN,NQ,L}
    e2n = D.mesh.e2n
    fe  = Matrix{SVector{2,T2}}(undef, NN, size(e2n, 2))
    Threads.@threads for e ∈ axes(e2n, 2)
        f = zero(SMatrix{NN,2,T2,L})
        for q ∈ 1:NQ
            σ = get_tensor(D.state.τ[q, e], Val(2)) / D.state.J[q, e]
            if pore !== nothing                              # written out as in `residual!` (muladd fusion)
                Pw = corners(pore, e2n, e)
                σ -= bishop(retention, dot(p1_weights(Val(NN), T2) * geo.N[q], Pw)) * I
            end
            f += geo.∇N[q, e] * σ * geo.dΩ[q, e]
        end
        for a ∈ 1:NN
            fe[a, e] = SVector(f[a, 1], f[a, 2])
        end
    end
    r = zeros(SVector{2,T2}, length(D.mesh.x))
    for e ∈ axes(e2n, 2), a ∈ 1:NN
        r[e2n[a, e]] += fe[a, e]
    end
    fixed = node_fixed(D)
    return [r[n] .* .!fixed[n] for n ∈ eachindex(r)]
end

"""
    kinetic_energy(D) -> T2

`½ vᵀMv` with the consistent mass on the current mesh [J/m].
"""
function kinetic_energy(D::Discretum{T2}) where {T2}
    geo = FiniteElements(D.mesh)
    e2n = D.mesh.e2n
    NN  = size(e2n, 1)
    E   = zero(T2)
    ρ₀  = reference_density(D)
    for e ∈ axes(e2n, 2)
        M = element_mass(D, geo, e, ρ₀)
        for a ∈ 1:NN, b ∈ 1:NN
            E += M[a, b] * dot(D.mechanical.v[e2n[a, e]], D.mechanical.v[e2n[b, e]])
        end
    end
    return E / 2
end

"""
    step!(D, g, Δt; θ₁=0.5, θ₂=0.5, admissible=nothing, solver=Solver(), options, kwargs...) -> (iterations, status, outer)

One implicit time step of length `Δt` under gravity `g` (`Dynamic`, `relax!`; `θ₁`, `θ₂` the θ-scheme's, the
discretization's `TimeSteps`; `predict` and the step's options `solver`'s, its `step` defaults, or `options` resolved
(`run!`'s); `status` as `relax!`'s; the keywords, the
step's physics and state, passed on to `relax!`): what a
dynamic period's steps call (`run!`); called directly, a unit of the tests. The state accepted,
the nodes moved by `Δu`, `D.mechanical.v` updated; `D` unchanged if not accepted. With `predict`, the iteration starts from
`Δu = vₙΔt` (the step at constant velocity) instead of 0: a starting iterate only, the solution is the same to the
tolerance; it starts closer than 0 whenever the discretum moves (a stated choice; Newmark's predictor would add `Δt²aₙ/4`,
`aₙ` not kept). One that inverts an element is not used (the iteration then starts from 0), and a step whose iteration
from it fails before converging (`:inverted`, `:diverged`, `:capped`: which iterates invert an element depends on the
start; seen on the plastic slump) is solved again from 0 before it is refused.
"""
function step!(D::Discretum{T2}, g::SVector{2,T2}, Δt::Real; θ₁::Real=0.5, θ₂::Real=0.5, admissible=nothing, solver::Solver=Solver(),
               options=solver_options(solver, :step), geo=FiniteElements(D.mesh), kwargs...) where {T2}
    predict = options.predict
    fₙ  = θ₁ < 1 ? internal_force(D; geo) : SVector{2,T2}[]
    dyn = Dynamic{T2}(T2(Δt), T2(θ₁), T2(θ₂), copy(D.mechanical.v), fₙ)
    fixed = node_fixed(D)                                    # this step's: a node held from now on starts where it
    guess = predict ? [dyn.v[n] * T2(Δt) .* .!fixed[n] for n ∈ eachindex(dyn.v)] : nothing   # is (its vₙ was
                                                             # masked by the last step's; until 2026-11-17 it moved vₙΔt)
    if guess !== nothing && strain_increment(geo, D.mesh.e2n, guess) === nothing
        guess = nothing                                      # the predictor inverts an element
    end
    it, status, outer = relax!(D, g; dynamic=dyn, admissible, guess, options, geo, kwargs...)
    if status ∉ (:converged, :inadmissible) && guess !== nothing && it < options.itmax   # failed from the predictor:
        it₀, status, outer = relax!(D, g; dynamic=dyn, admissible, options=merge(options, (; itmax=options.itmax - it)),
                                    geo, kwargs...)          # once more from 0, with what is left of the step's `itmax`
        it += it₀                                            # (until 2026-11-17 the whole of it again)
    end
    return it, status, outer
end

"""
    strain_increment(geo, e2n, Δu) -> Union{T2,Nothing}

The largest displacement-gradient increment `‖∇Δu‖` (Frobenius norm, on the step's start configuration `geo`) over the
quadrature points, or `nothing` if `Δu` inverts one (`det(I + ∇Δu) ≤ 0`).
"""
function strain_increment(geo::FiniteElements{T2,NN,NQ,L}, e2n::Matrix{Int}, Δu) where {T2,NN,NQ,L}
    big = zero(T2)
    for e ∈ axes(e2n, 2)
        U = element_values(Δu, e2n, e, Val(NN))
        for q ∈ 1:NQ
            H = U' * geo.∇N[q, e]
            det(SMatrix{2,2,T2}(I) + H) > 0 || return nothing
            big = max(big, norm(H))
        end
    end
    return big
end

# whether a time loop takes another step: more than a millionth of the step `Δt` remains to `duration`. Summing Δt can land
# a few rounding errors short of `duration`; that sliver of a step (~1e-13 Δt) has a near-singular system that DR does
# not converge (the Darcy flow spent its 1e6 iterations on one in the tests). The time loop's guard (`run!`).
function time_left(t::T2, duration, Δt) where {T2}
    return T2(duration) - t > T2(1.0e-6) * T2(Δt)
end

"""
    run!(D, r; t0=0, after=nothing) -> NamedTuple

A period in time (`solve!` calls it for a `Period` with a duration), `r` a `PeriodRun`: the discretum `D` advanced
over the period's `duration` from the first step `Δt` of its `TimeSteps` (and within their bounds), with or
without its inertia, the period's solver's options (`Solver`) with the defaults of the kind of step its unknowns call
for (`time_kind`, `get_solver_defaults`). One time loop for every physics; each step, by the fields solved:
- the displacement, with the temperature or not (`run`): one implicit time step with the inertia (`step!`, the
  θ-scheme's parameters the steps') or without it (`relax!` over `Δt`, quasi-static: a discretum heated or cooled, or loaded, slowly, its velocity the step's
  rate); thermo-mechanical with the temperature (the temperature's physics evaluated on the discretum at each step,
  `thermal_points`: the porosity follows the volume change, and a remeshed body needs its own), the temperature
  relaxed with the displacement;
- the displacement and the pore pressure (`consolidate`, a `ConsolidationStep`, `hydro.jl`): a mixed element's three fields;
- the temperature alone (`heat`, `heat_step!`), the pore pressure alone (`darcy`, `darcy_step!`), the two together
  (`thermo_flow`, `thermo_flow_step!`): through the rigid body, its physics evaluated once.
The load (the mechanics): the gravity `G` of the discretum's physics and the groups' forces (`node_force`), ramped
linearly over the period's `ramp` [s] (0: at once), the forces scaled by its `load` (a `LoadHistory`) instead if it
has one, the gravity still ramped (Tang et al.'s cyclic test: gravity over 0.1 s, then the cyclic load).

The step size: with `adaptive` (the mechanics' default), a step whose increment exceeds `β` is refused and halved, as
is one the solver does not accept (an element inverted, no convergence); after an accepted step with an increment
below `β/2`, `Δt` grows by 1.25, up to `Δt_max`; below `Δt_min`, an error. Without `adaptive`, `Δt` fixed and a
refused step an error. The increment:
- `limit = :displacement`: the largest nodal `|Δu|` over the element size `√(2·mean area)` (Wang & Lei 2023: the
  incremental displacement smaller than the element size); `β = 0.1`, a stated choice. It also limits a rigid motion,
  so a discretum moving at speed `v` gets `Δt ≤ βh/v`, smaller as the mesh is refined;
- `limit = :strain`: the largest `‖∇Δu‖` over the quadrature points (`strain_increment`, on the step's start
  configuration, against which the step is solved); `β = 0.02`, a stated choice. Only the deformation, not a rigid
  translation, is limited; the accuracy in time is then `Δt_max`'s.

The power iteration measuring `λmax` (`solve!`) starts from the previous step's last vector (anew after a remesh; a
consolidation's every step). A step that does not converge runs to its iteration cap before it is refused: without
`itmax`, `stall` times the most iterations an accepted step has taken so far, at least 20,000 (a discretum starting at rest
takes a few iterations per step at first; 1e6 before the first step), as `load!` does. Both numbers are stated
choices. Before, the cap was 1e6: the capped plastic slump (`dump/popov/`) once spent over 20 min (300k+ iterations)
on one step, where accepted steps took ~30.

`tol` is the DR tolerance of each step: 1e-6 for the mechanics, a stated choice, far below the time discretisation's
error (on the plastic slump, `dump/cost/tol.jl`: 1e-9 → 1e-6 moved the surface by 4e-5 m after 3 s, against 1e-3 from
halving Δt, and cut the iterations by 31%); 1e-9 for the others.

Before each step of the mechanics, a remesh (`remesh!`) when the smallest element angle is below `remesh_angle`
degrees, with `remesh`, as `load!` (not yet with the pore pressure). `after(D, (; step, t))` is called on the initial
state and after each step, `t` the problem's time (`t0` the period's start; the period's own time, from 0, sets its
steps, its ramp and its load). A progress bar shows the time reached, the step, `Δt`, its DR
iterations and wall time (`progress`, `show_progress()` by default). With `verbose`, also one line per step (the time
reached, `Δt`, iterations, wall time, the largest node speed), per refused step and per remesh.

Returns the time series `(; t, Δt, iterations, kinetic, vmax, u)`: the problem's time [s], step [s], DR
iterations, kinetic energy [J/m], the largest node speed [m/s] (both zero when the displacement is not solved), and the
displacement [m] of the vertex nearest each `monitor` point (one vector of `SVector{2}` per point, found at the start
and again after a remesh).
"""
function run!(D::Discretum{T2}, r::PeriodRun; t0::Real=0, after=nothing) where {T2}
    kind = time_kind(r.unknowns)
    o    = run_options(r, kind)
    duration, Δt = o.duration, o.Δt
    moves  = :u ∈ r.unknowns
    adaptive = o.adaptive && moves                            # the size control measures the displacement's increment
    limit, stall, itmax = o.limit, o.stall, o.itmax
    β      = something(o.β, limit === :strain ? 0.02 : 0.1)
    Δt_max, Δt_min = o.Δt_max, o.Δt_min
    monitor, verbose, progress = o.monitor, o.verbose, o.progress
    limit ∈ (:displacement, :strain) || throw(ArgumentError("run!: limit is :displacement or :strain, not :$limit"))
    o.remesh && kind !== :run &&
        throw(ArgumentError("run!: remeshing a $(physics_name(r.unknowns.names)) period: not yet"))
    can_remesh(D, o, "run!")
    hold_period_start!(D, r)                                  # the held values: the period's initial state there
    stepper = time_step(Val(kind), D, r, o)
    nearest(p) = argmin([norm(D.mesh.x[i] - p) for i ∈ 1:D.mesh.nv])
    kinetic()  = moves ? kinetic_energy(D) : zero(T2)
    fastest()  = moves ? maximum(norm, D.mechanical.v; init=zero(T2)) : zero(T2)
    mon  = [nearest(p) for p ∈ monitor]
    pos  = [D.mesh.x[i] for i ∈ mon]                         # the monitored vertices' positions, to find them again
    out  = (; t=T2[t0], Δt=T2[], iterations=Int[], kinetic=T2[kinetic()], vmax=T2[fastest()], u=[[D.mechanical.u[i]] for i ∈ mon])
    t, dt = zero(T2), T2(Δt)
    hsize() = mesher_size(FiniteElements(D.mesh))            # the mesher's h, √2 `element_size`
    λv   = power_start(SVector{2,T2}, length(D.mesh.x))     # the power iteration's start, kept between steps
    isnothing(after) || after(D, (; step=0, t=t0 + t))
    bar  = progress_bar("run!", progress)
    while time_left(t, duration, Δt)
        if maybe_remesh!(D, o)
            verbose && @info "run!: remeshed at t = $(round(t, sigdigits=4)) s: $(D.mesh.nv) particles, $(size(D.mesh.e2n, 2)) elements"
            mon = [nearest(p) for p ∈ pos]
            λv  = power_start(SVector{2,T2}, length(D.mesh.x))     # anew: a vector interpolated through the remesh is
                                                                    # smooth, and the measure then came out low (the
                                                                    # plastic slump took twice as long)
        end
        dt  = min(dt, T2(duration) - t)
        tn  = t + dt
        h   = moves ? hsize() : zero(T2)
        big = Ref(zero(T2))
        function ok_size(Δu, geo)
            big[] = limit === :strain ? something(strain_increment(geo, D.mesh.e2n, Δu), T2(Inf)) : maximum(norm, Δu) / h
            return !adaptive || big[] ≤ β
        end
        wall   = time()
        cap    = iteration_cap(itmax, out.iterations, stall; least=20_000)
        it, status, what = advance!(stepper, t, dt, cap, ok_size, λv)
        wall   = time() - wall
        if status !== :converged
            why = status_text(status, it, o.diverge)
            adaptive || error("run!: the step to t = $tn s not accepted with Δt = $dt s, fixed: $why")
            dt /= 2
            dt < Δt_min && error("run!: Δt below Δt_min = $Δt_min at t = $t (the last step: $why)")
            verbose && @info "run!: step to t = $(round(tn, sigdigits=4)) s refused ($why, $(round(wall, digits=1)) s); Δt → $(round(dt, sigdigits=3)) s"
            continue
        end
        t = tn
        push!(out.t, t0 + t); push!(out.Δt, dt); push!(out.iterations, it)
        push!(out.kinetic, kinetic()); push!(out.vmax, fastest())
        for (k, i) ∈ enumerate(mon)
            push!(out.u[k], D.mechanical.u[i]); pos[k] = D.mesh.x[i]
        end
        verbose && @info "run!: step $(length(out.Δt)) to t = $(round(t, sigdigits=4)) of $(duration) s, Δt = $(round(dt, sigdigits=3)) s: " *
                         "$it iterations, $(round(wall, digits=1)) s, vmax = $(round(out.vmax[end], sigdigits=3)) m/s"
        progress!(bar, t / T2(duration), ["iteration" => what, "step" => length(out.Δt),
                                       "t" => "$(round(t, sigdigits=4)) s", "Δt" => "$(round(dt, sigdigits=3)) s",
                                       "time" => "$(round(wall, digits=1)) s"])
        isnothing(after) || after(D, (; step=length(out.Δt), t=t0 + t))
        adaptive && big[] < β / 2 && (dt = min(dt * T2(1.25), T2(Δt_max)))
    end
    progress_done!(bar)
    return out
end

"""
    hold_period_start!(D, r) -> D

The held values of the fields a period in time evolves (`r`, a `PeriodRun`: the temperature's held vertices, the pore
pressure's drained ones at the period's load at its start, `water_factor`) set on the discretum before its first step: a
boundary condition applies from the period's start (`t = 0⁺`), so the held values are the initial state there, as
Terzaghi's and the diffusion series' drained face at 0 (the user's choice, 2026-11-16). Within the period each step
starts from the discretum's state and then holds (`PorePressure`, `Temperature`, `darcy_step!`, `heat_step!`,
`thermo_flow_step!`), so a held value that changes in time counts its change over the step as any other vertex's. Until
2026-11-16 the pore pressure was held at every step's start and the temperature never (only Darcy's period held its
start, as here).
"""
function hold_period_start!(D::Discretum, r::PeriodRun)
    if :T ∈ r.unknowns
        th = thermal_points(D)
        hold!(D.thermal.T, th.held, th.value)
    end
    if :pw ∈ r.unknowns
        d = hydraulic_points(D, r.period, 0.0)
        hold!(D.hydraulic.pw, d.held, d.value)
    end
    return D
end

"""
    time_kind(unknowns) -> Symbol

The kind of step a period in time takes, by the fields it solves: `:run` (the displacement, with the temperature or
not), `:consolidate` (with the pore pressure), `:heat`, `:darcy`, `:thermo_flow` (through the rigid body); the key of
its defaults in `get_solver_defaults()` and of its step (`time_step`, `advance!`).
"""
function time_kind(U::Unknowns)
    k = findfirst(((n, a, _),) -> n == U.names && a != "static", get_period_kinds())   # the table's (`get_period_kinds`)
    k === nothing && throw(ArgumentError("run!: a period of a $(physics_name(U.names)) problem: not yet"))
    return get_period_kinds()[k][3]
end

# the gravity's factor at the time `t` of a period (its `ramp`), and the groups' forces' (its `load`, else the gravity's)
function ramp_factor(p::Period, t::T2) where {T2}
    return p.ramp > 0 ? min(t / T2(p.ramp), one(T2)) : one(T2)
end
function load_factor(p::Period, t::T2) where {T2}
    return p.load === nothing ? ramp_factor(p, t) : T2(p.load(t))
end
"""
    step_load(D, gravity, f; F=node_force(D)) -> (; g, force, held)

The load a step applies to the discretum `D`, at the gravity `gravity` [m/s²] and the factor `f` of the groups' forces and
held displacements: the body force `g`, the groups' forces `f F` (`F` their full value; `nothing` when there is none)
and the held displacements' increment from the load the discretum has reached (`held_increment`). What `load!` and the
mechanical steps in time apply; `reached!` records it once the step is accepted.
"""
function step_load(D::Discretum{T2}, gravity::Real, f::Real; F=node_force(D)) where {T2}
    g     = SVector(zero(T2), -T2(gravity))
    force = any(!iszero, F) ? (isone(f) ? F : T2(f) .* F) : nothing
    return (; g, force, held=held_increment(D, f))
end

"""
    held_increment(D, f) -> Vector{SVector{2,T2}} or nothing

The held displacements' increment that brings the discretum `D` from the factor it has reached (`D.progress.factor`) to `f`: the
displacement groups' values at full load (`node_shift`) times the difference, given to `relax!` as its start (`guess`),
which DR keeps on the held components; `nothing` when nothing moves. So a held displacement follows the period's load
(its `ramp`, its `load`, or at once) and is applied once whatever the periods: a later equilibrium, at full load
already, adds nothing (each added it again until the audit of 2026-11-16). Under conditions other than those the
discretum reached its load under (`D.progress.conditions`: a later period's), the increment is from the held
displacements it stands at, `f U − factor U₀` (`U₀` those conditions' `node_shift`), so a changed or added held
displacement is applied (until 2026-11-17 it was ignored once at full load). An added group's nodes are moved by its
values from where they stand.
"""
function held_increment(D::Discretum{T2}, f::Real) where {T2}
    c = D.progress.conditions
    if c === nothing || c === D.physics.conditions          # the same conditions: the factor's increment
        df = T2(f) - T2(D.progress.factor)
        iszero(df) && return nothing
        U  = node_shift(D)
        any(!iszero, U) || return nothing
        return df .* U
    end
    H = T2(f) .* node_shift(D) .- T2(D.progress.factor) .* node_shift(D, mechanical_table(D, c))
    return any(!iszero, H) ? H : nothing
end

# the held displacements' increment of an equilibrium's load step from the fraction `s0` to `s` of its way, the
# equilibrium having started at the factor `f0` under the conditions `c0` (`load!`): the factor's (`held_increment`)
# under the same conditions; under changed ones the difference spread over the steps, `(s − s0)(U − f0 U₀)`, so that a
# refused step's halving halves it too
function load_held(D::Discretum{T2}, c0, f0::Real, s0::Real, s::Real) where {T2}
    (c0 === nothing || c0 === D.physics.conditions) && return held_increment(D, f0 + (1 - f0) * s)
    H = T2(s - s0) .* (node_shift(D) .- T2(f0) .* node_shift(D, mechanical_table(D, c0)))
    return any(!iszero, H) ? H : nothing
end

# the load an accepted step brought the discretum to (`step_load`): its gravity, its groups' factor and the conditions
# in force
function reached!(D::Discretum, gravity::Real, f::Real)
    D.progress.gravity    = Float64(gravity)
    D.progress.factor     = Float64(f)
    D.progress.conditions = D.physics.conditions
    return D
end

# a dynamic step keeps its held components as they start: one that would move them is refused
function no_held_change(held)
    held === nothing ||
        throw(ArgumentError("run!: a held displacement that changes in a dynamic period: not yet (apply it in an " *
                            "equilibrium or a quasi-static period before)"))
    return nothing
end
# the heads' surface factor (`hydraulic_points`' `f`): the period's load, else 1 (held as given); the held pressures
# follow `load_factor`, the heads the ramped gravity (`hydraulic_points(D, p, t)`)
function water_factor(p::Period, t)
    return p.load === nothing ? 1.0 : p.load(t)
end
# whether the pore pressure's held values change within a period (a load over time, a ramp, a seepage face): its points
# then evaluated at each step of a rigid body's period, else once
function water_varies(P, p::Period)
    has_field(P, :pw) || return false
    return p.load !== nothing || p.ramp > 0 || any(g -> g.condition isa Seepage, hydraulic_groups(P.conditions))
end

"""
    MechanicsStep

A time step of the displacement, with the temperature or not (`time_kind` `:run`): `step!` with the inertia (a dynamic
period), `relax!` over `Δt` without it; the gravity ramped and the groups' forces scaled as the period says
(`ramp_factor`, `load_factor`), the temperature's physics evaluated on the discretum at each step (`thermal_points`). What
`run!` advances by (`advance!`).

# Fields
- `discretum ::DT`: the discretum.
- `run ::R`: its period run (a `PeriodRun`).
- `o ::O`: the period's options, resolved (`run_options`, its `run` defaults: the DR tolerance 1e-6, the θ-scheme's
  parameters the steps').
- `inertia ::Bool`: the period dynamic.
- `thermal ::Bool`: the temperature solved with the displacement.

`DT`, `R`, `O` are the fields' types.
"""
struct MechanicsStep{DT,R,O}
    discretum    ::DT
    run     ::R
    o       ::O
    inertia ::Bool
    thermal ::Bool
end
function time_step(::Val{:run}, D::Discretum, r::PeriodRun, o)
    return MechanicsStep(D, r, o, r.period.inertia, :T ∈ r.unknowns)
end

"""
    advance!(step, t, dt, cap, admissible, λv) -> (iterations, status, text)

One step of a period in time over `dt` from the period's time `t` (`run!`'s loop): `cap` the iteration cap, `admissible`
the step-size test (`run!`'s `ok_size`), `λv` the power iteration's start kept between steps; `status` as `relax!`'s
(`step_status`: `:converged` accepted, the discretum advanced; else the discretum unchanged); `text` what the progress bar shows. A method per kind of step (`MechanicsStep`, `ConsolidationStep`, `HeatStep`, `DarcyStep`,
`ThermoFlowStep`).
"""
function advance!(k::MechanicsStep{<:Discretum{T2}}, t, dt, cap, admissible, λv) where {T2}
    D, r = k.discretum, k.run
    p  = r.period
    tn = t + dt
    gravity, f = D.physics.conditions.G * ramp_factor(p, tn), load_factor(p, tn)
    ld = step_load(D, gravity, f)
    th = k.thermal ? thermal_points(D) : nothing
    options = merge(k.o, (; itmax=cap))
    geo = FiniteElements(D.mesh)                              # the step's start configuration, built once for it
    k.inertia && no_held_change(ld.held)
    it, status = k.inertia ? step!(D, ld.g, dt; k.o.θ₁, k.o.θ₂, options, geo, admissible, λstart=λv, ld.force,
                                   thermal=th, plastic=p.plastic, mixed=r.mixed) :
                             relax!(D, ld.g; options, geo, admissible, λstart=λv, ld.force, thermal=th, Δt=dt,
                                    plastic=p.plastic, mixed=r.mixed, guess=ld.held)
    status === :converged && reached!(D, gravity, f)
    return it, status, "relax $it"
end
