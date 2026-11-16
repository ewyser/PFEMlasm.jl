export Dynamic, kinetic_energy, internal_force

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
    geo = FiniteElements(B.mesh)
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
    step!(B, g, Δt; θ₁=0.5, θ₂=0.5, admissible=nothing, solver=Solver(), kwargs...) -> (iterations, accepted, outer)

One implicit time step of length `Δt` under gravity `g` (`Dynamic`, `relax!`; `θ₁`, `θ₂` the θ-scheme's, the
discretization's `TimeSteps`; `predict` and the step's options `solver`'s, its `step` defaults; the keywords, the
step's physics and state, passed on to `relax!`): what a
dynamic period's steps call (`run!`); called directly, a unit of the tests. The state accepted,
the nodes moved by `Δu`, `B.v` updated; `B` unchanged if not accepted. With `predict`, the iteration starts from
`Δu = vₙΔt` (the step at constant velocity) instead of 0: a starting iterate only, the solution is the same to the
tolerance; it starts closer than 0 whenever the body moves (a stated choice; Newmark's predictor would add `Δt²aₙ/4`,
`aₙ` not kept). One that inverts an element is not used (the iteration then starts from 0), and a step whose iteration
from it fails before converging (an iterate inverted an element: which iterates do depends on the start; seen on the
plastic slump) is solved again from 0 before it is refused.
"""
function step!(B::Body{T2}, g::SVector{2,T2}, Δt::Real; θ₁::Real=0.5, θ₂::Real=0.5, admissible=nothing, solver::Solver=Solver(),
               kwargs...) where {T2}
    s = solver
    o = solver_options(s, :step)
    predict = o.predict
    fₙ  = θ₁ < 1 ? internal_force(B) : SVector{2,T2}[]
    dyn = Dynamic{T2}(T2(Δt), T2(θ₁), T2(θ₂), copy(B.v), fₙ)
    guess = predict ? dyn.v .* T2(Δt) : nothing
    if guess !== nothing && strain_increment(FiniteElements(B.mesh), B.mesh.e2n, guess) === nothing
        guess = nothing                                      # the predictor inverts an element
    end
    checked = Ref(false)                                     # whether the iteration converged (admissible was asked)
    adm(Δu, geo) = (checked[] = true; admissible === nothing || admissible(Δu, geo))
    it, ok, outer = relax!(B, g; dynamic=dyn, admissible=adm, guess, solver=s, kwargs...)
    if !ok && !checked[] && guess !== nothing                # failed from the predictor: once more from 0
        it₀, ok, outer = relax!(B, g; dynamic=dyn, admissible=adm, solver=s, kwargs...)
        it += it₀
    end
    return it, ok, outer
end

"""
    strain_increment(geo, e2n, Δu) -> Union{T2,Nothing}

The largest displacement-gradient increment `‖∇Δu‖` (Frobenius norm, on the step's start configuration `geo`) over the
quadrature points, or `nothing` if `Δu` inverts one (`det(I + ∇Δu) ≤ 0`).
"""
function strain_increment(geo::FiniteElements{T2,NN,NQ,L}, e2n::Matrix{Int}, Δu) where {T2,NN,NQ,L}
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

# whether a time loop takes another step: more than a millionth of the step `Δt` remains to `duration`. Summing Δt can land
# a few rounding errors short of `duration`; that sliver of a step (~1e-13 Δt) has a near-singular system that DR does
# not converge (the Darcy flow spent its 1e6 iterations on one in the tests). The time loop's guard (`run!`).
function time_left(t::T2, duration, Δt) where {T2}
    return T2(duration) - t > T2(1.0e-6) * T2(Δt)
end

"""
    run!(B, r; t0=0, after=nothing) -> NamedTuple

A period in time (`solve!` calls it for a `Period` with a duration), `r` a `PeriodRun`: the body `B` advanced
over the period's `duration` from the first step `Δt` of its `TimeSteps` (and within their bounds), with or
without its inertia, the period's solver's options (`Solver`) with the defaults of the kind of step its unknowns call
for (`time_kind`, `get_solver_defaults`). One time loop for every physics; each step, by the fields solved:
- the displacement, with the temperature or not (`run`): one implicit time step with the inertia (`step!`, the
  θ-scheme's parameters the steps') or without it (`relax!` over `Δt`, quasi-static: a body heated or cooled, or loaded, slowly, its velocity the step's
  rate); thermo-mechanical with the temperature (the body's thermal part evaluated on it at each step,
  `thermal_points`: the porosity follows the volume change, and a remeshed body needs its own), the temperature
  relaxed with the displacement;
- the displacement and the pore pressure (`consolidate`, `consolidation_step`): a mixed element's three fields;
- the temperature alone (`heat`, `heat_step!`), the pore pressure alone (`darcy`, `darcy_step!`), the two together
  (`thermo_flow`, `thermo_flow_step!`): through the rigid body, its physics evaluated once.
The load (the mechanics): the gravity `G` of the body's physics and the groups' forces (`node_force`), ramped
linearly over the period's `ramp` [s] (0: at once), the forces scaled by its `load` (a `LoadHistory`) instead if it
has one, the gravity still ramped (Tang et al.'s cyclic test: gravity over 0.1 s, then the cyclic load).

The step size: with `adaptive` (the mechanics' default), a step whose increment exceeds `β` is refused and halved, as
is one the solver does not accept (an element inverted, no convergence); after an accepted step with an increment
below `β/2`, `Δt` grows by 1.25, up to `Δt_max`; below `Δt_min`, an error. Without `adaptive`, `Δt` fixed and a
refused step an error. The increment:
- `limit = :displacement`: the largest nodal `|Δu|` over the element size `√(2·mean area)` (Wang & Lei 2023: the
  incremental displacement smaller than the element size); `β = 0.1`, a stated choice. It also limits a rigid motion,
  so a body moving at speed `v` gets `Δt ≤ βh/v`, smaller as the mesh is refined;
- `limit = :strain`: the largest `‖∇Δu‖` over the quadrature points (`strain_increment`, on the step's start
  configuration, against which the step is solved); `β = 0.02`, a stated choice. Only the deformation, not a rigid
  translation, is limited; the accuracy in time is then `Δt_max`'s.

The power iteration measuring `λmax` (`solve!`) starts from the previous step's last vector (anew after a remesh; a
consolidation's every step). A step that does not converge runs to its iteration cap before it is refused: without
`itmax`, `stall` times the most iterations an accepted step has taken so far, at least 20,000 (a body starting at rest
takes a few iterations per step at first; 1e6 before the first step), as `load!` does. Both numbers are stated
choices. Before, the cap was 1e6: the capped plastic slump (`dump/popov/`) once spent over 20 min (300k+ iterations)
on one step, where accepted steps took ~30.

`tol` is the DR tolerance of each step: 1e-6 for the mechanics, a stated choice, far below the time discretisation's
error (on the plastic slump, `dump/cost/tol.jl`: 1e-9 → 1e-6 moved the surface by 4e-5 m after 3 s, against 1e-3 from
halving Δt, and cut the iterations by 31%); 1e-9 for the others.

Before each step of the mechanics, a remesh (`remesh!`) when the smallest element angle is below `remesh_angle`
degrees (0 = never), as `load!` (not yet with the pore pressure). `after(B, (; step, t))` is called on the initial
state and after each step, `t` the problem's time (`t0` the period's start; the period's own time, from 0, sets its
steps, its ramp and its load). A progress bar shows the time reached, the step, `Δt`, its DR
iterations and wall time (`progress`, `show_progress()` by default). With `verbose`, also one line per step (the time
reached, `Δt`, iterations, wall time, the largest node speed), per refused step and per remesh.

Returns the time series `(; t, Δt, iterations, kinetic, vmax, u)`: the problem's time [s], step [s], DR
iterations, kinetic energy [J/m], the largest node speed [m/s] (both zero when the displacement is not solved), and the
displacement [m] of the vertex nearest each `monitor` point (one vector of `SVector{2}` per point, found at the start
and again after a remesh).
"""
function run!(B::Body{T2}, r::PeriodRun; t0::Real=0, after=nothing) where {T2}
    kind = time_kind(r.unknowns)
    o    = run_options(r, kind)
    duration, Δt = o.duration, o.Δt
    moves  = :u ∈ r.unknowns
    adaptive = o.adaptive && moves                            # the size control measures the displacement's increment
    limit, stall, itmax = o.limit, o.stall, o.itmax
    β      = something(o.β, limit === :strain ? 0.02 : 0.1)
    Δt_max, Δt_min = o.Δt_max, o.Δt_min
    monitor, remesh_angle, α, smooth, verbose, progress = o.monitor, o.remesh_angle, o.α, o.smooth, o.verbose, o.progress
    limit ∈ (:displacement, :strain) || throw(ArgumentError("run!: limit is :displacement or :strain, not :$limit"))
    remesh_angle > 0 && kind !== :run &&
        throw(ArgumentError("run!: remeshing a $(physics_name(r.unknowns.names)) period: not yet"))
    remesh_angle > 0 && !all(isfinite, B.spacing) &&
        throw(ArgumentError("run!: remeshing needs the particles' spacing: a body from a Discretization (Body(D))"))
    stepper = time_step(Val(kind), B, r, o)
    nearest(p) = argmin([norm(B.mesh.x[i] - p) for i ∈ 1:B.mesh.nv])
    kinetic()  = moves ? kinetic_energy(B) : zero(T2)
    fastest()  = moves ? maximum(norm, B.v; init=zero(T2)) : zero(T2)
    mon  = [nearest(p) for p ∈ monitor]
    pos  = [B.mesh.x[i] for i ∈ mon]                         # the monitored vertices' positions, to find them again
    out  = (; t=T2[t0], Δt=T2[], iterations=Int[], kinetic=T2[kinetic()], vmax=T2[fastest()], u=[[B.u[i]] for i ∈ mon])
    t, dt = zero(T2), T2(Δt)
    hsize() = sqrt(2 * sum(FiniteElements(B.mesh).dΩ) / size(B.mesh.e2n, 2))
    λv   = power_start(SVector{2,T2}, length(B.mesh.x))     # the power iteration's start, kept between steps
    isnothing(after) || after(B, (; step=0, t=t0 + t))
    bar  = progress_bar("run!", progress)
    while time_left(t, duration, Δt)
        if remesh_angle > 0 && min_angle(B.mesh) < remesh_angle
            remesh!(B; α, smooth)
            verbose && @info "run!: remeshed at t = $(round(t, sigdigits=4)) s: $(B.mesh.nv) particles, $(size(B.mesh.e2n, 2)) elements"
            mon = [nearest(p) for p ∈ pos]
            λv  = power_start(SVector{2,T2}, length(B.mesh.x))     # anew: a vector interpolated through the remesh is
                                                                    # smooth, and the measure then came out low (the
                                                                    # plastic slump took twice as long)
        end
        dt  = min(dt, T2(duration) - t)
        tn  = t + dt
        h   = moves ? hsize() : zero(T2)
        big = Ref(zero(T2))
        function ok_size(Δu, geo)
            big[] = limit === :strain ? something(strain_increment(geo, B.mesh.e2n, Δu), T2(Inf)) : maximum(norm, Δu) / h
            return !adaptive || big[] ≤ β
        end
        wall   = time()
        cap    = something(itmax, isempty(out.iterations) ? 1_000_000 : max(20_000, ceil(Int, stall * maximum(out.iterations))))
        it, ok, what = advance!(stepper, t, dt, cap, ok_size, λv)
        wall   = time() - wall
        if !ok
            adaptive || error("run!: the step to t = $tn s not accepted with Δt = $dt s, fixed (an element inverted, " *
                              "or $cap iterations)")
            dt /= 2
            dt < Δt_min && error("run!: Δt below Δt_min = $Δt_min at t = $t")
            verbose && @info "run!: step to t = $(round(tn, sigdigits=4)) s refused ($it iterations, $(round(wall, digits=1)) s); Δt → $(round(dt, sigdigits=3)) s"
            continue
        end
        t = tn
        push!(out.t, t0 + t); push!(out.Δt, dt); push!(out.iterations, it)
        push!(out.kinetic, kinetic()); push!(out.vmax, fastest())
        for (k, i) ∈ enumerate(mon)
            push!(out.u[k], B.u[i]); pos[k] = B.mesh.x[i]
        end
        verbose && @info "run!: step $(length(out.Δt)) to t = $(round(t, sigdigits=4)) of $(duration) s, Δt = $(round(dt, sigdigits=3)) s: " *
                         "$it iterations, $(round(wall, digits=1)) s, vmax = $(round(out.vmax[end], sigdigits=3)) m/s"
        progress!(bar, t / T2(duration), ["iteration" => what, "step" => length(out.Δt),
                                       "t" => "$(round(t, sigdigits=4)) s", "Δt" => "$(round(dt, sigdigits=3)) s",
                                       "time" => "$(round(wall, digits=1)) s"])
        isnothing(after) || after(B, (; step=length(out.Δt), t=t0 + t))
        adaptive && big[] < β / 2 && (dt = min(dt * T2(1.25), T2(Δt_max)))
    end
    progress_done!(bar)
    return out
end

"""
    time_kind(unknowns) -> Symbol

The kind of step a period in time takes, by the fields it solves: `:run` (the displacement, with the temperature or
not), `:consolidate` (with the pore pressure), `:heat`, `:darcy`, `:thermo_flow` (through the rigid body); the key of
its defaults in `get_solver_defaults()` and of its step (`time_step`, `advance!`).
"""
function time_kind(U::Unknowns)
    n = U.names
    n ∈ ((:u,), (:u, :T)) && return :run
    n == (:u, :pw) && return :consolidate
    n == (:T,) && return :heat
    n == (:pw,) && return :darcy
    n == (:T, :pw) && return :thermo_flow
    throw(ArgumentError("run!: a period of a $(physics_name(n)) problem: not yet"))
end

# the gravity's factor at the time `t` of a period (its `ramp`), and the groups' forces' (its `load`, else the gravity's)
function ramp_factor(p::Period, t::T2) where {T2}
    return p.ramp > 0 ? min(t / T2(p.ramp), one(T2)) : one(T2)
end
function load_factor(p::Period, t::T2) where {T2}
    return p.load === nothing ? ramp_factor(p, t) : T2(p.load(t))
end
"""
    step_load(B, gravity, f; F=node_force(B)) -> (; g, force, held)

The load a step applies to the body `B`, at the gravity `gravity` [m/s²] and the factor `f` of the groups' forces and
held displacements: the body force `g`, the groups' forces `f F` (`F` their full value; `nothing` when there is none)
and the held displacements' increment from the load the body has reached (`held_increment`). What `load!` and the
mechanical steps in time apply; `reached!` records it once the step is accepted.
"""
function step_load(B::Body{T2}, gravity::Real, f::Real; F=node_force(B)) where {T2}
    g     = SVector(zero(T2), -T2(gravity))
    force = any(!iszero, F) ? (isone(f) ? F : T2(f) .* F) : nothing
    return (; g, force, held=held_increment(B, f))
end

"""
    held_increment(B, f) -> Vector{SVector{2,T2}} or nothing

The held displacements' increment that brings the body `B` from the factor it has reached (`B.factor`) to `f`: the
displacement groups' values at full load (`node_shift`) times the difference, given to `relax!` as its start (`guess`),
which DR keeps on the held components; `nothing` when nothing moves. So a held displacement follows the period's load
(its `ramp`, its `load`, or at once) and is applied once whatever the periods: a later equilibrium, at full load
already, adds nothing (each added it again until the audit of 2026-11-16).
"""
function held_increment(B::Body{T2}, f::Real) where {T2}
    df = T2(f) - T2(B.factor)
    iszero(df) && return nothing
    U  = node_shift(B)
    any(!iszero, U) || return nothing
    return df .* U
end

# the load an accepted step brought the body to (`step_load`): its gravity and its groups' factor
function reached!(B::Body, gravity::Real, f::Real)
    B.gravity = Float64(gravity)
    B.factor  = Float64(f)
    return B
end

# a dynamic step keeps its held components as they start: one that would move them is refused
function no_held_change(held)
    held === nothing ||
        throw(ArgumentError("run!: a held displacement that changes in a dynamic period: not yet (apply it in an " *
                            "equilibrium or a quasi-static period before)"))
    return nothing
end
# the held pore pressures' and heads' factor (`hydraulic_points`' `f`): the period's load, else 1 (held as given)
function water_factor(p::Period, t)
    return p.load === nothing ? 1.0 : p.load(t)
end
# whether the hydraulic part's held values change within a period (a load over time, a seepage face): its points then
# evaluated at each step of a rigid body's period, else once
function water_varies(P, p::Period)
    P.hydraulic === nothing && return false
    return p.load !== nothing || any(g -> g.kind == "seepage", P.hydraulic.groups)
end

"""
    MechanicsStep

A time step of the displacement, with the temperature or not (`time_kind` `:run`): `step!` with the inertia (a dynamic
period), `relax!` over `Δt` without it; the gravity ramped and the groups' forces scaled as the period says
(`ramp_factor`, `load_factor`), the temperature's physics evaluated on the body at each step (`thermal_points`). What
`run!` advances by (`advance!`).

# Fields
- `body ::BD`: the body.
- `run ::R`: its period run (a `PeriodRun`).
- `tol ::TL`: the step's DR tolerance (the period's `run` defaults: 1e-6).
- `inertia ::Bool`: the period dynamic.
- `thermal ::Bool`: the temperature solved with the displacement.
- `θ₁`, `θ₂`: the θ-scheme's parameters (the steps', `run_options`).

`BD`, `R`, `TL` are the fields' types.
"""
struct MechanicsStep{BD,R,TL}
    body    ::BD
    run     ::R
    tol     ::TL
    inertia ::Bool
    thermal ::Bool
    θ₁      ::Float64
    θ₂      ::Float64
end
function time_step(::Val{:run}, B::Body, r::PeriodRun, o)
    return MechanicsStep(B, r, o.tol, r.period.inertia, :T ∈ r.unknowns, Float64(o.θ₁), Float64(o.θ₂))
end

"""
    advance!(step, t, dt, cap, admissible, λv) -> (iterations, accepted, text)

One step of a period in time over `dt` from the period's time `t` (`run!`'s loop): `cap` the iteration cap, `admissible`
the step-size test (`run!`'s `ok_size`), `λv` the power iteration's start kept between steps; `text` what the progress
bar shows. A method per kind of step (`MechanicsStep`, `ConsolidationStep`, `HeatStep`, `DarcyStep`,
`ThermoFlowStep`).
"""
function advance!(k::MechanicsStep{<:Body{T2}}, t, dt, cap, admissible, λv) where {T2}
    B, r = k.body, k.run
    p  = r.period
    tn = t + dt
    gravity, f = B.physics.G * ramp_factor(p, tn), load_factor(p, tn)
    ld = step_load(B, gravity, f)
    th = k.thermal ? thermal_points(B) : nothing
    sk = with(r.solver; tol=k.tol, itmax=cap)
    k.inertia && no_held_change(ld.held)
    it, ok = k.inertia ? step!(B, ld.g, dt; k.θ₁, k.θ₂, solver=sk, admissible, λstart=λv, ld.force, thermal=th,
                               plastic=p.plastic, mixed=r.mixed) :
                         relax!(B, ld.g; solver=sk, admissible, λstart=λv, ld.force, thermal=th, Δt=dt, plastic=p.plastic,
                                mixed=r.mixed, guess=ld.held)
    ok && reached!(B, gravity, f)
    return it, ok, "relax $it"
end
