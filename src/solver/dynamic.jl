export kinetic_energy

"""
    Dynamic{T2}

One implicit time step of the θ-scheme of Zhang, Krabbenhøft, Pedroso, Lyamin, Sheng, Vicente da Silva & Wang (2013,
Comput Geotech 54:133, §4.1, Eqs 6–9):

    ∇ᵀ[θ₁σₙ₊₁ + (1 − θ₁)σₙ] + b = ρ (vₙ₊₁ − vₙ)/Δt,     θ₂vₙ₊₁ + (1 − θ₂)vₙ = Δu/Δt.

It is solved for `Δu` as a static-like problem (their Eq 7, `ρ̃ = ρ/(θ₁θ₂)`) by the same dynamic relaxation as a load
step (`residual!`, `relax!`). The scheme is unconditionally stable for `θ₁, θ₂ ≥ ½`. `θ₁ = θ₂ = ½` is Newmark's average
acceleration (no numerical damping); `θ₁ = θ₂ = 1` is backward Euler (strongly damping, as in Wang & Lei 2023 and
Sutcliffe et al. 2026 §2.2).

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
    internal_force(D; conditions=standing(D), fixed=node_fixed(D, conditions), geo, pw=nothing, retention=Saturated())
        -> Vector{SVector{2,T2}}

Returns each node's internal force `fⁱⁿᵗ = ∫ σ ∇ₓN dΩ` in the discretum's current state, zero on the components held
under `conditions` (`fixed`; a caller that has them passes them). `σ = τ/J` is the stored, converged stress on the
current mesh; with a pore pressure `pw` (per vertex), it is the total stress `σ' − S_w p_w I` (Bishop, `retention`).

The stress is the stored one, not rebuilt by the law from the stored strain. Under the mixed formulation the strain
carries the step's trial pressure, not the element pressure the step was in equilibrium with, and a rebuilt stress
would set a mixed body at rest moving in a dynamic period.
"""
function internal_force(D::Discretum{T2}; conditions::Conditions=standing(D), fixed=node_fixed(D, conditions),
                        geo::FiniteElements{T2,NN,NQ,L}=FiniteElements(D.mesh), pw=nothing,
                        retention::Retention=Saturated()) where {T2,NN,NQ,L}
    e2n = D.mesh.e2n
    fe  = Matrix{SVector{2,T2}}(undef, NN, size(e2n, 2))
    Threads.@threads for e ∈ axes(e2n, 2)
        f = zero(SMatrix{NN,2,T2,L})
        for q ∈ 1:NQ
            σ = get_tensor(D.state.τ[q, e], Val(2)) / D.state.J[q, e]
            if pw !== nothing                              # written out as in `residual!` (muladd fusion)
                Pw = corners(pw, e2n, e)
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
            E += M[a, b] * dot(D.unknowns.u.v[e2n[a, e]], D.unknowns.u.v[e2n[b, e]])
        end
    end
    return E / 2
end

"""
    step!(D, g, Δt; conditions=standing(D), θ₁=0.5, θ₂=0.5, admissible=nothing, solver=Solver(), options, geo,
          kwargs...) -> (iterations, status, outer)

Takes one implicit time step of length `Δt` under gravity `g` (the θ-scheme of `Dynamic`), solved and accepted by
`relax!`. `status` is `relax!`'s; `D` is unchanged unless the step is accepted. `run!` calls it for each step with
inertia (`time_step`), with its period's θ-scheme and resolved `options`. Called directly (in the tests), it takes
`solver`'s options with its `step` defaults. The other keywords pass on to `relax!`.

With `predict`, the iteration starts from `Δu = vₙΔt`, the step at constant velocity, instead of 0. It is closer
whenever the body moves, and the solution is the same to the tolerance (a stated choice; Newmark's predictor would add
`Δt²aₙ/4`, but `aₙ` is not kept). A predictor that inverts an element is not used. A step that fails from it
(`:inverted`, `:diverged`, `:capped`) is solved again from 0 before it is refused: which iterates invert an element
depends on the start, as seen on the plastic slump.
"""
function step!(D::Discretum{T2}, g::SVector{2,T2}, Δt::Real; conditions::Conditions=standing(D), θ₁::Real=0.5, θ₂::Real=0.5,
               admissible=nothing, solver::Solver=Solver(), options=solver_options(solver, :step), geo=FiniteElements(D.mesh),
               kwargs...) where {T2}
    predict = options.predict
    fixed = node_fixed(D, conditions)                        # this step's: a node held from now on starts where it is
    fₙ  = θ₁ < 1 ? internal_force(D; conditions, fixed, geo) : SVector{2,T2}[]
    dyn = Dynamic{T2}(T2(Δt), T2(θ₁), T2(θ₂), copy(D.unknowns.u.v), fₙ)
    guess = predict ? [dyn.v[n] * T2(Δt) .* .!fixed[n] for n ∈ eachindex(dyn.v)] : nothing
    if guess !== nothing && strain_increment(geo, D.mesh.e2n, guess) === nothing
        guess = nothing                                      # the predictor inverts an element
    end
    it, status, outer = relax!(D, g; conditions, dynamic=dyn, admissible, guess, options, geo, kwargs...)
    if status ∉ (:converged, :inadmissible) && guess !== nothing && it < options.itmax   # failed from the predictor:
        it₀, status, outer = relax!(D, g; conditions, dynamic=dyn, admissible, options=merge(options, (; itmax=options.itmax - it)),
                                    geo, kwargs...)          # once more from 0, with what is left of the step's `itmax`
        it += it₀
    end
    return it, status, outer
end

"""
    strain_increment(geo, e2n, Δu) -> Union{T2,Nothing}

Returns the largest displacement-gradient increment `‖∇Δu‖` over the quadrature points (Frobenius norm, on the step's
start configuration `geo`), or `nothing` if `Δu` inverts one (`det(I + ∇Δu) ≤ 0`).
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

# whether `run!`'s time loop takes another step: more than a millionth of `Δt` (a stated choice) remains to
# `duration`. Summing Δt can land a few rounding errors short of `duration`, and DR does not converge on that sliver
# of a step (~1e-13 Δt, a near-singular system: the Darcy flow spent its 1e6 iterations on one in the tests).
function time_left(t::T2, duration, Δt) where {T2}
    return T2(duration) - t > T2(1.0e-6) * T2(Δt)
end

"""
    run!(D, r; t0=0, after=nothing, verbose=false, progress=false) -> NamedTuple

Solves a period in time (a `Period` with a duration; `solve!` calls it) on the discretum `D` and returns its time
series. `r` is the `PeriodRun`: its options hold the duration, the first step `Δt` and its bounds (`TimeSteps`), with
the defaults of its kind of step (`time_kind`, `get_solver_defaults`). One time loop serves every physics; each kind of
step has its step function (`time_step`).

With `adaptive` (the mechanics' default), a step whose increment exceeds `β`, or that the solver does not accept, is
refused and `Δt` halved. After an accepted step with an increment below `β/2`, `Δt` grows by 1.25, up to `Δt_max`
(both numbers a stated choice). Below `Δt_min`, or with a fixed `Δt`, a refused step is an error. `limit` says how
the increment is measured:
- `:displacement`: the largest nodal `|Δu|` over the element size `√(2·mean area)` (Wang & Lei 2023: the incremental
  displacement smaller than the element size); `β = 0.1`, a stated choice. It also limits a rigid motion: a body moving
  at speed `v` gets `Δt ≤ βh/v`, smaller as the mesh is refined;
- `:strain`: the largest `‖∇Δu‖` over the quadrature points on the step's start configuration (`strain_increment`);
  `β = 0.02`, a stated choice. Only the deformation is limited, so the accuracy in time is then `Δt_max`'s.

Without `itmax`, a step's iteration cap is `stall` times the most iterations an accepted step has taken, at least 20,000
(a body starting at rest takes few iterations per step at first), as in `load!` (`iteration_cap`). Both numbers are
stated choices: with a cap of 1e6, the plastic slump (`dump/popov/`) once spent over 20 min (300k+ iterations) on one
step, where accepted steps took ~30. The power iteration measuring `λmax` (`iterate_step!`) starts from the previous
step's last vector, anew after a remesh and at each step of a consolidation. `tol` is 1e-6 for the mechanics, a stated
choice, far below the error of the time discretisation (on the plastic slump, `dump/cost/tol.jl`: 1e-9 → 1e-6 moved
the surface by 4e-5 m after 3 s, against 1e-3 from halving Δt, and cut the iterations by 31%); 1e-9 for the others.

Before each step of the mechanics, the particles are remeshed as in `load!`. `after(D, TimeStepReached(k))` is called
on the initial state and after each step, with `D.progress.t` the sequence's time (`t0` is the period's start; the
period's own time, from 0, sets its steps and its loading). `progress` shows a progress bar, `verbose` logs a line per
step, refused step and remesh.

The time series is `(; t, Δt, iterations, kinetic, vmax)`: the time [s] (the sequence's), the step [s], the DR
iterations, the kinetic energy [J/m] and the largest node speed [m/s], the last two zero when the displacement is not
solved. To follow a displacement in time, pass an `after` (`monitor(points)`).
"""
function run!(D::Discretum{T2}, r::PeriodRun; t0::Real=0, after=nothing, verbose::Bool=false,
              progress::Bool=false) where {T2}
    kind, o = r.kind, r.options
    duration, Δt = o.duration, o.Δt
    moves  = :u ∈ r.unknowns
    adaptive = o.adaptive && moves                            # the size control measures the displacement's increment
    limit, stall, itmax = o.limit, o.stall, o.itmax
    β      = something(o.β, limit === :strain ? 0.02 : 0.1)
    Δt_max, Δt_min = o.Δt_max, o.Δt_min
    hold_period_start!(D, r)                                  # the held values: the period's initial state there
    step    = time_step(Val(kind), D, r)
    kinetic()  = moves ? kinetic_energy(D) : zero(T2)
    fastest()  = moves ? maximum(norm, D.unknowns.u.v; init=zero(T2)) : zero(T2)
    out  = (; t=T2[t0], Δt=T2[], iterations=Int[], kinetic=T2[kinetic()], vmax=T2[fastest()])
    t, dt = zero(T2), T2(Δt)
    hsize() = mesher_size(FiniteElements(D.mesh))            # the mesher's h, √2 `element_size`
    λv   = power_start(SVector{2,T2}, length(D.mesh.x))     # the power iteration's start, kept between steps
    D.progress.t = Float64(t0)                                # the time reached, at each step
    isnothing(after) || after(D, TimeStepReached(0))
    bar  = progress_bar("run!", progress)
    while time_left(t, duration, Δt)
        if maybe_remesh!(D, o, r.conditions)
            verbose && @info "run!: remeshed at t = $(round(t, sigdigits=4)) s: $(D.mesh.nv) particles, $(size(D.mesh.e2n, 2)) elements"
            λv  = power_start(SVector{2,T2}, length(D.mesh.x))     # anew: a vector interpolated through the remesh is
                                                                    # smooth and measures λmax low (the plastic slump
                                                                    # took twice as long)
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
        it, status, what = step(t, dt, cap, ok_size, λv)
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
        verbose && @info "run!: step $(length(out.Δt)) to t = $(round(t, sigdigits=4)) of $(duration) s, Δt = $(round(dt, sigdigits=3)) s: " *
                         "$it iterations, $(round(wall, digits=1)) s, vmax = $(round(out.vmax[end], sigdigits=3)) m/s"
        progress!(bar, t / T2(duration), ["iteration" => what, "step" => length(out.Δt),
                                       "t" => "$(round(t, sigdigits=4)) s", "Δt" => "$(round(dt, sigdigits=3)) s",
                                       "time" => "$(round(wall, digits=1)) s"])
        D.progress.t = Float64(t0 + t)
        isnothing(after) || after(D, TimeStepReached(length(out.Δt)))
        adaptive && big[] < β / 2 && (dt = min(dt * T2(1.25), T2(Δt_max)))
    end
    progress_done!(bar)
    return out
end

"""
    hold_period_start!(D, r) -> D

Sets the held values of the fields a period in time evolves (`r`, a `PeriodRun`) on the discretum before the first
step: the temperature at its held vertices, and the pore pressure at its drained ones, at the period's load at its start
(`water_factor`). A boundary condition applies from the period's start (`t = 0⁺`), so the held values are the initial
state there, as at the drained face of Terzaghi's and the diffusion series at 0. Within the period, each step starts
from the discretum's state and then holds (`PorePressure`, `Temperature`, `darcy_step!`, `heat_step!`,
`thermo_flow_step!`), so a held value that changes in time counts its change over the step as any other vertex does.
"""
function hold_period_start!(D::Discretum, r::PeriodRun)
    if :T ∈ r.unknowns
        th = thermal_points(D, r.conditions)
        hold!(D.unknowns.T, th.held, th.value)
    end
    if :pw ∈ r.unknowns
        d = hydraulic_points(D, r.conditions, r.period, 0.0)
        hold!(D.unknowns.pw, d.held, d.value)
    end
    return D
end

"""
    time_kind(unknowns) -> Symbol

Returns the kind of step a period in time takes, by the fields it solves: `:mechanics` (the displacement, with the
temperature or not), `:consolidate` (with the pore pressure), `:heat`, `:darcy` or `:thermo_flow` (through a rigid
body). The kind is the key of its defaults in `get_solver_defaults()` and of its step function (`time_step`).
"""
function time_kind(U::Tuple)
    k = findfirst(((n, a, _),) -> n == U && a != "static", get_period_kinds())   # the table's (`get_period_kinds`)
    k === nothing && throw(ArgumentError("run!: a period of $(fields_name(U)): not yet"))
    return get_period_kinds()[k][3]
end

"""
    step_load(D, c, gravity, f; F=node_force(D, c)) -> (; g, force)

Returns the load a step applies to the discretum `D` under the conditions `c`: the body force `g` at the gravity
`gravity` [m/s²] and the forces `f F` at the factor `f` (`F` their full value, `node_force`; `nothing` when there are
none). The held displacements are moved apart (`held_increment`, `load_held`). `reached!` records the load once the
step is accepted.
"""
function step_load(D::Discretum{T2}, c::Conditions, gravity::Real, f::Real; F=node_force(D, c)) where {T2}
    g     = SVector(zero(T2), -T2(gravity))
    force = any(!iszero, F) ? (isone(f) ? F : T2(f) .* F) : nothing
    return (; g, force)
end

"""
    held_increment(D, c, f) -> Vector{SVector{2,T2}} or nothing

The increment of the held displacements that takes the discretum `D` from the load factor it has reached
(`D.progress.load.factor`) to `f` under the conditions `c`, or `nothing` when nothing moves. `relax!` starts from it
(`guess`), and DR keeps it on the held components.

Under the conditions the load was reached under, it is `(f − factor) U`, `U` the held values at full load
(`node_shift`): a held displacement is applied once, so a later equilibrium at full load adds nothing. Under other
conditions (compared by value) it is `f U − factor U₀`, `U₀` the old conditions' values, so a changed or added held
displacement is applied from where the nodes stand.
"""
function held_increment(D::Discretum{T2}, c::Conditions, f::Real) where {T2}
    L = D.progress.load
    if L.conditions === nothing || L.conditions == c         # the same conditions: the factor's increment
        df = T2(f) - T2(L.factor)
        iszero(df) && return nothing
        U  = node_shift(D, c)
        any(!iszero, U) || return nothing
        return df .* U
    end
    H = T2(f) .* node_shift(D, c) .- T2(L.factor) .* node_shift(D, L.conditions)
    return any(!iszero, H) ? H : nothing
end

# the increment of the held displacements over one load step of `load!`, from the fraction `s0` to `s` of the way, the
# equilibrium having started at the factor `f0` under the conditions `c0`, now under `c`. Under the same conditions it
# is `held_increment`'s; under changed ones, the difference spread over the steps, `(s − s0)(U − f0 U₀)`, so that
# halving a refused step halves it too
function load_held(D::Discretum{T2}, c::Conditions, c0, f0::Real, s0::Real, s::Real) where {T2}
    (c0 === nothing || c0 == c) && return held_increment(D, c, f0 + (1 - f0) * s)
    H = T2(s - s0) .* (node_shift(D, c) .- T2(f0) .* node_shift(D, c0))
    return any(!iszero, H) ? H : nothing
end

# records the load an accepted step brought the discretum to (`step_load`): its gravity, its factor and the conditions
# `c` in force, by value (`LoadReached`)
function reached!(D::Discretum, c::Conditions, gravity::Real, f::Real)
    D.progress.load = LoadReached(Float64(gravity), Float64(f), c)
    return D
end

# a dynamic step keeps its held components where they start: a held displacement that would move them is refused
function no_held_change(held)
    held === nothing ||
        throw(ArgumentError("run!: a held displacement that changes in a dynamic period: not yet (apply it in an " *
                            "equilibrium or a quasi-static period before)"))
    return nothing
end
# whether the pore pressure's held values change within the period `p` (a loading in time, or a seepage face among the
# conditions `c`); if so, a rigid body's period evaluates its points at each step, else once
function water_varies(D::Discretum, c::Conditions, p::Period)
    has_field(D, :pw) || return false
    return p.loading !== nothing || any(p -> last(p) isa Seepage, hydraulic_on(c))
end

"""
    time_step(Val(kind), D, r) -> step

Returns the step function of a period in time of the kind `kind` (`time_kind`), for the period run `r` on `D`.
`step(t, dt, cap, admissible, λv) -> (iterations, status, text)` advances the discretum over `dt` from the period's
time `t`, with the iteration cap `cap`, the step-size test `admissible` and the power iteration's start `λv`, kept
between steps (`run!`). A `status` other than `:converged` (`step_status`) leaves the discretum unchanged; `text` is
for the progress bar. What a kind evaluates once per period is made before the function is returned. Methods:
`:mechanics` here, `:consolidate` and `:darcy` in `hydro.jl`, `:heat` in `thermal.jl`, `:thermo_flow` in
`thermohydro.jl`.

`:mechanics` solves the displacement, with the temperature or not: `step!` with inertia, else `relax!` over `dt`, a
quasi-static step whose velocity is its rate. The load is the gravity `G` of the conditions and their forces
(`node_force`), ramped linearly over the period's `Ramp` (`ramp_factor`; none: at once), or the forces scaled by its
`History` (`load_factor`) with the gravity in full. With the temperature, its physics is evaluated at each step
(`thermal_points`: the porosity follows the volume change, and a remeshed body needs its own), and the temperature is
relaxed with the displacement. The options are the period's, with the `mechanics` defaults (`run_options`).
"""
function time_step(::Val{:mechanics}, D::Discretum{T2}, r::PeriodRun) where {T2}
    p, c, o = r.period, r.conditions, r.options
    thermal = :T ∈ r.unknowns
    return function (t, dt, cap, admissible, λv)
        tn = t + dt
        gravity, f = c.G * ramp_factor(p, tn), load_factor(p, tn)
        ld = step_load(D, c, gravity, f)
        held = held_increment(D, c, f)
        th = thermal ? thermal_points(D, c) : nothing
        options = merge(o, (; itmax=cap))
        geo = FiniteElements(D.mesh)                          # the step's start configuration, built once for it
        p.inertia && no_held_change(held)
        it, status = p.inertia ? step!(D, ld.g, dt; conditions=c, o.θ₁, o.θ₂, options, geo, admissible, λstart=λv,
                                       ld.force, coupled=th, plastic=p.plastic, mixed=r.mixed) :
                                 relax!(D, ld.g; conditions=c, options, geo, admissible, λstart=λv, ld.force, coupled=th,
                                        Δt=dt, plastic=p.plastic, mixed=r.mixed, guess=held)
        status === :converged && reached!(D, c, gravity, f)
        return it, status, "relax $it"
    end
end
