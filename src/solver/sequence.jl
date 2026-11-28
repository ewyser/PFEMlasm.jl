# The evolution made numerical in time (`sequence`: a `Sequence`, a `Solver` per period) and run on a discretum
# (`solve!(D, S)`).

export Sequence, sequence, solve!, get_solvable_periods, LoadStepReached, TimeStepReached

"""
    Sequence

An evolution made numerical in time: a `Solver` per period, holding its steps. `solve!(D, S)` runs it and changes
only the discretum, so a discretum can be run with another sequence (a smaller step, a tighter tolerance).

# Fields
- `evolution ::Evolution`: the evolution it makes numerical, a reference.
- `solvers ::Vector{Solver}`: one per period (`TimeSteps` for a period in time, `LoadSteps` for an equilibrium).

# Constructors
- `sequence(E; steps, options…)`; `Sequence(E, solvers)`, checked the same way.

# Throws
- `ArgumentError`: not one solver per period, or a solver without steps or with steps of the wrong kind.
"""
struct Sequence
    evolution ::Evolution
    solvers   ::Vector{Solver}
    function Sequence(E::Evolution, solvers::AbstractVector)
        n = length(E.periods)
        length(solvers) == n || throw(ArgumentError("sequence: $(length(solvers)) solver(s) for $n period(s)"))
        for (k, (p, s)) ∈ enumerate(zip(E.periods, solvers))
            want = p.duration === nothing ? LoadSteps : TimeSteps
            s.steps isa want || throw(ArgumentError("sequence: period $k is $(period_analysis(p)): its steps are a " *
                                                    "$want, not $(s.steps === nothing ? "none" : typeof(s.steps))"))
        end
        return new(E, collect(Solver, solvers))
    end
end

"""
    sequence(E; steps=nothing, options...) -> Sequence

Makes the evolution `E` numerical in time, a `Solver` per period. `steps` gives one entry per period (`TimeSteps` or
`LoadSteps`) or one for all; without it, every equilibrium takes `LoadSteps()` and a period in time is refused. Each
option (a field of `Solver`) is one value for every period or a vector of one per period (`nothing`: the default).

# Throws
- `ArgumentError`: not one entry per period, a step of the wrong kind, an option that is not one.

# Examples
```julia
S = sequence(E; steps=[LoadSteps(10), TimeSteps(10.0)], tol=1.0e-8)
solve!(D, S; verbose=true)
```
"""
function sequence(E::Evolution; steps=nothing, options...)
    n = length(E.periods)
    function each(v, what)                                   # one per period: given so, or one for all
        v isa AbstractVector || return fill(v, n)
        length(v) == n || throw(ArgumentError("sequence: $(length(v)) entries of $what for $n period(s)"))
        return v
    end
    st = steps === nothing ? default_steps(E.periods) : each(steps, "steps")
    per = Dict(k => each(v, k) for (k, v) ∈ pairs(options))
    return Sequence(E, [Solver(; steps=st[k], (o => v[k] for (o, v) ∈ per)...) for k ∈ 1:n])
end

# `LoadSteps()` for each equilibrium when no steps are given; a period in time refused (its step is not guessed)
function default_steps(periods::AbstractVector{Period})
    for (k, p) ∈ enumerate(periods)
        p.duration === nothing ||
            throw(ArgumentError("sequence: period $k lasts $(p.duration) s: its time steps (steps, a TimeSteps per period)"))
    end
    return [LoadSteps() for _ ∈ periods]
end

"""
    LoadStepReached(step), TimeStepReached(step)

The step a driver has just reached, given to `after(D, s)`: a load step (`load!`) or a step in time (`run!`). The
time and the load reached are the discretum's own (`D.progress`).

# Fields
- `step ::Int`: the step's number in its period (0: the initial state).
"""
struct LoadStepReached
    step ::Int
end
struct TimeStepReached
    step ::Int
end

"""
    StepReached

A step a driver reached: `LoadStepReached` or `TimeStepReached`.
"""
const StepReached = Union{LoadStepReached,TimeStepReached}

"""
    PeriodRun

A period ready to run, as the drivers (`load!`, `run!`) and the steps in time take it; `period_plan` builds it.

# Fields
- `unknowns ::Tuple{Vararg{Symbol}}`: the fields that evolve over the period (`period_unknowns`).
- `period ::Period`: the period.
- `kind ::Symbol`: its kind of step, `:load` for an equilibrium, else `time_kind`'s.
- `options ::NamedTuple`: its solver's options resolved for its kind (`run_options`).
- `mixed ::Bool`: whether the mixed formulation is used (`D.mixed`).
- `conditions ::Conditions`: the conditions in force over it (`conditions_in_force`).
"""
struct PeriodRun
    unknowns   ::Tuple{Vararg{Symbol}}
    period     ::Period
    kind       ::Symbol
    options    ::NamedTuple
    mixed      ::Bool
    conditions ::Conditions
end

"""
    run_options(s, p, kind) -> NamedTuple

The options of the solver `s` for the kind of step `kind` (`solver_options`), with the period `p`'s steps: its
`duration`, `Δt`, `Δt_min`, `Δt_max`, `θ₁`, `θ₂` (`step_theta`) in time, `load_steps` for an equilibrium.
"""
function run_options(s::Solver, p::Period, kind::Symbol)
    o, st = solver_options(s, kind), s.steps
    time = if st isa TimeSteps
        (; duration=p.duration, st.Δt, st.Δt_min, st.Δt_max, step_theta(st, kind)...)
    else
        (; load_steps=st.n)
    end
    return merge(o, time)
end

"""
    conditions_in_force(D, E, k) -> Conditions

The conditions in force over period `k` of `E`: those of the last period up to `k` that gives any, else those `D`
stands under (`standing`). The periods before `solve!`'s `from` count though they are not run.

# Throws
- `ArgumentError`: no period up to `k` gives conditions and the discretum stands under none.
"""
function conditions_in_force(D::Discretum, E::Evolution, k::Int)
    for j ∈ k:-1:1
        c = E.periods[j].conditions
        c === nothing || return c
    end
    return standing(D)
end

# refuses a discretum an error left part way through a period (`D.progress.interrupted`): its state is past its time
function no_interruption(D::Discretum, who)
    D.progress.interrupted && throw(ArgumentError("$who: the discretum was left part way through a period by an error, " *
                                                  "its state past where its time says: build it again"))
    return nothing
end

"""
    period_plan(D, S; from=1) -> Vector{NamedTuple}

The periods of `S` from `from` on, as `solve!` runs them on `D`: each `(; index, run)`, its index in the evolution
and its `PeriodRun` (the fields that evolve, the conditions in force, the kind of step and the options resolved for
it). Every period is checked before the first is run: it can be solved (`get_solvable_periods`), a `Ramp` starts
from rest, its conditions suit the discretum (`check_under`) and its options are valid (`check_options`). A
hydrostatic initial pore pressure must match the first period's gravity (`check_hydrostatic`).
"""
function period_plan(D::Discretum, S::Sequence; from::Int=1)
    E = S.evolution
    n = length(E.periods)
    1 ≤ from ≤ n || throw(ArgumentError("solve!: from period $from of $n"))
    names = keys(D.unknowns)
    plan = NamedTuple[]
    for k ∈ from:n
        p = E.periods[k]
        U = period_unknowns(p, names; who="solve!: period $k")
        (U, period_analysis(p)) ∈ get_solvable_periods() ||
            throw(ArgumentError("solve!: period $k, a $(period_analysis(p)) analysis of $(fields_name(U)): not yet"))
        p.loading isa Ramp && has_moved(D) &&
            throw(ArgumentError("solve!: period $k ramps the load from zero, but the discretum has moved (a load reached, " *
                                "or time gone by): a ramp only on the first period a body goes through"))
        c = conditions_in_force(D, E, k)
        check_under(D, c; who="solve!")
        kind = p.duration === nothing ? :load : time_kind(U)
        run  = PeriodRun(U, p, kind, run_options(S.solvers[k], p, kind), D.mixed, c)
        check_options(D, run, k)
        push!(plan, (; index=k, run))
    end
    check_hydrostatic(D, first(plan).run.conditions)
    return plan
end

# a period's options, checked before any period is run so that a bad one does not leave the discretum interrupted: a
# known step-size limit; remeshing only in the mechanics' steps (`:load`, `:mechanics`), with the particles' spacing
function check_options(D::Discretum, r::PeriodRun, k::Int)
    kind, o = r.kind, r.options
    kind === :load || o.limit ∈ (:displacement, :strain) ||
        throw(ArgumentError("solve!: period $k: limit is :displacement or :strain, not :$(o.limit)"))
    o.remesh && kind ∉ (:load, :mechanics) &&
        throw(ArgumentError("solve!: period $k: remeshing a period of $(fields_name(r.unknowns)): not yet"))
    o.remesh && !all(isfinite, D.particles.spacing) &&
        throw(ArgumentError("solve!: period $k: remeshing needs the particles' spacing: a discretum from discretize (the " *
                            "zones' element sizes, or a spacing given with the mesh)"))
    return nothing
end

# a hydrostatic initial pore pressure assumes a gravity (`Hydrostatic`'s `g`), which the continuum cannot check since
# the gravity is a condition: a discretum at rest is refused under another gravity, beyond a relative 1e-12
# (a stated choice: the same number written twice, not two gravities)
function check_hydrostatic(D::Discretum, c::Conditions)
    h = D.continuum.fields.pw
    (h isa Hydrostatic && !has_moved(D)) || return nothing
    isapprox(h.g, c.G; rtol=1.0e-12) ||
        throw(ArgumentError("solve!: the initial pore pressure is hydrostatic under g = $(h.g) m/s², the first period's " *
                            "gravity is G = $(c.G) m/s² (Hydrostatic(; surface, g))"))
    return nothing
end

"""
    get_solvable_periods() -> Vector{Tuple}

The periods that can be solved, as `(unknowns, analysis)` (`period_unknowns`, `period_analysis`): an equilibrium of
the displacement alone (`load!`), or a period in time (`run!`, `time_kind`). Not yet: the thermo-hydro-mechanical
coupling, load steps with pore water, an equilibrium of anything but the displacement (nothing diffuses without time),
and the temperature or the pore pressure with inertia but no displacement.
"""
function get_solvable_periods()
    return [(U, a) for (U, a, _) ∈ get_period_kinds()]
end

# the one table of what can be solved: the fields that evolve, the analysis and the kind of step (`:load` for `load!`,
# else one of `run!`'s); read by `get_solvable_periods` and `time_kind`
function get_period_kinds()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return [(M, "static", :load), (M, "quasi-static", :mechanics), (M, "dynamic", :mechanics), (MT, "quasi-static", :mechanics),
            (MT, "dynamic", :mechanics), (T, "quasi-static", :heat), (MH, "quasi-static", :consolidate),
            (MH, "dynamic", :consolidate), (H, "quasi-static", :darcy), (TH, "quasi-static", :thermo_flow)]
end

"""
    solve!(D, S; after=nothing, from=1, verbose=false, progress=show_progress()) -> Vector{Any}

Runs the sequence `S` on the discretum `D`, period by period from `from` on, after `period_plan` has checked them
all. Each period starts from the state the previous one left, under its conditions in force: an equilibrium is
solved by `load!`, a period in time by `run!`. The time goes on from `D.progress.t`. `after(D, s)` is called on each
period's initial state and after each step, `s` a `LoadStepReached` or `TimeStepReached` (e.g. `record_frames`,
`monitor(points)`); `verbose` logs a line per step and `progress` draws a bar.

Returns each period's result (`load!`'s or `run!`'s). An error marks the discretum `interrupted` and is rethrown, and
no `solve!` takes it again. To go on from where a run stopped, call `solve!(D, sequence(E2))`, `E2`'s first period
without a `Ramp`.

# Throws
- `ArgumentError`: as `period_plan`, before any period is run; a discretum left part way by an error
  (`D.progress.interrupted`); at a dynamic period's first step, a held displacement that changes over it (it needs the
  state the periods before leave).

# Examples
```julia
D = discretize(C; h=0.05, mixed=true)
solve!(D, sequence(E; steps=[LoadSteps(10), TimeSteps(10.0)]); after=record_frames("dump/frames.jld2"))
```
"""
function solve!(D::Discretum, S::Sequence; after=nothing, from::Int=1, verbose::Bool=false, progress=nothing)
    no_interruption(D, "solve!")
    progress = something(progress, show_progress())
    plan, results = period_plan(D, S; from), Any[]
    n = length(S.evolution.periods)
    for q ∈ plan
        r, j = q.run, q.index
        p = r.period
        @info "solve!: period $j of $n, $(period_analysis(p)) ($(fields_name(r.unknowns)))"
        D.progress.conditions = r.conditions                 # in force from now on
        try
            if p.duration === nothing
                push!(results, load!(D, r; after, verbose, progress))
            else
                t0 = D.progress.t
                push!(results, run!(D, r; t0, after, verbose, progress))
                D.progress.t = t0 + p.duration               # the period's end, exactly (its steps' sum may round)
            end
        catch
            D.progress.interrupted = true                    # its steps so far accepted: part way
            rethrow()
        end
    end
    return results
end
