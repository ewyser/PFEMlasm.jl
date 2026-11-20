# The evolution made numerical (`sequence`: a `Sequence`, its steps and solvers by period) and run on a discretum
# (`solve!(D, S)`).

export Sequence, sequence, solve!, get_solvable_periods, LoadStepReached, TimeStepReached, StepReached

"""
    Sequence

An evolution made numerical, in time: each of its periods with its solver, which holds its steps (`Solver`). What
`solve!(D, S)` runs on a discretum; the discretum is not changed by it, so the same discretum can be run with another
sequence (a smaller step, a tighter tolerance), and going on from where a run stopped is another sequence. The
options a solver leaves to the defaults are resolved by `solve!`, which sees the body (`period_plan`): the defaults
depend on the kind of step, so on the fields that evolve, which a period may leave to the body's.

# Fields
- `evolution ::Evolution`: what it makes numerical, a reference.
- `solvers ::Vector{Solver}`: one per period, its steps `TimeSteps` for a period with a duration, `LoadSteps` for an
  equilibrium.

# Constructors
- `sequence(E; steps, options…)`; `Sequence(E, solvers)`, checked the same.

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
    sequence(E; steps=nothing, relaxation, control, remeshing, options...) -> Sequence

The evolution `E` made numerical, in time: each period's `Solver`. `steps`: one entry per period (`TimeSteps` for a
period with a duration, `LoadSteps` for an equilibrium), or one for all when the periods are of one kind; without,
`LoadSteps()` for every equilibrium, and a period in time refused (its step is not guessed). The options: flat
(`tol=1e-8`, `remesh=true`, the names of `get_solver_options`) or as groups (`relaxation=Relaxation(…)`,
`control=StepControl(…)`, `remeshing=Remeshing(…)`), each one value for every period or a vector of one per period
(`tol=[nothing, 1.0e-6]`: the first period's default), a flat option set over its group's. Named for what it decides,
as `discretize` is: how in time (the choices in space make the unknowns, so they are the discretum's).

# Throws
- `ArgumentError`: not one entry per period, a step of the wrong kind, an option that is not one.

# Examples
```julia
S = sequence(E; steps=[LoadSteps(10), TimeSteps(10.0)], tol=1.0e-8)
solve!(D, S; verbose=true)
```
"""
function sequence(E::Evolution; steps=nothing, relaxation=Relaxation(), control=StepControl(), remeshing=Remeshing(),
                  options...)
    n = length(E.periods)
    function each(v, what)                                   # one per period: given so, or one for all
        v isa AbstractVector || return fill(v, n)
        length(v) == n || throw(ArgumentError("sequence: $(length(v)) entries of $what for $n period(s)"))
        return v
    end
    st = steps === nothing ? default_steps(E.periods) : each(steps, "steps")
    rel, ctl, rem = each(relaxation, "relaxation"), each(control, "control"), each(remeshing, "remeshing")
    flat = Dict(k => each(v, k) for (k, v) ∈ pairs(options))
    solvers = [set_options(Solver(st[k], rel[k], ctl[k], rem[k]), (; (o => v[k] for (o, v) ∈ flat)...), "sequence")
               for k ∈ 1:n]
    return Sequence(E, solvers)
end

# an equilibrium's `LoadSteps()` per period, when no steps are given; a period in time refused (its step not guessed)
function default_steps(periods::AbstractVector{Period})
    for (k, p) ∈ enumerate(periods)
        p.duration === nothing ||
            throw(ArgumentError("sequence: period $k lasts $(p.duration) s: its time steps (steps, a TimeSteps per period)"))
    end
    return [LoadSteps() for _ ∈ periods]
end

"""
    LoadStepReached(step), TimeStepReached(step)

The step a period's driver has just reached, what `after(D, s)` is given (`solve!`, `load!`, `run!`; `record_frames`): a
load step of an equilibrium (`load!`) or a step in time (`run!`), by its number in the period (0: the period's
initial state). What the body reached there is the discretum's own: the time `D.progress.t`, the load
`D.progress.load` (its gravity, its factor).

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

A period with what solves it, as the drivers (`load!`, `run!`) and the kinds of step in time take it; built by
`solve!` (`period_plan`), its options resolved for its kind of step.

# Fields
- `unknowns ::Tuple{Vararg{Symbol}}`: the fields that evolve, solved for (`period_unknowns`).
- `period ::Period`: the period solved.
- `kind ::Symbol`: its kind of step: `:load` (an equilibrium, `load!`), else `time_kind`'s.
- `options ::NamedTuple`: its solver's options resolved for its kind (`run_options`).
- `mixed ::Bool`: the mixed formulation (the discretum's, `discretize`'s).
- `conditions ::Conditions`: the conditions in force over it (`conditions_in_force`): read, not copied.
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

The options of the solver `s` for period `p` taking the kind of step `kind` (`solver_options`), with the period's
`duration` and its steps': `Δt`, `Δt_min`, `Δt_max` and the θ-scheme (`θ₁`, `θ₂`, `step_theta`) for a period in
time, `load_steps` for an equilibrium.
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

The conditions in force over period `k` of the evolution `E` on the discretum `D`: the last period's up to `k` that
gives some, else those the discretum stands under (`standing`: those in force over the last period it went through),
so a later sequence starts where the last one stopped. Read, not copied. With `solve!`'s `from`, the periods before
`from` count though not solved on `D`: starting at period `k` means under the conditions in force there.

# Throws
- `ArgumentError`: none given up to `k` and the discretum stands under none (`standing`).
"""
function conditions_in_force(D::Discretum, E::Evolution, k::Int)
    for j ∈ k:-1:1
        c = E.periods[j].conditions
        c === nothing || return c
    end
    return standing(D)
end

# a discretum a period left part way (`D.progress.interrupted`) refused: its state is past what its time says
function no_interruption(D::Discretum, who)
    D.progress.interrupted && throw(ArgumentError("$who: the discretum was left part way through a period by an error, " *
                                                  "its state past where its time says: build it again"))
    return nothing
end

"""
    period_plan(D, S; from=1) -> Vector{NamedTuple}

The periods of the sequence `S` from `from` on, as `solve!` runs them on `D`, each `(; index, run)`: its index in the
evolution and its `PeriodRun` (the fields that evolve, `period_unknowns`; the period; its kind of step and its
solver's options resolved for it, `run_options`, the defaults of the kind its fields call for; the discretum's `mixed`;
the conditions in force, `conditions_in_force`), each checked against the discretum: a period it
can solve (`get_solvable_periods`), a ramp only on a discretum that has not moved, conditions for the fields it has on
the targets its space has (`check_conditions`; a roller group with a direction, `mechanical_table`), and a hydrostatic
initial pore pressure assuming the gravity of the conditions it starts under.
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

# a period run's options checked before any period is run (until 2026-11-19 by `load!` and `run!`, an error part way
# through a sequence then marking the discretum interrupted though that period had not moved it): the step-size limit
# a known one, remeshing only the mechanics' steps (`:load`, `:run`), and with the particles' spacing
function check_options(D::Discretum, r::PeriodRun, k::Int)
    kind, o = r.kind, r.options
    kind === :load || o.limit ∈ (:displacement, :strain) ||
        throw(ArgumentError("solve!: period $k: limit is :displacement or :strain, not :$(o.limit)"))
    o.remesh && kind ∉ (:load, :run) &&
        throw(ArgumentError("solve!: period $k: remeshing a period of $(fields_name(r.unknowns)): not yet"))
    o.remesh && !all(isfinite, D.particles.spacing) &&
        throw(ArgumentError("solve!: period $k: remeshing needs the particles' spacing: a discretum from discretize (the " *
                            "zones' element sizes, or a spacing given with the mesh)"))
    return nothing
end

# a hydrostatic initial pore pressure assumes a gravity (`Hydrostatic`'s `g`): a discretum that has not moved refused
# under conditions whose gravity is another (the continuum does not see the gravity, a condition); "another" beyond a
# relative 1e-12, a stated choice (the same number written twice, not two gravities)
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

The periods that can be solved, as `(unknowns, analysis)`: the fields that evolve over it (`period_unknowns`) and its
analysis (`period_analysis`). An equilibrium (`"static"`) is solved in load steps (`load!`), of the displacement
alone; a period in time by `run!`, its kind of step from the fields (`time_kind`). Not listed, not yet: the
thermo-hydro-mechanical coupling, load steps with pore water, an equilibrium of anything but the displacement (no time
passes, nothing diffuses), the temperature or the pore pressure with inertia but no displacement.
"""
function get_solvable_periods()
    return [(U, a) for (U, a, _) ∈ get_period_kinds()]
end

# the one table of what can be solved: per period, the fields that evolve, its analysis and its kind of step (`:load`,
# `load!`; in time `run!`'s, `time_kind`): what `get_solvable_periods` and `time_kind` read
function get_period_kinds()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return [(M, "static", :load), (M, "quasi-static", :run), (M, "dynamic", :run), (MT, "quasi-static", :run),
            (MT, "dynamic", :run), (T, "quasi-static", :heat), (MH, "quasi-static", :consolidate),
            (MH, "dynamic", :consolidate), (H, "quasi-static", :darcy), (TH, "quasi-static", :thermo_flow)]
end

"""
    solve!(D, S; after=nothing, from=1, verbose=false, progress=show_progress()) -> Vector{Any}

The sequence `S` run on the discretum `D`: its periods from `from` on (`period_plan`, every one checked before the
first is run), in order, each with its solver: an equilibrium by `load!` in its load steps, a period in time by `run!`
in its time steps, for the fields that evolve over it, under the conditions in force (`conditions_in_force`), from the
state the previous one left, time running on from the time the discretum has reached (`D.progress.t`, moved at each
step; each period's steps and loading on its own time). `after(D, s)` is called on each period's initial state and
after each step (`record_frames`), `s` the step reached (`LoadStepReached`, `TimeStepReached`), the time and the load
the discretum's (`D.progress`; `monitor(points)` a ready-made one). What a run reports goes with the call, as `after`
does, not with the sequence: it changes nothing in the solution: `verbose`, a line per step; `progress`, a progress
bar. Returns each period's result (`load!`'s DR iterations per load step, `run!`'s time
series). A period stopped by an error marks the discretum `interrupted` (the error rethrown): its accepted steps have
moved it part way through the period, so no `solve!` takes it again. Going on from where a run stopped is another
call, `solve!(D, sequence(E2))`, its first period without a `Ramp`.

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
