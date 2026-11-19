# The evolution made numerical (`sequence`: a `Sequence`, its steps and solvers by period) and run on a discretum
# (`solve!(D, S)`). Until 2026-11-19 a `Problem` paired a discretum with its solvers, the steps given to `discretize`
# and kept by the discretum, and `extend!` appended periods to the continuum's time.

export Sequence, sequence, solve!, get_solvable_periods, LoadStepReached, TimeStepReached, StepReached

"""
    Sequence

An evolution made numerical, in time: each of its periods with its steps and its solver. What `solve!(D, S)` runs on a
discretum; the discretum is not changed by it, so the same discretum can be run with another sequence (a smaller step,
a tighter tolerance), and going on from where a run stopped is another sequence.

# Fields
- `evolution ::Evolution`: what it makes numerical, a reference.
- `steps ::Vector{Union{TimeSteps,LoadSteps}}`: one per period: `TimeSteps` for a period with a duration, `LoadSteps`
  for an equilibrium.
- `solvers ::Vector{Solver}`: one per period.

# Constructors
- `sequence(E; steps, solver)`.
"""
struct Sequence
    evolution ::Evolution
    steps     ::Vector{Union{TimeSteps,LoadSteps}}
    solvers   ::Vector{Solver}
end

"""
    sequence(E; steps=nothing, solver=Solver()) -> Sequence

The evolution `E` made numerical, in time: one entry of `steps` per period (`TimeSteps` for a period with a duration,
`LoadSteps` for an equilibrium; without, `LoadSteps()` for every equilibrium, and a period in time refused: its step
is not guessed) and its `solver`, one `Solver` for every period or a vector of one per period. Named for what it
decides, as `discretize` is: how in time (the choices in space make the unknowns, so they are the discretum's).

# Throws
- `ArgumentError`: not one entry of `steps` or of `solver` per period, or a step of the wrong kind.

# Examples
```julia
S = sequence(E; steps=[LoadSteps(10), TimeSteps(10.0)], solver=Solver(; tol=1.0e-8))
solve!(D, S)
```
"""
function sequence(E::Evolution; steps=nothing, solver=Solver())
    n = length(E.periods)
    solvers = solver isa Solver ? fill(solver, n) : collect(Solver, solver)
    length(solvers) == n ||
        throw(ArgumentError("sequence: $(length(solvers)) solver(s) for $n period(s)"))
    return Sequence(E, time_steps(E.periods, steps), solvers)
end

# one time discretization per period, of the period's kind; an equilibrium's `LoadSteps()` by default
function time_steps(periods::AbstractVector{Period}, steps)
    if steps === nothing
        for (k, p) ∈ enumerate(periods)
            p.duration === nothing ||
                throw(ArgumentError("sequence: period $k lasts $(p.duration) s: its time steps (steps, a TimeSteps per period)"))
        end
        return Union{TimeSteps,LoadSteps}[LoadSteps() for _ ∈ periods]
    end
    length(steps) == length(periods) ||
        throw(ArgumentError("sequence: $(length(steps)) entries of steps for $(length(periods)) period(s)"))
    for (k, (p, s)) ∈ enumerate(zip(periods, steps))
        want = p.duration === nothing ? LoadSteps : TimeSteps
        s isa want || throw(ArgumentError("sequence: period $k is $(period_analysis(p)): its steps are a $want, not $(typeof(s))"))
    end
    return collect(Union{TimeSteps,LoadSteps}, steps)
end

"""
    LoadStepReached(step), TimeStepReached(step)

The step a period's driver has just reached, what `after(D, s)` is given (`solve!`, `load!`, `run!`; `record_frames`): a
load step of an equilibrium (`load!`) or a step in time (`run!`), by its number in the period (0: the period's
initial state). What the body reached there is the discretum's own: the time `D.progress.t`, the load
`D.progress.load` (its gravity, its factor). Until 2026-11-19 `after` was given `(; step, t)` or `(; step, g, load)`,
and a frame told the kind of step by a `NaN` in its time or its gravity.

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
`solve!`.

# Fields
- `unknowns ::Tuple{Vararg{Symbol}}`: the fields that evolve, solved for (`period_unknowns`).
- `solver ::Solver`: how.
- `period ::Period`: the period solved.
- `steps ::Union{TimeSteps,LoadSteps}`: its time discretization.
- `mixed ::Bool`: the mixed formulation (the discretum's, `discretize`'s).
- `conditions ::Conditions`: the conditions in force over it (`conditions_in_force`): read, not copied.
"""
struct PeriodRun
    unknowns   ::Tuple{Vararg{Symbol}}
    solver     ::Solver
    period     ::Period
    steps      ::Union{TimeSteps,LoadSteps}
    mixed      ::Bool
    conditions ::Conditions
end

"""
    run_options(r, kind) -> NamedTuple

The options of a period run for the kind of step `kind` (`solver_options`), with the period's `duration` and its
steps': `Δt`, `Δt_min`, `Δt_max` and the θ-scheme (`θ₁`, `θ₂`, `step_theta`) for a period in time, `load_steps` for an
equilibrium. The mixed formulation is read from the run (`r.mixed`).
"""
function run_options(r::PeriodRun, kind::Symbol)
    o = solver_options(r.solver, kind)
    s = r.steps
    time = if s isa TimeSteps
        (; duration=r.period.duration, s.Δt, s.Δt_min, s.Δt_max, step_theta(s, kind)...)
    else
        (; load_steps=s.n)
    end
    return merge(o, time)
end

"""
    conditions_in_force(D, E, k) -> Conditions

The conditions in force over period `k` of the evolution `E` on the discretum `D`: the last period's up to `k` that
gives some, else those the discretum stands under (`D.progress.conditions`, those in force over the last period it
went through), so a later sequence starts where the last one stopped. Read, not copied (until 2026-11-19 a whole `Physics` rebuilt by `with_conditions`,
held by the discretum).

# Throws
- `ArgumentError`: none given up to `k` and the discretum stands under none (a first sequence's first period gives
  them).
"""
function conditions_in_force(D::Discretum, E::Evolution, k::Int)
    for j ∈ k:-1:1
        c = E.periods[j].conditions
        c === nothing || return c
    end
    c = D.progress.conditions
    c === nothing && throw(ArgumentError("solve!: period $k gives no conditions, nor does one before it, and the " *
                                         "discretum stands under none yet (a first sequence's first period gives them: " *
                                         "Period(; conditions=Conditions(…)))"))
    return c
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
evolution and its `PeriodRun` (the fields that evolve, `period_unknowns`; the solver, the period, its steps; the
discretum's `mixed`; the conditions in force, `conditions_in_force`), each checked against the discretum: a period it
can solve (`get_solvable_periods`), conditions for the fields it has on the targets its space has
(`check_conditions`; a roller group with a direction, `mechanical_table`), and a hydrostatic initial pore pressure assuming the gravity of the conditions it starts under.
"""
function period_plan(D::Discretum, S::Sequence; from::Int=1)
    E = S.evolution
    n = length(E.periods)
    1 ≤ from ≤ n || throw(ArgumentError("solve!: from period $from of $n"))
    names = keys(D.unknowns)
    plan = NamedTuple[]
    for k ∈ from:n
        p = E.periods[k]
        U = period_unknowns(p, names)
        (U, period_analysis(p)) ∈ get_solvable_periods() ||
            throw(ArgumentError("solve!: period $k, a $(period_analysis(p)) analysis of a $(physics_name(U)) problem: not yet"))
        c = conditions_in_force(D, E, k)
        check_conditions(D.continuum.space, names, c)
        has_field(D, :u) && mechanical_table(D, c)          # a roller group has a direction (until 2026-11-19
                                                             # checked by `discretize`, the conditions then the physics')
        push!(plan, (; index=k, run=PeriodRun(U, S.solvers[k], p, S.steps[k], D.mixed, c)))
    end
    check_hydrostatic(D, first(plan).run.conditions)
    return plan
end

# a hydrostatic initial pore pressure assumes a gravity (`Hydrostatic`'s `g`): a discretum that has not moved refused
# under conditions whose gravity is another (the continuum does not see the gravity, a condition)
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
# `load!`; in time `run!`'s, `time_kind`): what `get_solvable_periods` and `time_kind` read (until 2026-11-17 two
# tables, which agreed only by care)
function get_period_kinds()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return [(M, "static", :load), (M, "quasi-static", :run), (M, "dynamic", :run), (MT, "quasi-static", :run),
            (MT, "dynamic", :run), (T, "quasi-static", :heat), (MH, "quasi-static", :consolidate),
            (MH, "dynamic", :consolidate), (H, "quasi-static", :darcy), (TH, "quasi-static", :thermo_flow)]
end

"""
    solve!(D, S; after=nothing, from=1) -> Vector{Any}

The sequence `S` run on the discretum `D`: its periods from `from` on (`period_plan`, every one checked before the
first is run), in order, each with its solver: an equilibrium by `load!` in its load steps, a period in time by `run!`
in its time steps, for the fields that evolve over it, under the conditions in force (`conditions_in_force`), from the
state the previous one left, time running on from the time the discretum has reached (`D.progress.t`, moved at each
step; each period's steps and loading on its own time). `after(D, s)` is called on each period's initial state and
after each step (`record_frames`), `s` the step reached (`LoadStepReached`, `TimeStepReached`), the time and the load
the discretum's (`D.progress`). Returns each period's result
(`load!`'s DR iterations per load step, `run!`'s time series): as many as it solved. A period stopped by an error marks
the discretum `interrupted` (the error rethrown): its accepted steps have moved it part way through the period, so no
`solve!` takes it again. Going on from where a run stopped is another call, `solve!(D, sequence(E2))`.

# Throws
- `ArgumentError`: as `period_plan`; a discretum left part way by an error (`D.progress.interrupted`).

# Examples
```julia
D = discretize(C; h=0.05, mixed=true)
solve!(D, sequence(E; steps=[LoadSteps(10), TimeSteps(10.0)]); after=record_frames("dump/frames.jld2"))
```
"""
function solve!(D::Discretum, S::Sequence; after=nothing, from::Int=1)
    no_interruption(D, "solve!")
    plan, results = period_plan(D, S; from), Any[]
    n = length(S.evolution.periods)
    for q ∈ plan
        r, j = q.run, q.index
        p = r.period
        @info "solve!: period $j of $n, $(period_analysis(p)) ($(physics_name(r.unknowns)))"
        D.progress.conditions = r.conditions                 # in force from now on
        try
            if p.duration === nothing
                push!(results, load!(D, r; after))
            else
                t0 = D.progress.t
                push!(results, run!(D, r; t0, after))
                D.progress.t = t0 + p.duration               # the period's end, exactly (its steps' sum may round)
            end
        catch
            D.progress.interrupted = true                    # its steps so far accepted: part way
            rethrow()
        end
    end
    return results
end
