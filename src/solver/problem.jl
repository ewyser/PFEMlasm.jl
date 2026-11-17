export Problem, solve!, extend!, get_solvable_periods

"""
    Problem(D, solver=Solver(); after=nothing)
    Problem(D, solvers; after=nothing)

What is solved and how: a discretum (the continuum it discretizes in space and time, and its state) and the solver of each
period of its continuum's time it has not yet gone through: one `Solver` for all of them, or one per period
(`solvers`, a vector), in order. What each period solves for is the continuum's (`period_unknowns`, `period_plan`). `solve!(problem)`
runs them on the discretum, from the state it stands in, time running on across the periods with a duration;
`after(D, (; step, t, …))` is called on the initial state and after each step (`record_frames`). To go on from there,
`extend!` the discretum's history and make another problem.

# Fields
- `discretum ::DT`: the discretum, a discretized continuum (`discretize`).
- `start ::Int`: the periods the discretum had gone through when the problem was made (`D.progress.solved`): it solves the next
  `length(solvers)`.
- `solvers ::Vector{Solver}`: one per period it solves.
- `after`: what is called after each step, or `nothing`.

`DT` is the discretum's type.

# Throws
- `ArgumentError`: a discretum a period left part way by an error
  (`D.progress.interrupted`); not one solver per period left; a combination of unknowns and analysis (static, quasi-static,
  dynamic) that cannot be solved yet (`get_solvable_periods`).
"""
struct Problem{DT<:Discretum}
    discretum ::DT
    start   ::Int
    solvers ::Vector{Solver}
    after   ::Any
end
function Problem(D::Discretum, solvers::AbstractVector; after=nothing)
    no_interruption(D, "Problem")
    plan = period_plan(D)
    length(solvers) == length(plan) ||
        throw(ArgumentError("Problem: $(length(solvers)) solver(s) for the $(length(plan)) period(s) the discretum has not solved"))
    for q ∈ plan
        (q.unknowns.names, period_analysis(q.period)) ∈ get_solvable_periods() ||
            throw(ArgumentError("Problem: period $(q.index), a $(period_analysis(q.period)) analysis of a " *
                                "$(physics_name(q.unknowns.names)) problem: not yet"))
    end
    return Problem(D, D.progress.solved, collect(Solver, solvers), after)
end
function Problem(D::Discretum, solver::Solver=Solver(); after=nothing)
    left = D.progress.interrupted ? 0 : length(period_plan(D))
    return Problem(D, fill(solver, left); after)
end

# a discretum a period left part way (`D.progress.interrupted`) refused: its state is past what its count of periods and time say
function no_interruption(D::Discretum, who)
    D.progress.interrupted && throw(ArgumentError("$who: the discretum was left part way through period $(D.progress.solved + 1) by an error, " *
                                         "its state past where its periods and time say: build it again"))
    return nothing
end

"""
    period_plan(D) -> Vector{NamedTuple}

The periods of the discretum's continuum's time it has not gone through, in order, each as `(; index, period, physics,
unknowns)`: its index in the time, the `Period`, the physics in force over it (`physics_in_force`, from the discretum's) and
the fields that evolve over it (`period_unknowns`). What `Problem` checks and `solve!` runs.
"""
function period_plan(D::Discretum)
    periods = D.continuum.time.periods[D.progress.solved + 1:end]
    return [(; index=D.progress.solved + k, period=p, physics=P, unknowns=period_unknowns(p, P))
            for (k, (p, P)) ∈ enumerate(zip(periods, physics_in_force(periods, D.physics)))]
end

"""
    extend!(D, periods; steps=nothing, initial=Initial()) -> D

The discretum's history extended: `periods` appended to its continuum's time and their time discretization (`steps`, one
`TimeSteps` or `LoadSteps` per period, as `discretize`'s) to its steps, checked as when they are made
(the whole history, from the continuum's initial physics). The next `Problem` on `D` solves them, from the state the discretum stands in and the time it has reached (`D.progress.t`); a problem made before solves only the periods it was made for. The
initial state is the discretum's own: `Initial` is not applied again, but to a field a new period brings (the
temperature, the pore pressure), which starts from `initial`'s value (or the continuum's `Initial`); a temperature
brought without one is refused (it would start at 0 K).

# Throws
- `ArgumentError`: the periods or steps refused (`Continuum`, `discretize`'s checks); an `initial` value for a field the
  discretum has already.

# Examples
```julia
solve!(Problem(D))                                                        # its periods so far
extend!(D, [Period(; duration=1.0, load=LoadHistory([0.0], [0.0]))]; steps=[TimeSteps(1.0)])
solve!(Problem(D))                                                        # the one added
```
"""
function extend!(D::Discretum, periods; steps=nothing, initial::Initial=Initial())
    C    = D.continuum
    more = collect(Period, periods)
    new  = time_steps(Time(; periods=more), steps)
    for (n, v, has) ∈ ((:T, initial.T, D.thermal !== nothing), (:pw, initial.pw, D.hydraulic !== nothing))
        v === nothing || !has ||
            throw(ArgumentError("extend!: an initial $n, but the discretum has it already (its state is its own)"))
    end
    ini  = Initial(something(initial.T, C.time.initial.T, Some(nothing)), something(initial.pw, C.time.initial.pw, Some(nothing)))
    time = Time(ini, [C.time.periods; more])
    C2   = Continuum(C.space, time, C.physics)              # the whole history checked again
    had  = (D.thermal !== nothing, D.hydraulic !== nothing)
    D.continuum = C2
    append!(D.steps, new)
    add_unknowns!(D, continuum_fields(C2))                  # a field a new period brings, from its initial value
    fields = Symbol[]
    had[1] || D.thermal === nothing || push!(fields, :T)
    had[2] || D.hydraulic === nothing || push!(fields, :pw)
    return isempty(fields) ? D : initial_state!(D, C2; fields)
end

"""
    get_solvable_periods() -> Vector{Tuple}

The periods that can be solved, as `(unknowns, analysis)`: the fields that evolve over it (`period_unknowns`,
`Unknowns`' names) and its analysis (`period_analysis`). An equilibrium (`"static"`) is solved in load steps (`load!`),
of the displacement alone; a period in time by `run!`, its kind of step from the fields (`time_kind`). Not listed,
not yet: the thermo-hydro-mechanical coupling, load steps with pore water, an equilibrium of anything but the
displacement (no time passes, nothing diffuses), the temperature or the pore pressure with inertia but no displacement.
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
    solve!(problem) -> Vector{Any}

The periods the problem was made for (`period_plan`, from `problem.start`, one per solver), in order, each with its
solver: an equilibrium by `load!` in its load steps, a period in time by `run!` in its time steps (the discretum's
discretization's), for the fields that evolve over it, from the state the previous one left: the physics in force set
first when the period gives one (`D.physics`), time running on across the periods in time from the time the discretum has
reached (`run!`'s `t0`; each period's steps, ramp and load on its own time). Each period solved is counted on the discretum
(`D.progress.solved`, `D.progress.t`). Each period's result (`load!`'s DR iterations per load step, `run!`'s time series). A period
stopped by an error marks the discretum `interrupted` (the error rethrown): its accepted steps have moved it, its count and
time have not, so no problem takes it again.

# Throws
- `ArgumentError`: the discretum has gone through periods since the problem was made (solved already, or by another
  problem), or was left part way through one (`D.progress.interrupted`).
"""
function solve!(P::Problem)
    D, results = P.discretum, Any[]
    no_interruption(D, "solve!")
    D.progress.solved == P.start ||
        throw(ArgumentError("solve!: the discretum has gone through $(D.progress.solved) period(s), the problem was made at $(P.start): make another"))
    n = length(D.steps)
    for (q, s) ∈ zip(period_plan(D), P.solvers)
        p, j = q.period, q.index
        D.physics = q.physics                                # in force from now on
        @info "solve!: period $j of $n, $(period_analysis(p)) ($(physics_name(q.unknowns.names)))"
        r = PeriodRun(q.unknowns, s, p, D.steps[j], D.mixed)
        try
            if p.duration === nothing
                push!(results, load!(D, r; after=P.after))
            else
                push!(results, run!(D, r; t0=D.progress.t, after=P.after))
                D.progress.t += p.duration
            end
        catch
            D.progress.interrupted = true                             # its steps so far accepted, its count and time not moved
            rethrow()
        end
        D.progress.solved = j
    end
    return results
end
