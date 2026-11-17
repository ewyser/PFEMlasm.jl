export Problem, solve!, extend!, get_solvable_periods

"""
    Problem(body, solver=Solver(); after=nothing)
    Problem(body, solvers; after=nothing)

What is solved and how: a body (the continuum it discretizes in space and time, and its state) and the solver of each
period of its continuum's time it has not yet gone through: one `Solver` for all of them, or one per period
(`solvers`, a vector), in order. What each period solves for is the continuum's (`period_unknowns`, `period_plan`). `solve!(problem)`
runs them on the body, from the state it stands in, time running on across the periods with a duration;
`after(B, (; step, t, …))` is called on the initial state and after each step (`record_frames`). To go on from there,
`extend!` the body's history and make another problem.

# Fields
- `body ::B`: the body, a discretized continuum (`Body(D)`).
- `start ::Int`: the periods the body had gone through when the problem was made (`B.progress.solved`): it solves the next
  `length(solvers)`.
- `solvers ::Vector{Solver}`: one per period it solves.
- `after`: what is called after each step, or `nothing`.

`B` is the body's type.

# Throws
- `ArgumentError`: a body not built from a `Discretization`; a body a period left part way by an error
  (`B.progress.interrupted`); not one solver per period left; a combination of unknowns and analysis (static, quasi-static,
  dynamic) that cannot be solved yet (`get_solvable_periods`).
"""
struct Problem{B<:Body}
    body    ::B
    start   ::Int
    solvers ::Vector{Solver}
    after   ::Any
end
function Problem(body::Body, solvers::AbstractVector; after=nothing)
    no_interruption(body, "Problem")
    plan = period_plan(body)
    length(solvers) == length(plan) ||
        throw(ArgumentError("Problem: $(length(solvers)) solver(s) for the $(length(plan)) period(s) the body has not solved"))
    for q ∈ plan
        (q.unknowns.names, period_analysis(q.period)) ∈ get_solvable_periods() ||
            throw(ArgumentError("Problem: period $(q.index), a $(period_analysis(q.period)) analysis of a " *
                                "$(physics_name(q.unknowns.names)) problem: not yet"))
    end
    return Problem(body, body.progress.solved, collect(Solver, solvers), after)
end
function Problem(body::Body, solver::Solver=Solver(); after=nothing)
    left = body.progress.interrupted ? 0 : length(period_plan(body))
    return Problem(body, fill(solver, left); after)
end

# a body a period left part way (`B.progress.interrupted`) refused: its state is past what its count of periods and time say
function no_interruption(B::Body, who)
    B.progress.interrupted && throw(ArgumentError("$who: the body was left part way through period $(B.progress.solved + 1) by an error, " *
                                         "its state past where its periods and time say: build it again"))
    return nothing
end

"""
    period_plan(B) -> Vector{NamedTuple}

The periods of the body's continuum's time it has not gone through, in order, each as `(; index, period, physics,
unknowns)`: its index in the time, the `Period`, the physics in force over it (`physics_in_force`, from the body's) and
the fields that evolve over it (`period_unknowns`). What `Problem` checks and `solve!` runs.
"""
function period_plan(B::Body)
    periods = B.discretization.continuum.time.periods[B.progress.solved + 1:end]
    return [(; index=B.progress.solved + k, period=p, physics=P, unknowns=period_unknowns(p, P))
            for (k, (p, P)) ∈ enumerate(zip(periods, physics_in_force(periods, B.physics)))]
end

"""
    extend!(B, periods; steps=nothing) -> B

The body's history extended: `periods` appended to its continuum's time and their time discretization (`steps`, one
`TimeSteps` or `LoadSteps` per period, as `Discretization`'s) to its discretization, checked as when they are made
(the whole history, from the continuum's initial physics). The next `Problem` on `B` solves them, from the state the
body stands in and the time it has reached (`B.progress.t`); a problem made before solves only the periods it was made for. The
initial state is the body's own: `Initial` is not applied again.

# Throws
- `ArgumentError`: a body not built from a `Discretization`; the periods or steps refused (`Continuum`,
  `Discretization`).

# Examples
```julia
solve!(Problem(B))                                                        # its periods so far
extend!(B, [Period(; duration=1.0, load=LoadHistory([0.0], [0.0]))]; steps=[TimeSteps(1.0)])
solve!(Problem(B))                                                        # the one added
```
"""
function extend!(B::Body, periods; steps=nothing)
    D    = B.discretization
    C    = D.continuum
    more = collect(Period, periods)
    new  = time_steps(Time(; periods=more), steps)
    time = Time(C.time.initial, [C.time.periods; more])
    B.discretization = Discretization(Continuum(C.space, time, C.physics), D.meshing, D.mixed, [D.steps; new])
    return add_unknowns!(B, body_fields(B.discretization.continuum))   # a field a new period brings, at zero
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
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return [(M, "static"), (M, "quasi-static"), (M, "dynamic"), (MT, "quasi-static"), (MT, "dynamic"),
            (T, "quasi-static"), (MH, "quasi-static"), (MH, "dynamic"), (H, "quasi-static"), (TH, "quasi-static")]
end

"""
    solve!(problem) -> Vector{Any}

The periods the problem was made for (`period_plan`, from `problem.start`, one per solver), in order, each with its
solver: an equilibrium by `load!` in its load steps, a period in time by `run!` in its time steps (the body's
discretization's), for the fields that evolve over it, from the state the previous one left: the physics in force set
first when the period gives one (`B.physics`), time running on across the periods in time from the time the body has
reached (`run!`'s `t0`; each period's steps, ramp and load on its own time). Each period solved is counted on the body
(`B.progress.solved`, `B.progress.t`). Each period's result (`load!`'s DR iterations per load step, `run!`'s time series). A period
stopped by an error marks the body `interrupted` (the error rethrown): its accepted steps have moved it, its count and
time have not, so no problem takes it again.

# Throws
- `ArgumentError`: the body has gone through periods since the problem was made (solved already, or by another
  problem), or was left part way through one (`B.progress.interrupted`).
"""
function solve!(P::Problem)
    B, results = P.body, Any[]
    no_interruption(B, "solve!")
    B.progress.solved == P.start ||
        throw(ArgumentError("solve!: the body has gone through $(B.progress.solved) period(s), the problem was made at $(P.start): make another"))
    D = B.discretization
    n = length(D.steps)
    for (q, s) ∈ zip(period_plan(B), P.solvers)
        p, j = q.period, q.index
        B.physics = q.physics                                # in force from now on
        @info "solve!: period $j of $n, $(period_analysis(p)) ($(physics_name(q.unknowns.names)))"
        r = PeriodRun(q.unknowns, s, p, D.steps[j], D.mixed)
        try
            if p.duration === nothing
                push!(results, load!(B, r; after=P.after))
            else
                push!(results, run!(B, r; t0=B.progress.t, after=P.after))
                B.progress.t += p.duration
            end
        catch
            B.progress.interrupted = true                             # its steps so far accepted, its count and time not moved
            rethrow()
        end
        B.progress.solved = j
    end
    return results
end
