export Problem, solve!, extend!

"""
    Problem(body, solver=Solver(); after=nothing)
    Problem(body, solvers; after=nothing)

What is solved and how: a body (the continuum it discretizes in space and time, and its state) and the solver of each
period of its continuum's time it has not yet gone through: one `Solver` for all of them, or one per period
(`solvers`, a vector), in order. What each period solves for is the continuum's (`period_unknowns`). `solve!(problem)`
runs them on the body, from the state it stands in, time running on across the periods with a duration;
`after(B, (; step, t, …))` is called on the initial state and after each step (`record_frames`). To go on from there,
`extend!` the body's history and make another problem.

# Fields
- `body ::B`: the body, a discretized continuum (`Body(D)`).
- `start ::Int`: the periods the body had gone through when the problem was made (`B.solved`): it solves the next
  `length(solvers)`.
- `solvers ::Vector{Solver}`: one per period it solves.
- `after`: what is called after each step, or `nothing`.

`B` is the body's type.

# Throws
- `ArgumentError`: a body not built from a `Discretization`; not one solver per period left; a period whose unknowns
  the physics in force has no part for, a combination of unknowns and period (equilibrium, quasi-static, dynamic) no
  driver solves (`get_period_drivers`).
"""
struct Problem{B<:Body}
    body    ::B
    start   ::Int
    solvers ::Vector{Solver}
    after   ::Any
end
function Problem(body::Body, solvers::AbstractVector; after=nothing)
    body.discretization === nothing && throw(ArgumentError("Problem: the body has no discretization (build it with Body(D))"))
    left = periods_left(body)
    length(solvers) == length(left) ||
        throw(ArgumentError("Problem: $(length(solvers)) solver(s) for the $(length(left)) period(s) the body has not solved"))
    P = body.physics
    for (k, p) ∈ enumerate(left)
        j = body.solved + k
        p.physics === nothing || (P = p.physics)             # the physics in force from this period on
        U = period_unknowns(p, P)
        for n ∈ U.names
            field_part(P, n) === nothing && throw(ArgumentError("Problem: period $j evolves $n, but the physics has no part for it"))
        end
        haskey(get_period_drivers(), (U.names, period_analysis(p))) ||
            throw(ArgumentError("Problem: period $j, a $(period_analysis(p)) analysis of a $(physics_name(U.names)) problem: not yet"))
    end
    return Problem(body, body.solved, collect(Solver, solvers), after)
end
function Problem(body::Body, solver::Solver=Solver(); after=nothing)
    left = body.discretization === nothing ? 0 : length(periods_left(body))
    return Problem(body, fill(solver, left); after)
end

# the periods of the body's continuum's time it has not yet gone through
function periods_left(B::Body)
    return B.discretization.continuum.time.periods[B.solved + 1:end]
end

"""
    extend!(B, periods; steps=nothing) -> B

The body's history extended: `periods` appended to its continuum's time and their time discretization (`steps`, one
`TimeSteps` or `LoadSteps` per period, as `Discretization`'s) to its discretization, checked as when they are made
(the whole history, from the continuum's initial physics). The next `Problem` on `B` solves them, from the state the
body stands in and the time it has reached (`B.t`); a problem made before solves only the periods it was made for. The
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
    D = B.discretization
    D === nothing && throw(ArgumentError("extend!: the body has no discretization (build it with Body(D))"))
    C    = D.continuum
    more = collect(Period, periods)
    new  = time_steps(Time(; periods=more), steps)
    time = Time(C.time.initial, [C.time.periods; more])
    B.discretization = Discretization(Continuum(C.space, time, C.physics), D.meshing, D.mixed, [D.steps; new])
    return B
end

"""
    get_period_drivers() -> Dict

What solves a period, by the fields that evolve over it (`period_unknowns`, `Unknowns`' names) and its analysis
(`period_analysis`): `load!` (static, an equilibrium in load steps, of the displacement alone) or `run!` (in time; the
kind of step from the fields, `time_kind`). A pair not listed cannot run yet: the thermo-hydro-mechanical coupling,
load steps with pore water, an equilibrium of anything but the displacement (no time, nothing diffuses).
"""
function get_period_drivers()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return Dict((M, "static") => load!, (M, "quasi-static") => run!, (M, "dynamic") => run!,
                (MT, "quasi-static") => run!, (MT, "dynamic") => run!,
                (T, "quasi-static") => run!,
                (MH, "quasi-static") => run!, (MH, "dynamic") => run!,
                (H, "quasi-static") => run!, (TH, "quasi-static") => run!)
end

"""
    solve!(problem) -> Vector{Any}

The periods the problem was made for (from `problem.start`, one per solver), in order, each with its solver
(`get_period_drivers`: `load!` for an equilibrium, `run!` for a period in time), for the fields that evolve over it
(`period_unknowns`), on its time or load steps (the body's discretization's), from the state the previous one left:
the physics in force set first when the period gives one (`B.physics`), time running on across the periods in time
from the time the body has reached (`run!`'s `t0`; each period's steps, ramp and load on its own time). Each period
solved is counted on the body (`B.solved`, `B.t`). Each period's result (`load!`'s DR iterations per load step,
`run!`'s time series).

# Throws
- `ArgumentError`: the body has gone through periods since the problem was made (solved already, or by another
  problem).
"""
function solve!(P::Problem)
    B, results = P.body, Any[]
    B.solved == P.start ||
        throw(ArgumentError("solve!: the body has gone through $(B.solved) period(s), the problem was made at $(P.start): make another"))
    D = B.discretization
    n = length(D.steps)
    for (k, s) ∈ enumerate(P.solvers)
        j = P.start + k
        p = D.continuum.time.periods[j]
        p.physics === nothing || (B.physics = p.physics)    # in force from now on
        U = period_unknowns(p, B.physics)
        @info "solve!: period $j of $n, $(period_analysis(p)) ($(physics_name(U.names)))"
        r      = PeriodRun(U, s, p, D.steps[j], D.mixed)
        driver = get_period_drivers()[(U.names, period_analysis(p))]
        if driver === load!
            push!(results, load!(B, r; after=P.after))
        else
            push!(results, run!(B, r; t0=B.t, after=P.after))
            B.t += p.duration
        end
        B.solved = j
    end
    return results
end
