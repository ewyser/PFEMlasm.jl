export Problem, solve!, extend!

"""
    Problem(body, stages; after=nothing)

What is solved and how: a body (the continuum it discretizes in space and time, and its state) and the stages that
solve the periods of its continuum's time it has not yet gone through, one stage per period, in order (the fields each
solves, its solver). `solve!(problem)` runs them on the body, from the state it stands in, time running on across the
periods with a duration; `after(B, (; step, t, …))` is called on the initial state and after each step
(`record_frames`). To go on from there, `extend!` the body's history and make another problem.

# Fields
- `body ::Body`: the body, a discretized continuum (`Body(D)`).
- `stages ::Vector{Stage}`: the stages, one per period left.
- `after`: what is called after each step, or `nothing`.

# Throws
- `ArgumentError`: a body not built from a `Discretization`; not one stage per period left; a stage solving a field the
  physics in force has no part for (the body's, or the last period's `physics` given), or a combination of fields and
  period (equilibrium, quasi-static, dynamic) no driver solves (`get_stage_solvers`).
"""
struct Problem{B<:Body}
    body   ::B
    stages ::Vector{Stage}
    after  ::Any
end
function Problem(body::Body, stages; after=nothing)
    D = body.discretization
    D isa Discretization || throw(ArgumentError("Problem: the body has no discretization (build it with Body(D))"))
    left = periods_left(body)
    length(stages) == length(left) ||
        throw(ArgumentError("Problem: $(length(stages)) stage(s) for the $(length(left)) period(s) the body has not solved"))
    P = body.continuum.physics
    for (k, (p, st)) ∈ enumerate(zip(left, stages))
        p.physics === nothing || (P = p.physics)             # the physics in force from this period on
        parts = Dict(:u => P.mechanics, :T => P.thermal, :pw => P.hydraulic)
        for n ∈ st.unknowns.names
            parts[n] === nothing && throw(ArgumentError("Problem: stage $k solves $n, but the physics has no part for it"))
        end
        haskey(get_stage_solvers(), (st.unknowns.names, period_analysis(p))) ||
            throw(ArgumentError("Problem: stage $k, a $(period_analysis(p)) analysis of a $(physics_name(st.unknowns.names)) problem: not yet"))
    end
    return Problem(body, collect(Stage, stages), after)
end

# the periods of the body's continuum's time it has not yet gone through, and their steps
function periods_left(B::Body)
    return B.discretization.continuum.time.periods[B.solved + 1:end]
end

"""
    extend!(B, periods; steps=nothing) -> B

The body's history extended: `periods` appended to its continuum's time and their time discretization (`steps`, one
`TimeSteps` or `LoadSteps` per period, as `Discretization`'s) to its discretization, checked as when they are made. The
next `Problem` on `B` solves them, from the state the body stands in and the time it has reached (`B.t`). The initial
state is the body's own: `Initial` is not applied again.

# Throws
- `ArgumentError`: a body not built from a `Discretization`; the periods or steps refused (`Continuum`,
  `Discretization`).

# Examples
```julia
solve!(Problem(B, [Stage((:u, :pw))]))                                   # its periods so far
extend!(B, [Period(; duration=1.0, load=LoadHistory([0.0], [0.0]))]; steps=[TimeSteps(1.0)])
solve!(Problem(B, [Stage((:u, :pw))]))                                   # the one added
```
"""
function extend!(B::Body, periods; steps=nothing)
    D = B.discretization
    D isa Discretization || throw(ArgumentError("extend!: the body has no discretization (build it with Body(D))"))
    C    = D.continuum
    more = collect(Period, periods)
    new  = time_steps(Time(; periods=more), steps)
    time = Time(C.time.initial, [C.time.periods; more])
    C1   = Continuum(C.space, time, C.physics)
    B.discretization = Discretization(C1, D.element, D.elements, D.min_angle, D.mixed, [D.steps; new], D.mesh, D.spacing)
    B.continuum = Continuum(C.space, time, B.continuum.physics)
    return B
end

"""
    get_stage_solvers() -> Dict

What solves a stage, by the fields it solves (`Unknowns`' names) and its period's analysis (`period_analysis`):
`load!` (static, an equilibrium in load steps) or `run!` (in time; the kind of step from the fields, `time_kind`). A
pair not listed cannot run yet: the thermo-hydro-mechanical coupling, load steps with pore water, an equilibrium of
heat or flow alone (no time, nothing evolves).
"""
function get_stage_solvers()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return Dict((M, "static") => load!, (M, "quasi-static") => run!, (M, "dynamic") => run!,
                (MT, "static") => load!, (MT, "quasi-static") => run!, (MT, "dynamic") => run!,
                (T, "quasi-static") => run!,
                (MH, "quasi-static") => run!, (MH, "dynamic") => run!,
                (H, "quasi-static") => run!, (TH, "quasi-static") => run!)
end

"""
    physics_name(unknowns) -> String

The problem's physics in words, from the fields it solves: `"M (mechanical)"`, `"M + T (mechanical, thermal)"`,
`"T + H (thermal, hydraulic)"`, …, `"THM (thermo-hydro-mechanical)"`; the letters M, T and H, and their sums.
"""
function physics_name(U)
    isempty(U) && return "no physics"
    letters = Dict(:u => "M", :T => "T", :pw => "H")
    words   = Dict(:u => "mechanical", :T => "thermal", :pw => "hydraulic")
    length(U) == 3 && return "THM (thermo-hydro-mechanical)"
    return join([letters[n] for n ∈ U], " + ") * " (" * join([words[n] for n ∈ U], ", ") * ")"
end

"""
    solve!(problem) -> Vector{Any}

Each period the body has not yet gone through, in order, by its stage (`get_stage_solvers`: `load!` for an
equilibrium, `run!` for a period in time), on its time or load steps (the body's discretization's), from the state the
previous one left: the physics in force set first when the period gives one, time running on across the periods in time
from the time the body has reached (`run!`'s `t0`; each period's steps, ramp and load on its own time). Each period
solved is counted on the body (`B.solved`, `B.t`). Each stage's result (`load!`'s DR iterations per load step,
`run!`'s time series).
"""
function solve!(P::Problem)
    B, results = P.body, Any[]
    D    = B.discretization
    left = periods_left(B)
    for (k, (p, st)) ∈ enumerate(zip(left, P.stages))
        j = B.solved + 1
        @info "solve!: period $j of $(length(D.steps)), $(period_analysis(p)) ($(physics_name(st.unknowns.names)))"
        p.physics === nothing || (B.continuum = Continuum(B.continuum.space, B.continuum.time, p.physics))   # in force from now on
        ps     = PeriodStage(st.unknowns, st.solver, p, D.steps[j], D.mixed)
        driver = get_stage_solvers()[(st.unknowns.names, period_analysis(p))]
        if driver === load!
            push!(results, load!(B, ps; after=P.after))
        else
            push!(results, run!(B, ps; t0=B.t, after=P.after))
            B.t += p.duration
        end
        B.solved = j
    end
    return results
end
