export Stage

"""
    Stage(unknowns, solver=Solver())

How one period of the body's continuum is solved: the fields it solves (`unknowns`, a subset of what the physics in
force can solve; the others read as they are) and the iterative method's options (`solver`). What the period is (its
duration or an equilibrium, its inertia, plasticity, load) is the continuum's (`Period`), how finely it is followed (its
time or load steps) the discretization's (`TimeSteps`, `LoadSteps`). A `Problem` pairs its stages with the periods the
body has not yet solved, in order.

# Fields
- `unknowns ::Unknowns`: the fields solved.
- `solver ::Solver`: how.

# Examples
```julia
Stage((:u,))
Stage((:u, :pw), Solver(; tol=1.0e-10))
```
"""
struct Stage
    unknowns ::Unknowns
    solver   ::Solver
end
function Stage(unknowns, solver::Solver=Solver())
    return Stage(convert(Unknowns, Tuple(unknowns)), solver)
end

"""
    PeriodStage

A stage with what it solves: its period (`Period`, the continuum's), its time or load steps (the discretization's)
and whether the mixed formulation is on (the discretization's). What the drivers (`load!`, `run!`) and the kinds of
step in time take; built by `solve!`.

# Fields
- `unknowns ::Unknowns`, `solver ::Solver`: the stage's.
- `period ::Period`: the period solved.
- `steps ::Union{TimeSteps,LoadSteps}`: its time discretization.
- `mixed ::Bool`: the mixed formulation (`Discretization`'s).
"""
struct PeriodStage
    unknowns ::Unknowns
    solver   ::Solver
    period   ::Period
    steps    ::Union{TimeSteps,LoadSteps}
    mixed    ::Bool
end

"""
    stage_options(st, kind) -> NamedTuple

The options of a stage on its period for the kind of step `kind` (`solver_options`), with the period's duration
(`t_end`) and its steps': `Δt`, `Δt_min`, `Δt_max` and the θ-scheme (`θ₁`, `θ₂`; the kind's default,
`get_solver_defaults`, when the steps leave it) for a period in time, `lstps` for an equilibrium; and `mixed`.
"""
function stage_options(st::PeriodStage, kind::Symbol)
    o = solver_options(st.solver, kind)
    d = getfield(get_solver_defaults(), kind)
    s = st.steps
    time = if s isa TimeSteps
        (; t_end=st.period.duration, Δt=s.Δt, Δt_min=s.Δt_min, Δt_max=s.Δt_max,
           θ₁=something(s.θ₁, get(d, :θ₁, nothing), Some(nothing)), θ₂=something(s.θ₂, get(d, :θ₂, nothing), Some(nothing)))
    else
        (; lstps=s.n)
    end
    return merge(o, time, (; mixed=st.mixed))
end
