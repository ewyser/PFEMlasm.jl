# A period with what solves it, as the drivers take it (`solve!` builds it), and the options its steps read.

"""
    PeriodRun

A period of the body's continuum with what solves it: the fields that evolve over it (`period_fields`, the continuum's:
the unknowns of its steps), its `Solver` (the problem's), the period (`Period`), its time or load steps (the
discretization's) and whether the mixed formulation is on (the discretization's). What the drivers (`load!`, `run!`)
and the kinds of step in time take; built by `solve!`.

# Fields
- `unknowns ::Unknowns`: the fields that evolve, solved for.
- `solver ::Solver`: how.
- `period ::Period`: the period solved.
- `steps ::Union{TimeSteps,LoadSteps}`: its time discretization.
- `mixed ::Bool`: the mixed formulation (`Discretization`'s).
"""
struct PeriodRun
    unknowns ::Unknowns
    solver   ::Solver
    period   ::Period
    steps    ::Union{TimeSteps,LoadSteps}
    mixed    ::Bool
end

"""
    run_options(st, kind) -> NamedTuple

The options of a period run for the kind of step `kind` (`solver_options`), with the period's duration
(`t_end`) and its steps': `Δt`, `Δt_min`, `Δt_max` and the θ-scheme (`θ₁`, `θ₂`; the kind's default,
`get_solver_defaults`, when the steps leave it) for a period in time, `lstps` for an equilibrium; and `mixed`.
"""
function run_options(st::PeriodRun, kind::Symbol)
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
