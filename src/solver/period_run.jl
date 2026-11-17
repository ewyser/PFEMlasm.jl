# A period with what solves it, as the drivers take it (`solve!` builds it), and the options its steps read.

"""
    PeriodRun

A period of the discretum's continuum with what solves it: the fields that evolve over it (`period_unknowns`, the continuum's:
the unknowns of its steps), its `Solver` (the problem's), the period (`Period`), its time or load steps (the
discretization's) and whether the mixed formulation is on (the discretization's). What the drivers (`load!`, `run!`)
and the kinds of step in time take; built by `solve!`.

# Fields
- `unknowns ::Unknowns`: the fields that evolve, solved for.
- `solver ::Solver`: how.
- `period ::Period`: the period solved.
- `steps ::Union{TimeSteps,LoadSteps}`: its time discretization.
- `mixed ::Bool`: the mixed formulation (the discretum's, `discretize`'s).
"""
struct PeriodRun
    unknowns ::Unknowns
    solver   ::Solver
    period   ::Period
    steps    ::Union{TimeSteps,LoadSteps}
    mixed    ::Bool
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
