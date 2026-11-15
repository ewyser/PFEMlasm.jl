# A case's periods and their steps, and its run (`run_case`): the periods as the continuum's time, their steps as its
# time discretization, each period's `Solver`, solved as a `Problem`.

"""
    run_case(case; kwargs...) -> (B, results)

The case solved, period after period (`case_periods`, each with its steps, `case_steps`), on one body (`case_body`),
each from the state the previous one left: what evolves over a period is the problem's physics (`case_unknowns`:
mechanical, thermal, hydraulic; the displacement alone in an equilibrium, `period_fields`) under its analysis, through
`get_period_drivers()`; `results` holds each period's, in order. Time runs on across the periods in time (an equilibrium
takes none). `kwargs` are `Solver` options set over every period's own (`case_solver`; `run_case(case; verbose=true)`);
an option a period's driver does not use is ignored by it.

- `static`: an equilibrium, the self-weight `G` in its `lstps` load steps (`load!`), the temperature and pore
  pressure as they are; the period's result the DR iterations of each load step.
- `quasi-static`, `dynamic` (in time, for the period's `duration` from its step `Δt = dt`, also the largest;
  `run!`): the mechanics (with inertia when dynamic; adaptive, the strain increment limited to `β = 0.05`, `limit =
  :strain`, the plastic slump's), thermo-mechanical with the temperature (`case_continuum`'s thermal part); heat alone
  through the rigid body; heat and water through the rigid body together (thermal and hydraulic, no mechanics: frozen
  soil's flow, `hydraulic.impedance`); with pore water, the consolidation (`ramp`: the load ramped over it; the first
  period, since it applies the load from rest); the period's result `run!`'s time series.

Plastic as `material.behaviour` says, unless the period is `elastic` (the plastic slump's start: its static state found
elastic, a stated choice, plastic flow then happening in time); displacement or mixed (`solver.formulation`, `γ =
solver.gamma · G_max`); remeshed below the smallest angle `mesh.remesh` with the alpha shape's `mesh.alpha` and each
particle's zone's element size as spacing. The initial temperature is each zone's `T0` (`initial_state!`).

With `plot.status` on, the run is recorded (`record_frames`) into `<folder>/frames.jld2`, `folder` the case's (its
layout's folder, else `run` in the current directory): every load step, and the steps in time every `plot.every`
seconds: the whole state of each (`Frame`), from which every quantity (`get_quantities`) is drawn afterwards. No
video is made: what to show is chosen after the run, in `video_window(<folder>/frames.jld2)` (GLMakie: quantities,
colour scales, extent, Save video) or with `animate_frames` from code (any Makie backend); a line says so. Nothing
is shown during the run.

# Throws
- `ArgumentError`: when `check_case` finds an error (a period the problem's physics cannot run yet, …).
"""
function run_case(case::Case; kwargs...)
    errors = check_case(case).errors
    isempty(errors) || throw(ArgumentError("run_case: " * join(errors, "; ")))
    B      = case_body(case)
    flow   = case_workflow(case)
    γ      = B.continuum.physics.mechanics === nothing ? nothing :          # the mixed penalty; none for a rigid body
             Float64(case_option(case, "solver.gamma")) * maximum(c -> c.Gc, B.cmp)
    record = case_option(case, "plot.status") == "on"
    folder = isempty(case.layout.folder) ? joinpath(pwd(), "run") : case.layout.folder
    frames = joinpath(folder, "frames.jld2")
    timed  = [Float64(period_option(case, p, "duration")) for (p, _) ∈ flow if period_in_time(case, p)]
    after  = record ? record_frames(frames; every=Float64(case_option(case, "plot.every")), t_end=isempty(timed) ? Inf : sum(timed)) : nothing
    ctx    = (; γ, after,
               remesh=(; remesh_angle=Float64(case_option(case, "mesh.remesh")), α=Float64(case_option(case, "mesh.alpha"))),
               overrides=Solver(; kwargs...))
    results = solve!(Problem(B, [case_solver(case, p, ctx) for (p, _) ∈ flow]; after))
    if record
        @info "run_case: frames recorded in $frames; to look at them, using GLMakie and video_window(\"$frames\") " *
              "(quantities, colour scales, extent, Save video), or animate_frames(\"$frames\"; what, logscale) from code"
    end
    return B, results
end

"""
    case_unknowns(case) -> Tuple{Vararg{Symbol}}

The fields the case's physics solves, in `get_unknown_fields()`'s order: `:u` (mechanical, `mechanical.status`),
`:T` (thermal, `thermal.status`), `:pw` (hydraulic, `hydraulic.status`); none, an empty tuple. They name the problem
(`physics_name`): mechanical off, the body is rigid.
"""
function case_unknowns(case::Case)
    on(key) = case_option(case, key) == "on"
    return Tuple(n for (n, key) ∈ ((:u, "mechanical.status"), (:T, "thermal.status"), (:pw, "hydraulic.status")) if on(key))
end
"""
    physics_combinations() -> Vector{Vector{String}}

The physics a problem may have together: those a period can be solved for (`get_period_drivers`), as the catalog's section
keys (`"mechanical"`, `"thermal"`, `"hydraulic"`); the drawing window refuses switching to another set.
"""
function physics_combinations()
    names = Dict(:u => "mechanical", :T => "thermal", :pw => "hydraulic")
    return sort(unique([sort([names[n] for n ∈ U]) for (U, _) ∈ keys(get_period_drivers())]))
end
"""
    case_periods(case) -> Vector{Dict{String,Any}}

The model's periods (`settings.time["period"]`, each its values by key, those not set taking the catalog's period
defaults: `period_option`), in order; none written: one static period (an equilibrium). A case file with
`[[settings.run.stage]]` (the formats before the continuum had a time, and before a period's time steps were named
so) is refused.

# Throws
- `ArgumentError`: `run.stage` in the settings (an older format).
"""
function case_periods(case::Case)
    haskey(case.settings.run, "stage") &&
        throw(ArgumentError("[[settings.run.stage]] is an older case format: a period's settings are [[settings.time.period]] " *
                            "(analysis, elastic, duration, ramp), its time discretization [[settings.run.steps]] (lstps, " *
                            "dt), paired in order; write the case again"))
    return collect(get(case.settings.time, "period", [Dict{String,Any}("analysis" => "static")]))
end
"""
    case_steps(case) -> Vector{Dict{String,Any}}

Each period's time discretization (`settings.run["steps"]`, each its values by key, those not set taking the catalog's
defaults: `steps_option`), in order, one per period (`case_periods`): an equilibrium's load steps `lstps`, a period in
time's step `dt`; none written: one with the defaults.
"""
function case_steps(case::Case)
    return collect(get(case.settings.run, "steps", [Dict{String,Any}()]))
end
"A period's setting `key`: the period's value, else the catalog's period default."
function period_option(case::Case, p::AbstractDict, key::AbstractString)
    haskey(p, key) && return p[key]
    return PFEMDraw.field(case_catalog().period, key).default
end
"A period's time-discretization setting `key`: its value, else the catalog's steps default."
function steps_option(case::Case, st::AbstractDict, key::AbstractString)
    haskey(st, key) && return st[key]
    return PFEMDraw.field(case_catalog().steps, key).default
end

# the case's periods and their steps, paired in order (`case_periods`, `case_steps`)
function case_workflow(case::Case)
    ps, sts = case_periods(case), case_steps(case)
    length(ps) == length(sts) ||
        throw(ArgumentError("$(length(ps)) period(s) and $(length(sts)) entries of steps: one per period, in order"))
    return collect(zip(ps, sts))
end
# whether the period is plastic: the material's behaviour, unless the period is elastic
function period_plastic(case, p)
    return case_option(case, "material.behaviour") == "plastic" && !period_option(case, p, "elastic")
end
# whether a period lasts (quasi-static or dynamic) rather than being an equilibrium (static, or an analysis unknown,
# which `check_case` reports)
function period_in_time(case, p)
    return period_option(case, p, "analysis") ∈ ("quasi-static", "dynamic")
end

"""
    case_period(case, p) -> Period

A period of the case's time (a `Dict` of `case_periods`) as a `Period` of its continuum: a static one an
equilibrium, a quasi-static or dynamic one lasting its `duration` (with its inertia when dynamic, its load ramped over
`ramp`); plastic as `material.behaviour` says, unless the period is `elastic`. An analysis that is none of the three
is read as static (`check_case` reports it).
"""
function case_period(case::Case, p::AbstractDict)
    plastic = period_plastic(case, p)
    period_in_time(case, p) || return Period(; plastic)
    return Period(; duration=Float64(period_option(case, p, "duration")), inertia=period_option(case, p, "analysis") == "dynamic",
                  plastic, ramp=Float64(period_option(case, p, "ramp")))
end

# a period's time discretization (`case_steps`' entry `st`): the load steps `lstps` of an equilibrium, the step `dt` in
# time
function case_time_steps(case::Case, p::AbstractDict, st::AbstractDict)
    period_in_time(case, p) || return LoadSteps(Int(steps_option(case, st, "lstps")))
    return TimeSteps(Float64(steps_option(case, st, "dt")))
end

# a case's period's solver: a `Solver` with the penalty and the remeshing from `ctx` and, for the mechanics in time (the
# fields that evolve, `case_unknowns`, or the displacement alone in an equilibrium), `run!`'s strain-limited step
# control; then those given to `run_case` over them (`ctx.overrides`)
function case_solver(case::Case, p::AbstractDict, ctx)
    options = if !period_in_time(case, p)
        (; ctx.γ, ctx.remesh...)
    elseif time_kind(Unknowns(case_unknowns(case)...)) === :run
        (; ctx.γ, ctx.remesh..., limit=:strain, β=0.05)
    else
        (;)
    end
    o = ctx.overrides
    return with(Solver(; options...); (n => getfield(o, n) for n ∈ fieldnames(Solver) if getfield(o, n) !== nothing)...)
end
