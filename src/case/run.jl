# A case's periods and stages and its run (`run_case`): the periods as the continuum's time, the stages as `Stage`s,
# solved as a `Problem`.

"""
    run_case(case; kwargs...) -> (B, results)

The case solved, period after period (`case_periods`, each with its stage, `case_stages`), on one body (`case_body`),
each from the state the previous one left: what a stage solves is the problem's physics (`case_unknowns`: mechanical,
thermal, hydraulic) under its period's analysis, through `get_stage_solvers()`; `results` holds each stage's, in
order. Time runs on across the periods in time (an equilibrium takes none). `kwargs` are `Solver` options set over
every stage's own (`run_case(case; verbose=true)`); an option a stage's driver does not use is ignored by it.

- `static`: an equilibrium, the self-weight `G` in its stage's `lstps` load steps (`load!`), the temperature and pore
  pressure as they are; the stage's result the DR iterations of each load step.
- `quasi-static`, `dynamic` (in time, for the period's `duration` from its stage's `Δt = dt`, also the largest;
  `run!`): the mechanics (with inertia when dynamic; adaptive, the strain increment limited to `β = 0.05`, `limit =
  :strain`, the plastic slump's), thermo-mechanical with the temperature (`case_continuum`'s thermal part); heat alone
  through the rigid body; heat and water through the rigid body together (thermal and hydraulic, no mechanics: frozen
  soil's flow, `hydraulic.impedance`); with pore water, the consolidation (`ramp`: the load ramped over it; the first
  period, since it applies the load from rest); the stage's result `run!`'s time series.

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
    γ      = Float64(case_option(case, "solver.gamma")) * maximum(c -> c.Gc, B.cmp)
    record = case_option(case, "plot.status") == "on"
    folder = isempty(case.layout.folder) ? joinpath(pwd(), "run") : case.layout.folder
    frames = joinpath(folder, "frames.jld2")
    timed  = [Float64(period_option(case, p, "duration")) for (p, _) ∈ flow if period_in_time(case, p)]
    after  = record ? record_frames(frames; every=Float64(case_option(case, "plot.every")), t_end=isempty(timed) ? Inf : sum(timed)) : nothing
    ctx    = (; γ, after,
               remesh=(; remesh_angle=Float64(case_option(case, "mesh.remesh")), α=Float64(case_option(case, "mesh.alpha"))),
               overrides=Solver(; kwargs...))
    results = solve!(Problem(B, [case_stage(case, p, ctx) for (p, _) ∈ flow]; after))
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

The physics a problem may have together: those a stage can solve (`get_stage_solvers`), as the catalog's section
keys (`"mechanical"`, `"thermal"`, `"hydraulic"`); the drawing window refuses switching to another set.
"""
function physics_combinations()
    names = Dict(:u => "mechanical", :T => "thermal", :pw => "hydraulic")
    return sort(unique([sort([names[n] for n ∈ U]) for (U, _) ∈ keys(get_stage_solvers())]))
end
"""
    case_periods(case) -> Vector{Dict{String,Any}}

The model's periods (`settings.time["period"]`, each its values by key, those not set taking the catalog's period
defaults: `period_option`), in order; none written: one static period (an equilibrium). A case file whose stages still
hold their period's settings (`analysis`, `t_end`, `ramp`, `elastic` in `[[settings.run.stage]]`, the format before
the continuum had a time) is refused.

# Throws
- `ArgumentError`: a stage holding a period's settings (the older format).
"""
function case_periods(case::Case)
    old = intersect(Set(k for st ∈ get(case.settings.run, "stage", []) for k ∈ keys(st)), ("analysis", "t_end", "ramp", "elastic"))
    isempty(old) || throw(ArgumentError("the run's stages hold $(join(sort(collect(old)), ", ")): an older case format. " *
                                        "These are the periods' now, [[settings.time.period]] (t_end as duration), paired " *
                                        "in order with the stages, which keep lstps and dt; write the case again"))
    return collect(get(case.settings.time, "period", [Dict{String,Any}("analysis" => "static")]))
end
"""
    case_stages(case) -> Vector{Dict{String,Any}}

The run's stages (`settings.run["stage"]`, each its values by key, those not set taking the catalog's stage defaults:
`stage_option`), in order, one per period (`case_periods`): how each is discretized in time (`lstps`, `dt`); none
written: one with the defaults.
"""
function case_stages(case::Case)
    return collect(get(case.settings.run, "stage", [Dict{String,Any}()]))
end
"A period's setting `key`: the period's value, else the catalog's period default."
function period_option(case::Case, p::AbstractDict, key::AbstractString)
    haskey(p, key) && return p[key]
    return PFEMDraw.field(case_catalog().period, key).default
end
"A stage's setting `key`: the stage's value, else the catalog's stage default."
function stage_option(case::Case, st::AbstractDict, key::AbstractString)
    haskey(st, key) && return st[key]
    return PFEMDraw.field(case_catalog().stage, key).default
end

# the case's periods and stages, paired in order (`case_periods`, `case_stages`)
function case_workflow(case::Case)
    ps, sts = case_periods(case), case_stages(case)
    length(ps) == length(sts) ||
        throw(ArgumentError("$(length(ps)) period(s) and $(length(sts)) stage(s): one stage per period, in order"))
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

# a period's time discretization, its stage's: the load steps `lstps` of an equilibrium, the step `dt` in time
function case_steps(case::Case, p::AbstractDict, st::AbstractDict)
    period_in_time(case, p) || return LoadSteps(Int(stage_option(case, st, "lstps")))
    return TimeSteps(Float64(stage_option(case, st, "dt")))
end

# a case's stage as a `Stage` (with its period `p`): the fields the case's physics solves (`case_unknowns`; an
# equilibrium the displacement only, the temperature read), a `Solver` with the penalty and the remeshing from `ctx`
# and, for the mechanics in time, `run!`'s strain-limited step control; then those given to `run_case` over them
# (`ctx.overrides`)
function case_stage(case::Case, p::AbstractDict, ctx)
    U       = case_unknowns(case)
    solved  = period_in_time(case, p) ? U : (:u,)
    options = if !period_in_time(case, p)
        (; ctx.γ, ctx.remesh...)
    elseif time_kind(Unknowns(solved...)) === :run
        (; ctx.γ, ctx.remesh..., limit=:strain, β=0.05)
    else
        (;)
    end
    o = ctx.overrides
    s = with(Solver(; options...); (n => getfield(o, n) for n ∈ fieldnames(Solver) if getfield(o, n) !== nothing)...)
    return Stage(solved, s)
end
