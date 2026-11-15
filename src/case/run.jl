# A case's stages and its run (`run_case`): the stages as `Stage`s, solved as a `Problem`.

"""
    run_case(case; kwargs...) -> (B, results)

The case solved, stage after stage (`case_stages`), on one body (`case_body`), each stage from the state the previous
one left: what a stage solves is the problem's physics (`case_unknowns`: mechanical, thermal, hydraulic) under the
stage's analysis, through `get_stage_solvers()`; `results` holds each stage's, in order. Time runs on across the stages
in time (a static stage takes none). `kwargs` are `Solver` options set over every stage's own (`run_case(case;
verbose=true)`); an option a stage's driver does not use is ignored by it.

- `static`: the self-weight `G` in `lstps` load steps (`load!`), the temperature and pore pressure as they are; the
  stage's result the DR iterations of each load step.
- `quasi-static`, `dynamic` (in time, for `t_end` seconds from `Δt = dt`, also the largest; `run!`): the mechanics
  (with inertia when dynamic; adaptive, the strain increment limited to `β = 0.05`, `limit = :strain`, the plastic
  slump's), thermo-mechanical with the temperature (`case_continuum`'s thermal part); heat alone through the rigid body;
  heat and water through the rigid body together (thermal and hydraulic, no mechanics: frozen soil's flow,
  `hydraulic.impedance`); with pore water, the consolidation (`ramp`: the load ramped over it; the stage first, since
  it applies the load from rest); the stage's result `run!`'s time series.

Plastic as `material.behaviour` says, unless the stage is `elastic` (the plastic slump's start: its static state found
elastic, a stated choice, plastic flow then happening in time); displacement or mixed (`solver.formulation`, `γ =
solver.gamma · G_max`); remeshed below the smallest angle `mesh.remesh` with the alpha shape's `mesh.alpha` and each
particle's zone's element size as spacing. The initial temperature is each zone's `T0` (`case_temperature`).

With `plot.status` on, the run is recorded (`record_frames`) into `<folder>/frames.jld2`, `folder` the case's (its
layout's folder, else `run` in the current directory): every load step, and the steps in time every `plot.every`
seconds: the whole state of each (`Frame`), from which every quantity (`get_quantities`) is drawn afterwards. No
video is made: what to show is chosen after the run, in `video_window(<folder>/frames.jld2)` (GLMakie: quantities,
colour scales, extent, Save video) or with `animate_frames` from code (any Makie backend); a line says so. Nothing
is shown during the run.

# Throws
- `ArgumentError`: when `check_case` finds an error (a stage the problem's physics cannot run yet, …).
"""
function run_case(case::Case; kwargs...)
    errors = check_case(case).errors
    isempty(errors) || throw(ArgumentError("run_case: " * join(errors, "; ")))
    B      = case_body(case)
    stages = case_stages(case)
    γ      = Float64(case_option(case, "solver.gamma")) * maximum(c -> c.Gc, B.cmp)
    record = case_option(case, "plot.status") == "on"
    folder = isempty(case.layout.folder) ? joinpath(pwd(), "run") : case.layout.folder
    frames = joinpath(folder, "frames.jld2")
    timed  = [Float64(stage_option(case, st, "t_end")) for st ∈ stages if stage_option(case, st, "analysis") != "static"]
    after  = record ? record_frames(frames; every=Float64(case_option(case, "plot.every")), t_end=isempty(timed) ? Inf : sum(timed)) : nothing
    ctx    = (; mixed=case_option(case, "solver.formulation") == "mixed", γ, after,
               remesh=(; remesh_angle=Float64(case_option(case, "mesh.remesh")), α=Float64(case_option(case, "mesh.alpha"))),
               overrides=Solver(; kwargs...))
    results = solve!(Problem(B, [case_stage(case, st, ctx) for st ∈ stages]; after))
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
    case_stages(case) -> Vector{Dict{String,Any}}

The run's stages (`settings.run["stage"]`, each its values by key, those not set taking the catalog's stage defaults:
`stage_option`), in order; none written: one static stage.
"""
function case_stages(case::Case)
    return collect(get(case.settings.run, "stage", [Dict{String,Any}("analysis" => "static")]))
end
"A stage's setting `key`: the stage's value, else the catalog's stage default."
function stage_option(case::Case, st::AbstractDict, key::AbstractString)
    haskey(st, key) && return st[key]
    return PFEMDraw.field(case_catalog().stage, key).default
end

# whether the stage is plastic: the material's behaviour, unless the stage is elastic
function stage_plastic(case, st)
    return case_option(case, "material.behaviour") == "plastic" && !stage_option(case, st, "elastic")
end
# the stage's time span and first (largest) step
stage_time_span(case, st) = (Float64(stage_option(case, st, "t_end")), Float64(stage_option(case, st, "dt")))
# a case's stage as a `Stage`: the fields the case's physics solves (`case_unknowns`), a `Solver` with the stage's
# analysis and its options (the load steps; the span and step of a stage in time, `run!`'s strain-limited step control;
# the formulation, the penalty and the remeshing from `ctx`), then those given to `run_case` over them (`ctx.overrides`)
function case_stage(case::Case, st::AbstractDict, ctx)
    U        = case_unknowns(case)
    analysis = stage_option(case, st, "analysis")
    te, dt   = stage_time_span(case, st)
    solved   = analysis == "static" ? (:u,) : U             # load steps solve the displacement, the temperature read
    options  = if analysis == "static"
        (; lstps=Int(stage_option(case, st, "lstps")), mixed=ctx.mixed, ctx.γ, ctx.remesh...)
    elseif time_kind(Unknowns(solved...)) === :run
        (; t_end=te, Δt=dt, Δt_max=dt, mixed=ctx.mixed, ctx.γ, ctx.remesh..., limit=:strain, β=0.05)
    else
        (; t_end=te, Δt=dt)
    end
    o = ctx.overrides
    s = with(Solver(; analysis, options...); (n => getfield(o, n) for n ∈ fieldnames(Solver) if getfield(o, n) !== nothing)...)
    return Stage(solved, s; plastic=stage_plastic(case, st), ramp=Float64(stage_option(case, st, "ramp")))
end
