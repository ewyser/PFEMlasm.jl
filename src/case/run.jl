# A case's periods, and its run (`run_case`): the periods as its evolution, made numerical with their steps and each
# period's `Solver` (`case_sequence`), solved on its discretum (`solve!(D, S)`).

"""
    run_case(case; verbose=false, progress=show_progress(), kwargs...) -> (D, results)

The case solved, period after period (`case_periods`, each with its steps), on one discretum (`case_discretum`),
each from the state the previous one left: what evolves over a period is the case's physics (`case_unknowns`:
mechanical, thermal, hydraulic; the displacement alone in an equilibrium, `derived_unknowns`) under its analysis, through
`get_solvable_periods()`; `results` holds each period's, in order. Time runs on across the periods in time (an equilibrium
takes none). `kwargs` are `Solver` options, flat, set over every period's own (`case_solver`; `run_case(case;
tol=1e-8)`); an option a period's driver does not use is ignored by it. `verbose` and `progress` are the run's
reporting (`solve!`'s).

- `static`: an equilibrium, the load in its `sequence.load_steps` from the load the discretum has reached (`load!`: the
  self-weight `evolution.G` at first), the temperature and pore pressure as they are; the period's result the DR iterations of
  each load step.
- `quasi-static`, `dynamic` (in time, for the period's `evolution.duration` from its step `Δt = sequence.dt`, also the largest;
  `run!`): the mechanics (with inertia when dynamic; adaptive, the strain increment limited to `β = 0.05`, `limit =
  :strain`, the plastic slump's), thermo-mechanical with the temperature (`case_continuum`'s temperature); heat alone
  through the rigid body; heat and water through the rigid body together (thermal and hydraulic, no mechanics: frozen
  soil's flow, `material.freezing.impedance`); with pore water, the consolidation; the load ramped over `evolution.ramp` (the first period only); the period's
  result `run!`'s time series.

Plastic as `material.mechanical.behaviour` says, unless the period is `evolution.elastic` (the plastic slump's start: its static state found
elastic, a stated choice, plastic flow then happening in time); displacement or mixed (`discretization.formulation`, `γ =
sequence.gamma · G_max`); remeshed with `sequence.remesh` on, below the smallest angle `sequence.remesh_angle`, with the alpha shape's `sequence.alpha` and each
particle's zone's element size as spacing. The initial temperature is each zone's `fields.T0` (`initial_values!`).

With `output.status` on, the run is recorded (`record_frames`) into `<folder>/frames.jld2`, `folder` the case's (its
layout's folder, else `run` in the current directory): every load step, and the steps in time every `output.every`
seconds: the whole state of each (`Frame`), from which every quantity (`get_quantities`) is drawn afterwards. No
video is made: what to show is chosen after the run, in `video_window(<folder>/frames.jld2)` (GLMakie: quantities,
colour scales, extent, Save video) or with `animate_frames` from code (any Makie backend); a line says so. Nothing
is shown during the run.

# Throws
- `ArgumentError`: when `check_case` finds an error (a period the case's physics cannot run yet, …).
"""
function run_case(case::Case; verbose::Bool=false, progress=nothing, kwargs...)
    errors = check_case(case).errors
    isempty(errors) || throw(ArgumentError("run_case: " * join(errors, "; ")))
    D      = case_discretum(case)
    flow   = case_periods(case)
    record = case_option(case, "output.status") == "on"
    folder = isempty(case.layout.folder) ? joinpath(pwd(), "run") : case.layout.folder
    frames = joinpath(folder, "frames.jld2")
    timed  = [Float64(period_option(case, p, "evolution.duration")) for p ∈ flow if period_in_time(case, p)]
    after  = record ? record_frames(frames; every=Float64(case_option(case, "output.every")), until=isempty(timed) ? Inf : sum(timed)) : nothing
    results = solve!(D, case_sequence(case, D; kwargs...); after, verbose, progress)
    if record
        @info "run_case: frames recorded in $frames; to look at them, using GLMakie and video_window(\"$frames\") " *
              "(quantities, colour scales, extent, Save video), or animate_frames(\"$frames\"; what, logscale) from code"
    end
    return D, results
end

"""
    case_unknowns(case) -> Tuple{Vararg{Symbol}}

The fields the case's physics solves, in `get_unknown_fields()`'s order: `:u` (mechanical, `fields.u`),
`:T` (thermal, `fields.T`), `:pw` (hydraulic, `fields.pw`); none, an empty tuple. They name the problem
(`fields_name`): mechanical off, the discretum is rigid.
"""
function case_unknowns(case::Case)
    f = get_unknown_fields()                                 # each field's switch, `fields.u`, `fields.T`, `fields.pw`
    return Tuple(n for n ∈ keys(f) if case_option(case, "fields.$n") == "on")
end
"""
    physics_combinations() -> Vector{Vector{String}}

The physics a problem may have together: those a period can be solved for (`get_solvable_periods`), as the catalog's section
keys (`"mechanical"`, `"thermal"`, `"hydraulic"`); the drawing window refuses switching to another set.
"""
function physics_combinations()
    f = get_unknown_fields()
    return sort(unique([sort([getfield(f, n).word for n ∈ U]) for (U, _) ∈ get_solvable_periods()]))
end
"""
    case_periods(case) -> Vector{Dict{String,Any}}

The model's periods (`Settings.sequence`, each its values by key, nested by part: what the period is under
`evolution`, its time discretization under `sequence`; those not set taking the catalog's defaults, `period_option`),
in order; none written: one static period (an equilibrium). A case file of an older format is refused.

# Throws
- `ArgumentError`: `run.stage` or `run.steps` in the settings (the formats before a period held its steps).
"""
function case_periods(case::Case)
    for old ∈ ("stage", "steps")
        haskey(case.settings.run, old) &&
            throw(ArgumentError("[[settings.run.$old]] is an older case format: each period is an [[evolution.period]] " *
                                "(analysis, elastic, duration, ramp) with its time discretization in a [[sequence.period]] " *
                                "(load_steps, dt); write the case again"))
    end
    isempty(case.settings.sequence) && return [Dict{String,Any}("evolution" => Dict{String,Any}("analysis" => "static"))]
    return collect(case.settings.sequence)
end
"""
    period_option(case, p, key) -> value

A period's setting `key` (a key of the catalog's `sequence`; its steps' as `"sequence.load_steps"`, `"sequence.dt"`): the
period's value as its field reads it (`PFEMDraw.field_value`: one of a menu's values, a number at least its minimum,
an integer), else the catalog's default.

# Throws
- `ArgumentError`: a value its field does not take (a hand-written `sequence.load_steps = 10.5`, `evolution.elastic = "yes"`).
"""
function period_option(case::Case, p::AbstractDict, key::AbstractString)
    f = PFEMDraw.field(case_catalog().sequence, key)
    x = PFEMDraw.getoption(p, PFEMDraw.key_path(key)...)
    return isnothing(x) ? f.default : PFEMDraw.field_value(f, x)
end

# whether the period is plastic: the material's behaviour, unless the period is elastic
function period_plastic(case, p)
    return case_option(case, "material.mechanical.behaviour") == "plastic" && !period_option(case, p, "evolution.elastic")
end
# whether a period lasts (quasi-static or dynamic) rather than being an equilibrium (static, or an analysis unknown,
# which `check_case` reports)
function period_in_time(case, p)
    return period_option(case, p, "evolution.analysis") ∈ ("quasi-static", "dynamic")
end

"""
    case_period(case, p) -> Period

A period of the case's time (a `Dict` of `case_periods`) as a `Period` of its continuum: a static one an
equilibrium, a quasi-static or dynamic one lasting its `evolution.duration` (with its inertia when dynamic, its load ramped over
`evolution.ramp`); plastic as `material.mechanical.behaviour` says, unless the period is `evolution.elastic`. An analysis that is none of the three
is read as static (`check_case` reports it).
"""
function case_period(case::Case, p::AbstractDict)
    plastic = period_plastic(case, p)
    period_in_time(case, p) || return Period(; plastic)
    ramp = Float64(period_option(case, p, "evolution.ramp"))
    return Period(; duration=Float64(period_option(case, p, "evolution.duration")), inertia=period_option(case, p, "evolution.analysis") == "dynamic",
                  plastic, loading=ramp > 0 ? Ramp(ramp) : nothing)
end

"""
    case_sequence(case, D=case_discretum(case); kwargs...) -> Sequence

The case's evolution made numerical (`Sequence(case_evolution(case), solvers)`): each period's solver (`case_solver`:
its time discretization, `case_time_steps`; the mixed penalty `γ = sequence.gamma · G_max`, `G_max` the largest shear
modulus at the discretum `D`'s points, none for a rigid body; the remeshing; `kwargs`, flat `Solver` options, over
them).
"""
function case_sequence(case::Case, D::Discretum=case_discretum(case); kwargs...)
    flow = case_periods(case)
    γ    = !has_field(D, :u) ? nothing :                      # the mixed penalty; none for a rigid body
           Float64(case_option(case, "sequence.gamma")) * maximum(c -> c.Gc, PFEMlasm.point_models(D))
    ctx  = (; γ, remesh=case_remesh(case), overrides=values(kwargs))
    return Sequence(case_evolution(case), [case_solver(case, p, ctx) for p ∈ flow])
end

# a period's time discretization (its `sequence` part): the load steps `load_steps` of an equilibrium, the step `dt` in time
function case_time_steps(case::Case, p::AbstractDict)
    period_in_time(case, p) || return LoadSteps(Int(period_option(case, p, "sequence.load_steps")))
    return TimeSteps(Float64(period_option(case, p, "sequence.dt")))
end

# a case's remeshing, as `Solver` options: on or off (`sequence.remesh`), below which angle, the alpha shape's factor
function case_remesh(case::Case)
    return (; remesh=case_option(case, "sequence.remesh") == "on", remesh_angle=Float64(case_option(case, "sequence.remesh_angle")),
              α=Float64(case_option(case, "sequence.alpha")))
end

# a case's period's solver: a `Solver` with its steps (`case_time_steps`), the penalty and the remeshing from `ctx` and,
# for the mechanics in time (the fields that evolve, `case_unknowns`, or the displacement alone in an equilibrium),
# `run!`'s strain-limited step control; then the flat options given to `run_case` over them (`ctx.overrides`)
function case_solver(case::Case, p::AbstractDict, ctx)
    options = if !period_in_time(case, p)
        (; ctx.γ, ctx.remesh...)
    elseif time_kind(case_unknowns(case)) === :run
        (; ctx.γ, ctx.remesh..., limit=:strain, β=0.05)
    else
        (;)
    end
    return with(Solver(; steps=case_time_steps(case, p), options...); ctx.overrides...)
end
