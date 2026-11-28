# A case's periods and its run: the periods read as an evolution, made numerical with a `Solver` per period
# (`case_sequence`), and solved on the case's discretum (`run_case`, `solve!(D, S)`).

"""
    run_case(case; verbose=false, progress=show_progress(), kwargs...) -> (D, results)

Checks the case (`check_case`), then solves its periods in order on one discretum (`case_discretum`), each from the
state the previous one left. Returns the discretum `D` and `results`, one entry per period. Time runs on across the
periods in time; an equilibrium takes none. `kwargs` are `Solver` options, flat, set over every period's own
(`run_case(case; tol=1e-8)`); a period whose kind of step does not use an option ignores it. `verbose` and `progress`
go to `solve!`.

What a period solves follows from the fields switched on (`case_unknowns`) and its analysis (`get_solvable_periods`):
- `static`: an equilibrium of the displacement alone (`derived_unknowns`) in `sequence.load_steps`, from the load the
  discretum has reached (`load!`; at first the self-weight, `evolution.G`). The temperature and pore pressure stay as
  they are. Its result is the DR iterations of each load step.
- `quasi-static` or `dynamic`: a period in time (`run!`) of `evolution.duration`, from the step `sequence.dt`, which is
  also the largest; the load is ramped over `evolution.ramp` (the first period only). With the displacement it is the
  mechanics, with inertia when dynamic and thermo-mechanical with the temperature; its step is adaptive, the strain
  increment limited to `β = 0.05` (`limit = :strain`, the plastic slump's). With pore water it is the consolidation.
  Without the displacement the body is rigid: heat alone, or heat and water together (frozen soil's flow,
  `material.freezing.impedance`). Its result is `run!`'s time series.

A period is plastic as `material.mechanical.behaviour` says, unless it is `evolution.elastic` (the plastic slump's
start: its static state found elastic, a stated choice, the plastic flow then in time). The formulation is
`discretization.formulation`, with the mixed penalty `γ = sequence.gamma · G_max`. With `sequence.remesh` on, the
particles are remeshed below the smallest angle `sequence.remesh_angle`, with the alpha shape's `sequence.alpha`; a
particle's spacing is its zone's element size. The penalty and the remeshing apply to an equilibrium and to the
mechanics in time; the consolidation keeps its own penalty and does not remesh (`case_solver`).

With `output.status` on, the run is recorded (`record_frames`) in `<folder>/frames.jld2`, `folder` the layout's
folder, else `run` in the current directory: every load step, and a step in time every `output.every` seconds. A
frame holds the whole state (`Frame`). Nothing is shown during the run: look at the frames afterwards with
`video_window` (GLMakie) or `animate_frames` (any Makie backend).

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

The fields the case solves, those switched on, in the order of `get_unknown_fields()`: `:u` (mechanical, `fields.u`),
`:T` (thermal, `fields.T`), `:pw` (hydraulic, `fields.pw`). With none on, an empty tuple; with the mechanics off, the
discretum is rigid. They name the problem (`fields_name`).
"""
function case_unknowns(case::Case)
    f = get_unknown_fields()                                 # each field's switch is `fields.<name>`
    return Tuple(n for n ∈ keys(f) if case_option(case, "fields.$n") == "on")
end
"""
    physics_combinations() -> Vector{Vector{String}}

The sets of physics a problem may have, those a period can be solved for (`get_solvable_periods`), as the catalog's
section keys (`"mechanical"`, `"thermal"`, `"hydraulic"`). The drawing window refuses switching to any other set.
"""
function physics_combinations()
    f = get_unknown_fields()
    return sort(unique([sort([getfield(f, n).word for n ∈ U]) for (U, _) ∈ get_solvable_periods()]))
end
"""
    case_periods(case) -> Vector{Dict{String,Any}}

The case's periods in order (`Settings.sequence`), each its values by key, nested by part: what the period is under
`evolution`, its time discretization under `sequence`. A value not set takes the catalog's default (`period_option`).
A case with no period has one static period, an equilibrium.

# Throws
- `ArgumentError`: `run.stage` or `run.steps` in the settings, an older case format in which a period held its steps.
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

The setting `key` of the period `p`, a key of the catalog's `sequence` (`"evolution.duration"`, `"sequence.dt"`, …),
read through its catalog field (`PFEMDraw.field_value`: one of a menu's values, a number at least its minimum, an
integer), else the catalog's default.

# Throws
- `ArgumentError`: a value its field does not take (a hand-written `sequence.load_steps = 10.5`,
  `evolution.elastic = "yes"`).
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
# whether a period lasts in time (quasi-static or dynamic) rather than being an equilibrium; an unknown analysis is
# read as an equilibrium, and `check_case` reports it
function period_in_time(case, p)
    return period_option(case, p, "evolution.analysis") ∈ ("quasi-static", "dynamic")
end

"""
    case_period(case, p) -> Period

A period of the case (a `Dict` of `case_periods`) as a `Period` of its continuum. A static period is an equilibrium;
a quasi-static or dynamic one lasts its `evolution.duration`, with inertia when dynamic and its load ramped over
`evolution.ramp`. It is plastic as `material.mechanical.behaviour` says, unless it is `evolution.elastic`. An analysis
that is none of the three is read as static (`check_case` reports it).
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

The case's evolution made numerical: `Sequence(case_evolution(case), solvers)`, one solver per period (`case_solver`).
Each solver has the period's steps (`case_time_steps`), the mixed penalty `γ = sequence.gamma · G_max` (`G_max` the
largest shear modulus at the points of `D`; none for a rigid body) and the remeshing, with `kwargs`, flat `Solver`
options, set over them.
"""
function case_sequence(case::Case, D::Discretum=case_discretum(case); kwargs...)
    flow = case_periods(case)
    γ    = !has_field(D, :u) ? nothing :                      # the mixed penalty; none for a rigid body
           Float64(case_option(case, "sequence.gamma")) * maximum(c -> c.Gc, PFEMlasm.point_models(D))
    ctx  = (; γ, remesh=case_remesh(case), overrides=values(kwargs))
    return Sequence(case_evolution(case), [case_solver(case, p, ctx) for p ∈ flow])
end

# a period's time discretization (its `sequence` part): `load_steps` for an equilibrium, the step `dt` in time
function case_time_steps(case::Case, p::AbstractDict)
    period_in_time(case, p) || return LoadSteps(Int(period_option(case, p, "sequence.load_steps")))
    return TimeSteps(Float64(period_option(case, p, "sequence.dt")))
end

# the case's remeshing as `Solver` options: whether to remesh (`sequence.remesh`), below which angle, the alpha
# shape's factor
function case_remesh(case::Case)
    return (; remesh=case_option(case, "sequence.remesh") == "on", remesh_angle=Float64(case_option(case, "sequence.remesh_angle")),
              α=Float64(case_option(case, "sequence.alpha")))
end

# the `Solver` of a period: its steps (`case_time_steps`); for an equilibrium or the mechanics in time, the penalty and
# the remeshing of `ctx`, with the strain-limited step control in time; other kinds of step keep their defaults. The
# options given to `run_case` (`ctx.overrides`) are set over these.
function case_solver(case::Case, p::AbstractDict, ctx)
    options = if !period_in_time(case, p)
        (; ctx.γ, ctx.remesh...)
    elseif time_kind(case_unknowns(case)) === :mechanics
        (; ctx.γ, ctx.remesh..., limit=:strain, β=0.05)
    else
        (;)
    end
    return with(Solver(; steps=case_time_steps(case, p), options...); ctx.overrides...)
end
