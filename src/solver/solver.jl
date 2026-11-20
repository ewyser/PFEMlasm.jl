export Solver, Relaxation, StepControl, Remeshing, get_solver_defaults

# a group of options: each field the value given (converted to its type) or `nothing`, the kind of step's default
# (`get_solver_defaults`), resolved when `solve!` plans the periods (`period_plan`, `solver_options`)
abstract type OptionGroup end

# a group made from keywords: each a field of `G`, the others `nothing` (`who` names it in the message)
function option_group(::Type{G}, options) where {G<:OptionGroup}
    names = fieldnames(G)
    for k ∈ keys(options)
        k ∈ names || throw(ArgumentError("$(nameof(G)): $k is not an option ($(join(names, ", ")))"))
    end
    return G((get(options, n, nothing) for n ∈ names)...)
end

"""
    Relaxation(; tol, itmax, c_cfl, c_damp, ncheck, nλ, λmax_safety, diverge, γ, tol_c, outer_max)

How a step's equations are relaxed: the dynamic relaxation's options (`dyrel!`, `iterate_step!`) and the mixed
formulation's iterations (`relax!`; the formulation itself is the discretum's, `D.mixed`). A field not given is
`nothing`, the default of the kind of step the period takes (`get_solver_defaults`).

# Fields
- `tol ::Union{Float64,Nothing}`: the residual's tolerance, relative to its scale.
- `itmax ::Union{Int,Nothing}`: the iteration cap of a solve; `nothing` in `load!`/`run!`: `stall` times the most an
  accepted step took.
- `c_cfl ::Union{Float64,Nothing}`, `c_damp ::Union{Float64,Nothing}`: the pseudo-time step's safety factor and the
  damping's.
- `ncheck ::Union{Int,Nothing}`: the iterations between two convergence checks (and the temperature's operator
  refresh).
- `nλ ::Union{Int,Nothing}`, `λmax_safety ::Union{Float64,Nothing}`: the iterations between two power iterations
  measuring `λmax`, and its factor.
- `diverge ::Union{Float64,Nothing}`: a step refused once its residual exceeds this times its start (`Inf`: never).
- `γ ::Union{Float64,Nothing}`: the mixed formulation's penalty [Pa] (`nothing`: `10 G_max`; in a consolidation,
  `hydro_penalty`).
- `tol_c ::Union{Float64,Nothing}`, `outer_max ::Union{Int,Nothing}`: its continuity tolerance and its outer iteration
  cap.
"""
struct Relaxation <: OptionGroup
    tol         ::Union{Float64,Nothing}
    itmax       ::Union{Int,Nothing}
    c_cfl       ::Union{Float64,Nothing}
    c_damp      ::Union{Float64,Nothing}
    ncheck      ::Union{Int,Nothing}
    nλ          ::Union{Int,Nothing}
    λmax_safety ::Union{Float64,Nothing}
    diverge     ::Union{Float64,Nothing}
    γ           ::Union{Float64,Nothing}
    tol_c       ::Union{Float64,Nothing}
    outer_max   ::Union{Int,Nothing}
end
Relaxation(; options...) = option_group(Relaxation, options)

"""
    StepControl(; predict, adaptive, limit, β, stall, split, soften)

How the steps are controlled: a dynamic step's predictor, the step size in time, the iteration cap, the load steps'
splitting. A field not given is `nothing`, the kind of step's default (`get_solver_defaults`).

# Fields
- `predict ::Union{Bool,Nothing}`: a dynamic step's iteration starts from `vₙΔt` (`step!`).
- `adaptive ::Union{Bool,Nothing}`, `limit ::Union{Symbol,Nothing}` (`:displacement` or `:strain`), `β
  ::Union{Float64,Nothing}`: the step-size control in time (within the time steps' bounds, `TimeSteps`; `run!`).
- `stall ::Union{Float64,Nothing}`: the iteration cap's factor (`run!`, `load!`).
- `split ::Union{Int,Nothing}`: how many times a refused load step may be halved below its nominal size (`load!`).
- `soften ::Union{Float64,Nothing}`: the secant stiffness, relative to the first load step's, below which a warning
  says a limit load nears (`load!`).
"""
struct StepControl <: OptionGroup
    predict  ::Union{Bool,Nothing}
    adaptive ::Union{Bool,Nothing}
    limit    ::Union{Symbol,Nothing}
    β        ::Union{Float64,Nothing}
    stall    ::Union{Float64,Nothing}
    split    ::Union{Int,Nothing}
    soften   ::Union{Float64,Nothing}
end
StepControl(; options...) = option_group(StepControl, options)

"""
    Remeshing(; on, angle, α, smooth)

The remeshing between the steps of a period (`remesh!`, from `load!` and `run!`, the displacement alone or with the
temperature). In time, though `α` and `smooth` are spatial in kind: it acts while a period runs and may differ between
periods. A field not given is `nothing`, the kind of step's default (`get_solver_defaults`).

# Fields
- `on ::Union{Bool,Nothing}`: remesh before a step when the smallest element angle is below `angle` (flat: `remesh`).
  Off by default (scripts and tests remesh only when asked); a drawn case's `mesh.remesh` is on by default (PFEM
  remeshes), a stated difference.
- `angle ::Union{Float64,Nothing}`: that angle [°], in (0°, 90°] (flat: `remesh_angle`); 20° by default, ESPFEM2D's
  criterion; 90° remeshes before every step.
- `α ::Union{Float64,Nothing}`, `smooth ::Union{Float64,Nothing}`: the alpha shape's factor and the smoothing. The
  particles' spacing is the discretum's (`D.particles.spacing`, from `discretize`).

# Throws
- `ArgumentError`: an angle not in (0°, 90°].
"""
struct Remeshing <: OptionGroup
    on     ::Union{Bool,Nothing}
    angle  ::Union{Float64,Nothing}
    α      ::Union{Float64,Nothing}
    smooth ::Union{Float64,Nothing}
    function Remeshing(on, angle, α, smooth)
        angle === nothing || 0 < angle ≤ 90 ||
            throw(ArgumentError("Remeshing: angle = $(angle)° is not in (0°, 90°] (to remesh never, on = false)"))
        return new(on, angle, α, smooth)
    end
end
Remeshing(; options...) = option_group(Remeshing, options)

"""
    get_solver_options() -> NamedTuple

The `Solver`'s options by their flat names, each its group and its field there: `sequence(E; tol=1e-8, remesh=true)`,
`Solver(; …)` and `with` take them flat (each name unique) and put each in its group (`Relaxation`, `StepControl`,
`Remeshing`); the remeshing's `on` and `angle` are `remesh` and `remesh_angle` flat. The one table of the names.
"""
function get_solver_options()
    flat(g, rename=(;)) = (; (get(rename, f, f) => (g, f) for f ∈ fieldnames(group_type(g)))...)
    return (; flat(:relaxation)..., flat(:control)..., flat(:remeshing, (; on=:remesh, angle=:remesh_angle))...)
end
# the field names of each group by the group's name in `Solver`
group_type(g::Symbol) = (; relaxation=Relaxation, control=StepControl, remeshing=Remeshing)[g]

"""
    Solver(; steps=nothing, relaxation=Relaxation(), control=StepControl(), remeshing=Remeshing(), options...)

How a period is solved: its time or load steps (`TimeSteps`, `LoadSteps`), how its steps are relaxed (`Relaxation`),
controlled (`StepControl`) and remeshed (`Remeshing`). Only what decides the solution: what a run reports goes with the
call (`solve!(D, S; after, verbose, progress)`). An option not given is `nothing`, the default of the kind of step the
period takes (`get_solver_defaults`), which depends on the fields that evolve over it, so on the body: resolved when
`solve!` plans the periods (`period_plan`, `solver_options`), so one `Solver` serves any period. An option a kind of
step does not use is ignored by it. The options may be given flat (`Solver(; tol=1e-8, remesh=true)`, the names of
`get_solver_options`), each put in its group over the groups given. What a period is (its duration, inertia,
plasticity, loading) is the evolution's (`Period`), the mixed formulation the discretum's (`D.mixed`). A sequence holds
one per period (`sequence(E; steps, options…)`).

# Fields
- `steps ::Union{TimeSteps,LoadSteps,Nothing}`: the period's time discretization (`nothing`: not yet given, a
  `Solver` for the low-level functions, `relax!`, `step!`).
- `relaxation ::Relaxation`: how a step's equations are relaxed.
- `control ::StepControl`: how the steps are controlled.
- `remeshing ::Remeshing`: the remeshing between steps.

# Throws
- `ArgumentError`: an option that is not one, naming the valid ones.

# Examples
```julia
s = Solver(; steps=TimeSteps(0.01), tol=1.0e-8, remesh=true)
s = with(s; split=10)                       # a copy, `split` changed
```

See also `sequence`, `get_solver_defaults`, `solver_options`.
"""
struct Solver
    steps      ::Union{TimeSteps,LoadSteps,Nothing}
    relaxation ::Relaxation
    control    ::StepControl
    remeshing  ::Remeshing
end
function Solver(; steps=nothing, relaxation::Relaxation=Relaxation(), control::StepControl=StepControl(),
                remeshing::Remeshing=Remeshing(), options...)
    return set_options(Solver(steps, relaxation, control, remeshing), options, "Solver")
end

# the solver `s` with the flat options `options` set in their groups (`get_solver_options`; `nothing` returns one to
# the kind of step's default); `who` names the caller in the message
function set_options(s::Solver, options, who::AbstractString)
    table = get_solver_options()
    for k ∈ keys(options)
        haskey(table, k) || throw(ArgumentError("$who: $k is not an option ($(join(keys(table), ", ")))"))
    end
    groups = map((:relaxation, :control, :remeshing)) do g
        G = getfield(s, g)
        set = Dict{Symbol,Any}(f => getfield(G, f) for f ∈ fieldnames(typeof(G)))
        for (k, v) ∈ pairs(options)
            table[k][1] === g && (set[table[k][2]] = v)
        end
        return group_type(g)((set[f] for f ∈ fieldnames(typeof(G)))...)
    end
    return Solver(s.steps, groups...)
end

"""
    with(solver; steps, options...) -> Solver

A copy of `solver` with its `steps` (if given) and the flat options `options` set (an option given as `nothing`
returns to the kind of step's default).
"""
function with(s::Solver; steps=s.steps, options...)
    return set_options(Solver(steps, s.relaxation, s.control, s.remeshing), options, "with")
end

"""
    get_solver_defaults() -> NamedTuple

The defaults of the `Solver`'s options by the kind of step they are read for: `relax` (a step: `relax!` and the
`solve!` it calls), `step` (a dynamic step), `load` (`load!`, an equilibrium), then the kinds of a period in time
(`run!`, by the fields it solves, `time_kind`): `run` (the displacement, with the temperature or not), `consolidate`
(with the pore pressure), `heat` (the temperature alone), `darcy` (the pore pressure alone), `thermo_flow` (the
temperature and the pore pressure). They differ where the physics does (stated where each is): a step in time of the
mechanics converged to 1e-6 and its size adapted, the others to 1e-9 at a fixed step; `load!`'s `diverge` 10; a
consolidation's penalty. `nothing` is the step's own rule (`itmax` in `load!` and the mechanics in time, `β`). Every
kind has every option of the iteration (`relax`'s), so its resolved options (`solver_options`, `run_options`) are what
its steps take, resolved once per period before any runs (`period_plan`; passed down as `relax!`'s and `step!`'s
`options`). The θ-scheme's parameters are the time steps' (`TimeSteps`, `step_theta`).
"""
function get_solver_defaults()
    kernel = (; tol=1.0e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500, λmax_safety=1.2, diverge=Inf)
    relax  = (; kernel..., γ=nothing, tol_c=1.0e-9, outer_max=200)
    step   = (; relax..., predict=true)
    remesh = (; remesh=false, remesh_angle=20.0, α=1.2, smooth=0.2)
    time   = (; relax..., remesh..., adaptive=false, limit=:displacement, β=nothing, stall=5)
    return (; relax, step,
              load=(; relax..., remesh..., itmax=nothing, diverge=10.0, split=8, stall=5, soften=0.3),
              run=(; step..., time..., tol=1.0e-6, itmax=nothing, adaptive=true),
              consolidate=(; time..., tol=1.0e-9, itmax=1_000_000),
              heat=(; time..., tol=1.0e-9, itmax=1_000_000),
              darcy=(; time..., tol=1.0e-9, itmax=1_000_000),
              thermo_flow=(; time..., tol=1.0e-9, itmax=1_000_000))
end

"""
    solver_options(solver, kind) -> NamedTuple

Every option of `solver` for the kind of step `kind` (a key of `get_solver_defaults()`), by its flat name
(`get_solver_options`): its value, else that kind's default, else `nothing`. What a period's steps read, resolved once
(`period_plan`, for the kind its fields call for; `relax!` and `step!` called directly, for theirs).
"""
function solver_options(s::Solver, kind::Symbol)
    d     = getfield(get_solver_defaults(), kind)
    table = get_solver_options()
    vals  = map(keys(table)) do n
        g, f = table[n]
        v = getfield(getfield(s, g), f)
        return v === nothing ? get(d, n, nothing) : v
    end
    return NamedTuple{keys(table)}(vals)
end

"""
    step_theta(s::TimeSteps, kind) -> NamedTuple

The θ-scheme's parameters `(; θ₁, θ₂)` of the steps `s` for the kind of step in time `kind` (`time_kind`): those `s`
gives, else the kind's (`get_theta_defaults`), else `nothing` (a kind without inertia).
"""
function step_theta(s::TimeSteps, kind::Symbol)
    d = get(get_theta_defaults(), kind, (; θ₁=nothing, θ₂=nothing))
    return (; θ₁=something(s.θ₁, d.θ₁, Some(nothing)), θ₂=something(s.θ₂, d.θ₂, Some(nothing)))
end

"""
    get_theta_defaults() -> NamedTuple

The θ-scheme's parameters a `TimeSteps` leaves to the kind of step in time (`time_kind`): ½ for the mechanics (`run`,
Newmark's average acceleration, no numerical damping), 0.6 for a consolidation (`consolidate`); the other kinds have
no inertia.
"""
function get_theta_defaults()
    return (; run=(; θ₁=0.5, θ₂=0.5), consolidate=(; θ₁=0.6, θ₂=0.6))
end
