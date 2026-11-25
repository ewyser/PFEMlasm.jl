export Solver, get_solver_defaults

"""
    Solver(; steps=nothing, options...)

How a period is solved: its time or load steps (`TimeSteps`, `LoadSteps`) and its options, each a field, given by
name (`Solver(; steps=TimeSteps(0.01), tol=1e-8, remesh=true)`). An option not given is `nothing`: the default of the
kind of step the period takes (`get_solver_defaults`), which depends on the fields that evolve over it, so on the body;
`solve!` resolves it (`period_plan`, `solver_options`), so one `Solver` serves any period. An option a kind of step
does not use is ignored by it. Only what decides the solution: what a run reports goes with the call (`solve!(D, S;
after, verbose, progress)`); what a period is (its duration, inertia, plasticity, loading) is the evolution's
(`Period`), the mixed formulation the discretum's (`D.mixed`). A sequence holds one per period (`sequence(E; steps,
options…)`).

# Fields
- `steps ::Union{TimeSteps,LoadSteps,Nothing}`: the period's time discretization (`nothing`: not yet given, a
  `Solver` for the low-level functions, `relax!`, `step!`).

How a step's equations are relaxed (`dyrel!`, `iterate_step!`, `relax!`):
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

How the steps are controlled:
- `predict ::Union{Bool,Nothing}`: a dynamic step's iteration starts from `vₙΔt` (`step!`).
- `adaptive ::Union{Bool,Nothing}`, `limit ::Union{Symbol,Nothing}` (`:displacement` or `:strain`), `β
  ::Union{Float64,Nothing}`: the step-size control in time (within the time steps' bounds, `TimeSteps`; `run!`).
- `stall ::Union{Float64,Nothing}`: the iteration cap's factor (`run!`, `load!`).
- `split ::Union{Int,Nothing}`: how many times a refused load step may be halved below its nominal size (`load!`).
- `soften ::Union{Float64,Nothing}`: the secant stiffness, relative to the first load step's, below which a warning
  says a limit load nears (`load!`).

How the particles are remeshed between steps (`remesh!`, from `load!` and `run!`; in time, though `α` and `smooth` are
spatial in kind: it acts while a period runs and may differ between periods):
- `remesh ::Union{Bool,Nothing}`: remesh before a step when the smallest element angle is below `remesh_angle`. Off by
  default (scripts and tests remesh only when asked); a drawn case's `sequence.remesh` is on by default (PFEM
  remeshes), a stated difference.
- `remesh_angle ::Union{Float64,Nothing}`: that angle [°], in (0°, 90°]; 20° by default, ESPFEM2D's criterion; 90°
  remeshes before every step.
- `α ::Union{Float64,Nothing}`, `smooth ::Union{Float64,Nothing}`: the alpha shape's factor and the smoothing. The
  particles' spacing is the discretum's (`D.particles.spacing`, from `discretize`).

# Throws
- `ArgumentError`: an option that is not one, naming the valid ones; a `remesh_angle` not in (0°, 90°].

# Examples
```julia
s = Solver(; steps=TimeSteps(0.01), tol=1.0e-8, remesh=true)
s = with(s; split=10)                       # a copy, `split` changed
```

See also `sequence`, `get_solver_defaults`, `solver_options`.
"""
struct Solver
    steps        ::Union{TimeSteps,LoadSteps,Nothing}
    tol          ::Union{Float64,Nothing}
    itmax        ::Union{Int,Nothing}
    c_cfl        ::Union{Float64,Nothing}
    c_damp       ::Union{Float64,Nothing}
    ncheck       ::Union{Int,Nothing}
    nλ           ::Union{Int,Nothing}
    λmax_safety  ::Union{Float64,Nothing}
    diverge      ::Union{Float64,Nothing}
    γ            ::Union{Float64,Nothing}
    tol_c        ::Union{Float64,Nothing}
    outer_max    ::Union{Int,Nothing}
    predict      ::Union{Bool,Nothing}
    adaptive     ::Union{Bool,Nothing}
    limit        ::Union{Symbol,Nothing}
    β            ::Union{Float64,Nothing}
    stall        ::Union{Float64,Nothing}
    split        ::Union{Int,Nothing}
    soften       ::Union{Float64,Nothing}
    remesh       ::Union{Bool,Nothing}
    remesh_angle ::Union{Float64,Nothing}
    α            ::Union{Float64,Nothing}
    smooth       ::Union{Float64,Nothing}
    function Solver(steps, options...)
        s = new(steps, options...)
        s.remesh_angle === nothing || 0 < s.remesh_angle ≤ 90 ||
            throw(ArgumentError("Solver: remesh_angle = $(s.remesh_angle)° is not in (0°, 90°] (to remesh never, remesh = false)"))
        return s
    end
end
function Solver(; steps=nothing, options...)
    names = solver_option_names()
    for k ∈ keys(options)
        k ∈ names || throw(ArgumentError("Solver: $k is not an option ($(join(names, ", ")))"))
    end
    return Solver(steps, (get(options, n, nothing) for n ∈ names)...)
end

# the options' names: every field of `Solver` but its steps
solver_option_names() = fieldnames(Solver)[2:end]

"""
    with(solver; steps, options...) -> Solver

A copy of `solver` with its `steps` (if given) and the options `options` set (an option given as `nothing` returns to
the kind of step's default).
"""
function with(s::Solver; steps=s.steps, options...)
    given = NamedTuple{solver_option_names()}(map(n -> getfield(s, n), solver_option_names()))
    return Solver(; steps, merge(given, values(options))...)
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

Every option of `solver` for the kind of step `kind` (a key of `get_solver_defaults()`), by name: its value, else that
kind's default, else `nothing`. What a period's steps read, resolved once (`period_plan`, for the kind its fields call
for; `relax!` and `step!` called directly, for theirs).
"""
function solver_options(s::Solver, kind::Symbol)
    d = getfield(get_solver_defaults(), kind)
    names = solver_option_names()
    return NamedTuple{names}(map(n -> something(getfield(s, n), get(d, n, nothing), Some(nothing)), names))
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
