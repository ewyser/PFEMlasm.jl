export Solver, get_solver_defaults

"""
    Solver(; options...)

How a period is solved: the iterative method's options, the dynamic relaxation's, the mixed formulation's penalty and
outer iterations, a step's predictor, the step-size control, the load steps' splitting and the remeshing. Plain values;
a field not given is `nothing`, which is read as the default of the kind of step the period takes
(`get_solver_defaults`), so one `Solver` serves any period. An option a kind of step does not use is ignored by it. What
a period is (its duration, inertia, plasticity, loading) is the evolution's (`Period`), its time or load steps and
θ-scheme the sequence's (`TimeSteps`, `LoadSteps`, `sequence(E; steps)`), the mixed formulation the discretum's
(`D.mixed`), the fields that evolve the period's (`evolves`, `period_unknowns`). A sequence takes one per period, or one
for all (`sequence(E; solver)`), and `solve!(D, S)` runs it: there is no other way to pass these options.

# Fields
Each `nothing` (the kind of step's default, `get_solver_defaults`) or of its type (`Union{T,Nothing}`, the value given
converted; untyped until 2026-11-18). The dynamic relaxation (`dyrel!`, `solve!`):
- `tol`: the residual's tolerance, relative to its scale.
- `itmax`: the iteration cap of a solve; `nothing` in `load!`/`run!`: `stall` times the most an accepted step took.
- `c_cfl`, `c_damp`: the pseudo-time step's safety factor and the damping's.
- `ncheck`: the iterations between two convergence checks (and the temperature's operator refresh).
- `nλ`, `λmax_safety`: the iterations between two power iterations measuring `λmax`, and its factor.
- `diverge`: a step refused once its residual exceeds this times its start (`Inf`: never).
The mixed formulation's iterations (`relax!`; the formulation itself is the discretum's, `D.mixed`):
- `γ`: its penalty [Pa] (`nothing`: `10 G_max`; in a consolidation, `hydro_penalty`).
- `tol_c`, `outer_max`: its continuity tolerance and its outer iteration cap.
A step in time (`step!`, `run!`):
- `predict ::Bool`: a dynamic step's iteration starts from `vₙΔt`.
- `adaptive ::Bool`, `limit ::Symbol` (`:displacement` or `:strain`), `β`, `stall`: the step-size control (within the
  time steps' bounds, `TimeSteps`) and the iteration cap's factor (`run!`, `load!`).
The load steps (`load!`):
- `split`: how many times a refused step may be halved below its nominal size; `soften`: the secant stiffness, relative
  to the first step's, below which a warning says a limit load nears.
The remeshing (`remesh!`, from `load!` and `run!`, the displacement alone or with the temperature):
- `remesh ::Bool`: remesh before a step when the smallest element angle is below `remesh_angle`. Off by default in a `Solver` (scripts and
  tests remesh only when asked); a drawn case's `mesh.remesh` is on by default (PFEM remeshes), a stated difference.
- `remesh_angle`: that angle [°], in (0°, 90°]; 20° by default, ESPFEM2D's criterion; 90° remeshes before every step.
- `α`, `smooth`: the alpha shape's factor and the smoothing. The particles' spacing is the discretum's (`D.particles.spacing`, from
  `discretize`).
What is reported:
- `monitor`: points whose nearest vertex's displacement `run!` records.
- `verbose ::Bool`, `progress ::Bool`: a line per step; the progress bar (`show_progress()` by default).

# Throws
- `ArgumentError`: an option that is not a field, naming the valid ones.

# Examples
```julia
s = Solver(; tol=1.0e-8, remesh=true)
s = with(s; split=10)                       # a copy, `split` changed
solve!(D, sequence(E; steps, solver=s))
```

See also `get_solver_defaults`, `solver_options`.
"""
struct Solver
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
    monitor      ::Union{Vector{SVector{2,Float64}},Nothing}
    verbose      ::Union{Bool,Nothing}
    progress     ::Union{Bool,Nothing}
end

function Solver(; options...)
    names = fieldnames(Solver)
    for k ∈ keys(options)
        k ∈ names || throw(ArgumentError("Solver: $k is not an option ($(join(names, ", ")))"))
    end
    a = get(options, :remesh_angle, nothing)
    a === nothing || 0 < a ≤ 90 ||
        throw(ArgumentError("Solver: remesh_angle = $(a)° is not in (0°, 90°] (to remesh never, remesh = false)"))
    return Solver((get(options, n, nothing) for n ∈ names)...)
end

"""
    with(solver; options...) -> Solver

A copy of `solver` with `options` set (an option given as `nothing` returns to the driver's default).
"""
function with(s::Solver; options...)
    set = (; (n => getfield(s, n) for n ∈ fieldnames(Solver) if getfield(s, n) !== nothing)...)
    return Solver(; merge(set, values(options))...)
end

"""
    get_solver_defaults() -> NamedTuple

The defaults of the `Solver`'s options by the kind of step they are read for: `relax` (a step: `relax!` and the
`solve!` it calls), `step` (a dynamic step), `load` (`load!`, an equilibrium), then the kinds of a period in time
(`run!`, by the fields it solves, `time_kind`): `run` (the displacement, with the temperature or not), `consolidate`
(with the pore pressure), `heat` (the temperature alone), `darcy` (the pore pressure alone), `thermo_flow` (the
temperature and the pore pressure). They differ where the physics does (stated where each is): a step in time of the
mechanics converged to 1e-6 and its size adapted, the others to 1e-9 at a fixed step; `load!`'s `diverge` 10; a
consolidation's penalty. `nothing` is the step's own rule (`itmax` in `load!` and the mechanics in time, `β`,
`progress`). Every kind has every option of the iteration (`relax`'s), so its resolved options (`solver_options`,
`run_options`) are what its steps take, resolved once per period (`load!`, `run!`, passed down as `relax!`'s and
`step!`'s `options`). The θ-scheme's parameters are the time steps' (`TimeSteps`, `step_theta`).
"""
function get_solver_defaults()
    kernel = (; tol=1.0e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500, λmax_safety=1.2, diverge=Inf)
    relax  = (; kernel..., γ=nothing, tol_c=1.0e-9, outer_max=200)
    step   = (; relax..., predict=true)
    remesh = (; remesh=false, remesh_angle=20.0, α=1.2, smooth=0.2)
    time   = (; relax..., remesh..., adaptive=false, limit=:displacement, β=nothing, stall=5, monitor=SVector{2,Float64}[],
              verbose=false, progress=nothing)
    return (; relax, step,
              load=(; relax..., remesh..., itmax=nothing, diverge=10.0, split=8, stall=5, soften=0.3, verbose=false,
                      progress=nothing),
              run=(; step..., time..., tol=1.0e-6, itmax=nothing, adaptive=true),
              consolidate=(; time..., tol=1.0e-9, itmax=1_000_000),
              heat=(; time..., tol=1.0e-9, itmax=1_000_000),
              darcy=(; time..., tol=1.0e-9, itmax=1_000_000),
              thermo_flow=(; time..., tol=1.0e-9, itmax=1_000_000))
end

"""
    solver_options(solver, driver) -> NamedTuple

Every option of `solver` for the kind of step `driver` (a key of `get_solver_defaults()`): its value, else that
kind's default, else `nothing`; `progress` resolved to `show_progress()` when not given.
"""
function solver_options(s::Solver, driver::Symbol)
    d     = getfield(get_solver_defaults(), driver)
    names = fieldnames(Solver)
    vals  = map(names) do n
        v = getfield(s, n)
        return v === nothing ? get(d, n, nothing) : v
    end
    o = NamedTuple{names}(vals)
    return merge(o, (; progress=something(o.progress, show_progress())))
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
