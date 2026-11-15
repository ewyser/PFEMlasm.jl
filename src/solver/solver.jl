export Solver, get_solver_defaults

"""
    Solver(; options...)

How a stage is solved: the numerical options of the dynamic relaxation, the mixed formulation, the time scheme and its
step control, the load stepping and the remeshing, and the stage's span and step. Plain values; a field not given is
`nothing`, which is read as the default of the kind of step the stage takes (`get_solver_defaults`), so one `Solver`
serves any stage. An option a kind of step does not use is ignored by it. A `Stage` holds one (`Stage(unknowns,
solver)`), and `solve!(Problem(body, stages))` runs it: there is no other way to pass these options.

# Fields
- `analysis`: `"static"` (load steps, `load!`), `"quasi-static"` (in time, without inertia, `run!`) or `"dynamic"`
  (in time, with the inertia): how a stage of a `Problem` advances.
The dynamic relaxation (`dyrel!`, `solve!`):
- `tol`: the residual's tolerance, relative to its scale.
- `itmax`: the iteration cap of a solve; `nothing` in `load!`/`run!`: `stall` times the most an accepted step took.
- `c_cfl`, `c_damp`: the pseudo-time step's safety factor and the damping's.
- `ncheck`: the iterations between two convergence checks (and the temperature's operator refresh).
- `nλ`, `λmax_safety`: the iterations between two power iterations measuring `λmax`, and its factor.
- `diverge`: a step refused once its residual exceeds this times its start (`Inf`: never).
The mixed formulation (`relax!`):
- `mixed ::Bool`: the P2+/P1disc formulation, the pressure an unknown (Powell–Hestenes).
- `γ`: its penalty [Pa] (`nothing`: `10 G_max`; in a consolidation, `hydro_penalty`).
- `tol_c`, `outer_max`: its continuity tolerance and its outer iteration cap.
The time scheme (`step!`, `run!`):
- `θ₁`, `θ₂`: the θ-scheme's parameters (`Dynamic`).
- `predict ::Bool`: a dynamic step's iteration starts from `vₙΔt`.
- `adaptive ::Bool`, `limit ::Symbol` (`:displacement` or `:strain`), `β`, `Δt_max`, `Δt_min`, `stall`: the step-size
  control and the iteration cap's factor (`run!`, `load!`).
The load steps (`load!`):
- `lstps`: the load steps; `split`: how many times a refused step may be halved below its nominal size;
  `soften`: the secant stiffness, relative to the first step's, below which a warning says a limit load nears.
The remeshing (`remesh!`, from `load!` and `run!`, the displacement alone or with the temperature):
- `remesh_angle`: remesh before a step when the smallest element angle is below it [°] (0: never).
- `α`, `smooth`: the alpha shape's factor and the smoothing. The particles' spacing is the body's (`B.spacing`, from
  its `Discretization`).
The stage in time:
- `t_end`, `Δt`: the stage's duration and its (first) step [s].
- `monitor`: points whose nearest vertex's displacement `run!` records.
- `verbose ::Bool`, `progress ::Bool`: a line per step; the progress bar (`show_progress()` by default).

# Throws
- `ArgumentError`: an option that is not a field, naming the valid ones.

# Examples
```julia
s = Solver(; analysis="static", tol=1.0e-8, remesh_angle=20.0)
s = with(s; lstps=20)                       # a copy, `lstps` changed
solve!(Problem(B, [Stage((:u,), s)]))
```

See also `get_solver_defaults`, `solver_options`.
"""
struct Solver
    analysis
    tol
    itmax
    c_cfl
    c_damp
    ncheck
    nλ
    λmax_safety
    diverge
    mixed
    γ
    tol_c
    outer_max
    θ₁
    θ₂
    predict
    adaptive
    limit
    β
    Δt_max
    Δt_min
    stall
    lstps
    split
    soften
    remesh_angle
    α
    smooth
    t_end
    Δt
    monitor
    verbose
    progress
end

function Solver(; options...)
    names = fieldnames(Solver)
    for k ∈ keys(options)
        k ∈ names || throw(ArgumentError("Solver: $k is not an option ($(join(names, ", ")))"))
    end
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
`solve!` it calls), `step` (a dynamic step), `load` (`load!`, a static stage), then the kinds of a stage in time
(`run!`, by the fields it solves, `time_kind`): `run` (the displacement, with the temperature or not), `consolidate`
(with the pore pressure), `heat` (the temperature alone), `darcy` (the pore pressure alone), `thermo_flow` (the
temperature and the pore pressure). They differ where the physics does (stated where each is): a step in time of the
mechanics converged to 1e-6 and its size adapted, the others to 1e-9 at a fixed step; `load!`'s `diverge` 10; a
consolidation's `θ` 0.6 and its penalty. `nothing` is the step's own rule (`itmax` in `load!` and the mechanics in
time, `β`, `Δt_max`, `Δt_min`, `progress`).
"""
function get_solver_defaults()
    kernel = (; tol=1.0e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500, λmax_safety=1.2, diverge=Inf)
    relax  = (; kernel..., mixed=false, γ=nothing, tol_c=1.0e-9, outer_max=200)
    step   = (; relax..., θ₁=0.5, θ₂=0.5, predict=true)
    remesh = (; remesh_angle=0.0, α=1.2, smooth=0.2)
    time   = (; remesh..., adaptive=false, limit=:displacement, β=nothing, Δt_max=nothing, Δt_min=nothing, stall=5,
              t_end=nothing, Δt=nothing, monitor=SVector{2,Float64}[], verbose=false, progress=nothing)
    return (; relax, step,
              load=(; relax..., remesh..., itmax=nothing, diverge=10.0, lstps=10, split=8, stall=5, soften=0.3,
                      verbose=false, progress=nothing),
              run=(; step..., time..., tol=1.0e-6, itmax=nothing, adaptive=true),
              consolidate=(; time..., tol=1.0e-9, itmax=1_000_000, γ=nothing, tol_c=1.0e-9, outer_max=200, θ₁=0.6, θ₂=0.6),
              heat=(; time..., tol=1.0e-9, itmax=1_000_000, ncheck=10),
              darcy=(; time..., tol=1.0e-9, itmax=1_000_000),
              thermo_flow=(; time..., tol=1.0e-9, itmax=1_000_000, ncheck=10, outer_max=200))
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

# a stage in time needs its duration and step
function run_span(o)
    (o.t_end === nothing || o.Δt === nothing) &&
        throw(ArgumentError("run!: a stage in time needs its duration and step (Solver(; t_end, Δt))"))
    return o.t_end, o.Δt
end
