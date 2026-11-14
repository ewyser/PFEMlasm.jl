export Solver, get_solver_defaults

"""
    Solver(; options...)

How a body is solved: the numerical options of the dynamic relaxation, the mixed formulation, the time scheme and its
step control, the load stepping and the remeshing, and the run's settings (its span, its step, what is called after
each step). Plain values; a field not given is `nothing`, which each driver reads as its own default
(`get_solver_defaults`), so one `Solver` serves any driver. An option a driver does not use is ignored by it.

# Fields
- `analysis`: `"static"` (load steps, `load!`), `"quasi-static"` (in time, without inertia) or `"dynamic"` (in time,
  with it): how a stage of a `Problem` advances.
The dynamic relaxation (`dyrel!`, `solve!`):
- `tol`: the residual's tolerance, relative to its scale.
- `itmax`: the iteration cap of a solve; `nothing` in `load!`/`run!`: `stall` times the most an accepted step took.
- `c_cfl`, `c_damp`: the pseudo-time step's safety factor and the damping's.
- `ncheck`: the iterations between two convergence checks (and the temperature's operator refresh).
- `nλ`, `λmax_safety`: the iterations between two power iterations measuring `λmax`, and its factor.
- `diverge`: a step refused once its residual exceeds this times its start (`Inf`: never).
The mixed formulation (`relax!`):
- `mixed ::Bool`: the P2+/P1disc formulation, the pressure an unknown (Powell–Hestenes).
- `γ`: its penalty [Pa] (`nothing`: `10 G_max`; in `consolidate!`, `hydro_penalty`).
- `tol_c`, `outer_max`: its continuity tolerance and its outer iteration cap.
The time scheme (`step!`, `run!`, `consolidate!`):
- `θ₁`, `θ₂`: the θ-scheme's parameters (`Dynamic`).
- `predict ::Bool`: a dynamic step's iteration starts from `vₙΔt`.
- `inertia ::Bool`: with the inertia (dynamic), else quasi-static in time.
- `adaptive ::Bool`, `limit ::Symbol` (`:displacement` or `:strain`), `β`, `Δt_max`, `Δt_min`, `stall`: the step-size
  control and the iteration cap's factor (`run!`, `load!`).
The load steps (`load!`):
- `lstps`: the load steps; `split`: how many times a refused step may be halved below its nominal size;
  `soften`: the secant stiffness, relative to the first step's, below which a warning says a limit load nears.
The remeshing (`remesh!`, from `load!` and `run!`):
- `remesh_angle`: remesh before a step when the smallest element angle is below it [°] (0: never).
- `α`, `smooth`: the alpha shape's factor and the smoothing; `h`: the particles' spacing to set (0: kept).
The run:
- `t`, `t_end`, `Δt`: the start, the end and the (first) step of a run in time [s].
- `after`: a function called on the initial state and after each step (`record_frames`, `plot_steps`).
- `monitor`: points whose nearest vertex's displacement `run!` records.
- `verbose ::Bool`, `progress ::Bool`: a line per step; the progress bar (`show_progress()` by default).

# Throws
- `ArgumentError`: an option that is not a field, naming the valid ones.

# Examples
```julia
s = Solver(; tol=1.0e-8, remesh_angle=20.0)
s = with(s; lstps=20)                       # a copy, `lstps` changed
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
    inertia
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
    h
    t
    t_end
    Δt
    after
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

Each driver's defaults of the `Solver`'s options, by driver: `relax` (a step: `relax!` and the `solve!` it calls),
`step` (a dynamic step), `load` (`load!`), `run` (`run!`), `consolidate` (`consolidate!`), `heat` (`heat!`), `darcy`
(`darcy!`), `thermo_flow` (`thermo_flow!`). They differ where the drivers do (stated where each is): `run!`'s `tol`
1e-6 (a step in time), `load!`'s `diverge` 10, `consolidate!`'s `θ` 0.6 and its penalty. An option a driver lacks is
not used by it; `nothing` is the driver's own rule (`itmax` in `load!`/`run!`, `β`, `Δt_max`, `Δt_min`, `progress`).
"""
function get_solver_defaults()
    kernel = (; tol=1.0e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500, λmax_safety=1.2, diverge=Inf)
    relax  = (; kernel..., mixed=false, γ=nothing, tol_c=1.0e-9, outer_max=200)
    step   = (; relax..., θ₁=0.5, θ₂=0.5, predict=true)
    remesh = (; remesh_angle=0.0, α=1.2, smooth=0.2, h=0.0)
    return (; relax, step,
              load=(; relax..., remesh..., itmax=nothing, diverge=10.0, lstps=10, split=8, stall=5, soften=0.3,
                      after=nothing, verbose=false, progress=nothing),
              run=(; step..., remesh..., tol=1.0e-6, itmax=nothing, inertia=true, adaptive=true, limit=:displacement,
                     β=nothing, Δt_max=nothing, Δt_min=nothing, stall=5, t=0.0, t_end=nothing, Δt=nothing,
                     after=nothing, monitor=SVector{2,Float64}[], verbose=false, progress=nothing),
              consolidate=(; tol=1.0e-9, itmax=1_000_000, γ=nothing, tol_c=1.0e-9, outer_max=200, θ₁=0.6, θ₂=0.6,
                             inertia=false, t_end=nothing, Δt=nothing, after=nothing, progress=nothing),
              heat=(; tol=1.0e-9, itmax=1_000_000, ncheck=10, t_end=nothing, Δt=nothing, after=nothing, progress=nothing),
              darcy=(; tol=1.0e-9, itmax=1_000_000, t_end=nothing, Δt=nothing, after=nothing, progress=nothing),
              thermo_flow=(; tol=1.0e-9, itmax=1_000_000, ncheck=10, outer_max=200, t_end=nothing, Δt=nothing,
                             after=nothing, progress=nothing))
end

"""
    solver_options(solver, driver) -> NamedTuple

Every option of `solver` for `driver` (a key of `get_solver_defaults()`): its value, else the driver's default, else
`nothing`; `progress` resolved to `show_progress()` when not given.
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

# a driver's options from its `solver` and the options given as keywords beside it (the keyword calls of before the
# `Solver`, kept until the drivers take a `Problem`)
function solver_options(s::Solver, driver::Symbol, options)
    return solver_options(isempty(options) ? s : with(s; options...), driver)
end

# the keywords given to a driver split into the `Solver`'s options and the others (the step's physics and state,
# passed on)
function split_options(kwargs)
    names = fieldnames(Solver)
    opts  = (; (k => v for (k, v) ∈ pairs(kwargs) if k ∈ names)...)
    rest  = (; (k => v for (k, v) ∈ pairs(kwargs) if k ∉ names)...)
    return opts, rest
end

# a run in time needs its span and step
function run_span(o, driver::AbstractString)
    (o.t_end === nothing || o.Δt === nothing) &&
        throw(ArgumentError("$driver: a run in time needs t_end and Δt (Solver(; t_end, Δt))"))
    return o.t_end, o.Δt
end
