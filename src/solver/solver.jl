export Solver, get_solver_defaults

"""
    Solver(; steps=nothing, options...)

How a period is solved: its steps (`TimeSteps`, `LoadSteps`) and its options, each a field given by name. An option
not given is `nothing`: `solve!` gives it the default of the period's kind of step (`get_solver_defaults`,
`period_plan`), so one `Solver` serves any period. A solver holds only what decides the solution; what a period is
belongs to the `Period`, the mixed formulation to the discretum.

# Fields
- `steps ::Union{TimeSteps,LoadSteps,Nothing}`: the period's steps (`nothing` for the low-level `relax!`, `step!`).

How each step is relaxed (`dyrel!`, `relax!`):
- `tol ::Union{Float64,Nothing}`: the residual's tolerance, relative to its scale.
- `itmax ::Union{Int,Nothing}`: a step's iteration cap (`nothing` in `load!`, `run!`: `stall` times the most taken).
- `c_cfl ::Union{Float64,Nothing}`, `c_damp ::Union{Float64,Nothing}`: the pseudo-time step's and the damping's
  safety factors.
- `ncheck ::Union{Int,Nothing}`: the iterations between convergence checks (and the temperature's operator refreshes).
- `nλ ::Union{Int,Nothing}`, `λmax_safety ::Union{Float64,Nothing}`: the iterations between measures of `λmax`, and
  its factor.
- `diverge ::Union{Float64,Nothing}`: refuse a step once its residual exceeds this times its initial one (`Inf`: never).
- `γ ::Union{Float64,Nothing}`: the mixed formulation's penalty [Pa] (`nothing`: `10 G_max`, or `hydro_penalty`).
- `tol_c ::Union{Float64,Nothing}`, `outer_max ::Union{Int,Nothing}`: its continuity tolerance and outer-iteration cap.

How the steps are controlled:
- `predict ::Union{Bool,Nothing}`: a dynamic step's iteration starts from `vₙΔt` (`step!`).
- `adaptive ::Union{Bool,Nothing}`, `limit ::Union{Symbol,Nothing}`, `β ::Union{Float64,Nothing}`: the step-size
  control in time (`run!`): on or off, the measure limited (`:displacement` or `:strain`) and its bound.
- `stall ::Union{Float64,Nothing}`: the factor of the iteration cap (`load!`, `run!`).
- `split ::Union{Int,Nothing}`: how many times a refused load step may be halved below its nominal size (`load!`).
- `soften ::Union{Float64,Nothing}`: the secant stiffness, relative to the first load step's, that warns of a limit
  load (`load!`).

How the particles are remeshed (`remesh!`; in the solver, since it acts while a period runs):
- `remesh ::Union{Bool,Nothing}`: remesh before a step when the smallest element angle is below `remesh_angle`; off
  by default, on in a drawn case (`sequence.remesh`, as PFEM remeshes; a stated difference).
- `remesh_angle ::Union{Float64,Nothing}`: that angle [°], in (0°, 90°]; 20° by default, ESPFEM2D's criterion
  (Zhang W. et al. 2024); 90° remeshes every step.
- `α ::Union{Float64,Nothing}`, `smooth ::Union{Float64,Nothing}`: the alpha shape's factor and the smoothing.

# Throws
- `ArgumentError`: an option that is not one, naming the valid ones; a `remesh_angle` not in (0°, 90°].

# Examples
```julia
s = Solver(; steps=TimeSteps(0.01), tol=1.0e-8, remesh=true)
s = PFEMlasm.with(s; split=10)              # a copy, `split` changed (not exported)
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

A copy of `solver` with `steps` (if given) and the `options` set; an option given as `nothing` returns to the kind of
step's default.
"""
function with(s::Solver; steps=s.steps, options...)
    given = NamedTuple{solver_option_names()}(map(n -> getfield(s, n), solver_option_names()))
    return Solver(; steps, merge(given, values(options))...)
end

"""
    get_solver_defaults() -> NamedTuple

The defaults of the `Solver`'s options by kind of step: `relax` and `step` (`relax!`, `step!` called directly),
`load` (`load!`), and the kinds in time (`run!`, `time_kind`): `mechanics`, `consolidate`, `heat`, `darcy`,
`thermo_flow`. They differ where the physics does, each explained where it is used: a step in time of the mechanics
converges to 1e-6 with an adapted size, the others to 1e-9 at a fixed size. A default `nothing` leaves the option to
the step's own rule (`itmax` in `load!` and the mechanics in time, `β`, `γ`).
"""
function get_solver_defaults()
    kernel = (; tol=1.0e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500, λmax_safety=1.2, diverge=Inf)
    relax  = (; kernel..., γ=nothing, tol_c=1.0e-9, outer_max=200)
    step   = (; relax..., predict=true)
    remesh = (; remesh=false, remesh_angle=20.0, α=1.2, smooth=0.2)
    time   = (; relax..., remesh..., adaptive=false, limit=:displacement, β=nothing, stall=5)
    return (; relax, step,
              load=(; relax..., remesh..., itmax=nothing, diverge=10.0, split=8, stall=5, soften=0.3),
              mechanics=(; step..., time..., tol=1.0e-6, itmax=nothing, adaptive=true),
              consolidate=(; time..., tol=1.0e-9, itmax=1_000_000),
              heat=(; time..., tol=1.0e-9, itmax=1_000_000),
              darcy=(; time..., tol=1.0e-9, itmax=1_000_000),
              thermo_flow=(; time..., tol=1.0e-9, itmax=1_000_000))
end

"""
    solver_options(solver, kind) -> NamedTuple

Every option of `solver` for the kind of step `kind` (a key of `get_solver_defaults()`), by name: its value if given,
else that kind's default, else `nothing`.
"""
function solver_options(s::Solver, kind::Symbol)
    d = getfield(get_solver_defaults(), kind)
    names = solver_option_names()
    return NamedTuple{names}(map(n -> something(getfield(s, n), get(d, n, nothing), Some(nothing)), names))
end

"""
    step_theta(s::TimeSteps, kind) -> NamedTuple

The θ-scheme's parameters `(; θ₁, θ₂)` of the time steps `s` for the kind of step `kind`: those `s` gives, else the
kind's (`get_theta_defaults`), else `nothing` (no inertia).
"""
function step_theta(s::TimeSteps, kind::Symbol)
    d = get(get_theta_defaults(), kind, (; θ₁=nothing, θ₂=nothing))
    return (; θ₁=something(s.θ₁, d.θ₁, Some(nothing)), θ₂=something(s.θ₂, d.θ₂, Some(nothing)))
end

"""
    get_theta_defaults() -> NamedTuple

The θ-scheme's parameters a `TimeSteps` leaves to the kind of step: ½ for `mechanics` (Newmark's average
acceleration, no numerical damping), 0.6 for `consolidate` (a stated choice, see `time_step(Val(:consolidate), …)`).
"""
function get_theta_defaults()
    return (; mechanics=(; θ₁=0.5, θ₂=0.5), consolidate=(; θ₁=0.6, θ₂=0.6))
end
