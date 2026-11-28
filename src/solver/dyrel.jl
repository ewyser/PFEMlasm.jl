# PFEM: new in PFEMlasm, after SPHlasm.jl @ 3b154d9 : src/solver/relaxation.jl lines 391-478 (dyrel!, power_λmax): no
# longer a verbatim copy (several fields together, `Relaxing` and its refresh rules, the stop and the round-off floor,
# `panic!`, the scalar fields' scales), so not re-synced by a diff.


"""
    PanicError(msg) <: Exception

What `panic!` throws: the calculation stopped because its iterations became numerically unstable (a residual not
finite, or grown far beyond its start). The discretum is left at its last accepted step.

# Fields
- `msg ::String`: where and why it stopped.
"""
struct PanicError <: Exception
    msg ::String
end

function Base.showerror(io::IO, e::PanicError)
    print(io, "PanicError: ", e.msg)
end

"""
    panic!(msg)

Stops the calculation: throws a `PanicError(msg)`. The relaxations (`dyrel!`) call it when a residual is not finite
(NaN or Inf: an element inverted, a law evaluated outside its domain) and nothing upstream recovers, or when it grew
`panic_growth` times beyond its start. Without it they would iterate on NaN until `itmax` (a million iterations, tens of
minutes per step). The drivers (`load!`, `run!`) update the discretum only after a step converged, so it stays at the
last accepted step, ready to be saved and inspected.

# Throws
- `PanicError`, always
"""
function panic!(msg::AbstractString)
    throw(PanicError(String(msg)))
end


# the Euclidean norm of a field, a vector of numbers or of small vectors (a residual, an iterate)
function field_norm(x::AbstractVector{<:Number})
    return sqrt(sum(abs2, x))
end
function field_norm(x::AbstractVector)
    return sqrt(sum(y -> sum(abs2, y), x))
end

# a typical element size: the square root of the mean element area
function element_size(geo)
    return sqrt(sum(geo.dΩ) / size(geo.dΩ, 2))
end
# the mesher's element size `h`, an element's area being `h²/2` (`zone_sizes`): `√2 element_size`, computed as `run!`'s
# step-size limit (`β h`) has it, so that its rounding stays the same
function mesher_size(geo)
    return sqrt(2 * sum(geo.dΩ) / size(geo.dΩ, 2))
end

"""
    scalar_scale(r, floor) -> T2

Returns the residual's scale of a scalar field (the temperature, the pore pressure), one rule for all: the norm of its
residual `r` at the step's start, at least `floor`, or 1 when both vanish (an absolute tolerance). `floor` is the size
of the residual a physical change of the field causes: one unit of it over the free vertices (`unit_floor`), or the
field's unassembled flux. The start residual alone is round-off for a step that changes little, and the tolerance may
then be out of reach (one daily step of the footing's heat stalled at 2e-9 and ran to the cap; a steady flow's
assembled residual). The floors are stated choices, each where it is computed (`heat_scale`, `darcy_step!`,
`th_flow_scale`, the consolidation's `iterate_step!`).
"""
function scalar_scale(r::AbstractVector{T2}, floor::Real) where {T2}
    n = max(field_norm(r), T2(floor))
    return iszero(n) ? one(T2) : n
end

# a floor of `scalar_scale`: the residual that changing every free vertex by one unit (1 K, 1 Pa) causes through the
# operator's Jacobi diagonal `dg` alone
function unit_floor(dg::AbstractVector{T2}, held) where {T2}
    return sqrt(sum(abs2, dg[i] for i ∈ eachindex(dg) if !held[i]; init=zero(T2)))
end

# a scalar field's Jacobi diagonal `dg` made usable (1 at held vertices and where it is not positive), and the
# Gershgorin bound `max(rs/dg)` over the other vertices, `rs` the rows' absolute sums; the flow and heat operators
# return both
function jacobi_bound!(dg::Vector{T2}, rs::Vector{T2}, held) where {T2}
    λmax = zero(T2)
    for i ∈ eachindex(dg)
        if held[i] || !(dg[i] > 0)
            dg[i] = one(T2)
        else
            λmax = max(λmax, rs[i] / dg[i])
        end
    end
    return dg, max(λmax, eps(T2))
end

"""
    power_λmax(x, residual!, dg, h; iterations=30, rtol=1e-3, start=nothing) -> T2

Returns the largest eigenvalue of the Jacobi-preconditioned stiffness `M⁻¹K`, `M = diag(dg)`, by power iteration, as
FEMTools.jl measures it (`measure_λmax`); the caller applies a safety factor (`λmax_safety`, 1.2). `K` is applied
matrix-free by a difference of residuals at the current `x`, `K v ≈ (r(x) − r(x + εv))/ε`, with `ε` a 1e-7 fraction of
`h` over the largest `|v|`. Unlike the Gershgorin upper bound, the estimate is close to the true value, so the
pseudo-time step can be larger. `start`, if given, is the starting vector and receives the last one (a warm start for
the next measure).

FEMTools takes 12 iterations, a tolerance of 1e-2 and a factor 1.1. Here 12 iterations stayed 6-11% below the true value
on the slump (1.65 for 1.855 at 80×20, `dump/perf/`) and the iteration diverged, while 30 come within 4-5%.
"""
function power_λmax(x::AbstractVector{SVector{D,T2}}, residual!, dg, h::T2; iterations::Int=30, rtol::T2=T2(1.0e-3),
                    start::Union{Nothing,Vector{SVector{D,T2}}}=nothing) where {D,T2}
    n  = length(x)
    r0 = similar(x)
    r1 = similar(x)
    residual!(r0, x)
    v  = start === nothing ? power_start(SVector{D,T2}, n) : copy(start)   # a fixed, rough start, or the last vector
    λ  = zero(T2)
    for _ ∈ 1:iterations
        nv = field_norm(v)
        v  = v ./ nv
        ε  = T2(1.0e-7) * h / maximum(norm, v)
        residual!(r1, x .+ ε .* v)
        w  = [((r0[i] - r1[i]) / ε) ./ dg[i] for i ∈ 1:n]
        λ₁ = field_norm(w)
        done = abs(λ₁ - λ) < rtol * λ₁
        λ  = λ₁
        v  = w
        done && break
    end
    start === nothing || copyto!(start, v)
    return λ
end

# power_λmax's fixed, rough starting vector of `n` entries
function power_start(::Type{SVector{D,T2}}, n::Int) where {D,T2}
    return [SVector{D,T2}(ntuple(d -> sin(T2(1.3) * i + d), Val(D))) for i ∈ 1:n]
end

# one field's damping from the Rayleigh quotient of its last update `Δx = a p` (`a` the coefficient that update used):
# `c = c_damp · 2√λmin`, `λmin = |Δx·Δr| / Δx·M Δx` (Duretz et al. 2026, Eq 21)
function damping_rate(a::T2, p, r, r₀, dg, c_damp::T2) where {T2}
    num, den = zero(T2), zero(T2)
    for i ∈ eachindex(p)
        Δx   = a * p[i]
        num += dot(Δx, r[i] - r₀[i])
        den += dot(Δx, dg[i] .* Δx)
    end
    return den > 0 ? c_damp * T2(2) * sqrt(abs(num) / den) : zero(T2)
end

# the update's coefficients for the pseudo-time step `Δτ` and the damping `c`: `p ← b p + r/dg`, `x ← x + a p`
function step_coefficients(Δτ::T2, c::T2) where {T2}
    return T2(2) * Δτ^2 / (T2(2) + c * Δτ), (T2(2) - c * Δτ) / (T2(2) + c * Δτ)
end

"""
    Relaxing(x, r, dg, λ, nf; c_cfl, refresh=nothing)

One field relaxed by `dyrel!`: its iterate `x`, residual `r`, Jacobi diagonal `dg` and scale `nf`. Each field moves with
its own pseudo-time step, from its `λmax` (`λ`), and its own damping (Duretz et al. 2026, §7.2).

# Fields
- `x ::V`: the iterate, a vector of numbers or of small vectors; changed in place.
- `r ::V`: its residual, written by the caller's `res!`.
- `r₀ ::V`: the residual before the last update (the damping's Rayleigh quotient).
- `p ::V`: the momentum.
- `dg ::DG`: the Jacobi diagonal (the preconditioner).
- `nf ::T2`: the residual's scale: converged when `‖r‖/nf < tol`.
- `Δτ ::T2`: the pseudo-time step, `c_cfl·2/√λmax`.
- `a ::T2`, `b ::T2`: the update's coefficients, `p ← b p + r/dg`, `x ← x + a p`.
- `refresh ::R`: how the spectrum is measured again during the iterations: `nothing`, `Remeasure`, `Rebound` or
  `Rebuild`.
"""
mutable struct Relaxing{V,DG,T2,R}
    x       ::V
    r       ::V
    r₀      ::V
    p       ::V
    dg      ::DG
    nf      ::T2
    Δτ      ::T2
    a       ::T2
    b       ::T2
    refresh ::R
end
function Relaxing(x, r, dg, λ::T2, nf::T2; c_cfl::T2, refresh=nothing) where {T2}
    Δτ = c_cfl * T2(2) / sqrt(λ)
    return Relaxing(x, r, similar(r), zero(x), dg, nf, Δτ, Δτ^2, one(T2), refresh)
end

# a refresh: λmax measured again at the iterate, `λ(x)`, every `every` iterations (a multiple of `ncheck`). The
# displacement's power iteration (`power_λmax`) overwrites the work arrays, so the residuals are evaluated again.
struct Remeasure{F}
    λ     ::F
    every ::Int
end
# a refresh: λmax bounded again at the iterate, `λ(x)`, every `every` iterations (a multiple of `ncheck`), by the
# temperature's operator, which also refreshes the diagonal in place
struct Rebound{F}
    λ     ::F
    every ::Int
end
# a refresh: the diagonal and the bound rebuilt at the iterate, `(dg, λ) = op(x)`, every `every` iterations, the
# momentum rescaled to the new diagonal (an unsaturated fluid's operator, `flow_operator`)
struct Rebuild{F}
    op    ::F
    every ::Int
end

# a field's refresh at iteration `it`; returns true when the residuals must be evaluated again
function refresh!(w::Relaxing, ::Nothing, it, c_cfl)
    return false
end
function refresh!(w::Relaxing{V,DG,T2}, rule::Remeasure, it, c_cfl) where {V,DG,T2}
    (it > 0 && it % rule.every == 0) || return false
    w.Δτ = c_cfl * T2(2) / sqrt(rule.λ(w.x))
    return true
end
function refresh!(w::Relaxing{V,DG,T2}, rule::Rebound, it, c_cfl) where {V,DG,T2}
    (it > 0 && it % rule.every == 0) || return false
    w.Δτ = c_cfl * T2(2) / sqrt(rule.λ(w.x))
    return false
end
function refresh!(w::Relaxing{V,DG,T2}, rule::Rebuild, it, c_cfl) where {V,DG,T2}
    (it > 0 && it % rule.every == 0) || return false
    dgn, λ = rule.op(w.x)
    for i ∈ eachindex(w.p)
        w.p[i] *= w.dg[i] / dgn[i]
    end
    copyto!(w.dg, dgn)
    Δτn  = c_cfl * T2(2) / sqrt(λ)
    w.a  = w.a * (Δτn / w.Δτ)^2
    w.Δτ = Δτn
    return false
end

# a field's update: `p ← b p + r/dg`, `x ← x + a p`
function update!(w::Relaxing)
    for i ∈ eachindex(w.x)
        w.p[i] = w.b * w.p[i] + w.r[i] ./ w.dg[i]
        w.x[i] += w.a * w.p[i]
    end
    return w
end

"""
    dyrel!(fields, res!; tol, itmax, c_cfl, c_damp, ncheck, stop=nothing, nfloor=20000, floor=10,
           panic_growth=1e6, name="dyrel!") -> iterations

Relaxes one field or several together (`fields`, a tuple of `Relaxing`) by the pseudo-transient iteration of
Duretz et al. (2026, GMD 19:5343, Eqs 16-22), and returns the number of residual evaluations after the first. Several
fields relax together as in their §7.2 (the fluid pressure inside the DR iterations), each with its own pseudo-time
step and damping. `res!(fields)` evaluates every field's residual `r` from every field's iterate `x` (positive where `x`
should grow). The iteration has converged when every `‖r‖/nf` is below `tol`.

Each update is `p ← b p + M⁻¹r`, `x ← x + a p`, with `M = diag(dg)` the Jacobi preconditioner, `a = 2Δτ²/(2 + cΔτ)`
and `b = (2 − cΔτ)/(2 + cΔτ)`. The pseudo-time step is `Δτ = c_cfl·2/√λmax` (Eq 20); the damping is
`c = c_damp·2√λmin`, with `λmin = |ΔxᵀΔr|/ΔxᵀMΔx` the Rayleigh quotient of the last update (Eq 21), taken every
`ncheck` iterations (`c = 0` before the first). At such a check the order is FEMTools.jl's (`stokes/solvers/DR.jl`):
the damping from the update just made, then the spectrum again (each field's `refresh`), then `a` and `b` from the new
`Δτ` and that damping (a stated choice).

The iteration also ends when `stop(fields)`, checked every `ncheck` iterations, is true (an inverted element, a
diverging residual), and at `itmax`, logged at `@debug` only: the callers refuse such a step (`relax!`'s `:capped`).
A residual that is not finite, or grown `panic_growth` times beyond its first (1e6, a stated choice; not the
`Solver`'s `diverge`, which refuses a step), is a `panic!`, unless `stop` ends the iteration first. A round-off floor
is accepted (a stated choice): the largest relative residual has not improved by 10% over `nfloor` iterations and is
below `floor·tol`. Tang et al.'s cyclic box (2025, §4.3: E = 600 MPa, real water, 0.05 m cells) sat at
`‖ru‖/nu ≈ 1.75e-9` for 140k iterations in its first step: the gravity just ramped on is a small external force
against internal forces made of large cancelling terms (effective stress, pore pressure, γ).
"""
function dyrel!(fields::Tuple, res!; tol::Real, itmax::Int, c_cfl::Real, c_damp::Real, ncheck::Int,
                stop=nothing, nfloor::Int=20000, floor::Real=10, panic_growth::Real=1.0e6, name::String="dyrel!")
    T2 = typeof(first(fields).nf)
    tol, c_cfl, c_damp, floor, growth = T2(tol), T2(c_cfl), T2(c_damp), T2(floor), T2(panic_growth)
    it = 0
    best, since = T2(Inf), 0                             # the round-off floor's watch
    e₀ = T2(NaN)                                         # the first residual, the divergence's scale
    while true
        res!(fields)
        es = map(w -> field_norm(w.r) / w.nf, fields)
        all(<(tol), es) && break
        e = maximum(es)
        isnan(e₀) && isfinite(e) && (e₀ = e)
        if !isfinite(e) || e > growth * e₀              # the caller's stop first (a refused, retried step)
            stop !== nothing && stop(fields) && break
        end
        isfinite(e) || panic!("$name: the residual is not finite after $it iterations ($(join(es, ", "))): an " *
                              "element inverted or the iterations diverged")
        e > growth * e₀ && panic!("$name: the residual grew $(round(e / e₀, sigdigits=3)) times its start after " *
                                   "$it iterations ($(join(es, ", "))): the iterations diverge")
        if e < T2(0.9) * best
            best, since = e, it
        elseif it - since ≥ nfloor && best < floor * tol
            @debug "$name: accepted at a round-off floor after $it iterations ($(join(es, ", ")))"
            break
        end
        it ≥ itmax && (@debug "$name: no convergence after $itmax iterations ($(join(es, ", ")))"; break)
        check = it > 0 && it % ncheck == 0
        check && stop !== nothing && stop(fields) && break
        # at a check, in FEMTools' order: the damping from the update just made, then the spectrum
        cs    = check ? map(w -> damping_rate(w.a, w.p, w.r, w.r₀, w.dg, c_damp), fields) : nothing
        again = map(w -> refresh!(w, w.refresh, it, c_cfl), fields)
        any(again) && res!(fields)
        if check                                         # the next updates: the new step, the measured damping
            foreach((w, c) -> ((w.a, w.b) = step_coefficients(w.Δτ, c)), fields, cs)
        end
        foreach(w -> copyto!(w.r₀, w.r), fields)
        foreach(update!, fields)
        it += 1
    end
    return it
end
