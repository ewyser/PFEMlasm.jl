# Copied from SPHlasm.jl @ 3b154d9 : src/solver/relaxation.jl lines 391-478 (dyrel!, power_λmax); verbatim but for the `panic!` on a residual that is not finite

export PanicError, panic!

"""
    PanicError(msg) <: Exception

What `panic!` throws: a calculation stopped because its iterations became numerically unstable (a residual not finite,
or grown far beyond its start). The body is left at its last accepted step.

# Fields
- `msg ::String`: where and why it stopped
"""
struct PanicError <: Exception
    msg ::String
end

function Base.showerror(io::IO, e::PanicError)
    print(io, "PanicError: ", e.msg)
end

"""
    panic!(msg)

Stops the calculation: throws a `PanicError(msg)`. Called by the relaxations (`dyrel!`, `dyrel2!`) when a residual is
not finite (NaN or Inf: an element inverted, a law evaluated outside its domain) and nothing upstream recovers from it,
or when it grew `diverge` times beyond its start; without it they iterated on NaN until `itmax` (a million iterations,
tens of minutes per step). The drivers update the body only after a step converged, so it stays at the last accepted
step (`consolidate!`, `darcy!`), ready to be saved and inspected.

# Throws
- `PanicError`, always
"""
function panic!(msg::AbstractString)
    throw(PanicError(String(msg)))
end


"""
    dyrel!(x, residual!, r, dg, λmax, nf; tol, itmax, c_cfl, c_damp, ncheck, name) -> Int

The pseudo-transient iteration of Duretz et al. (2026, GMD 19:5343, Eqs 16-22) on the unknowns `x` (one value or one
static vector per particle), `residual!(r, x)` filling the residual `r` (positive where `x` should grow; `r = −∂E/∂x` for
an energy): `p ← βp + M⁻¹r`, `x ← x + αp`, `M = diag(dg)` the Jacobi preconditioner, `α = 2Δt²/(2 + cΔt)`,
`β = (2 − cΔt)/(2 + cΔt)`, `Δt = c_cfl·2/√λmax` (`λmax` the Gershgorin bound of `M⁻¹K`, Eq 20), `c = c_damp·2√λmin`
with the Rayleigh quotient `λmin = |ΔxᵀΔr|/ΔxᵀMΔx` of the last update (Eq 21), every `ncheck` iterations (0 before
the first); until `‖r‖/nf < tol`, or until `stop(x)` (checked at the same times, and at once on a residual that is not
finite) is true; a residual not finite that `stop` does not take is a `panic!`. Returns the number of residual
evaluations after the first.
"""
function dyrel!(x::AbstractVector, residual!, r::AbstractVector, dg::AbstractVector, λmax::T2, nf::T2; tol::T2, itmax::Int,
                c_cfl::T2, c_damp::T2, ncheck::Int, name::String="dyrel!", stop=nothing, λmax_update=nothing,
                nλ::Int=0) where {T2}
    n    = length(x)
    r₀   = similar(r)
    Δt   = c_cfl * T2(2.0) / sqrt(λmax)
    p    = zeros(eltype(x), n)
    a, b = Δt^2, one(T2)                                        # c = 0 until the first λmin
    c    = zero(T2)
    it   = 0
    while true
        residual!(r, x)
        e = field_norm(r) / nf
        e < tol && break
        if !isfinite(e)                                      # an inverted element the caller's stop recovers from
            stop !== nothing && stop(x) && break             # (a refused step), else nothing can
            panic!("$name: the residual is not finite after $it iterations")
        end
        it ≥ itmax && (@warn "$name: no convergence after $itmax iterations"; break)
        if λmax_update !== nothing && nλ > 0 && it > 0 && it % nλ == 0
            Δt   = c_cfl * T2(2.0) / sqrt(λmax_update(x))    # the step from the current stiffness (Duretz et al. §7.3)
            a, b = T2(2.0) * Δt^2 / (T2(2.0) + c * Δt), (T2(2.0) - c * Δt) / (T2(2.0) + c * Δt)
            residual!(r, x)                                   # restores the work arrays λmax_update's residuals overwrote
        end
        if it > 0 && it % ncheck == 0
            stop !== nothing && stop(x) && break             # the caller changes the problem and calls again
            num, den = zero(T2), zero(T2)                    # loops, not closures: a closure capturing the reassigned
            for i ∈ 1:n                                       # `a` would box it and make the update below type-unstable
                Δxᵢ  = a * p[i]                               # Δx = αp, the last update
                num += dot(Δxᵢ, r[i] - r₀[i])
                den += dot(Δxᵢ, dg[i] .* Δxᵢ)
            end
            num  = abs(num)
            λmin = den > 0 ? num / den : zero(T2)
            c    = c_damp * T2(2.0) * sqrt(λmin)
            a, b = T2(2.0) * Δt^2 / (T2(2.0) + c * Δt), (T2(2.0) - c * Δt) / (T2(2.0) + c * Δt)
        end
        copyto!(r₀, r)
        for i ∈ 1:n
            p[i]  = b * p[i] + r[i] ./ dg[i]
            x[i] += a * p[i]
        end
        it += 1
    end
    return it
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

# a scalar field's Jacobi diagonal `dg` made usable (1 at held vertices and where it is not positive) and the Gershgorin
# bound `max(rs/dg)` over the other vertices, `rs` the rows' absolute sums: what the flow and heat operators return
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

The largest eigenvalue of the Jacobi-preconditioned stiffness `M⁻¹K`, `M = diag(dg)`, by power iteration, as FEMTools.jl
measures it (`measure_λmax`), then a safety factor applied by the caller (`λmax_safety`, 1.2). FEMTools takes 12
iterations, a tolerance of 1e-2 and 1.1; here 12 iterations stayed 6-11% below the true value on the slump (1.65 for
1.855 at 80×20, `dump/perf/`) and the iteration diverged, while 30 come within 4-5%. `K` is applied matrix-free by a difference of residuals at the current `x`,
`K v ≈ (r(x) − r(x + εv))/ε`, `ε` a 1e-7 fraction of `h` over the largest `|v|`. The Gershgorin bound is an upper bound;
this estimate is close to the true value, so the pseudo-time step can be larger. `start`, if given, is the starting
vector and receives the last one (a warm start for the next measure).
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
