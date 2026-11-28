# How the body evolves (`Evolution`): the periods it goes through, each with its duration, how its load varies (`Ramp`,
# `History`), its conditions and the fields that evolve. Plain data; the time steps are the sequence's.

export History, Ramp, Period, Evolution

"""
    History(t, f)

A load factor over a period: the factors `f` at the times `t`, counted from the period's start. It is linear in
between and held before the first time and after the last. Call it as `h(t)`.

A period whose `loading` is a `History` scales by it the loads (`Force`, `Traction`), the held displacements, the held
pore pressures and the height of a hydrostatic water surface. It does not scale the gravity. Liu et al. load this way:
ramped, then cyclic, sampled finely.

# Fields
- `t ::Vector{Float64}`: the times [s], increasing.
- `f ::Vector{Float64}`: the factor at each.

# Examples
```julia
History([0.0, 0.02, 1.0], [0.0, 1.0, 1.0])                                    # ramped over 0.02 s, then held
ts = 0:1e-4:1; History(ts, [t ≤ 0.02 ? t / 0.02 : 1 + 0.25sin(20π * (t - 0.02)) for t ∈ ts])   # cyclic
```
"""
struct History
    t ::Vector{Float64}
    f ::Vector{Float64}
    function History(t, f)
        length(t) == length(f) || throw(ArgumentError("History: $(length(t)) times, $(length(f)) factors"))
        isempty(t) && throw(ArgumentError("History: no time"))
        all(isfinite, t) && all(isfinite, f) || throw(ArgumentError("History: a time or a factor not finite"))
        issorted(t; lt=≤) || throw(ArgumentError("History: the times increase"))
        return new(Float64.(collect(t)), Float64.(collect(f)))
    end
end
function (h::History)(t::Real)
    t ≤ h.t[1] && return h.f[1]
    t ≥ h.t[end] && return h.f[end]
    k = searchsortedlast(h.t, t)
    w = (t - h.t[k]) / (h.t[k + 1] - h.t[k])
    return (1 - w) * h.f[k] + w * h.f[k + 1]
end

"""
    Ramp(duration)

A load that rises linearly from zero to its full value over `duration` from the period's start, then is held. It
ramps the gravity (and with it a hydrostatic head), the loads (`Force`, `Traction`), the held displacements and the
held pore pressures.

Only the first period a body goes through may ramp, since the load is in full after it. `Evolution` refuses a `Ramp`
on a later period, and `solve!` refuses one on a discretum that has already moved.

# Fields
- `duration ::Float64`: the time over which the load rises [s], positive.
"""
struct Ramp
    duration ::Float64
    function Ramp(duration::Real)
        0 < duration < Inf || throw(ArgumentError("Ramp: a duration of $duration s (none: no loading)"))
        return new(Float64(duration))
    end
end

"""
    Loading

How a period's load varies in time: `Ramp` (rising from zero over a duration), `History` (a factor over time) or
`nothing` (in full from the start).
"""
const Loading = Union{Ramp,History,Nothing}

"""
    Period(; duration=nothing, inertia=false, plastic=false, loading=nothing, conditions=nothing, evolves=nothing)

One period of the body's evolution: how long it lasts, how its load varies, the conditions in force and which fields
evolve. Without a `duration` it is an **equilibrium**, as in a static analysis: no time passes, and the body is brought
to equilibrium under its load (the gravity, the loads, the held displacements), in full at its end. With a `duration`
the body evolves over that time, with its inertia (dynamic) or without (quasi-static). The time steps and load steps
are the sequence's (`sequence`).

# Fields
- `duration ::Union{Float64,Nothing}`: how long it lasts [s]; `nothing` for an equilibrium.
- `inertia ::Bool`: whether inertia is accounted for (in time only).
- `plastic ::Bool`: whether the material yields (its return map); `false`: elastic. A modelling step, for example a
  slope's initial stress found elastically, then let yield.
- `loading ::Loading`: how the load varies over the period.
- `conditions ::Union{Conditions,Nothing}`: the conditions in force from this period on, for example a drained
  boundary opened or a held temperature changed; `nothing` keeps those before, which the body stands under
  (`LoadReached`).
- `evolves ::Union{Tuple{Vararg{Symbol}},Nothing}`: the fields that evolve, in `get_unknown_fields()`'s order. The
  others are held, a modelling assumption (the skeleton held still while heat diffuses). `nothing`: derived from the
  body's fields (`period_unknowns`).

# Throws
- `ArgumentError`: a duration that is not positive; inertia or a loading in an equilibrium; `evolves` naming something
  that is not a field, a field twice, or none. `solve!` checks what depends on the body (its fields, the places).

# Examples
```julia
Period()                                                   # an equilibrium, elastic
Period(; duration=1.0, loading=Ramp(0.1))                  # quasi-static, the load ramped over 0.1 s
Period(; duration=20.0, inertia=true, plastic=true)        # dynamic, plastic
Period(; duration=3600.0, evolves=(:T,))                   # heat diffusing, the skeleton held still
```
"""
struct Period
    duration   ::Union{Float64,Nothing}
    inertia    ::Bool
    plastic    ::Bool
    loading    ::Loading
    conditions ::Union{Conditions,Nothing}
    evolves    ::Union{Tuple{Vararg{Symbol}},Nothing}
    function Period(duration, inertia::Bool, plastic::Bool, loading, conditions, evolves)
        if duration === nothing
            inertia && throw(ArgumentError("Period: inertia in an equilibrium (no duration)"))
            loading === nothing || throw(ArgumentError("Period: a loading in an equilibrium (no duration)"))
        else
            0 < duration < Inf || throw(ArgumentError("Period: a duration of $duration s"))
        end
        loading isa Loading || throw(ArgumentError("Period: the loading is a Ramp or a History, not $(typeof(loading))"))
        conditions === nothing || conditions isa Conditions ||
            throw(ArgumentError("Period: the conditions are a Conditions, not $(typeof(conditions))"))
        names = evolves === nothing ? nothing : field_tuple(evolves, "Period evolves")
        return new(duration === nothing ? nothing : Float64(duration), inertia, plastic, loading, conditions, names)
    end
end
function Period(; duration=nothing, inertia::Bool=false, plastic::Bool=false, loading=nothing, conditions=nothing,
                evolves=nothing)
    return Period(duration, inertia, plastic, loading, conditions, evolves)
end

"""
    Evolution(periods)

How the body evolves: the periods it goes through, in order, each starting from the state the previous one left.
Time runs on across the periods that have a duration. Like the `Continuum`, it is a description: `sequence` makes it
numerical, and `solve!(D, S)` runs it on a discretum.

To go on from where a run stopped, solve another evolution. Its first period keeps the conditions the body stands
under, unless it gives others.

# Fields
- `periods ::Vector{Period}`: the periods, at least one. Do not change them once made: the constructor checks them,
  and a sequence holds one solver per period.

# Throws
- `ArgumentError`: no period; a `Ramp` on a period after the first (see `Ramp`).

# Examples
```julia
E = Evolution([Period(; conditions=Conditions(:bottom => Fixed())), Period(; duration=1.0)])
```
"""
struct Evolution
    periods ::Vector{Period}
    function Evolution(periods::AbstractVector)
        isempty(periods) && throw(ArgumentError("Evolution: no period"))
        ps = collect(Period, periods)
        for (k, p) ∈ enumerate(ps)
            k > 1 && p.loading isa Ramp &&
                throw(ArgumentError("Evolution: period $k ramps the load from zero, but it is in full after period $(k - 1) " *
                                    "(a ramp only on the first period)"))
        end
        return new(ps)
    end
end

"""
    period_unknowns(p, names; who="period_unknowns") -> Tuple{Vararg{Symbol}}

The fields that evolve over the period `p` of a body whose fields are `names`: the period's `evolves` if given, else
those of `derived_unknowns`.

# Throws
- `ArgumentError`: an evolving field the body does not have; a body with no field.
"""
function period_unknowns(p::Period, names::Tuple; who::AbstractString="period_unknowns")
    if p.evolves !== nothing
        for n ∈ p.evolves
            n ∈ names || throw(ArgumentError("$who: it evolves $n, but the body does not have that field"))
        end
        return p.evolves
    end
    U = derived_unknowns(names, p.duration !== nothing)
    isempty(U) && throw(ArgumentError("$who: nothing to evolve, the body has no field"))
    return U
end

"""
    derived_unknowns(names, in_time) -> Tuple{Vararg{Symbol}}

The fields that evolve over a period that does not name them, for a body whose fields are `names`. In time
(`in_time`) every field evolves. In an equilibrium only the displacement does, and the temperature is held, since no
time passes for heat to diffuse. A body without displacement evolves all its fields. So does a body with pore water,
since its equilibrium is not separated from the flow (undrained or drained is a modelling choice not made); such a
period cannot be solved yet (`get_solvable_periods`). `period_unknowns` and the case layer (`check_case`) follow this
rule.
"""
function derived_unknowns(names::Tuple, in_time::Bool)
    (in_time || :pw ∈ names || :u ∉ names) && return names
    return (:u,)
end

"""
    period_analysis(p) -> String

The kind of analysis a period is: `"static"` (an equilibrium), `"quasi-static"` (in time, without inertia) or
`"dynamic"` (in time, with inertia).
"""
function period_analysis(p::Period)
    p.duration === nothing && return "static"
    return p.inertia ? "dynamic" : "quasi-static"
end

# the factors at the time `t` of the period `p`: the gravity's (`ramp_factor`, from a `Ramp`), and that of the loads,
# held displacements and held pressures (`load_factor`: a `History`, else the gravity's)
function ramp_factor(p::Period, t::T2) where {T2}
    return p.loading isa Ramp ? min(t / T2(p.loading.duration), one(T2)) : one(T2)
end
function load_factor(p::Period, t::T2) where {T2}
    return p.loading isa History ? T2(p.loading(t)) : ramp_factor(p, t)
end
# the factor on the height of a hydrostatic surface (`f` of `hydraulic_points`): the period's `History`, else 1. Under
# a `Ramp` the head follows the ramped gravity instead (`hydraulic_points(D, c, p, t)`)
function water_factor(p::Period, t)
    return p.loading isa History ? p.loading(t) : 1.0
end
