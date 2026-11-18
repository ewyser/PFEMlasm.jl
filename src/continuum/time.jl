# The continuum's time: its initial state and the periods it goes through, as data (no time step: the discretization's).

export LoadHistory, Period, Initial, Time

"""
    LoadHistory(t, f)

A load's factor over a period's time, as data: the factors `f` at the times `t` [s] (increasing, from the period's
start), linear in between and held beyond the last (before the first, its value). Callable: `h(t)`. A `Period`'s
`load` scales the groups' forces by it (Liu et al.'s ramped, then cyclic load, sampled finely).

# Fields
- `t ::Vector{Float64}`: the times [s], increasing.
- `f ::Vector{Float64}`: the factor at each.

# Examples
```julia
LoadHistory([0.0, 0.02, 1.0], [0.0, 1.0, 1.0])                                    # ramped over 0.02 s, then held
ts = 0:1e-4:1; LoadHistory(ts, [t ≤ 0.02 ? t / 0.02 : 1 + 0.25sin(20π * (t - 0.02)) for t ∈ ts])   # cyclic
```
"""
struct LoadHistory
    t ::Vector{Float64}
    f ::Vector{Float64}
    function LoadHistory(t, f)
        length(t) == length(f) || throw(ArgumentError("LoadHistory: $(length(t)) times, $(length(f)) factors"))
        isempty(t) && throw(ArgumentError("LoadHistory: no time"))
        issorted(t; lt=≤) || throw(ArgumentError("LoadHistory: the times increase"))
        return new(Float64.(collect(t)), Float64.(collect(f)))
    end
end
function (h::LoadHistory)(t::Real)
    t ≤ h.t[1] && return h.f[1]
    t ≥ h.t[end] && return h.f[end]
    k = searchsortedlast(h.t, t)
    w = (t - h.t[k]) / (h.t[k + 1] - h.t[k])
    return (1 - w) * h.f[k] + w * h.f[k + 1]
end

"""
    Period(; duration=nothing, inertia=false, plastic=false, ramp=0.0, load=nothing, conditions=nothing, unknowns=nothing)

One period of the continuum's history: how long it lasts, which fields evolve over it, and the conditions that hold
during it. Without a `duration` it is an **equilibrium**: no time passes, the body is brought to equilibrium under its
load (gravity and the groups' forces and displacements, in full at its end), as a static analysis; with one, the
continuum evolves over that time, with or without its `inertia` (dynamic, quasi-static). How finely it is followed (the
time steps, the load steps) is the discretization's.

# Fields
- `duration ::Union{Float64,Nothing}`: how long it lasts [s]; `nothing`: an equilibrium.
- `inertia ::Bool`: the inertia accounted for (in time only).
- `plastic ::Bool`: whether the material yields (its return map; `false`: elastic, e.g. a slope's initial state found
  elastic before it flows).
- `ramp ::Float64`: the time over which the gravity and the groups' forces rise from zero to their value [s] (0: at
  once); only on the first period, the load being in full once one has been gone through.
- `load ::Union{LoadHistory,Nothing}`: the groups' forces' factor over the period's time (`nothing`: as the gravity).
- `conditions ::Union{Conditions,Nothing}`: the conditions in force from this period on (a drained boundary opened, a
  held temperature or displacement changed, a load, the gravity), or `nothing` (unchanged). Only the conditions: the
  material and the fields are the problem's (`Physics`), the same for every period (until 2026-11-18 a period gave a
  whole `Physics`, its material checked equal to the first, and could add a field).
- `unknowns ::Union{Unknowns,Nothing}`: the fields that evolve over it, the others held (a modelling assumption: the
  skeleton held still while heat diffuses), each a field of the problem; `nothing`: derived (`period_unknowns`).

# Throws
- `ArgumentError`: a duration that is not positive; inertia, a ramp or a load history in an equilibrium; a field
  that is not one (`Unknowns`). What depends on the history (the ramp, the conditions, the unknowns) is checked by
  `Continuum`.

# Examples
```julia
Period()                                              # an equilibrium, elastic
Period(; duration=1.0, ramp=0.1)                      # quasi-static, the load ramped over 0.1 s
Period(; duration=20.0, inertia=true, plastic=true)   # dynamic, plastic
```
"""
struct Period
    duration ::Union{Float64,Nothing}
    inertia  ::Bool
    plastic  ::Bool
    ramp     ::Float64
    load       ::Union{LoadHistory,Nothing}
    conditions ::Union{Conditions,Nothing}
    unknowns   ::Union{Unknowns,Nothing}
    function Period(duration, inertia::Bool, plastic::Bool, ramp::Real, load, conditions, unknowns)   # checked however
        if duration === nothing                                                                  # made (until
            inertia && throw(ArgumentError("Period: inertia in an equilibrium (no duration)"))   # 2026-11-18 the keyword form only)
            (ramp > 0 || load !== nothing) && throw(ArgumentError("Period: a ramp or a load history in an equilibrium (no duration)"))
        else
            duration > 0 || throw(ArgumentError("Period: a duration of $duration s"))
        end
        ramp ≥ 0 || throw(ArgumentError("Period: a ramp of $ramp s"))
        load === nothing || load isa LoadHistory || throw(ArgumentError("Period: the load is a LoadHistory, not $(typeof(load))"))
        conditions === nothing || conditions isa Conditions ||
            throw(ArgumentError("Period: the conditions are a Conditions, not $(typeof(conditions))"))
        fields = unknowns === nothing || unknowns isa Unknowns ? unknowns : convert(Unknowns, Tuple(unknowns))
        return new(duration === nothing ? nothing : Float64(duration), inertia, plastic, Float64(ramp), load, conditions, fields)
    end
end
function Period(; duration=nothing, inertia::Bool=false, plastic::Bool=false, ramp::Real=0.0, load=nothing,
                conditions=nothing, unknowns=nothing)
    return Period(duration, inertia, plastic, ramp, load, conditions, unknowns)
end

"""
    period_unknowns(p, P) -> Unknowns

The fields that evolve over period `p` under the physics in force `P`: its `unknowns` if given, else derived from the
fields `P` has (its `unknowns`, `physics_fields`, `derived_unknowns`).

# Throws
- `ArgumentError`: a physics with no field.
"""
function period_unknowns(p::Period, P::Physics)
    p.unknowns === nothing || return p.unknowns
    names = derived_unknowns(physics_fields(P), p.duration !== nothing)
    isempty(names) && throw(ArgumentError("a period with nothing to evolve: the physics has no field"))
    return Unknowns(names...)
end

"""
    physics_in_force(periods, P) -> Vector{Physics}

The physics in force over each of `periods`, `P` the one before the first: `P` with a period's own `conditions` from it
on, else those before (`with_conditions`: the material and the fields `P`'s). What the continuum's checks, the problem
and its run read (`check_time`, `period_plan`).
"""
function physics_in_force(periods::AbstractVector{Period}, P::Physics)
    in_force = Physics[]
    for p ∈ periods
        p.conditions === nothing || (P = with_conditions(P, p.conditions))
        push!(in_force, P)
    end
    return in_force
end

"""
    derived_unknowns(names, in_time) -> Tuple{Vararg{Symbol}}

What evolves over a period whose physics has parts for the fields `names`, when not given: in time (`in_time`) every
one; in an equilibrium the displacement alone, the temperature held (no time passes, so nothing diffuses), unless the
body holds pore water: its equilibrium is not separated from the flow (an undrained or a drained one is a modelling
choice not made), so all its fields, which cannot be solved yet (`get_solvable_periods`). The rule `period_unknowns` and the case layer
(`check_case`) both follow.
"""
function derived_unknowns(names::Tuple, in_time::Bool)
    (in_time || :pw ∈ names || :u ∉ names) && return names
    return (:u,)
end

"""
    period_analysis(p) -> String

The kind of analysis a period is: `"static"` (an equilibrium), `"quasi-static"` (in time, without inertia) or
`"dynamic"` (with it).
"""
function period_analysis(p::Period)
    p.duration === nothing && return "static"
    return p.inertia ? "dynamic" : "quasi-static"
end

"""
    Initial(; T=nothing, pw=nothing)

The continuum's initial state beyond rest: the temperature `T` [K] and the pore pressure `pw` [Pa], each by zone (a
number, a `Dict` by zone name, a vector in the zones' order, as `Physics`' values) or a function of the point, `x ->
value` (a hydrostatic pressure), or `nothing` (0). The initial stress is not given: an equilibrium period finds it.

# Fields
- `T`: the temperature, or `nothing`.
- `pw`: the pore pressure, or `nothing`.

# Throws
- `ArgumentError`: a value that is neither by zone nor a function.
"""
struct Initial
    T  ::Union{ByZone{Float64},Function,Nothing}
    pw ::Union{ByZone{Float64},Function,Nothing}
end
function Initial(; T=nothing, pw=nothing)
    T isa Function || in_range(T, "Initial T", >(0), "positive (in K)")
    return Initial(initial_value(T, "Initial T"), initial_value(pw, "Initial pw"))
end
function initial_value(v, what)
    (v === nothing || v isa Function) && return v
    return by_zone(v, what)
end

"""
    Time(; initial=Initial(), periods=Period[])

The continuum's time: its initial state and the periods it goes through, in order, each from the state the previous
one left, time running on across those with a duration.

# Fields
- `initial ::Initial`: the initial temperature and pore pressure.
- `periods ::Vector{Period}`: the history (none: a continuum with no history yet, nothing to solve).

# Examples
```julia
Time(; initial=Initial(; T=263.15), periods=[Period(), Period(; duration=1.0, ramp=0.1)])
```
"""
struct Time
    initial ::Initial
    periods ::Vector{Period}
end
function Time(; initial::Initial=Initial(), periods=Period[])
    return Time(initial, collect(Period, periods))
end
