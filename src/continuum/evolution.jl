# How the body evolves (`Evolution`): the periods it goes through, each its duration, how its load varies (`Ramp`,
# `History`), its conditions and the fields that evolve, as data (no time step: the sequence's). Until 2026-11-19 the
# continuum's `Time` (its initial state now the `Fields`').

export History, Ramp, Loading, Period, Evolution

"""
    History(t, f)

A load's factor over a period's time, as data: the factors `f` at the times `t` [s] (increasing, from the period's
start), linear in between and held beyond the last (before the first, its value). Callable: `h(t)`. A `Period` whose
`loading` it is scales the groups' forces and held displacements by it, and the held pore pressures' heads (Liu et
al.'s ramped, then cyclic load, sampled finely); the gravity is not scaled. `LoadHistory` until 2026-11-19.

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

A load rising from zero to its value over `duration` [s] from a period's start, linearly, then held: the gravity, the
groups' forces and held displacements, the held pore pressures. Only on the first period a body goes through (the
load is in full once one has been gone through): `Evolution` refuses it on a later period, `solve!` on a discretum that
has moved.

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

How a period's load varies in time: `Ramp` (risen from zero over so many seconds), `History` (the groups' forces'
factor over time), or `nothing` (in full from the start). One field says it once. Until 2026-11-19 a period had a
`ramp` and a `load` (a `LoadHistory`), which could be given together, the gravity then ramped while the forces followed
the history; no period did, and that combination is no longer written.
"""
const Loading = Union{Ramp,History,Nothing}

"""
    Period(; duration=nothing, inertia=false, plastic=false, loading=nothing, conditions=nothing, evolves=nothing)

One period of the body's evolution: how long it lasts, how its load varies, the conditions that hold during it and
which fields evolve over it. Without a `duration` it is an **equilibrium**: no time passes, the body is brought to
equilibrium under its load (gravity and the groups' forces and displacements, in full at its end), as a static
analysis; with one, the body evolves over that time, with or without its `inertia` (dynamic, quasi-static). How
finely it is followed (the time steps, the load steps) is the sequence's (`sequence`).

# Fields
- `duration ::Union{Float64,Nothing}`: how long it lasts [s]; `nothing`: an equilibrium.
- `inertia ::Bool`: the inertia accounted for (in time only).
- `plastic ::Bool`: whether the material yields (its return map; `false`: elastic). The one material switch of the
  evolution, a modelling step: a slope's initial stress found elastically, then let yield.
- `loading ::Loading`: how the load varies over it (`Ramp`, `History`; `nothing`: in full at once).
- `conditions ::Union{Conditions,Nothing}`: the conditions in force from this period on (a drained boundary opened, a
  held temperature or displacement changed, a load, the gravity), or `nothing`: those before (the body stands under
  them, `LoadReached`). The conditions are the evolution's only: the material and the fields are the continuum's.
- `evolves ::Union{Tuple{Vararg{Symbol}},Nothing}`: the fields that evolve over it, the others held (a modelling
  assumption: the skeleton held still while heat diffuses), in `get_unknown_fields()`'s order; `nothing`: derived
  from the body's fields (`period_unknowns`). `unknowns` until 2026-11-19.

# Throws
- `ArgumentError`: a duration that is not positive; inertia or a loading in an equilibrium; `evolves` naming something
  that is not a field, one twice, or none. What depends on the body (the fields, the conditions' targets) is checked by
  `solve!`.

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

How the body evolves: the periods it goes through, in order, each from the state the previous one left, time running
on across those with a duration. A description, as the `Continuum` is: `sequence` makes it numerical (the steps, the
solvers), `solve!(D, S)` runs it on a discretum. Going on from where a run stopped is another evolution, its first
period's conditions those the body stands under unless it gives others.

# Fields
- `periods ::Vector{Period}`: the periods, at least one; not to be changed once made (the checks are the
  constructor's, and a sequence holds one step and one solver per period).

# Throws
- `ArgumentError`: no period; a `Ramp` on a period after the first (the load is in full once one has been gone through;
  `solve!` also refuses one on a discretum that has moved, a later sequence's first period).

# Examples
```julia
E = Evolution([Period(; conditions=Conditions(; sides=["bottom" => Fixed()])), Period(; duration=1.0)])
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
    period_unknowns(p, names) -> Tuple{Vararg{Symbol}}

The fields that evolve over period `p` of a body whose fields are `names`: its `evolves` if given (each one of
`names`), else derived (`derived_unknowns`).

# Throws
- `ArgumentError`: a field evolving that the body has not; a body with no field.
"""
function period_unknowns(p::Period, names::Tuple)
    if p.evolves !== nothing
        for n ∈ p.evolves
            n ∈ names || throw(ArgumentError("a period evolves $n, but the body does not have that field"))
        end
        return p.evolves
    end
    U = derived_unknowns(names, p.duration !== nothing)
    isempty(U) && throw(ArgumentError("a period with nothing to evolve: the body has no field"))
    return U
end

"""
    derived_unknowns(names, in_time) -> Tuple{Vararg{Symbol}}

What evolves over a period of a body whose fields are `names`, when not given: in time (`in_time`) every one; in an
equilibrium the displacement alone, the temperature held (no time passes, so nothing diffuses), unless the body holds
pore water: its equilibrium is not separated from the flow (an undrained or a drained one is a modelling choice not
made), so all its fields, which cannot be solved yet (`get_solvable_periods`). The rule `period_unknowns` and the case
layer (`check_case`) both follow.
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

# the gravity's factor at the time `t` of a period (its `Ramp`), and the groups' forces' (its `History`, else the
# gravity's)
function ramp_factor(p::Period, t::T2) where {T2}
    return p.loading isa Ramp ? min(t / T2(p.loading.duration), one(T2)) : one(T2)
end
function load_factor(p::Period, t::T2) where {T2}
    return p.loading isa History ? T2(p.loading(t)) : ramp_factor(p, t)
end
# the heads' surface factor (`hydraulic_points`' `f`): the period's `History`, else 1 (held as given); the held
# pressures follow `load_factor`, the heads the ramped gravity (`hydraulic_points(D, c, p, t)`)
function water_factor(p::Period, t)
    return p.loading isa History ? p.loading(t) : 1.0
end
