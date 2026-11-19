# The body's fields (`Fields`): which of the displacement, the temperature and the pore pressure it has, each with its
# initial value, and the profiles an initial value may be given as (`Hydrostatic`, `Linear`). Until 2026-11-19 three
# things kept apart: `Physics.fields::Unknowns` (which the body has), `Time.initial::Initial` (their initial values)
# and `Period.unknowns` (which evolve, now `Period(; evolves)`).

export Fields, Hydrostatic, Linear, InitialValue, get_unknown_fields

"""
    get_unknown_fields() -> NamedTuple

The fields a body may have, in the order they are solved, each with the type of the conditions it reads
(`Conditions`) and how a problem of it is named (`physics_name`): `u` the displacement (the discretum's
`D.unknowns.u`, a `MechanicalUnknown`, the mesh moving with it; `MechanicalCondition`), `T` the temperature
(`D.unknowns.T`, a `ThermalUnknown`; `ThermalCondition`), `pw` the pore pressure (`D.unknowns.pw`, a
`HydraulicUnknown`; `HydraulicCondition`). The one table of the fields: the checks, the derived unknowns and the names
read it.
"""
function get_unknown_fields()
    return (; u =(; condition=MechanicalCondition, letter="M", word="mechanical"),
              T =(; condition=ThermalCondition,    letter="T", word="thermal"),
              pw=(; condition=HydraulicCondition,  letter="H", word="hydraulic"))
end

"""
    physics_name(names) -> String

A problem's physics in words, from the fields it solves: `"M (mechanical)"`, `"M + T (mechanical, thermal)"`,
`"T + H (thermal, hydraulic)"`, …, `"THM (thermo-hydro-mechanical)"` (`get_unknown_fields`' letters and words).
"""
function physics_name(names)
    isempty(names) && return "no physics"
    length(names) == 3 && return "THM (thermo-hydro-mechanical)"
    f = get_unknown_fields()
    return join([getfield(f, n).letter for n ∈ names], " + ") * " (" * join([getfield(f, n).word for n ∈ names], ", ") * ")"
end

# field names checked and put in `get_unknown_fields()`'s order: only fields, each once, at least one (`who` for the
# message); a period's `evolves`
function field_tuple(names, who::AbstractString)
    fields = keys(get_unknown_fields())
    for n ∈ names
        n ∈ fields || throw(ArgumentError("$who: $n is not a field ($(join(fields, ", ")))"))
    end
    allunique(names) || throw(ArgumentError("$who: a field given twice in $(Tuple(names))"))
    isempty(names) && throw(ArgumentError("$who: no field"))
    return Tuple(n for n ∈ fields if n ∈ names)
end

"""
    Hydrostatic(; surface, g=9.81)

A pore pressure in hydrostatic equilibrium with a free water surface at the height `surface` [m]: `ρw g (surface − z)`
at the height `z` of a point's initial position, positive in compression below the surface and a suction above it,
`ρw` the material's `Water`. `g` [m/s²] is the gravity it assumes: 9.81 by default (a stated choice), and `solve!`
refuses a hydrostatic start under a first period whose gravity `G` is another (the continuum does not see the
gravity: it is a condition, ramped, possibly off).

# Fields
- `surface ::Float64`: the water surface's height [m].
- `g ::Float64`: the gravity assumed [m/s²].
"""
struct Hydrostatic
    surface ::Float64
    g       ::Float64
    function Hydrostatic(surface::Real, g::Real)
        isfinite(surface) || throw(ArgumentError("Hydrostatic: a water surface at $surface m"))
        0 ≤ g < Inf || throw(ArgumentError("Hydrostatic: a gravity of $g m/s²"))
        return new(Float64(surface), Float64(g))
    end
end
function Hydrostatic(; surface::Real, g::Real=9.81)
    return Hydrostatic(surface, g)
end

"""
    Linear(; at, value, gradient)

An initial value linear in the height `z` of a point's initial position: `value + gradient (z − at)`, `value` at the
height `at` [m], changing by `gradient` per metre upwards (a temperature [K], a pore pressure [Pa]).

# Fields
- `at ::Float64`: the height [m] where it is `value`.
- `value ::Float64`: its value there.
- `gradient ::Float64`: its change per metre upwards.
"""
struct Linear
    at       ::Float64
    value    ::Float64
    gradient ::Float64
    function Linear(at::Real, value::Real, gradient::Real)
        all(isfinite, (at, value, gradient)) || throw(ArgumentError("Linear: at = $at, value = $value, gradient = $gradient"))
        return new(Float64(at), Float64(value), Float64(gradient))
    end
end
function Linear(; at::Real, value::Real, gradient::Real)
    return Linear(at, value, gradient)
end

"""
    InitialValue

What a field's initial value may be (`Fields`): a number or a value by zone (`ByZone`: a number, a `Dict` by zone name,
a vector in the zones' order), a profile in height (`Hydrostatic`, `Linear`: plain data, checked when made, writable in
a case file), or a function of the initial position in scripts, `x -> value`, for anything else (used once by
`discretize`, never kept). Typed profiles first, a function as the escape (the user's decision, 2026-11-18).
"""
const InitialValue = Union{ByZone{Float64},Hydrostatic,Linear,Function}

# an initial value as given, checked: a profile or a function as it is, anything else by zone
function initial_value(v, what::AbstractString)
    (v === nothing || v isa Union{Hydrostatic,Linear,Function}) && return v
    return by_zone(v, what)
end

# an initial value at the initial position `X` (a profile, a function; by zone it is read by zone, `initial_values!`);
# `ρw` the water's density for a hydrostatic one
function value_at(v::Hydrostatic, X, ρw)
    return ρw * v.g * (v.surface - X[2])
end
function value_at(v::Linear, X, ρw)
    return v.value + v.gradient * (X[2] - v.at)
end
function value_at(v::Function, X, ρw)
    return v(X)
end

"""
    Fields(; u=nothing, T=nothing, pw=nothing)

The fields a body has, each with its initial value; a field not given the body has not. The displacement `u` is given
as `0`: the body at rest (its initial stress is found by an equilibrium period); without it the body is rigid, its
mesh never moving. The temperature `T` [K] and the pore pressure `pw` [Pa] take an `InitialValue`: a number or by
zone, `Hydrostatic`, `Linear`, or a function `x -> value` of the initial position. A part of the `Continuum`, beside
the `Space` (where it is) and the `Material` (what it is made of); once discretized, each field's values are the
discretum's unknowns (`D.unknowns`). Which fields evolve over a period is the period's (`Period(; evolves)`).

# Fields
- `u ::Union{Float64,Nothing}`: `0.0` (at rest) when the body deforms, else `nothing` (rigid).
- `T ::Union{InitialValue,Nothing}`: the initial temperature [K], or `nothing` (no temperature).
- `pw ::Union{InitialValue,Nothing}`: the initial pore pressure [Pa], positive in compression, or `nothing` (dry).

# Throws
- `ArgumentError`: a displacement other than 0; a temperature not positive (a number, by zone; a `Linear` profile
  where the body is, checked by `discretize`; a function taken as given); a value neither a number, by zone, a profile
  nor a function.

# Examples
```julia
Fields(; u=0)                                                   # mechanics
Fields(; u=0, T=273.15)                                         # thermo-mechanics, from 0 °C
Fields(; T=Dict("soil" => 271.15, "rock" => 268.15))             # heat through a rigid body, by zone
Fields(; u=0, pw=Hydrostatic(; surface=5.0))                    # consolidation, from a water table at 5 m
```
"""
struct Fields
    u  ::Union{Float64,Nothing}
    T  ::Union{InitialValue,Nothing}
    pw ::Union{InitialValue,Nothing}
    function Fields(u, T, pw)
        u === nothing || u == 0 ||
            throw(ArgumentError("Fields: u is 0 (the body at rest; its initial stress an equilibrium's), not $u"))
        T isa Hydrostatic && throw(ArgumentError("Fields: a hydrostatic temperature"))
        T isa Union{Hydrostatic,Linear,Function,Nothing} || in_range(T, "Fields T", x -> 0 < x < Inf, "positive (in K)")
        pw isa Union{Hydrostatic,Linear,Function,Nothing} || in_range(pw, "Fields pw", isfinite, "finite")
        return new(u === nothing ? nothing : 0.0, initial_value(T, "Fields T"), initial_value(pw, "Fields pw"))
    end
end
function Fields(; u=nothing, T=nothing, pw=nothing)
    return Fields(u, T, pw)
end

"""
    field_names(F) -> Tuple{Vararg{Symbol}}

The fields the body has (`Fields`), in `get_unknown_fields()`'s order; none, an empty tuple.
"""
function field_names(F::Fields)
    return Tuple(n for n ∈ keys(get_unknown_fields()) if getfield(F, n) !== nothing)
end
