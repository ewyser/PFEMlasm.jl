# The body's fields (`Fields`): which of the displacement, the temperature and the pore pressure it has, each with its
# initial value, and the profiles an initial value may be given as (`Hydrostatic`, `Linear`).

export Fields, Hydrostatic, Linear

"""
    get_unknown_fields() -> NamedTuple

The fields a body may have, in the order they are solved. Each comes with the type of conditions it reads and with
its letter and word for `fields_name`:
- `u`, the displacement (`MechanicalCondition`). `D.unknowns.u` is a `MechanicalUnknown`; the mesh moves with it.
- `T`, the temperature (`ThermalCondition`). `D.unknowns.T` is a vector at the vertices.
- `pw`, the pore pressure (`HydraulicCondition`). `D.unknowns.pw` is a vector at the vertices.

This is the one table of the fields: the checks, the derived unknowns and the names read it.
"""
function get_unknown_fields()
    return (; u =(; condition=MechanicalCondition, letter="M", word="mechanical"),
              T =(; condition=ThermalCondition,    letter="T", word="thermal"),
              pw=(; condition=HydraulicCondition,  letter="H", word="hydraulic"))
end

"""
    fields_name(names) -> String

The fields `names` in words, from the letters and words of `get_unknown_fields`: `"M (mechanical)"`,
`"M + T (mechanical, thermal)"`, `"T + H (thermal, hydraulic)"`, …, `"THM (thermo-hydro-mechanical)"`, or
`"no field"`.
"""
function fields_name(names)
    isempty(names) && return "no field"
    length(names) == 3 && return "THM (thermo-hydro-mechanical)"
    f = get_unknown_fields()
    return join([getfield(f, n).letter for n ∈ names], " + ") * " (" * join([getfield(f, n).word for n ∈ names], ", ") * ")"
end

# a period's `evolves`, checked and put in `get_unknown_fields()`'s order: only fields, each once, at least one; `who`
# names the caller in the message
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

A pore pressure in hydrostatic equilibrium with a free water surface at the height `surface`: `ρw g (surface − z)`,
where `z` is the height of a point's initial position and `ρw` the density of the material's `Water`. It is positive
(compression) below the surface and a suction above it.

`g` is the gravity it assumes, 9.81 by default (a stated choice). The continuum does not know the gravity, which is a
condition (ramped, possibly off), so `solve!` refuses a hydrostatic start under a first period whose `G` differs.

# Fields
- `surface ::Float64`: the height of the water surface [m].
- `g ::Float64`: the gravity it assumes [m/s²].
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

An initial value linear in the height `z` of a point's initial position: `value + gradient (z − at)`. It is a
temperature [K] or a pore pressure [Pa].

# Fields
- `at ::Float64`: the height where it is `value` [m].
- `value ::Float64`: its value at `at`.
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

What the initial value of a field may be (`Fields`): a number or a value by zone (`ByZone`), a profile in height
(`Hydrostatic`, `Linear`), or a function of the initial position, `x -> value`, for anything else. A profile is plain
data, checked when made, and a case file can hold it. A function is for scripts only; `discretize` calls it once and
does not keep it.
"""
const InitialValue = Union{ByZone{Float64},Hydrostatic,Linear,Function}

# an initial value as given: a profile or a function kept as it is, anything else made a `ByZone`
function initial_value(v, what::AbstractString)
    (v === nothing || v isa Union{Hydrostatic,Linear,Function}) && return v
    return by_zone(v, what)
end

# the value of a profile or a function at the initial position `X`, `ρw` the water's density (for `Hydrostatic`); a
# value by zone is read by `initial_values!`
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

The fields the body has, each with its initial value; a field not given is absent. The displacement `u` is given as
`0`, the body at rest, and an equilibrium period finds its initial stress. Without `u` the body is rigid and its mesh
never moves. The temperature `T` [K] and the pore pressure `pw` [Pa] each take an `InitialValue`.

Once discretized, the values of the fields are the discretum's unknowns (`D.unknowns`). Each period says which fields
evolve over it (`Period(; evolves)`).

# Fields
- `u ::Union{Float64,Nothing}`: `0.0` (at rest) when the body deforms, else `nothing` (rigid).
- `T ::Union{InitialValue,Nothing}`: the initial temperature [K], or `nothing` (no temperature).
- `pw ::Union{InitialValue,Nothing}`: the initial pore pressure [Pa], positive in compression, or `nothing` (dry).

# Throws
- `ArgumentError`: a displacement other than 0; a hydrostatic temperature; a temperature not positive (checked here
  for a number or by zone, by `discretize` for a `Linear` one, not at all for a function); a pore pressure not
  finite; a value that is not a number, by zone, a profile or a function.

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

The names of the fields the body has (`Fields`), in `get_unknown_fields()`'s order; an empty tuple if none.
"""
function field_names(F::Fields)
    return Tuple(n for n ∈ keys(get_unknown_fields()) if getfield(F, n) !== nothing)
end
