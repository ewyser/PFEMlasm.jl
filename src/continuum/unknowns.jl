export Unknowns, get_unknown_fields

"""
    get_unknown_fields() -> NamedTuple

The continuum's fields that can evolve, in the order they are solved, each with the part of the physics it evolves
under and how a problem of it is named (`physics_name`): `u` the displacement (the body's `B.u`, the mesh moving with
it; `Mechanics`), `T` the temperature (`B.T`; `Thermal`), `pw` the pore pressure (`B.pw`; `Hydraulic`). The one table
of the fields: the checks, the derived unknowns and the names read it.
"""
function get_unknown_fields()
    return (; u =(; part=:mechanics, letter="M", word="mechanical"),
              T =(; part=:thermal,   letter="T", word="thermal"),
              pw=(; part=:hydraulic, letter="H", word="hydraulic"))
end

"""
    field_part(P, name) -> part or nothing

The part of the physics `P` the field `name` evolves under (`get_unknown_fields`): its `Mechanics`, `Thermal` or
`Hydraulic`, or `nothing` when `P` has none.
"""
function field_part(P, name::Symbol)
    return getfield(P, getfield(get_unknown_fields(), name).part)
end

"""
    physics_fields(P) -> Tuple{Vararg{Symbol}}

The fields the physics `P` has a part for, in `get_unknown_fields()`'s order.
"""
function physics_fields(P)
    return Tuple(n for n ∈ keys(get_unknown_fields()) if field_part(P, n) !== nothing)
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

"""
    Unknowns(names::Symbol...)

Which of the continuum's fields evolve over a period (a `Period`'s `unknowns`, `period_unknowns`), the others held as they
are; once discretized, the unknowns a step solves for. Only fields of `get_unknown_fields()`, each once, at least one;
kept in that order whatever the order given, so `Unknowns(:T, :u) == Unknowns(:u, :T)`. A tuple of names given to a
`Period` is converted, so checked too.

Which combinations can be solved is the `Problem`'s to check (`get_solvable_periods`); the kind of step each takes,
`time_kind`'s.

# Fields
- `names ::Tuple{Vararg{Symbol}}`: the fields, in `get_unknown_fields()`'s order.

# Throws
- `ArgumentError`: a name that is not a field of `get_unknown_fields()`, a name given twice, or no name.

# Examples
```julia
U = Unknowns(:u, :T)               # thermo-mechanics
:T ∈ U                             # true
Period(; unknowns=(:u, :Temp))      # ArgumentError: Temp is not a field to solve for (u, T, pw)
```
"""
struct Unknowns
    names ::Tuple{Vararg{Symbol}}
    function Unknowns(names::Symbol...)
        fields = keys(get_unknown_fields())
        for n ∈ names
            n ∈ fields || throw(ArgumentError("Unknowns: $n is not a field to solve for ($(join(fields, ", ")))"))
        end
        allunique(names) || throw(ArgumentError("Unknowns: a field given twice in $(names)"))
        isempty(names) && throw(ArgumentError("Unknowns: no field to solve for"))
        return new(Tuple(n for n ∈ fields if n ∈ names))
    end
end

function Base.convert(::Type{Unknowns}, names::Tuple{Vararg{Symbol}})
    return Unknowns(names...)
end

function Base.in(name::Symbol, U::Unknowns)
    return name ∈ U.names
end

function Base.show(io::IO, U::Unknowns)
    print(io, "Unknowns(", join(map(repr, U.names), ", "), ")")
    return nothing
end
