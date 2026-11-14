export Unknowns, get_unknown_fields

"""
    get_unknown_fields() -> NTuple{3,Symbol}

The body's fields a step can solve for, in the order they are solved: `:u` the displacement (`B.u`, the mesh moving
with it), `:T` the temperature (`B.T`), `:pw` the pore pressure (`B.pw`).
"""
function get_unknown_fields()
    return (:u, :T, :pw)
end

"""
    Unknowns(names::Symbol...)

Which of the body's fields a stage solves for (a `Stage`'s `unknowns`); the others are read as they are. Only fields of
`get_unknown_fields()`, each once, at least one; kept in that order whatever the order given, so `Unknowns(:T, :u) ==
Unknowns(:u, :T)`. A tuple of names given to a `Stage` is converted, so checked too.

Which combinations can be solved is the `Problem`'s to check (`get_stage_solvers`); the kind of step each takes,
`time_kind`'s.

# Fields
- `names ::Tuple{Vararg{Symbol}}`: the fields solved for, in `get_unknown_fields()`'s order.

# Throws
- `ArgumentError`: a name that is not a field of `get_unknown_fields()`, a name given twice, or no name.

# Examples
```julia
U = Unknowns(:u, :T)               # thermo-mechanics
:T ∈ U                             # true
Stage((:u, :Temp), Solver(; analysis="static"))   # ArgumentError: Temp is not a field to solve for (u, T, pw)
```
"""
struct Unknowns
    names ::Tuple{Vararg{Symbol}}
    function Unknowns(names::Symbol...)
        fields = get_unknown_fields()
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
