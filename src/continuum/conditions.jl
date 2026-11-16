# PFEM: new in PFEMlasm. The conditions put on a space's groups and sides, one type each, grouped by the physics they
# belong to: what a `GroupCondition` holds or applies, as data (the audit of 2026-11-16, Phase 3.1: until then a kind
# string and a `Dict` of values, read by string comparisons in three places).

export AbstractCondition, MechanicalCondition, SideCondition, LoadCondition, ThermalCondition, HydraulicCondition
export Free, Roller, Fixed, Displacement, Force, Traction, HeldTemperature, Convection, Drained, HeldPressure,
       HydrostaticPressure, Seepage, GroupCondition, get_group_kinds, get_side_kinds

"""
    AbstractCondition

What a group of nodes or a side of the domain holds or applies, one type per kind, under its physics:
- `MechanicalCondition`: the skeleton's; its `SideCondition`s (`Free`, `Roller`, `Fixed`, also a side's), `Displacement`,
  and its `LoadCondition`s (`Force`, `Traction`), which hold nothing;
- `ThermalCondition`: `HeldTemperature`, `Convection`;
- `HydraulicCondition`: `Drained`, `HeldPressure`, `HydrostaticPressure`, `Seepage`.

Each checks its values when made. A case names them by their kind (`get_condition_kinds`, `condition`, `kind_name`).
"""
abstract type AbstractCondition end
abstract type MechanicalCondition <: AbstractCondition end
abstract type SideCondition <: MechanicalCondition end
abstract type LoadCondition <: MechanicalCondition end
abstract type ThermalCondition <: AbstractCondition end
abstract type HydraulicCondition <: AbstractCondition end

"""
    Free()

Nothing held: on a group, its nodes released from what the sides hold (a `free` group on a fixed base frees part of
it); on a side, the default.
"""
struct Free <: SideCondition end

"""
    Roller()

One displacement component held: on a side, its normal one; on a group, the one across the direction its nodes spread
over most (wider in x than in z: z held; otherwise x; a stated choice, `body_groups`), so at least two nodes.
"""
struct Roller <: SideCondition end

"""
    Fixed()

Both displacement components held.
"""
struct Fixed <: SideCondition end

"""
    Displacement(; ux=nothing, uz=nothing)

The components given held at those displacements [m] at full load, applied with the load (`held_increment`); a
component not given is free. At least one.
"""
struct Displacement <: MechanicalCondition
    ux ::Union{Float64,Nothing}
    uz ::Union{Float64,Nothing}
end
function Displacement(; ux=nothing, uz=nothing)
    ux === nothing && uz === nothing && throw(ArgumentError("a displacement condition needs a value for ux or uz (or both)"))
    return Displacement(ux === nothing ? nothing : Float64(ux), uz === nothing ? nothing : Float64(uz))
end

"""
    Force(; fx=0, fz=0)

A dead load: the force [N/m, per unit thickness] on the group at full load, shared equally by its nodes (`node_force`);
it holds nothing, so its nodes keep what the sides give them. At least one component given.
"""
struct Force <: LoadCondition
    fx ::Float64
    fz ::Float64
end
function Force(; fx=nothing, fz=nothing)
    fx === nothing && fz === nothing && throw(ArgumentError("a force condition needs a value for fx or fz (or both)"))
    return Force(Float64(something(fx, 0.0)), Float64(something(fz, 0.0)))
end

"""
    Traction(; tx=0, tz=0)

A distributed dead load [Pa] on the group's boundary edges, as consistent nodal forces (`traction_forces!`); it holds
nothing. At least one component given.
"""
struct Traction <: LoadCondition
    tx ::Float64
    tz ::Float64
end
function Traction(; tx=nothing, tz=nothing)
    tx === nothing && tz === nothing && throw(ArgumentError("a traction condition needs a value for tx or tz (or both)"))
    return Traction(Float64(something(tx, 0.0)), Float64(something(tz, 0.0)))
end

"""
    HeldTemperature(T)

The group's vertices held at the temperature `T` [K].
"""
struct HeldTemperature <: ThermalCondition
    T ::Float64
end
function HeldTemperature(; T=nothing)
    T === nothing && throw(ArgumentError("a temperature condition needs T"))
    return HeldTemperature(Float64(T))
end

"""
    Convection(; h, Ta)

The boundary edges between the group's vertices exchanging heat with the ambient temperature `Ta` [K] through the
coefficient `h` [W/(m² K)] (Yu et al. 2024, Eq 24).
"""
struct Convection <: ThermalCondition
    h  ::Float64
    Ta ::Float64
end
function Convection(; h=nothing, Ta=nothing)
    (h === nothing || Ta === nothing) && throw(ArgumentError("a convection condition needs h and Ta"))
    return Convection(Float64(h), Float64(Ta))
end

"""
    Drained()

The group's vertices' pore pressure held at zero (free drainage).
"""
struct Drained <: HydraulicCondition end

"""
    HeldPressure(p)

The group's vertices' pore pressure held at `p` [Pa], scaled by a period's `load` (`LoadHistory`).
"""
struct HeldPressure <: HydraulicCondition
    p ::Float64
end
function HeldPressure(; p=nothing)
    p === nothing && throw(ArgumentError("a pressure condition needs p"))
    return HeldPressure(Float64(p))
end

"""
    HydrostaticPressure(surface)

Free water whose surface is at the height `surface` [m] against the group: its vertices below the surface held at the
hydrostatic pore pressure `ρw G (surface − z)` (`z` their current height), those above it not held (no flux); the
surface scaled by a period's `load` (a rising or falling water level). A pressure, as every hydraulic condition: the
unknown is the pore pressure (it was `head` with `hw` until 2026-11-16).
"""
struct HydrostaticPressure <: HydraulicCondition
    surface ::Float64
end
function HydrostaticPressure(; surface=nothing)
    surface === nothing && throw(ArgumentError("a hydrostatic condition needs its water surface, surface"))
    return HydrostaticPressure(Float64(surface))
end

"""
    Seepage()

A seepage face: the group's vertices held at zero where saturated (`pw ≥ 0` at the step's start), not held (no flux)
where not (Hidano et al. 2024, §5.3: their free surface, impermeable while unsaturated).
"""
struct Seepage <: HydraulicCondition end

"""
    GroupCondition(group, condition)

A condition (a `AbstractCondition`) on the group named `group` (the space's `Group`, a material target). Physics only: the
points it applies to are the space's. The physics part it belongs to takes it (`Mechanics`, `Thermal`, `Hydraulic`, by
the condition's type).

# Fields
- `group ::String`: the group's name (`Space`'s `groups`).
- `condition ::AbstractCondition`: what is held or applied there.

# Examples
```julia
GroupCondition("top", HeldTemperature(263.15))               # the group "top" held at −10 °C
GroupCondition("base", Displacement(; uz=-0.01))
```
"""
struct GroupCondition
    group     ::String
    condition ::AbstractCondition
end
function GroupCondition(group::AbstractString, c::AbstractCondition)
    return GroupCondition(String(group), c)
end

"""
    get_condition_kinds() -> NamedTuple

The conditions by the name a case gives them (its group kinds and side kinds, the drawing window's), in the order
offered: each its type and the keys of its values. The one table of the strings: the case layer maps a case's kinds
and values to conditions through it (`condition`) and back (`kind_name`), the catalog's group fields and the checks
read it.
"""
function get_condition_kinds()
    return (; free=(; type=Free, keys=()), roller=(; type=Roller, keys=()), fixed=(; type=Fixed, keys=()),
              displacement=(; type=Displacement, keys=("ux", "uz")), force=(; type=Force, keys=("fx", "fz")),
              traction=(; type=Traction, keys=("tx", "tz")), drained=(; type=Drained, keys=()),
              pressure=(; type=HeldPressure, keys=("p",)), hydrostatic=(; type=HydrostaticPressure, keys=("surface",)),
              seepage=(; type=Seepage, keys=()), temperature=(; type=HeldTemperature, keys=("T",)),
              convection=(; type=Convection, keys=("h", "Ta")))
end

"""
    get_group_kinds() -> Vector{String}

The kinds a group of picked nodes may be, by name, in the order offered (`get_condition_kinds`).
"""
function get_group_kinds()
    return [String(k) for k ∈ keys(get_condition_kinds())]
end

"""
    get_side_kinds() -> NTuple{3,String}

The kinds a side of the domain may be, by name: those of a `SideCondition` (`free`, `roller`, `fixed`).
"""
function get_side_kinds()
    return Tuple(condition_kinds(SideCondition))
end

# the names of the condition kinds of a type (`MechanicalCondition`, `LoadCondition`, `ThermalCondition`, …)
function condition_kinds(::Type{C}) where {C<:AbstractCondition}
    return [String(k) for (k, t) ∈ pairs(get_condition_kinds()) if t.type <: C]
end

# the keys of the values a condition of the kind named `kind` takes (none for an unknown kind)
function condition_keys(kind::AbstractString)
    table = get_condition_kinds()
    return haskey(table, Symbol(kind)) ? table[Symbol(kind)].keys : ()
end

"""
    condition(kind, values=Dict()) -> AbstractCondition

The condition a case names `kind` (`get_condition_kinds`) with its values by key (`values`, a `Dict` of strings to
numbers).

# Throws
- `ArgumentError`: an unknown kind, a value the kind does not take, or one it needs missing.
"""
function condition(kind::AbstractString, values::AbstractDict=Dict{String,Float64}())
    table = get_condition_kinds()
    haskey(table, Symbol(kind)) ||
        throw(ArgumentError("kind \"$kind\" is not one of $(join(keys(table), ", "))"))
    t   = table[Symbol(kind)]
    odd = sort([String(k) for k ∈ keys(values) if String(k) ∉ t.keys])
    isempty(odd) || throw(ArgumentError("a $kind condition takes no value $(join(odd, ", "))" *
                                        (isempty(t.keys) ? "" : " (its values: $(join(t.keys, ", ")))")))
    return t.type(; (Symbol(k) => Float64(v) for (k, v) ∈ values)...)
end

"""
    kind_name(c) -> String

The name a case gives the condition `c`'s kind (`get_condition_kinds`).
"""
function kind_name(c::AbstractCondition)
    for (k, t) ∈ pairs(get_condition_kinds())
        c isa t.type && return String(k)
    end
    throw(ArgumentError("no kind name for $(typeof(c))"))
end

# ---- the mechanics' reading of a condition: the components it holds and the displacement it holds them at, and the
# load it puts on its group (a force, or a traction, flagged)

# the components a group holds (a roller's from its nodes' spread, `body_groups`); `nothing` for a roller: decided there
function held_components(::Free)
    return SVector(false, false)
end
function held_components(::Fixed)
    return SVector(true, true)
end
function held_components(::LoadCondition)
    return SVector(false, false)
end
function held_components(c::Displacement)
    return SVector(c.ux !== nothing, c.uz !== nothing)
end
# the displacement [m] the held components are held at, at full load
function held_shift(c::MechanicalCondition)
    return SVector(0.0, 0.0)
end
function held_shift(c::Displacement)
    return SVector(something(c.ux, 0.0), something(c.uz, 0.0))
end
# the load at full value: a force [N/m] or a traction [Pa]
function group_load(c::MechanicalCondition)
    return SVector(0.0, 0.0)
end
function group_load(c::Force)
    return SVector(c.fx, c.fz)
end
function group_load(c::Traction)
    return SVector(c.tx, c.tz)
end

# the components a side holds, its normal one being `normal` (1: x, 2: z)
function side_held(::Free, normal::Int)
    return SVector(false, false)
end
function side_held(::Roller, normal::Int)
    return SVector(normal == 1, normal == 2)
end
function side_held(::Fixed, normal::Int)
    return SVector(true, true)
end
