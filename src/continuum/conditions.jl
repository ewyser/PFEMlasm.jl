# PFEM: new in PFEMlasm. The conditions put on places (a side, a shape: `Place`), one type each, grouped by the physics
# they belong to: what a `place => what` pair of `Conditions` holds or applies, as data.

export AbstractCondition, MechanicalCondition, SideCondition, LoadCondition, ThermalCondition, HydraulicCondition
export Free, Roller, Fixed, Displacement, Force, Traction, HeldTemperature, Convection, Drained, HeldPressure,
       HydrostaticPressure, Seepage, Conditions, get_group_kinds, get_side_kinds

"""
    AbstractCondition

What a place (`Place`: a side, a shape) holds or applies, one type per kind, under its physics:
- `MechanicalCondition`: the skeleton's; its `SideCondition`s (`Free`, `Roller`, `Fixed`: on a side, a wall),
  `Displacement`, and its `LoadCondition`s (`Force`, `Traction`), which hold nothing;
- `ThermalCondition`: `HeldTemperature`, `Convection`;
- `HydraulicCondition`: `Drained`, `HeldPressure`, `HydrostaticPressure`, `Seepage`.

Each checks its values when made; each says what it means on a side. A case names them by their kind
(`get_condition_kinds`, `condition`).
"""
abstract type AbstractCondition end
abstract type MechanicalCondition <: AbstractCondition end
abstract type SideCondition <: MechanicalCondition end
abstract type LoadCondition <: MechanicalCondition end
abstract type ThermalCondition <: AbstractCondition end
abstract type HydraulicCondition <: AbstractCondition end

"""
    Free()

Nothing held: on a shape, its nodes released from what the walls hold (a `free` shape on a fixed base frees part of
it); on a side, a wall that holds nothing, the default.
"""
struct Free <: SideCondition end

"""
    Roller()

One displacement component held: on a side, a wall, its normal one; on a shape, the one across the direction its nodes
spread over most (wider in x than in z: z held; otherwise x; a stated choice, `mechanical_table`), so at least two
nodes.
"""
struct Roller <: SideCondition end

"""
    Fixed()

Both displacement components held: on a side, a wall (what is on it now); on a shape, its nodes.
"""
struct Fixed <: SideCondition end

"""
    Displacement(; ux=nothing, uz=nothing)

The components given held at those displacements [m] at full load, applied with the load (`held_increment`); a
component not given is free. At least one. On a side, not a wall: the material that started on it (its points at
their initial positions), which it then follows.

# Fields
- `ux ::Union{Float64,Nothing}`: the horizontal displacement held [m]; `nothing`: free.
- `uz ::Union{Float64,Nothing}`: the vertical displacement held [m]; `nothing`: free.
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
    Force(; fx=nothing, fz=nothing)

A dead load: the force [N/m, per unit thickness] on its place at full load, shared equally by its nodes (`node_force`);
it holds nothing, so its nodes keep what the walls give them. At least one component given (the other 0). On a side,
the material that started on it.

# Fields
- `fx ::Float64`: the horizontal force [N/m].
- `fz ::Float64`: the vertical force [N/m].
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
    Traction(; tx=nothing, tz=nothing)

A distributed dead load [Pa] on its place's boundary edges, as consistent nodal forces (`traction_forces!`); it holds
nothing. At least one component given (the other 0). On a side, the material that started on it.

# Fields
- `tx ::Float64`: the horizontal traction [Pa].
- `tz ::Float64`: the vertical traction [Pa].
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
    HeldTemperature(; T)

Its place's vertices held at a temperature (on a side, those that started on it).

# Fields
- `T ::Float64`: the temperature [K].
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

The boundary edges between its place's vertices (on a side, those that started on it) exchanging heat with the ambient temperature `Ta` [K] through the
coefficient `h` (Yu et al. 2024, Eq 24).

# Fields
- `h ::Float64`: the heat transfer coefficient [W/(m² K)].
- `Ta ::Float64`: the ambient temperature [K].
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

Its place's vertices' pore pressure held at zero (free drainage). On a side, those that started on it: a settling
column's top keeps draining (at the current positions, it left its side after a step and stopped draining).
"""
struct Drained <: HydraulicCondition end

"""
    HeldPressure(; p)

Its place's vertices' pore pressure held (on a side, those that started on it), scaled by a period's `History` (`Loading`).

# Fields
- `p ::Float64`: the pore pressure [Pa].
"""
struct HeldPressure <: HydraulicCondition
    p ::Float64
end
function HeldPressure(; p=nothing)
    p === nothing && throw(ArgumentError("a pressure condition needs p"))
    return HeldPressure(Float64(p))
end

"""
    HydrostaticPressure(; surface)

Free water whose surface is at the height `surface` [m] against its place (on a side, what started on it): its vertices below the surface held at the
hydrostatic pore pressure `ρw G (surface − z)` (`z` their current height), those above it not held (no flux); the
surface scaled by a period's `History` (a rising or falling water level). A pressure, as every hydraulic condition: the
unknown is the pore pressure.

# Fields
- `surface ::Float64`: the height of the water surface [m].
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

A seepage face: its place's vertices (on a side, those that started on it) held at zero where saturated (`pw ≥ 0` at the step's start), not held (no flux)
where not (Hidano et al. 2024, §5.3: their free surface, impermeable while unsaturated).
"""
struct Seepage <: HydraulicCondition end

"""
    get_condition_kinds() -> NamedTuple

The conditions by the name a case gives them (its group kinds and side kinds, the drawing window's), in the order
offered: each its type and the keys of its values. The one table of the strings: the case layer maps a case's kinds
and values to conditions through it (`condition`), the catalog's group fields and the checks read it.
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
- `ArgumentError`: an unknown kind, a value the kind does not take, one not a number, or one it needs missing.
"""
function condition(kind::AbstractString, values::AbstractDict=Dict{String,Float64}())
    table = get_condition_kinds()
    haskey(table, Symbol(kind)) ||
        throw(ArgumentError("kind \"$kind\" is not one of $(join(keys(table), ", "))"))
    t   = table[Symbol(kind)]
    odd = sort([String(k) for k ∈ keys(values) if String(k) ∉ t.keys])
    isempty(odd) || throw(ArgumentError("a $kind condition takes no value $(join(odd, ", "))" *
                                        (isempty(t.keys) ? "" : " (its values: $(join(t.keys, ", ")))")))
    for (k, v) ∈ values
        v isa Real || throw(ArgumentError("a $kind condition's $k is a number, not $(repr(v))"))
    end
    return t.type(; (Symbol(k) => Float64(v) for (k, v) ∈ values)...)
end


# ---- the mechanics' reading of a condition: the components it holds and the displacement it holds them at, and the
# load it puts on its place (a force, or a traction, flagged)

# the components a place holds; no method for a `Roller`: its component comes from its nodes' spread (`roller_components`,
# `mechanical_table`)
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
function place_load(c::MechanicalCondition)
    return SVector(0.0, 0.0)
end
function place_load(c::Force)
    return SVector(c.fx, c.fz)
end
function place_load(c::Traction)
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


"""
    Conditions(pairs…; G=9.81)
    Conditions(pairs::AbstractVector; G=9.81)

What is held and what loads the continuum, as data, one place for every field: the gravity `G` [m/s², downwards along
z] and the conditions, each written where it applies, `place => what` (`Place`: a side as a `Symbol`, a shape,
`Inside(shape)`; `what` an `AbstractCondition`). How a load varies in time is the period's (`loading`). Each field
reads the conditions of its type (`MechanicalCondition`, `ThermalCondition`, `HydraulicCondition`); `solve!` refuses
one for a field the body does not have. The conditions are the evolution's periods' (`Period(; conditions)`), compared
by value.

**Walls by the condition's type** (the user, 2026-11-18): on a side, `Free`, `Roller` and `Fixed` are a **wall**, the
nodes held where they stand on it now (tested at their current positions, every step: a body sliding along it, or
pressed by its moving particles, `Sides`), one per side; any other condition on a side applies to the material that
**started** on it (tested at the initial positions `x − u` when the place is first met: a settling column's top keeps
draining). A shape picks the material at the start. Either then follows it, for every field (the particles' bits,
`Particles`).

# Fields
- `G ::Float64`: the gravity [m/s²].
- `on ::Vector{Pair{Place,AbstractCondition}}`: the conditions, in order: within a field, a later one sets a vertex's
  whole condition (the mechanical ones on shapes add up their held components, `node_fixed`; a shape's replace the
  walls' on its nodes).

# Throws
- `ArgumentError`: a gravity not finite; a place not a side's name, a shape or `Inside`; a side given two walls.

# Examples
```julia
Conditions(:left => Roller(), :bottom => Fixed(), :top => Drained(),
           Block([0, 10], [2, 10]) => Traction(; tz=-1e4), Inside(Block([0, 0], [20, 10])) => HeldTemperature(; T=263.15);
           G=9.81)
```
"""
struct Conditions
    G  ::Float64
    on ::Vector{Pair{Place,AbstractCondition}}
    function Conditions(G::Real, on::AbstractVector)                       # checked however made
        isfinite(G) || throw(ArgumentError("Conditions: a gravity of $G m/s²"))
        pairs = Pair{Place,AbstractCondition}[]
        for p ∈ on
            p isa Pair && last(p) isa AbstractCondition ||
                throw(ArgumentError("Conditions: a condition is place => what (an AbstractCondition), not $(repr(p))"))
            push!(pairs, check_place(first(p)) => last(p))
        end
        walls = [first(p) for p ∈ pairs if is_wall(p)]
        allunique(walls) || throw(ArgumentError("Conditions: a side given two walls ($(join(walls, ", ")))"))
        return new(Float64(G), pairs)
    end
end
function Conditions(on::Pair...; G::Real=9.81)
    return Conditions(G, collect(Pair, on))
end
function Conditions(on::AbstractVector; G::Real=9.81)
    return Conditions(G, on)
end

# a place checked: a side's name (a `Symbol`), a shape (a `Region` among them: a function of the position), `Inside`
function check_place(p)
    p isa Symbol && (String(p) ∈ get_side_names() ||
        throw(ArgumentError("Conditions: no side :$p ($(join(":" .* get_side_names(), ", ")))")))
    p isa Function && throw(ArgumentError("Conditions: a function as a place is a Region(f) (the boundary points where " *
                                          "f holds) or Inside(Region(f)) (every point), not a bare function"))
    p isa Place || throw(ArgumentError("Conditions: a place is a side (:left, :right, :bottom, :top), a shape or " *
                                       "Inside(shape), not $(repr(p))"))
    return p
end

# whether a condition is a wall: a `SideCondition` on a side (`Conditions`)
function is_wall(p::Pair)
    return first(p) isa Symbol && last(p) isa SideCondition
end

# conditions compared by value (`LoadReached`: the conditions a load was reached under, against those in force): the
# same gravity, the same places and conditions in the same order, each condition and shape by its type and values.
# `==` compares the values as numbers (0.0 == -0.0), `isequal` as `isequal` does, which `hash` agrees with (Julia's
# contract: a `Set` or a `Dict` key). Not to be changed once given to a period: a load is reached under them.
same_fields(eq, a::T, b::T) where {T} = all(f -> eq(getfield(a, f), getfield(b, f)), fieldnames(T))
const ByValue = Union{Conditions,AbstractCondition,Inside,Polygon,Block,Ball,Spot}
Base.:(==)(a::T, b::T) where {T<:ByValue} = same_fields(==, a, b)
Base.isequal(a::T, b::T) where {T<:ByValue} = same_fields(isequal, a, b)
function Base.hash(c::ByValue, h::UInt)
    T = typeof(c)
    return foldl((h, f) -> hash(getfield(c, f), h), fieldnames(T); init=hash(nameof(T), h))
end

# the conditions of one field's type, in order, as `place => what`: the mechanical ones but the walls, the thermal,
# the hydraulic
function mechanical_on(C::Conditions)
    return [p for p ∈ C.on if last(p) isa MechanicalCondition && !is_wall(p)]
end
function thermal_on(C::Conditions)
    return [p for p ∈ C.on if last(p) isa ThermalCondition]
end
function hydraulic_on(C::Conditions)
    return [p for p ∈ C.on if last(p) isa HydraulicCondition]
end
# the walls: each side's `SideCondition` by name (`Free()` where none is given)
function walls(C::Conditions)
    return Dict{String,SideCondition}(String(first(p)) => last(p) for p ∈ C.on if is_wall(p))
end

# a place, as a message reads it
place_name(p::Symbol) = "side :$p"
place_name(p::Inside) = "inside $(place_name(p.shape))"
place_name(p::PFEMDraw.AbstractShape) = "$(nameof(typeof(p))) $(join([getfield(p, f) for f ∈ fieldnames(typeof(p))], ", "))"
