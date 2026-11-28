# PFEM: new in PFEMlasm. The conditions put on places (a side, a shape: `Place`), one type each, grouped by the physics
# they belong to: what a `place => what` pair of `Conditions` holds or applies, as data.

export Free, Roller, Fixed, Displacement, Force, Traction, HeldTemperature, Convection, Drained, HeldPressure,
       HydrostaticPressure, Seepage, Conditions

"""
    AbstractCondition

What a place (`Place`) holds or applies, one type per kind, grouped by the field that reads it:
- `MechanicalCondition`: the `SideCondition`s `Free`, `Roller` and `Fixed` (a wall on a side), `Displacement`, and
  the `LoadCondition`s `Force` and `Traction`, which hold nothing;
- `ThermalCondition`: `HeldTemperature`, `Convection`;
- `HydraulicCondition`: `Drained`, `HeldPressure`, `HydrostaticPressure`, `Seepage`.

Each type checks its values when made. A case file names them by kind (`get_condition_kinds`, `condition`).
"""
abstract type AbstractCondition end
abstract type MechanicalCondition <: AbstractCondition end
abstract type SideCondition <: MechanicalCondition end
abstract type LoadCondition <: MechanicalCondition end
abstract type ThermalCondition <: AbstractCondition end
abstract type HydraulicCondition <: AbstractCondition end

"""
    Free()

Holds nothing. On a side it is a wall that holds nothing, the default. On a shape it releases the shape's nodes from
what the walls hold: a `Free` shape on a fixed base frees that part of the base.
"""
struct Free <: SideCondition end

"""
    Roller()

Holds one displacement component. On a side it is a wall that holds the normal component. On a shape it holds the
component across the direction its nodes spread over most: z if they spread wider in x than in z, else x (a stated
choice, `mechanical_table`). A roller shape therefore needs at least two nodes.
"""
struct Roller <: SideCondition end

"""
    Fixed()

Holds both displacement components. On a side it is a wall that holds whatever stands on it now; on a shape it holds
the shape's nodes.
"""
struct Fixed <: SideCondition end

"""
    Displacement(; ux=nothing, uz=nothing)

Holds the given components at these displacements at full load, applied with the load (`held_increment`). A component
not given is free; at least one must be given. On a side it is not a wall (see `Conditions`).

# Fields
- `ux ::Union{Float64,Nothing}`: the horizontal displacement held [m], or `nothing` (free).
- `uz ::Union{Float64,Nothing}`: the vertical displacement held [m], or `nothing` (free).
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

A dead load: the force on its place at full load [N/m, per unit thickness], shared equally by its nodes
(`node_force`). It holds nothing, so its nodes keep what the walls give them. At least one component must be given;
the other is 0.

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

A distributed dead load [Pa] on the boundary edges of its place, applied as consistent nodal forces
(`traction_forces!`). It holds nothing. At least one component must be given; the other is 0.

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

Holds the vertices of its place at the temperature `T`.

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

The boundary edges between the vertices of its place exchange heat with the ambient temperature `Ta` through the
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

Holds the pore pressure of its place's vertices at zero (free drainage). On a side, these are the vertices that
started on it, so a settling column's top keeps draining after it has moved down off the side.
"""
struct Drained <: HydraulicCondition end

"""
    HeldPressure(; p)

Holds the pore pressure of its place's vertices at `p`, scaled by the period's loading (`Ramp` or `History`).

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

Free water against its place, its surface at the height `surface`. The place's vertices below the surface are held at
the hydrostatic pore pressure `ρw G (surface − z)`, `z` their current height; those above it are not held (no flux).
The pressure follows the gravity in force, so a `Ramp` ramps it; a `History` scales the height of the surface (a
rising or falling water level).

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

A seepage face. It holds the pore pressure of its place's vertices at zero where they are saturated (`pw ≥ 0` at the
step's start) and leaves it free (no flux) where they are not (Hidano et al. 2024, §5.3: their free surface,
impermeable while unsaturated).
"""
struct Seepage <: HydraulicCondition end

"""
    get_condition_kinds() -> NamedTuple

The conditions by the names a case file gives them (on its groups and its sides), in the order the drawing window
offers them, each with its type and the keys of its values. It is the one table of these strings: `condition` makes a
case's conditions through it, and the catalog and the case checks read it.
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

The condition kinds, by name, that a case file's group may have, in the order offered (`get_condition_kinds`). A
group is the case file's word for a place: nodes picked in the drawing window.
"""
function get_group_kinds()
    return [String(k) for k ∈ keys(get_condition_kinds())]
end

"""
    get_side_kinds() -> NTuple{3,String}

The condition kinds, by name, that a side of the domain may have in a case file: those of a `SideCondition`
(`free`, `roller`, `fixed`).
"""
function get_side_kinds()
    return Tuple(condition_kinds(SideCondition))
end

# the names of the condition kinds whose type is a subtype of `C` (`LoadCondition`, `ThermalCondition`, …)
function condition_kinds(::Type{C}) where {C<:AbstractCondition}
    return [String(k) for (k, t) ∈ pairs(get_condition_kinds()) if t.type <: C]
end

# the keys of the values the condition kind named `kind` takes; none for an unknown kind
function condition_keys(kind::AbstractString)
    table = get_condition_kinds()
    return haskey(table, Symbol(kind)) ? table[Symbol(kind)].keys : ()
end

"""
    condition(kind, values=Dict()) -> AbstractCondition

Makes the condition a case file names `kind` (`get_condition_kinds`) from its values by key, a `Dict` from strings to
numbers.

# Throws
- `ArgumentError`: an unknown kind, a value the kind does not take, a value not a number, or a needed value missing.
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


# ---- how the mechanics reads a condition: the components it holds, the displacement it holds them at, and the load
# it puts on its place

# the components a condition holds; a `Roller` has no method, since its component depends on how its nodes spread
# (`roller_components`)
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

# the components a wall holds, `normal` being its normal component (1: x, 2: z)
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

What holds and loads the body during a period (`Period(; conditions)`): the gravity `G`, downwards along z, and the
conditions, each written `place => what` (`Place`, `AbstractCondition`). Each field reads the conditions of its type,
and `solve!` refuses a condition for a field the body does not have. Conditions are compared by value.

On a side, `Free`, `Roller` and `Fixed` are a **wall**, at most one per side. A wall holds the nodes that stand on it
now, tested at their current positions at every step (`Sides`), so a body can slide along it or press against it. Any
other condition on a side applies to the material that **started** on it, tested at the initial positions `x − u` when
the place is first met, so a settling column's top keeps draining. A shape also picks its material at the start. Such
a condition then follows that material, for every field (the particles' bits, `Particles`).

# Fields
- `G ::Float64`: the gravity [m/s²].
- `on ::Vector{Pair{Place,AbstractCondition}}`: the conditions, in order. Within a field, a later condition on a
  vertex replaces an earlier one. In the mechanics, the held components of several shapes on one node add up
  (`node_fixed`), and a shape's condition replaces the walls' on its nodes.

# Throws
- `ArgumentError`: a gravity not finite; an entry not `place => what`; a place not a side's name, a shape or
  `Inside`; a side given two walls.

# Examples
```julia
Conditions(:left => Roller(), :bottom => Fixed(), :top => Drained(),
           Block([0, 10], [2, 10]) => Traction(; tz=-1e4),
           Inside(Block([0, 0], [20, 10])) => HeldTemperature(; T=263.15); G=9.81)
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

# checks a place: a side's name (a `Symbol`), a shape (a `Region` among them) or `Inside`; a bare function is refused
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

# conditions, places and shapes compared by value: the same type and the same field values, in order. `LoadReached`
# compares the conditions a load was reached under with those in force. `==` compares numbers as numbers
# (0.0 == -0.0); `isequal` and `hash` agree, as a `Set` or a `Dict` key needs. Do not change conditions once a period
# holds them: a load is reached under them.
same_fields(eq, a::T, b::T) where {T} = all(f -> eq(getfield(a, f), getfield(b, f)), fieldnames(T))
const ByValue = Union{Conditions,AbstractCondition,Inside,Polygon,Block,Ball,Spot}
Base.:(==)(a::T, b::T) where {T<:ByValue} = same_fields(==, a, b)
Base.isequal(a::T, b::T) where {T<:ByValue} = same_fields(isequal, a, b)
function Base.hash(c::ByValue, h::UInt)
    T = typeof(c)
    return foldl((h, f) -> hash(getfield(c, f), h), fieldnames(T); init=hash(nameof(T), h))
end

# the conditions each field reads, in order, as `place => what`; the mechanical ones without the walls
function mechanical_on(C::Conditions)
    return [p for p ∈ C.on if last(p) isa MechanicalCondition && !is_wall(p)]
end
function thermal_on(C::Conditions)
    return [p for p ∈ C.on if last(p) isa ThermalCondition]
end
function hydraulic_on(C::Conditions)
    return [p for p ∈ C.on if last(p) isa HydraulicCondition]
end
# the walls: each side's `SideCondition`, by side name; a side left out is `Free` (`side_fixity`)
function walls(C::Conditions)
    return Dict{String,SideCondition}(String(first(p)) => last(p) for p ∈ C.on if is_wall(p))
end

# a place's name in a message
place_name(p::Symbol) = "side :$p"
place_name(p::Inside) = "inside $(place_name(p.shape))"
place_name(p::PFEMDraw.AbstractShape) = "$(nameof(typeof(p))) $(join([getfield(p, f) for f ∈ fieldnames(typeof(p))], ", "))"
