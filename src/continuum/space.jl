# The body's space: the domain and its named zones, in the reference configuration, and the places that conditions are
# put on (`Place`). Geometry only: no values, no mesh.

export Space, Inside, Zone, Polygon, Block, Ball, Spot, Region   # the shapes (PFEMDraw's)

"""
    Inside(shape)

A place made of every point of `shape`, inside the body and on its boundary; a bare shape picks boundary points only.
Makie also exports `Inside` (and `Fixed`), so a script that uses both writes `PFEMlasm.Inside`.

# Fields
- `shape ::PFEMDraw.AbstractShape`: the shape that picks the points.

# Examples
```julia
Inside(Block([0, 0], [20, 10])) => HeldTemperature(; T=263.15)   # every point of the block held at −10 °C
```
"""
struct Inside
    shape ::PFEMDraw.AbstractShape
end

"""
    Place

Where a condition applies, the left side of `place => what` in `Conditions`:
- a side, by name as a `Symbol` (`:left`, `:right`, `:bottom`, `:top`): a wall, or the material that started on it
  (see `Conditions`);
- a shape (`Block`, `Polygon`, `Ball`, `Spot`, `Region`): the boundary points it picks in the reference configuration.
  A `Spot` picks the nearest one, a `Block` those inside it widened by `tol`, the others those inside them;
- `Inside(shape)`: every point the shape picks, inside the body and on its boundary.

Places are compared by value, so the same place in two periods is the same target. A `Region(f)` is the same place
only with the same function (`f === g`). It calls `f` once on each particle's initial position `(x, z)`, when the
place is first met (`place_bits!`). It is for scripts only: a case file holds no function.
"""
const Place = Union{Symbol,PFEMDraw.AbstractShape,Inside}

"""
    get_side_names() -> NTuple{4,String}

The names of the domain's sides, the edges of the rectangle `[0, L₁] × [0, L₂]`. A point lies on a side when it is
within the space's `tol` of it.
"""
function get_side_names()
    return ("left", "right", "bottom", "top")
end

"""
    Space(; L=[Inf, Inf], zones=Zone[], tol=1e-9)

Where the body is, in the reference configuration: the domain `[0, L₁] × [0, L₂]` in the x–z plane and its named
zones. An infinite size means there is no side there. The material gives its values by zone name.

# Fields
- `L ::Vector{Float64}`: the domain's size [m].
- `zones ::Vector{Zone}`: named shapes, in order. A point belongs to the last zone that contains it, else to the
  first. With no zones the whole body is one zone.
- `tol ::Float64`: the geometric tolerance of the sides and of the places' shapes [m].

# Throws
- `ArgumentError`: `L` not two sizes, zone names not unique, a tolerance not positive.
"""
struct Space
    L      ::Vector{Float64}
    zones  ::Vector{Zone}
    tol    ::Float64
    function Space(L::AbstractVector, zones::AbstractVector, tol::Real)   # checked however made
        length(L) == 2 || throw(ArgumentError("Space: L is the domain's two sizes (x, z), not $(length(L))"))
        names = [z.name for z ∈ zones]
        allunique(names) || throw(ArgumentError("Space: zone names are not unique ($(join(names, ", ")))"))
        tol > 0 || throw(ArgumentError("Space: a tolerance of $tol"))
        return new(Float64.(collect(L)), collect(Zone, zones), Float64(tol))
    end
end
function Space(; L=[Inf, Inf], zones=Zone[], tol::Real=1.0e-9)
    return Space(L, zones, tol)
end

# whether the point `x` lies within `tol` of one of the named `sides` ("left", "right", "bottom", "top")
function on_sides(x, sides, L, tol)
    return ("left" ∈ sides && x[1] < tol) || ("right" ∈ sides && x[1] > L[1] - tol) ||
           ("bottom" ∈ sides && x[2] < tol) || ("top" ∈ sides && x[2] > L[2] - tol)
end

# the index of the zone of the point `x`: the last zone that contains it, else the first; 1 without zones
function zone_index(zones::AbstractVector{Zone}, x)
    isempty(zones) && return 1
    return max(PFEMDraw.zone_at(zones, (x[1], x[2])), 1)
end
