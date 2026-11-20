# The continuum's space: the domain, its named zones, the reference configuration the material refers to by zone name,
# and the places conditions are put on (`Place`: a side, a shape, `Inside`). Geometry only: no values, no mesh.

export Space, Inside, Place, get_side_names, Zone, Polygon, Block, Ball, Spot, Region   # the shapes (PFEMDraw's)

"""
    Inside(shape)

A place: every point of `shape`, the body's inside as well as its boundary (a field prescribed inside the body, a
temperature held everywhere). A bare shape picks among the boundary points only (a boundary condition). Until
2026-11-20 `Group(name, shape; boundary=false)`. Makie exports an `Inside` too (as a `Fixed`): a script
using both writes `PFEMlasm.Inside`.

# Fields
- `shape ::PFEMDraw.AbstractShape`: what picks the points.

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

Where a condition applies (`Conditions(place => what…)`), given instead of a name:
- a side, by its name as a `Symbol` (`:left`, `:right`, `:bottom`, `:top`, `get_side_names`): with `Free`, `Roller`,
  `Fixed` a **wall**, what is on it now held (`Sides`); with any other condition, the material that **started** on it
  (its points at their initial positions `x − u`), which it then follows;
- a shape (`Block`, `Polygon`, `Ball`, `Spot`, `Region`): the boundary points it picks in the reference configuration
  (a `Spot` the nearest one, a `Block` those within round-off, a `Polygon` those inside, a `Region(f)` those where
  `f(x)` holds), which then follow the material;
- `Inside(shape)`: every point the shape picks, inside and on the boundary.

Places are compared by value: the same place in two periods is the same target. A `Region` holds a function, the
same place only with the same function (`f === g`: give the same function to both periods, not two closures alike);
in scripts only, a case file holds no function. Its function is called once, when the place is first met (its bits
set, `place_bits!`), on each particle's initial position `(x, z)`.
"""
const Place = Union{Symbol,PFEMDraw.AbstractShape,Inside}

"""
    get_side_names() -> NTuple{4,String}

The domain's sides, places of conditions (`Place`, as a `Symbol`): the edges of the rectangle `[0, L₁] × [0, L₂]`, a
point on one when within the space's `tol` of it.
"""
function get_side_names()
    return ("left", "right", "bottom", "top")
end

"""
    Space(; L=[Inf, Inf], zones=Zone[], tol=1e-9)

Where the continuum is: the domain `[0, L₁] × [0, L₂]` (x–z, its lower corner at the origin; an infinite size has no
side there) and its zones, in the reference configuration. The material gives values by zone name; the periods'
conditions name their places themselves (`Place`: a side, a shape).

# Fields
- `L ::Vector{Float64}`: the domain's size [m].
- `zones ::Vector{Zone}`: named shapes, in order: a point belongs to the last zone containing it, else to the first
  (none: the whole body one zone).
- `tol ::Float64`: the geometric tolerance [m] of the sides and the places' shapes.

# Throws
- `ArgumentError`: `L` not two sizes, zone names not unique.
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

# whether the point `x` lies on one of the domain's `sides` (names, "left", "right", "bottom", "top"), within `tol`
function on_sides(x, sides, L, tol)
    return ("left" ∈ sides && x[1] < tol) || ("right" ∈ sides && x[1] > L[1] - tol) ||
           ("bottom" ∈ sides && x[2] < tol) || ("top" ∈ sides && x[2] > L[2] - tol)
end

# the zone of a point: the last containing it, else the first (as a case's points); 1 without zones
function zone_index(zones::AbstractVector{Zone}, x)
    isempty(zones) && return 1
    return max(PFEMDraw.zone_at(zones, (x[1], x[2])), 1)
end
