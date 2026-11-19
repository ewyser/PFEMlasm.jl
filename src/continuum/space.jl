# The continuum's space: the domain, its named zones and the named groups conditions are put on, the reference
# configuration the material and the conditions refer to by name. Geometry only: no values, no mesh.

export Space, Group, get_side_names, Zone, Polygon, Block, Ball, Spot   # the shapes (PFEMDraw's)

"""
    Group(name, shape; boundary=true)

A named target of conditions: the material points a shape picks in the reference configuration, which then follow
the material (a material target; the domain's sides are spatial ones, `get_side_names`). Geometry only: the
conditions put on it are the periods' (`GroupCondition`, by the group's name).

# Fields
- `name ::String`: the group's name, what the conditions refer to.
- `shape ::PFEMDraw.AbstractShape`: what picks the points: a `Spot` the nearest boundary point, a `Block` those within
  round-off, a `Polygon` those inside.
- `boundary ::Bool`: the points picked among the boundary ones only (a boundary condition), or among all (a field
  prescribed inside the body, e.g. a temperature imposed everywhere).

# Examples
```julia
Group("top", Block([0, 10], [20, 10]))                     # the top surface
Group("all", Block([0, 0], [20, 10]); boundary=false)      # every point of the block
```
"""
struct Group
    name     ::String
    shape    ::PFEMDraw.AbstractShape
    boundary ::Bool
end
function Group(name::AbstractString, shape::PFEMDraw.AbstractShape; boundary::Bool=true)
    return Group(String(name), shape, boundary)
end

"""
    get_side_names() -> NTuple{4,String}

The domain's sides, the spatial targets of conditions: fixed walls of the rectangle `[0, L₁] × [0, L₂]`, a point on one
when within the space's `tol` of it, wherever the material is then.
"""
function get_side_names()
    return ("left", "right", "bottom", "top")
end

"""
    Space(; L=[Inf, Inf], zones=Zone[], groups=Group[], tol=1e-9)

Where the continuum is: the domain `[0, L₁] × [0, L₂]` (x–z, its lower corner at the origin; an infinite size has no
side there), its zones and its groups, in the reference configuration. The material gives values by zone name, the periods'
conditions by group or side name.

# Fields
- `L ::Vector{Float64}`: the domain's size [m].
- `zones ::Vector{Zone}`: named shapes, in order: a point belongs to the last zone containing it, else to the first
  (none: the whole body one zone).
- `groups ::Vector{Group}`: the named targets of conditions.
- `tol ::Float64`: the geometric tolerance [m] of the sides and the groups.

# Throws
- `ArgumentError`: `L` not two sizes, zone or group names not unique.
"""
struct Space
    L      ::Vector{Float64}
    zones  ::Vector{Zone}
    groups ::Vector{Group}
    tol    ::Float64
    function Space(L::AbstractVector, zones::AbstractVector, groups::AbstractVector, tol::Real)   # checked however
        length(L) == 2 || throw(ArgumentError("Space: L is the domain's two sizes (x, z), not $(length(L))"))   # made
        for (what, names) ∈ (("zone", [z.name for z ∈ zones]), ("group", [g.name for g ∈ groups]))
            allunique(names) || throw(ArgumentError("Space: $what names are not unique ($(join(names, ", ")))"))
        end
        tol > 0 || throw(ArgumentError("Space: a tolerance of $tol"))
        return new(Float64.(collect(L)), collect(Zone, zones), collect(Group, groups), Float64(tol))
    end
end
function Space(; L=[Inf, Inf], zones=Zone[], groups=Group[], tol::Real=1.0e-9)
    return Space(L, zones, groups, tol)
end

# the group named `name`
function space_group(s::Space, name::AbstractString)
    return s.groups[group_index(s, name)]
end
# the group's index among the space's (its bit in the particles' membership)
function group_index(s::Space, name::AbstractString)
    i = findfirst(g -> g.name == name, s.groups)
    i === nothing && throw(ArgumentError("no group named \"$name\" ($(join([g.name for g ∈ s.groups], ", ")))"))
    return i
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
