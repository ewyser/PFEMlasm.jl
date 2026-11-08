# Copied from EasyDraw.jl @ 7cca3ad : src/sample.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# A layout at given coordinates, for grid-based codes (finite differences, particles): the zone of a point, of every
# point of a grid, a property's field, and the points the window previews.

"""
    zone_at(layout, x) -> Int
    zone_at(case, x) -> Int
    zone_at(zones, x) -> Int

The zone of the point `x`: the index of the last zone that contains it, or 0 when none does. `x` is `(x, z)`, or
`(x, y, z)` for a 3D layout.

# Examples
```jldoctest
julia> l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2])), Zone("lens", Ball([5, 2], 1.0))]);

julia> zone_at(l, (5.0, 1.5)), zone_at(l, (1.0, 1.0)), zone_at(l, (1.0, 4.0))
(2, 1, 0)
```

See also [`zone_index`](@ref), [`property`](@ref).
"""
function zone_at(zones::AbstractVector{Zone}, x)
    return something(findlast(z -> inside(z.shape, x), zones), 0)
end
function zone_at(l::Layout, x)
    return zone_at(l.zones, x)
end
function zone_at(c::Case, x)
    return zone_at(c.layout, x)
end

"""
    subcell_centres(L, nel, ni) -> Vector{Vector{Float64}}

The centres of the sub-cells of a domain `[0, L]`, with `nel` cells per axis and `ni` sub-cells per cell and axis, as
one coordinate vector per axis (any dimension): the points [`points`](@ref) and the window's preview are made of.

The range arithmetic is ElastoPlasm's for its material points (cell size `L/nel`, the last node `last(0:h:L)`), so a
preview and a simulation built from the same layout have the same points, to the bit.
"""
function subcell_centres(L, nel, ni)
    return map(eachindex(L)) do d
        h = L[d]/nel[d]
        collect(0.5*h/ni:h/ni:last(0.0:h:L[d]) - 0.5*h/ni)
    end
end

"""
    zone_index(layout, xs, zs) -> Matrix{Int}
    zone_index(case, xs, zs) -> Matrix{Int}

The zone of every point `(xs[i], zs[j])` of a grid, as [`zone_at`](@ref) gives it: 0 where no zone holds the point.
Use any coordinates: cell centres, vertices, or a staggered grid's velocity points. On a 3D layout, in its x–z plane.

# Examples
```jldoctest
julia> l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2])), Zone("lens", Ball([5, 2], 1.0))]);

julia> zone_index(l, [1.0, 5.0], [0.5, 1.5, 4.0])
2×3 Matrix{Int64}:
 1  1  0
 1  2  0
```
"""
function zone_index(l::Layout, xs, zs)
    return [zone_at(l, (x, z)) for x ∈ xs, z ∈ zs]
end
function zone_index(c::Case, xs, zs)
    return zone_index(c.layout, xs, zs)
end

"""
    property(layout, settings, key, xs, zs; default) -> Matrix{Float64}
    property(case, key, xs, zs; default) -> Matrix{Float64}

The value `key` at every point `(xs[i], zs[j])` of a grid: the one its zone has in `settings` (`settings.zones`, by
zone name), or `default` where the zone does not set it or no zone holds the point. `default` is the settings'
default for `key` (`settings.defaults`), else `NaN`. On a 3D layout, in its x–z plane.

# Throws
- `ArgumentError`: when a zone sets `key` to something other than a number, or the settings do not suit the layout
  ([`check_settings`](@ref PFEMDraw.check_settings)).

# Examples
```jldoctest
julia> l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2])), Zone("lens", Ball([5, 2], 1.0))]);

julia> s = Settings(; zones=Dict("base" => (; rho=2700), "lens" => (; rho=2100)));

julia> property(l, s, "rho", [1.0, 5.0], [0.5, 2.5, 4.0]; default=1000.0)
2×3 Matrix{Float64}:
 2700.0  1000.0  1000.0
 2700.0  2100.0  1000.0
```
"""
function property(l::Layout, s::Settings, key, xs, zs; default=get(s.defaults, string(key), NaN))
    check_settings(l, s)
    vals = [get(get(s.zones, z.name, Dict{String,Any}()), string(key), default) for z ∈ l.zones]
    all(v -> v isa Real, vals) || throw(ArgumentError("property $key: a zone sets it to something other than a number"))
    return [(k = zone_at(l, (x, z)); Float64(k == 0 ? default : vals[k])) for x ∈ xs, z ∈ zs]
end
function property(c::Case, key, xs, zs; default=get(c.settings.defaults, string(key), NaN))
    return property(c.layout, c.settings, key, xs, zs; default)
end

"""
    points(layout) -> (; x, z, zone)
    points(case) -> (; x, z, zone)

The points the zones hold: the centres of the `ni`×`ni` sub-cells of each cell (`ni = 1`: the cell centres) that lie in
a zone, with the zone of each. These are the points the window previews, e.g. for markers or material points. On a 3D
layout, those of its x–z plane.

# Examples
```jldoctest
julia> l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2])), Zone("lens", Ball([5, 2], 1.0))]);

julia> p = points(l);

julia> length(p.x), count(==(2), p.zone)
(86, 12)
```
"""
function points(l::Layout)
    L, nel = xz_domain(l)
    x, z, zone = drawn_points(L, nel, l.ni, [s.shape for s ∈ l.zones])
    return (; x, z, zone)
end
function points(c::Case)
    return points(c.layout)
end

# PFEM: new in PFEMDraw (not in EasyDraw)
"""
    group_members(shape, x; tol=0) -> Vector{Int}

The nodes of a group picked with `shape`, among the nodes at `x` (a vector of `(x, z)` or `[x, z]`): for a
[`Spot`](@ref), the node nearest to it; for a [`Block`](@ref), the nodes within `tol` of it (bounds included); for a
[`Polygon`](@ref) (a lasso) or another shape, the nodes inside it. Sorted. The window shows a pick's members with
it, and a program finds its group's nodes with it, so both agree.

# Examples
```jldoctest
julia> x = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)];

julia> group_members(Spot([0.9, 0.2]), x), group_members(Block([0.5, -1], [2, 0]), x; tol=1e-9)
([2], [2])
```
"""
function group_members(s::Spot, x; tol::Real=0)
    isempty(x) && return Int[]
    return [argmin([(p[1] - s.at[1])^2 + (p[2] - s.at[2])^2 for p ∈ x])]
end
function group_members(s::Block, x; tol::Real=0)
    lo, hi = [s.lo[1], s.lo[end]], [s.hi[1], s.hi[end]]
    return [k for (k, p) ∈ enumerate(x) if lo[1] - tol ≤ p[1] ≤ hi[1] + tol && lo[2] - tol ≤ p[2] ≤ hi[2] + tol]
end
function group_members(s::AbstractShape, x; tol::Real=0)
    return [k for (k, p) ∈ enumerate(x) if inside(s, (p[1], p[2]))]
end

# PFEM: new in PFEMDraw (not in EasyDraw)
"""
    boundary_vertices(triangles, n) -> Vector{Bool}

Which of a mesh's `n` vertices lie on its boundary: those of an edge that belongs to one triangle only. `triangles`:
each triangle's three vertices (tuples, vectors, or the columns of a 3 × triangles matrix).

# Examples
```jldoctest
julia> boundary_vertices([[1, 2, 5], [2, 3, 5], [3, 4, 5], [4, 1, 5]], 5)   # a square around its centre
5-element Vector{Bool}:
 1
 1
 1
 1
 0
```
"""
function boundary_vertices(triangles, n::Integer)
    tris  = triangles isa AbstractMatrix ? collect(eachcol(triangles)) : triangles
    count = Dict{Tuple{Int,Int},Int}()
    for t ∈ tris, (a, b) ∈ ((1, 2), (2, 3), (3, 1))
        k = minmax(Int(t[a]), Int(t[b]))
        count[k] = get(count, k, 0) + 1
    end
    on = fill(false, n)
    for ((a, b), c) ∈ count
        c == 1 && (on[a] = on[b] = true)
    end
    return on
end

"""
    group_members(shape, x, boundary; tol=0) -> Vector{Int}

The nodes of a group picked with `shape` among the boundary nodes only (`boundary[k]`: node `k` lies on the boundary,
`boundary_vertices`): a group holds nodes, which only a boundary node may be; a [`Spot`](@ref) is then the nearest
boundary node.
"""
function group_members(s::AbstractShape, x, boundary::AbstractVector{Bool}; tol::Real=0)
    idx = findall(boundary)
    return idx[group_members(s, x[idx]; tol)]
end
