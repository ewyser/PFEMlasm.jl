export Discretization, discretize

"""
    Discretization(layout; element=T7Element(), elements=nothing, h=nothing, min_angle=25.0)

How a body is meshed, as a description (plain data): the zones of `layout` (PFEMDraw's: the domain and the zones'
shapes; their values are the physics') triangulated into elements `element`, each zone asked for a number of elements,
`elements` (a number for every zone, a `Dict` by zone name, or a vector in the zones' order) or one element size `h`
[m] (each zone's count `2A/h²` from its area `A`), and no angle below `min_angle`. `discretize(D)` meshes it;
`Body(D, P)` is a body of it made of the physics `P`.

# Fields
- `layout ::Layout`: the domain (`L`, lower corner at the origin) and the zones to mesh.
- `element ::E`: the element (`T3Element()`, `T6Element()`, `T6StraightElement()`, `T7Element()`, `T7StraightElement()`).
- `elements ::Vector{Float64}`: the number of elements asked of each zone, in the zones' order (at least 1).
- `min_angle ::Float64`: the smallest angle of the triangles [°] (Ruppert's refinement).

`E` is the element's type.

# Throws
- `ArgumentError`: a layout not 2D; both or neither of `elements` and `h`.

# Examples
```julia
D = Discretization(Layout(; L=[20, 10], nel=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))]); h=0.5)
B = Body(D, P)                                       # P a Physics
```
"""
struct Discretization{E}
    layout    ::Layout
    element   ::E
    elements  ::Vector{Float64}
    min_angle ::Float64
end
function Discretization(layout::Layout; element=T7Element(), elements=nothing, h=nothing, min_angle::Real=25.0)
    length(layout.L) == 2 || throw(ArgumentError("PFEMlasm is 2D (x–z): this layout is $(length(layout.L))D"))
    (elements === nothing) == (h === nothing) &&
        throw(ArgumentError("Discretization: the elements per zone, or one element size h (one of the two)"))
    N = if h === nothing
        max.(1.0, zone_values(elements, layout.zones, "Discretization elements"))
    else
        area = PFEMDraw.zone_areas(PFEMDraw.partition(layout; background=false), length(layout.zones))
        max.(1.0, 2 .* area ./ Float64(h)^2)
    end
    return Discretization(layout, element, N, Float64(min_angle))
end

"""
    zone_sizes(D, p=partition(D.layout)) -> (; h, area, N)

Each zone's element size `h` [m] and number of elements `N` (`D.elements`), from its area `A` where it applies
(`zone_areas`: the partition's regions, holes taken out), a right triangle of legs `h` having area `h²/2`:
`h = √(2A/N)`.
"""
function zone_sizes(D::Discretization, p=PFEMDraw.partition(D.layout; background=false))
    area = PFEMDraw.zone_areas(p, length(D.layout.zones))
    return (; h=sqrt.(2 .* area ./ D.elements), area, N=D.elements)
end

"""
    discretize(D) -> (; mesh, zone, spacing)

The zones of `D` meshed (`triangulate_zones`), as a `TriMesh` of `D.element`; `zone` each element's zone, `spacing`
each particle's (what the remesh keeps).
"""
function discretize(D::Discretization)
    xv, t, zone, sp = triangulate_zones(D)
    return (; mesh=TriMesh(xv, t; element=D.element), zone, spacing=sp)
end

"""
    triangulate_zones(D) -> (xv, tri, zone, spacing)

The zones meshed: the partition of the layout into disjoint regions (`PFEMDraw.partition`, without the background), its
edges as constraints of a Delaunay triangulation (DelaunayTriangulation.jl), refined (Ruppert's refinement, its
`refine!`) until each zone's triangles have an area of at most `a`, and angles of at least `D.min_angle` (25°); the
triangles outside every zone dropped. `a` starts at the zone's `h²/2` (`zone_sizes`: its area over its count), but the
refinement stops below that bound (1.5 times the elements asked on the §4.3 block), so the zone is meshed again with
`a` scaled by the count it got over the count asked: then within about 10% of the count. `xv` the vertices (the
particles), `tri` 3 × elements, `zone` each element's zone (its centroid's, `zone_at`), `spacing` each particle's: the
smallest `h` of the zones around it (what the remesh keeps, `remesh!`). Interfaces between zones and the zones'
outlines are edges of the mesh. The area rule and the angle are a stated choice; the insertion order is seeded, so the
mesh is reproducible.
"""
function triangulate_zones(D::Discretization)
    layout = D.layout
    p   = PFEMDraw.partition(layout; background=false)
    isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
    zs  = zone_sizes(D, p)
    hz  = zs.h
    L   = layout.L
    tol = 1.0e-9 * maximum(L)
    side(x, l) = abs(x) < tol ? 0.0 : abs(x - l) < tol ? Float64(l) : Float64(x)
    # a vertex within round-off of a side put on it: a circle's point at sin(π) = 1.2e-16 r left a sliver between the
    # side and the zone's edge, which the refinement split without end
    pts = [(side(v[1], L[1]), side(v[2], L[2])) for v ∈ p.vertices]
    seg = Set{NTuple{2,Int}}(minmax(a, b) for (a, b) ∈ p.edges)
    function centroid(P, T)
        i, j, k = triangle_vertices(T)
        return ((P[i][1] + P[j][1] + P[k][1]) / 3, (P[i][2] + P[j][2] + P[k][2]) / 3)
    end
    function mesh(amax)                                      # the triangulation refined to each zone's area bound
        tri = triangulate(copy(pts); segments=copy(seg), rng=Random.Xoshiro(0))   # refine! adds to both
        function coarse(tri, T)
            P = get_points(tri)
            z = PFEMDraw.zone_at(layout, centroid(P, T))
            z == 0 && return false
            i, j, k = triangle_vertices(T)
            return abs((P[j][1] - P[i][1]) * (P[k][2] - P[i][2]) - (P[k][1] - P[i][1]) * (P[j][2] - P[i][2])) / 2 > amax[z]
        end
        cap = 10 * round(Int, sum(zs.N)) + 1000   # vertices: ~5 times what the counts asked need
        refine!(tri; min_angle=D.min_angle, custom_constraint=coarse, max_points=cap, rng=Random.Xoshiro(0))
        num_solid_vertices(tri) ≥ cap && throw(ArgumentError("the mesh did not converge ($cap vertices): " *
                                                               "zones' edges nearly touch or meet at a very small angle"))
        P = get_points(tri)
        keep, zone = NTuple{3,Int}[], Int[]
        for T ∈ each_solid_triangle(tri)
            z = PFEMDraw.zone_at(layout, centroid(P, T))
            z == 0 && continue
            push!(keep, triangle_vertices(T)); push!(zone, z)
        end
        return P, keep, zone
    end
    amax = hz .^ 2 ./ 2
    PFEMDraw.progress!("triangulating to the element sizes asked (1 of 2)", 0, 3)   # the window's progress bar
    _, _, zone = mesh(amax)                                  # once, then scaled to the count asked
    amax = [amax[k] * max(1, count(==(k), zone)) / zs.N[k] for k ∈ eachindex(amax)]
    PFEMDraw.progress!("triangulating to the number of elements asked (2 of 2)", 1, 3)
    P, keep, zone = mesh(amax)
    used = sort(unique(Iterators.flatten(keep)))
    id   = Dict(v => n for (n, v) ∈ enumerate(used))
    xv   = [SVector{2,Float64}(P[i][1], P[i][2]) for i ∈ used]
    t    = [id[keep[e][r]] for r ∈ 1:3, e ∈ eachindex(keep)]
    sp   = fill(Inf, length(xv))
    for e ∈ eachindex(keep), r ∈ 1:3
        sp[t[r, e]] = min(sp[t[r, e]], hz[zone[e]])
    end
    return xv, t, zone, sp
end

"""
    Body(D::Discretization, P::Physics) -> Body

A body meshed as `D` says (`discretize`) and made of `P` (`Body(mesh, P; spacing)`, the particles' spacing the zones'
element sizes): what is solved, from its two descriptions.
"""
function Body(D::Discretization, P::Physics)
    m = discretize(D)
    return Body(m.mesh, P; spacing=m.spacing)
end
