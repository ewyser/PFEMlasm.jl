# Copied from EasyDraw.jl @ 7cca3ad : src/partition.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# A layout as disjoint regions, for finite-element meshers: the partition (shared edges and vertices, each edge with
# the regions on its two sides, the domain's sides) and its Gmsh script.

"""
    Partition

A layout as disjoint regions, as [`partition`](@ref) makes it for a finite-element mesher. Neighbouring regions share
their edges and vertices.

# Fields
- `vertices::Vector{Vector{Float64}}`: the `[x, z]` vertices.
- `edges::Vector{Tuple{Int,Int}}`: each edge once, as a pair of vertex indices.
- `left::Vector{Int}`, `right::Vector{Int}`: the region on each side of each edge, left and right of its direction:
  a zone's index, 0 for the background, -1 outside the domain.
- `side::Vector{String}`: for an edge on the domain's boundary, its side (`"left"`, `"right"`, `"bottom"`, `"top"`);
  `""` inside.
- `regions::Vector{@NamedTuple{zone::Int, outer::Vector{Int}, holes::Vector{Vector{Int}}}}`: each part of each zone (or
  of the background, zone 0): its outer outline, counterclockwise, and its holes, clockwise, as loops of vertex
  indices.
"""
struct Partition
    vertices :: Vector{Vector{Float64}}
    edges    :: Vector{Tuple{Int,Int}}
    left     :: Vector{Int}
    right    :: Vector{Int}
    side     :: Vector{String}
    regions  :: Vector{@NamedTuple{zone::Int, outer::Vector{Int}, holes::Vector{Vector{Int}}}}
end

# a shape's outlines in the x–z plane, a circle's as an inscribed `ngon`-gon
function outlines(s::AbstractShape, ngon)
    s isa Polygon && return polygon_rings(s)
    s isa Block && length(s.lo) == 2 && return [[[s.lo[1], s.lo[2]], [s.hi[1], s.lo[2]], [s.hi[1], s.hi[2]], [s.lo[1], s.hi[2]]]]
    s isa Ball && length(s.centre) == 2 && return [[s.centre .+ s.radius .* reverse(collect(sincospi(2j/ngon))) for j ∈ 0:ngon-1]]   # PFEM: sincospi, exact zeros at the quarters
    throw(ArgumentError("a partition is made of x–z polygons, blocks and balls, not of a $(nameof(typeof(s))) like this one"))
end
# the signed area of an outline, a loop of vertex indices (counterclockwise: positive)
function signed_area(pts, loop)
    a = 0.0
    for (k, i) ∈ enumerate(loop)
        j = loop[mod1(k + 1, length(loop))]
        a += pts[i][1]*pts[j][2] - pts[j][1]*pts[i][2]
    end
    return a/2
end

"""
    partition(layout; ngon=32, background=true) -> Partition
    partition(case; kwargs...) -> Partition
    partition(L, zones; kwargs...) -> Partition

The layout as disjoint regions, as a finite-element mesher needs them:

- each zone where it applies (where zones overlap, the later one wins), clipped to the domain;
- with `background`, the rest of the domain as zone 0;
- shared edges and vertices between neighbouring regions, so that a mesh of them is conforming.

A circle is an inscribed `ngon`-gon, for itself and for the zones it meets. On a 3D layout, its x–z plane.

# Throws
- `ArgumentError`: when a zone is a [`Region`](@ref) or a 3D shape.

# Examples
```jldoctest
julia> l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2])), Zone("lens", Ball([5, 2], 1.0))]);

julia> p = partition(l);

julia> sort([r.zone for r in p.regions])
3-element Vector{Int64}:
 0
 1
 2
```

See also [`write_geo`](@ref).
"""
function partition(l::Layout; kwargs...)
    L, _ = xz_domain(l)
    return partition(L, l.zones; kwargs...)
end
# PFEM: the domain's x–z size and its zones, without a layout (PFEMlasm's space, which has no sampling grid)
function partition(L::AbstractVector{<:Real}, zones::AbstractVector{Zone}; ngon::Integer=32, background::Bool=true)
    scale = maximum(L); tol, ε = 1e-9scale, 1e-7scale
    zr = [outlines(z.shape, ngon) for z ∈ zones]
    shapes = Polygon.(zr)                                    # their inside rule, a circle as its polygon
    box = [[0.0, 0.0], [L[1], 0.0], [L[1], L[2]], [0.0, L[2]]]
    rings = [[box]; reduce(vcat, zr; init=Vector{Vector{Float64}}[])]
    pts, pieces = arrangement(rings, falses(length(rings)), tol)
    owner(x) = 0 ≤ x[1] ≤ L[1] && 0 ≤ x[2] ≤ L[2] ? something(findlast(s -> inside(s, x), shapes), 0) : -1
    kept, left, right = Tuple{Int,Int}[], Int[], Int[]
    for (i, j) ∈ sort(collect(keys(pieces)))
        a, b = owner.(probes(pts[i], pts[j], ε))
        a == b && continue
        push!(kept, (i, j)); push!(left, a); push!(right, b)
    end
    used = sort(unique(Iterators.flatten(kept)))             # the vertices the kept edges use, renumbered
    new = Dict(v => k for (k, v) ∈ enumerate(used))
    vertices = [copy(pts[v]) for v ∈ used]
    edges = [(new[i], new[j]) for (i, j) ∈ kept]
    side = map(eachindex(edges)) do k
        -1 ∈ (left[k], right[k]) || return ""
        m = (vertices[edges[k][1]] .+ vertices[edges[k][2]]) ./ 2
        abs(m[1]) ≤ tol ? "left" : abs(m[1] - L[1]) ≤ tol ? "right" : abs(m[2]) ≤ tol ? "bottom" : "top"
    end
    regions = @NamedTuple{zone::Int, outer::Vector{Int}, holes::Vector{Vector{Int}}}[]
    for o ∈ sort(unique(filter(z -> z > 0 || (background && z == 0), [left; right])))
        loops = trace(vertices, [left[k] == o ? e : reverse(e) for (k, e) ∈ enumerate(edges) if o ∈ (left[k], right[k])])
        outer = filter(r -> signed_area(vertices, r) > 0, loops)
        holes = [Vector{Int}[] for _ ∈ outer]
        for h ∈ filter(r -> signed_area(vertices, r) < 0, loops)   # in the smallest outer outline around it
            q = probes(vertices[h[1]], vertices[h[2]], ε)[2]   # inside the hole (the region is on the left)
            in_ = [k for (k, r) ∈ enumerate(outer) if inpolygon(q[1], q[2], vertices[r])]
            push!(holes[in_[argmin([signed_area(vertices, outer[k]) for k ∈ in_])]], h)
        end
        append!(regions, [(; zone=o, outer=r, holes=holes[k]) for (k, r) ∈ enumerate(outer)])
    end
    return Partition(vertices, edges, left, right, side, regions)
end
function partition(c::Case; kwargs...)
    return partition(c.layout; kwargs...)
end

"""
    zone_areas(p::Partition, nz) -> Vector{Float64}

PFEM: each of the `nz` zones' area where it applies (its regions in the partition `p`, their holes taken out) [m²].
"""
function zone_areas(p::Partition, nz::Integer)
    area = zeros(nz)
    for r ∈ p.regions
        r.zone > 0 || continue
        area[r.zone] += abs(signed_area(p.vertices, r.outer)) -
                        sum(hole -> abs(signed_area(p.vertices, hole)), r.holes; init=0.0)
    end
    return area
end

# the smallest cell size in the x–z plane: the default mesh size of `write_geo`
function xz_cell_size(l::Layout)
    L, nel = xz_domain(l)
    return minimum(L ./ nel)
end

"""
    write_geo(file, layout; h, ngon=32, background=true) -> file
    write_geo(file, case; kwargs...) -> file

Write the layout's [`partition`](@ref) as a Gmsh script, x–z as Gmsh's x–y, making its folder if needed:

- a `Point` per vertex, with mesh size `h` (by default the layout's smallest cell size in x–z);
- a `Line` per edge, shared by the regions on its two sides;
- a `Plane Surface` per region, its outer outline and its holes as `Curve Loop`s;
- a `Physical Surface` per zone name, and one called `"background"`;
- a `Physical Curve` per side of the domain: `"left"`, `"right"`, `"bottom"`, `"top"`.

Mesh it with `gmsh file -2`, or with Gmsh.jl.

# Examples
```julia
write_geo("model.geo", layout; h=0.5)
```
"""
function write_geo(file::AbstractString, l::Layout; h=xz_cell_size(l), ngon::Integer=32, background::Bool=true)
    p = partition(l; ngon, background)
    name(k) = replace(k == 0 ? "background" : l.zones[k].name, "\"" => "'")
    id = Dict(e => k for (k, e) ∈ enumerate(p.edges))
    line(i, j) = haskey(id, (i, j)) ? id[(i, j)] : -id[(j, i)]   # along the loop: the line, or reversed
    io = IOBuffer()
    println(io, "// PFEMDraw: a layout's partition, x–z as x–y. Mesh it with: gmsh $(basename(file)) -2")
    println(io, "h = $(Float64(h));")
    foreach(((k, v),) -> println(io, "Point($k) = {$(v[1]), $(v[2]), 0, h};"), enumerate(p.vertices))
    foreach(((k, (i, j)),) -> println(io, "Line($k) = {$i, $j};"), enumerate(p.edges))
    nloop, surfaces = 0, Dict{String,Vector{Int}}()
    for (s, r) ∈ enumerate(p.regions)
        loops = Int[]
        for c ∈ [[r.outer]; r.holes]
            nloop += 1; push!(loops, nloop)
            println(io, "Curve Loop($nloop) = {$(join((line(c[k], c[mod1(k + 1, length(c))]) for k ∈ eachindex(c)), ", "))};")
        end
        println(io, "Plane Surface($s) = {$(join(loops, ", "))};")
        push!(get!(surfaces, name(r.zone), Int[]), s)
    end
    foreach(n -> println(io, "Physical Surface(\"$n\") = {$(join(surfaces[n], ", "))};"), unique(name(r.zone) for r ∈ p.regions))
    for s ∈ side_names(2)
        ks = findall(==(s), p.side)
        isempty(ks) || println(io, "Physical Curve(\"$s\") = {$(join(ks, ", "))};")
    end
    mkpath(dirname(abspath(file)))
    write(file, take!(io))
    return file
end
function write_geo(file::AbstractString, c::Case; kwargs...)
    return write_geo(file, c.layout; kwargs...)
end
