# Copied from EasyDraw.jl @ 7cca3ad : src/editor/helpers.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The parts of the drawing window that do not depend on the GUI: points preview, snapping and edge editing, the
# options' storage. Used by the window's state (geometry.jl, values.jl, editor.jl).

# the number typed in `text`, or nothing (not a number, or not finite); the distance between two points
number(text) = (x = tryparse(Float64, strip(String(text))); isnothing(x) || !isfinite(x) ? nothing : x)
dist(p, q)   = hypot(p[1] - q[1], p[2] - q[2])

"""
    drawn_points(L, nel, ni, shapes) -> (x, z, zone)

The points of a domain `L` with `nel` cells per axis that lie in these shapes (sub-cell centres, `ni`×`ni` per cell)
and the index of the last shape containing each (a point belongs to the last zone containing it); the window
previews them. Also for the window's regions (their shapes).
"""
function drawn_points(L, nel, ni, shapes)
    ax, az = subcell_centres(L, nel, ni)
    x = [xi for xi ∈ ax, _ ∈ az]
    z = [zj for _ ∈ ax, zj ∈ az]
    r = [something(findlast(s -> inside(s, (x[k], z[k])), shapes), 0) for k ∈ eachindex(x)]
    return x[r .> 0], z[r .> 0], r[r .> 0]
end

# a zone as the window draws it: a polygon (its vertices; several outlines once cut by later zones, as `Polygon`) or a
# circle (a `Ball`: its centre and radius, and no vertices), its name, and an `id` that stays with it through edits,
# cuts and undo: the window's values are kept by it (`Values`), so that they follow a renamed zone
mutable struct DrawnRegion
    id       :: Int
    name     :: String
    vertices :: Vector{Vector{Float64}}                      # every outline's vertices, one outline after the other
    centre   :: Union{Nothing,Vector{Float64}}               # a circle: its centre (x, z) …
    radius   :: Float64                                      # … and radius
    sizes    :: Vector{Int}                                  # how many vertices each outline has (a circle: none)
end
function DrawnRegion(id, name, vertices)
    return DrawnRegion(id, name, vertices, nothing, 0.0, [length(vertices)])
end
function circle_region(id, name, centre, radius)
    return DrawnRegion(id, name, Vector{Float64}[], Float64.(collect(centre)), Float64(radius), Int[])
end
iscircle(rg::DrawnRegion) = !isnothing(rg.centre)
shape_of(rg::DrawnRegion) = iscircle(rg) ? Ball(rg.centre, rg.radius) : Polygon(rg.vertices, rg.sizes)
drawn_points(L, nel, ni, regions::AbstractVector{DrawnRegion}) = drawn_points(L, nel, ni, shape_of.(regions))
"""
    zone_rings(rg) -> outlines

A zone's outlines [m]: a polygon's, or a circle's as an inscribed 32-gon. Its chords lie inside the circle, so
cutting it out of an earlier zone leaves that zone the slivers between them and the arc, which the circle, drawn
later, still wins (32 sides: fewer vertices to edit; their number changes no point).
"""
function zone_rings(rg::DrawnRegion)
    iscircle(rg) && return [[rg.centre .+ rg.radius .* reverse(collect(sincospi(j/16))) for j ∈ 0:31]]   # PFEM: sincospi, exact zeros at the quarters
    return polygon_rings(shape_of(rg))
end
# a zone's bounding box (x0, x1, z0, z1) [m], and whether two boxes overlap
function bbox(rg::DrawnRegion)
    iscircle(rg) && return (rg.centre[1] - rg.radius, rg.centre[1] + rg.radius, rg.centre[2] - rg.radius, rg.centre[2] + rg.radius)
    xs, zs = first.(rg.vertices), last.(rg.vertices)
    return (minimum(xs), maximum(xs), minimum(zs), maximum(zs))
end
function overlap(a, b)
    return a[1] ≤ b[2] && b[1] ≤ a[2] && a[3] ≤ b[4] && b[3] ≤ a[4]
end

# the window's regions from a layout's zones, numbered 1, 2, …: polygons, (x, z) blocks as their rectangle, (x, z)
# balls as circles
function drawn_regions(l::Layout)
    map(enumerate(l.zones)) do (k, z)
        s = z.shape
        s isa Ball && length(s.centre) == 2 && return circle_region(k, z.name, s.centre, s.radius)
        vs = s isa Polygon ? deepcopy(s.vertices) :
             s isa Block && length(s.lo) == 2 ? [[s.lo[1], s.lo[2]], [s.hi[1], s.lo[2]], [s.hi[1], s.hi[2]], [s.lo[1], s.hi[2]]] :
             throw(ArgumentError("the window draws polygons, (x, z) blocks and (x, z) balls; zone \"$(z.name)\" is a $(nameof(typeof(s)))"))
        rg = DrawnRegion(k, z.name, vs)
        s isa Polygon && (rg.sizes = copy(s.sizes))
        return rg
    end
end

# closest point to `p` on the segment `a`–`b`
function closest_on_segment(p, a, b)
    d = b .- a
    t = iszero(d[1]^2 + d[2]^2) ? 0.0 : clamp(((p[1] - a[1])*d[1] + (p[2] - a[2])*d[2])/(d[1]^2 + d[2]^2), 0.0, 1.0)
    return a .+ t .* d
end
# a zone's edges as pairs of vertex indices, each outline closed on itself; and the outline vertex i is on
function edges(rg)
    out, o = Tuple{Int,Int}[], 0
    for n ∈ rg.sizes
        append!(out, [(o + i, o + mod1(i + 1, n)) for i ∈ 1:n])
        o += n
    end
    return out
end
function outline_of(rg, i)
    return findfirst(≥(i), cumsum(rg.sizes))
end

"""
    snap_point(p, regions, step, L, tol; grid=true, shapes=true, skip=()) -> (point, kind)

Where a click at `p` lands: on an existing vertex within `tol` (`kind = :vertex`), else on an existing
edge within `tol` (`:edge`), else on the sub-cell lattice `step` (`:grid`), else at `p` (`:free`);
clamped to the domain. `skip` lists `(region, vertex)` pairs left out, with their edges (the vertices
being dragged).
"""
function snap_point(p, regions, step, L, tol; grid::Bool=true, shapes::Bool=true, skip=())
    p = [Float64(p[1]), Float64(p[2])]
    clampL(q) = [min(max(q[1], 0.0), L[1]), min(max(q[2], 0.0), L[2])]   # max(-0.0, 0.0) == 0.0
    if shapes
        best, d = nothing, tol
        for (k, rg) ∈ enumerate(regions), (i, v) ∈ enumerate(rg.vertices)
            (k, i) ∈ skip && continue
            (h = dist(p, v)) < d && ((best, d) = (v, h))
        end
        isnothing(best) || return copy(best), :vertex
        for (k, rg) ∈ enumerate(regions), (i, j) ∈ edges(rg)
            ((k, i) ∈ skip || (k, j) ∈ skip) && continue
            q = closest_on_segment(p, rg.vertices[i], rg.vertices[j])
            (h = dist(p, q)) < d && ((best, d) = (q, h))
        end
        isnothing(best) || return clampL(best), :edge
    end
    grid && return clampL([round(p[1]/step[1])*step[1], round(p[2]/step[2])*step[2]]), :grid
    return clampL(p), :free
end

# all (region, vertex) pairs at the position `v`: a vertex shared by several regions
shared(regions, v) = [(k, i) for (k, rg) ∈ enumerate(regions) for (i, w) ∈ enumerate(rg.vertices) if w == v]

"""
    insert_on_edge!(regions, p, tol; exact=false) -> Union{Nothing,Vector{Float64}}

Insert a vertex on the edge nearest to `p` (within `tol`), at the closest point, in every region that
has this edge, so a shared boundary stays shared. Returns the new vertex, or `nothing`. With
`exact = true` the vertex is `p` itself (a vertex already snapped onto the edge, which a new zone
keeps: projecting it again would move it by round-off and break the shared boundary).
"""
function insert_on_edge!(regions, p, tol; exact=false)
    best, d = nothing, tol
    for rg ∈ regions, (i, j) ∈ edges(rg)
        a, b = rg.vertices[i], rg.vertices[j]
        q = closest_on_segment(p, a, b)
        (h = dist(p, q)) < d && q != a && q != b && ((best, d) = ((q, a, b), h))
    end
    isnothing(best) && return nothing
    q, a, b = best
    exact && (q = p)
    for rg ∈ regions                                           # (two loops: `break` leaves only the inner one)
        for (i, j) ∈ edges(rg)
            e = (rg.vertices[i], rg.vertices[j])
            if e == (a, b) || e == (b, a)
                rg.sizes[outline_of(rg, i)] += 1; insert!(rg.vertices, i + 1, copy(q))
                break
            end
        end
    end
    return q
end

"""
    delete_vertex!(regions, v) -> Bool

Remove the vertex at `v` from every region that has it, unless one of their outlines would keep fewer than 3
vertices: then from none, so a shared boundary stays shared.
"""
function delete_vertex!(regions, v)
    at = filter(rg -> v ∈ rg.vertices, regions)
    (isempty(at) || any(rg -> rg.sizes[outline_of(rg, findfirst(==(v), rg.vertices))] ≤ 3, at)) && return false
    for rg ∈ at
        i = findfirst(==(v), rg.vertices)
        rg.sizes[outline_of(rg, i)] -= 1; deleteat!(rg.vertices, i)
    end
    return true
end

# a round step for dragging the domain size: a tenth of its order of magnitude
nice_step(x) = 10.0^floor(log10(max(x, 1e-9)))/10
# elements along each axis for the element size h (square cells as far as L allows)
nel_for(L, h) = max.(1, round.(Int, L ./ h))

# the override at (section, path) in the nested options Dict, or nothing; and setting/removing it
function getoption(options, sec, path)
    d = get(options, sec, nothing)
    isempty(path) && return d
    for k ∈ path[1:end-1]
        d isa AbstractDict || return nothing
        d = get(d, k, nothing)
    end
    return d isa AbstractDict ? get(d, path[end], nothing) : nothing
end
function setoption!(options, sec, path, v)
    isempty(path) && return (options[sec] = v)
    d = get!(options, sec, Dict{String,Any}())
    for k ∈ path[1:end-1]
        d = get!(d, k, Dict{String,Any}())
    end
    d[path[end]] = v
end
function deleteoption!(options, sec, path)
    isempty(path) && return delete!(options, sec)
    chain = [options]
    for k ∈ [sec; path[1:end-1]]
        haskey(chain[end], k) || return
        push!(chain, chain[end][k])
    end
    delete!(chain[end], path[end])
    for (parent, k) ∈ zip(reverse(chain[1:end-1]), reverse([sec; path[1:end-1]]))   # drop emptied tables
        isempty(parent[k]) ? delete!(parent, k) : break
    end
end

