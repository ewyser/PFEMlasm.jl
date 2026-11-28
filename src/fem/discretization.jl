export TimeSteps, LoadSteps

"""
    TimeSteps(Δt; Δt_min=Δt/1024, Δt_max=Δt, θ₁=nothing, θ₂=nothing)

How a period with a duration is discretized in time: the first step `Δt` [s], the bounds an adaptive step stays within
(`Δt_min ≤ Δt ≤ Δt_max`; `Δt/1024`, ten halvings, a stated choice), and the θ-scheme's parameters of a step with
inertia (`nothing`: the default of the kind of step, see `step_theta`). Whether and how the step adapts is set by the
`Solver` (`adaptive`, `β`, `limit`), as is the remeshing.

# Fields
- `Δt ::Float64`: the first step [s].
- `Δt_min ::Float64`, `Δt_max ::Float64`: its bounds [s].
- `θ₁ ::Union{Float64,Nothing}`, `θ₂ ::Union{Float64,Nothing}`: the θ-scheme's parameters, or `nothing`.

# Throws
- `ArgumentError`: a step that is not positive or not within its bounds, or a θ not in (0, 1].
"""
struct TimeSteps
    Δt     ::Float64
    Δt_min ::Float64
    Δt_max ::Float64
    θ₁     ::Union{Float64,Nothing}
    θ₂     ::Union{Float64,Nothing}
    function TimeSteps(Δt::Real, Δt_min::Real, Δt_max::Real, θ₁, θ₂)  # checked however it is made
        Δt > 0 || throw(ArgumentError("TimeSteps: a step of $Δt s"))
        0 < Δt_min ≤ Δt ≤ Δt_max || throw(ArgumentError("TimeSteps: the step $Δt s is not within its bounds [$Δt_min, $Δt_max] s"))
        for (name, θ) ∈ (("θ₁", θ₁), ("θ₂", θ₂))            # the θ-scheme's (Zhang et al. 2013, Eqs 6–9): 1 backward Euler
            θ === nothing || 0 < θ ≤ 1 || throw(ArgumentError("TimeSteps: $name = $θ, not in (0, 1]"))
        end
        f(x) = x === nothing ? nothing : Float64(x)
        return new(Float64(Δt), Float64(Δt_min), Float64(Δt_max), f(θ₁), f(θ₂))
    end
end
function TimeSteps(Δt::Real; Δt_min=nothing, Δt_max=nothing, θ₁=nothing, θ₂=nothing)
    Δt > 0 || throw(ArgumentError("TimeSteps: a step of $Δt s"))
    h = Float64(Δt)
    return TimeSteps(h, something(Δt_min, h / 1024), something(Δt_max, h), θ₁, θ₂)
end

"""
    LoadSteps(n=10)

How an equilibrium period is discretized: its load (gravity, the conditions' forces and held displacements) is applied
in `n` uniform steps (`load!`). How a refused step is split is set by the `Solver` (`split`).

# Fields
- `n ::Int`: the number of load steps (at least 1).
"""
struct LoadSteps
    n ::Int
    function LoadSteps(n::Integer=10)
        n ≥ 1 || throw(ArgumentError("LoadSteps: $n load steps"))
        return new(Int(n))
    end
end

"""
    Meshing{E}

The continuum's space to be meshed: each zone triangulated (`triangulate_zones`) into about `elements` elements of
type `element`, with no angle below `min_angle`. One of the two ways `discretize` takes the space (the other is
`GivenMesh`), read once, when the discretum is made.

# Fields
- `element ::E`: the element (`get_elements`).
- `elements ::Vector{Float64}`: the number of elements asked of each zone, in the zones' order (at least 1).
- `min_angle ::Float64`: the smallest angle of the triangles [°] (Ruppert's refinement).
"""
struct Meshing{E}
    element   ::E
    elements  ::Vector{Float64}
    min_angle ::Float64
end

"""
    GivenMesh{M}

A mesh given for the continuum's space, with or without its particles' spacing. One of the two ways `discretize` takes
the space (the other is `Meshing`).

# Fields
- `mesh ::M`: the mesh, a `TriMesh`.
- `spacing ::Union{Vector{Float64},Nothing}`: each particle's spacing [m] (what the remesh keeps), or `nothing`.
"""
struct GivenMesh{M}
    mesh    ::M
    spacing ::Union{Vector{Float64},Nothing}
end

"""
    discretization_plan(C; element=T7Element(), elements=nothing, h=nothing, min_angle=25.0, mixed=false)
    discretization_plan(C, mesh; spacing=nothing, mixed=false) -> (; meshing, mixed)

Checks what `discretize` will do with the continuum `C`, without meshing, and returns it: a `Meshing` or a `GivenMesh`,
and `mixed` (the P2+/P1disc mixed formulation). `check_case` checks a case this way. To mesh the zones, give either
`elements` (one number for all zones, a `Dict` by zone name, or a vector in the zones' order) or one element size `h`
[m], each zone's count then `2A/h²` from its area `A`.

# Throws
- `ArgumentError`: both or neither of `elements` and `h`; meshing a domain not bounded, or without a zone; `h` not
  positive; `min_angle` not in (0°, 60°); a given mesh's `spacing` not one per particle; `mixed` without a P2+ element.
"""
function discretization_plan(C::Continuum; element=T7Element(), elements=nothing, h=nothing, min_angle::Real=25.0,
                             mixed::Bool=false)
    space = C.space
    (elements === nothing) == (h === nothing) &&
        throw(ArgumentError("discretize: the elements per zone, or one element size h (one of the two)"))
    all(isfinite, space.L) ||                                # what meshing needs, refused here rather than when meshed
        throw(ArgumentError("discretize: meshing needs a bounded domain, L = $(space.L) (Space(; L))"))
    isempty(space.zones) && throw(ArgumentError("discretize: meshing needs a zone (Space(; zones))"))
    h === nothing || h > 0 || throw(ArgumentError("discretize: an element size h = $h"))
    0 < min_angle < 60 || throw(ArgumentError("discretize: a smallest angle of $(min_angle)°"))
    N = if h === nothing
        max.(1.0, zone_values(elements, space.zones, "discretize elements"))
    else
        area = PFEMDraw.zone_areas(PFEMDraw.partition(space.L, space.zones; background=false), length(space.zones))
        max.(1.0, 2 .* area ./ Float64(h)^2)
    end
    check_mixed(element, mixed)
    return (; meshing=Meshing(element, N, Float64(min_angle)), mixed)
end
function discretization_plan(C::Continuum, mesh::TriMesh; spacing=nothing, mixed::Bool=false)
    check_mixed(mesh.element, mixed)
    sp = spacing === nothing ? nothing : Float64.(collect(spacing))
    sp === nothing || length(sp) == mesh.nv ||
        throw(ArgumentError("discretize: $(length(sp)) spacings for the mesh's $(mesh.nv) particles"))
    return (; meshing=GivenMesh(mesh, sp), mixed)
end

# the mixed formulation needs a P2+ element (its pressure linear in each element)
function check_mixed(element, mixed::Bool; who="discretize")
    mixed && !has_pressure(element) &&
        throw(ArgumentError("$who: the mixed formulation needs a P2+ element (T7Element, T7StraightElement), not $element"))
    return nothing
end

"""
    zone_sizes(space, m::Meshing, p=partition(space)) -> (; h, area, N)

Each zone's element size `h` [m], area and number of elements `N` (the `Meshing`'s). A right triangle of legs `h` has
area `h²/2`, so `h = √(2A/N)`, `A` the zone's area in the partition (`zone_areas`, holes taken out). For a
`GivenMesh`, which asks for no count, it throws an `ArgumentError`.
"""
function zone_sizes(space::Space, m::Meshing, p=PFEMDraw.partition(space.L, space.zones; background=false))
    area = PFEMDraw.zone_areas(p, length(space.zones))
    return (; h=sqrt.(2 .* area ./ m.elements), area, N=m.elements)
end
function zone_sizes(space::Space, m::GivenMesh, p=nothing)
    throw(ArgumentError("zone_sizes: the mesh is given, no element count asked"))
end

"""
    mesh_space(space, meshing) -> (; mesh, zone, spacing)

The mesh `discretize` starts from: the zones meshed into a `TriMesh` of the `Meshing`'s element
(`triangulate_zones`), or the mesh of a `GivenMesh`. `zone` is each element's zone (its centroid's) and `spacing` each
particle's spacing, what the remesh keeps (for a given mesh, the spacing given with it, or `nothing`).
"""
function mesh_space(space::Space, g::GivenMesh)
    m    = g.mesh
    zone = [zone_index(space.zones, sum(m.x[m.e2n[1:3, e]]) / 3) for e ∈ axes(m.e2n, 2)]
    return (; mesh=m, zone, spacing=g.spacing)
end
function mesh_space(space::Space, m::Meshing)
    xv, t, zone, sp = triangulate_zones(space, m)
    return (; mesh=TriMesh(xv, t; element=m.element), zone, spacing=sp)
end

"""
    triangulate_zones(space, m::Meshing) -> (xv, tri, zone, spacing)

Meshes the zones by a Delaunay triangulation (DelaunayTriangulation.jl) constrained by the edges of the space's
partition (`PFEMDraw.partition`, without the background), so that the zones' interfaces and outlines are edges of the
mesh. Ruppert's refinement (`refine!`) refines it until each zone's triangles have an area of at most `a` and no
angle below `min_angle` (25° by default), and the triangles outside every zone are dropped. Returns the vertices `xv`
(the particles), the triangles `tri` (`3 × elements`), each element's `zone` (its centroid's, `zone_at`) and each
particle's `spacing`, the smallest `h` of the zones around it (what `remesh!` keeps).

`a` starts at the zone's `h²/2` (`zone_sizes`), but the refinement ends well below it (1.5 times the elements asked on
the §4.3 block). The zones are therefore meshed again with `a` scaled by the count got over the count asked, which
brings each within about 10% of its count. The area rule and the angle are a stated choice. The insertion order is
seeded, so the mesh is reproducible.
"""
function triangulate_zones(space::Space, m::Meshing)
    p   = PFEMDraw.partition(space.L, space.zones; background=false)
    isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
    zs  = zone_sizes(space, m, p)
    hz  = zs.h
    L   = space.L
    tol = 1.0e-9 * maximum(L)
    side(x, l) = abs(x) < tol ? 0.0 : abs(x - l) < tol ? Float64(l) : Float64(x)
    # a vertex within round-off of a side is put on it: a circle's point at sin(π) = 1.2e-16 r would leave a sliver
    # between the side and the zone's edge, which the refinement splits without end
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
            z = PFEMDraw.zone_at(space.zones, centroid(P, T))
            z == 0 && return false
            i, j, k = triangle_vertices(T)
            return abs((P[j][1] - P[i][1]) * (P[k][2] - P[i][2]) - (P[k][1] - P[i][1]) * (P[j][2] - P[i][2])) / 2 > amax[z]
        end
        cap = 10 * round(Int, sum(zs.N)) + 1000   # vertices: ~5 times what the counts need, a stated choice
        refine!(tri; min_angle=m.min_angle, custom_constraint=coarse, max_points=cap, rng=Random.Xoshiro(0))
        num_solid_vertices(tri) ≥ cap && throw(ArgumentError("the mesh did not converge ($cap vertices): " *
                                                               "zones' edges nearly touch or meet at a very small angle"))
        P = get_points(tri)
        keep, zone = NTuple{3,Int}[], Int[]
        for T ∈ each_solid_triangle(tri)
            z = PFEMDraw.zone_at(space.zones, centroid(P, T))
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
