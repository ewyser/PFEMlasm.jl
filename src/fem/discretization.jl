export Discretization, discretize, TimeSteps, LoadSteps, Meshing, GivenMesh

"""
    TimeSteps(Δt; Δt_min=Δt/1024, Δt_max=Δt, θ₁=nothing, θ₂=nothing)

How a period with a duration is discretized in time: its first step `Δt` [s], the bounds an adaptive step stays within
(`Δt_min ≤ Δt ≤ Δt_max`), and the θ-scheme's parameters of a step with inertia (`nothing`: the kind of step's,
`step_theta`). Whether the step adapts, and how, is the solver's (`adaptive`, `β`, `limit`), as the remeshing is.

# Fields
- `Δt ::Float64`: the first step [s].
- `Δt_min ::Float64`, `Δt_max ::Float64`: its bounds [s].
- `θ₁ ::Union{Float64,Nothing}`, `θ₂ ::Union{Float64,Nothing}`: the θ-scheme's parameters, or `nothing`.

# Throws
- `ArgumentError`: a step that is not positive, or not within its bounds; a θ not in (0, 1].
"""
struct TimeSteps
    Δt     ::Float64
    Δt_min ::Float64
    Δt_max ::Float64
    θ₁     ::Union{Float64,Nothing}
    θ₂     ::Union{Float64,Nothing}
end
function TimeSteps(Δt::Real; Δt_min=nothing, Δt_max=nothing, θ₁=nothing, θ₂=nothing)
    Δt > 0 || throw(ArgumentError("TimeSteps: a step of $Δt s"))
    h   = Float64(Δt)
    lo  = Float64(something(Δt_min, h / 1024))
    hi  = Float64(something(Δt_max, h))
    0 < lo ≤ h ≤ hi || throw(ArgumentError("TimeSteps: the step $h s is not within its bounds [$lo, $hi] s"))
    for (name, θ) ∈ (("θ₁", θ₁), ("θ₂", θ₂))                # the θ-scheme's (Zhang et al. 2013, Eqs 6–9): 1 backward Euler
        θ === nothing || 0 < θ ≤ 1 || throw(ArgumentError("TimeSteps: $name = $θ, not in (0, 1]"))
    end
    f(x) = x === nothing ? nothing : Float64(x)
    return TimeSteps(h, lo, hi, f(θ₁), f(θ₂))
end

"""
    step_theta(s::TimeSteps, kind) -> NamedTuple

The θ-scheme's parameters `(; θ₁, θ₂)` of the steps `s` for the kind of step in time `kind` (`time_kind`): those `s`
gives, else the kind's (`get_theta_defaults`), else `nothing` (a kind without inertia).
"""
function step_theta(s::TimeSteps, kind::Symbol)
    d = get(get_theta_defaults(), kind, (; θ₁=nothing, θ₂=nothing))
    return (; θ₁=something(s.θ₁, d.θ₁, Some(nothing)), θ₂=something(s.θ₂, d.θ₂, Some(nothing)))
end

"""
    get_theta_defaults() -> NamedTuple

The θ-scheme's parameters a `TimeSteps` leaves to the kind of step in time (`time_kind`): ½ for the mechanics (`run`,
Newmark's average acceleration, no numerical damping), 0.6 for a consolidation (`consolidate`); the other kinds have
no inertia.
"""
function get_theta_defaults()
    return (; run=(; θ₁=0.5, θ₂=0.5), consolidate=(; θ₁=0.6, θ₂=0.6))
end

"""
    LoadSteps(n=10)

How an equilibrium period is discretized: its load (gravity, the groups' forces and displacements) applied in `n`
uniform steps (`load!`); how a refused step is split is the solver's (`split`).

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

The continuum's space to be meshed: its zones triangulated (`triangulate_zones`) into elements `element`, each zone
asked for a number of elements, with no angle below `min_angle`. One of the two discretizations in space
(`Discretization`; the other `GivenMesh`).

# Fields
- `element ::E`: the element (`T3Element()`, `T6Element()`, `T6StraightElement()`, `T7Element()`, `T7StraightElement()`).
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

A mesh given for the continuum's space, its particles' spacing given or not. One of the two discretizations in space
(`Discretization`; the other `Meshing`).

# Fields
- `mesh ::M`: the mesh, a `TriMesh`.
- `spacing ::Union{Vector{Float64},Nothing}`: each particle's spacing [m] (what the remesh keeps), or `nothing`.
"""
struct GivenMesh{M}
    mesh    ::M
    spacing ::Union{Vector{Float64},Nothing}
end

"""
    Discretization(C::Continuum; element=T7Element(), elements=nothing, h=nothing, min_angle=25.0, mixed=false, steps=nothing)
    Discretization(C::Continuum, mesh; spacing=nothing, mixed=false, steps=nothing)

How the continuum `C` is discretized in space and in time, as a description (plain data). In space: its space's zones
to be meshed (`Meshing`) into elements `element`, each zone asked for a number of elements, `elements` (a number for
every zone, a `Dict` by zone name, or a vector in the zones' order) or one element size `h` [m] (each zone's count
`2A/h²` from its area `A`), and no angle below `min_angle`; or a mesh given (`GivenMesh`: `mesh`, a `TriMesh`, its
particles' `spacing` given or none). With `mixed`, the P2+/P1disc mixed formulation (the pressure an unknown, linear
in each element: a `T7Element`/`T7StraightElement`); a consolidation always takes it. In time: one entry of `steps`
per period of `C.time`, `TimeSteps` for a period with a duration, `LoadSteps` for an equilibrium (default
`LoadSteps()` there; a period in time needs its `TimeSteps`). `discretize(D)` meshes it; `Body(D)` is the body it
makes.

# Fields
- `continuum ::Continuum`: what is discretized; its space's domain (`L`, lower corner at the origin) and zones.
- `meshing ::S`: in space, a `Meshing` or a `GivenMesh`.
- `mixed ::Bool`: the mixed formulation.
- `steps ::Vector{Union{TimeSteps,LoadSteps}}`: in time, one per period.

`S` is the discretization in space's type.

# Throws
- `ArgumentError`: both or neither of `elements` and `h`; meshing a domain not bounded, or without a zone; `h` not
  positive; `min_angle` not in (0°, 60°); a given mesh's `spacing` not one per particle; not one entry of `steps` per
  period, or one of the wrong kind; `mixed` without a P2+ element.

# Examples
```julia
C = Continuum(Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))]),
              Time(; periods=[Period(), Period(; duration=1.0)]), P)          # P a Physics
B = Body(Discretization(C; h=0.5, steps=[LoadSteps(10), TimeSteps(0.01)]))
```
"""
struct Discretization{S}
    continuum ::Continuum
    meshing   ::S
    mixed     ::Bool
    steps     ::Vector{Union{TimeSteps,LoadSteps}}
end
function Discretization(C::Continuum; element=T7Element(), elements=nothing, h=nothing, min_angle::Real=25.0,
                        mixed::Bool=false, steps=nothing)
    space = C.space
    (elements === nothing) == (h === nothing) &&
        throw(ArgumentError("Discretization: the elements per zone, or one element size h (one of the two)"))
    all(isfinite, space.L) ||                                # what meshing needs, refused here rather than when meshed
        throw(ArgumentError("Discretization: meshing needs a bounded domain, L = $(space.L) (Space(; L))"))
    isempty(space.zones) && throw(ArgumentError("Discretization: meshing needs a zone (Space(; zones))"))
    h === nothing || h > 0 || throw(ArgumentError("Discretization: an element size h = $h"))
    0 < min_angle < 60 || throw(ArgumentError("Discretization: a smallest angle of $(min_angle)°"))
    N = if h === nothing
        max.(1.0, zone_values(elements, space.zones, "Discretization elements"))
    else
        area = PFEMDraw.zone_areas(PFEMDraw.partition(space.L, space.zones; background=false), length(space.zones))
        max.(1.0, 2 .* area ./ Float64(h)^2)
    end
    check_mixed(element, mixed)
    return Discretization(C, Meshing(element, N, Float64(min_angle)), mixed, time_steps(C.time, steps))
end
function Discretization(C::Continuum, mesh::TriMesh; spacing=nothing, mixed::Bool=false, steps=nothing)
    check_mixed(mesh.element, mixed)
    sp = spacing === nothing ? nothing : Float64.(collect(spacing))
    sp === nothing || length(sp) == mesh.nv ||
        throw(ArgumentError("Discretization: $(length(sp)) spacings for the mesh's $(mesh.nv) particles"))
    return Discretization(C, GivenMesh(mesh, sp), mixed, time_steps(C.time, steps))
end

# the mixed formulation needs a P2+ element (its pressure linear in each element)
function check_mixed(element, mixed::Bool)
    mixed && !has_pressure(element) &&
        throw(ArgumentError("Discretization: the mixed formulation needs a P2+ element (T7Element, T7StraightElement), not $element"))
    return nothing
end

# one time discretization per period, of the period's kind; an equilibrium's `LoadSteps()` by default
function time_steps(time::Time, steps)
    periods = time.periods
    if steps === nothing
        for (k, p) ∈ enumerate(periods)
            p.duration === nothing ||
                throw(ArgumentError("Discretization: period $k lasts $(p.duration) s: its time steps (steps, a TimeSteps per period)"))
        end
        return Union{TimeSteps,LoadSteps}[LoadSteps() for _ ∈ periods]
    end
    length(steps) == length(periods) ||
        throw(ArgumentError("Discretization: $(length(steps)) entries of steps for $(length(periods)) period(s)"))
    for (k, (p, s)) ∈ enumerate(zip(periods, steps))
        want = p.duration === nothing ? LoadSteps : TimeSteps
        s isa want || throw(ArgumentError("Discretization: period $k is $(period_analysis(p)): its steps are a $want, not $(typeof(s))"))
    end
    return collect(Union{TimeSteps,LoadSteps}, steps)
end

"""
    zone_sizes(D, p=partition(D's space)) -> (; h, area, N)

Each zone's element size `h` [m] and number of elements `N` (the `Meshing`'s), from its area `A` where it applies
(`zone_areas`: the partition's regions, holes taken out), a right triangle of legs `h` having area `h²/2`:
`h = √(2A/N)`.

# Throws
- `ArgumentError`: a discretization on a given mesh (no number of elements asked).
"""
function zone_sizes(D::Discretization, p=PFEMDraw.partition(D.continuum.space.L, D.continuum.space.zones; background=false))
    D.meshing isa Meshing || throw(ArgumentError("zone_sizes: the discretization is on a given mesh, no element count asked"))
    area = PFEMDraw.zone_areas(p, length(D.continuum.space.zones))
    N    = D.meshing.elements
    return (; h=sqrt.(2 .* area ./ N), area, N)
end

"""
    discretize(D) -> (; mesh, zone, spacing)

The zones of `D` meshed (`triangulate_zones`), as a `TriMesh` of its element, or the mesh `D` was given; `zone` each
element's zone (its centroid's), `spacing` each particle's (what the remesh keeps; with a mesh given, the spacing given
with it, or `nothing`).
"""
function discretize(D::Discretization{<:GivenMesh})
    m    = D.meshing.mesh
    zone = [zone_index(D.continuum.space.zones, sum(m.x[m.e2n[1:3, e]]) / 3) for e ∈ axes(m.e2n, 2)]
    return (; mesh=m, zone, spacing=D.meshing.spacing)
end
function discretize(D::Discretization{<:Meshing})
    xv, t, zone, sp = triangulate_zones(D)
    return (; mesh=TriMesh(xv, t; element=D.meshing.element), zone, spacing=sp)
end

"""
    triangulate_zones(D) -> (xv, tri, zone, spacing)

The zones meshed: the partition of the space into disjoint regions (`PFEMDraw.partition`, without the background), its
edges as constraints of a Delaunay triangulation (DelaunayTriangulation.jl), refined (Ruppert's refinement, its
`refine!`) until each zone's triangles have an area of at most `a`, and angles of at least the `Meshing`'s `min_angle` (25°); the
triangles outside every zone dropped. `a` starts at the zone's `h²/2` (`zone_sizes`: its area over its count), but the
refinement stops below that bound (1.5 times the elements asked on the §4.3 block), so the zone is meshed again with
`a` scaled by the count it got over the count asked: then within about 10% of the count. `xv` the vertices (the
particles), `tri` 3 × elements, `zone` each element's zone (its centroid's, `zone_at`), `spacing` each particle's: the
smallest `h` of the zones around it (what the remesh keeps, `remesh!`). Interfaces between zones and the zones'
outlines are edges of the mesh. The area rule and the angle are a stated choice; the insertion order is seeded, so the
mesh is reproducible.
"""
function triangulate_zones(D::Discretization)
    space = D.continuum.space
    p   = PFEMDraw.partition(space.L, space.zones; background=false)
    isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
    zs  = zone_sizes(D, p)
    hz  = zs.h
    L   = space.L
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
            z = PFEMDraw.zone_at(space.zones, centroid(P, T))
            z == 0 && return false
            i, j, k = triangle_vertices(T)
            return abs((P[j][1] - P[i][1]) * (P[k][2] - P[i][2]) - (P[k][1] - P[i][1]) * (P[j][2] - P[i][2])) / 2 > amax[z]
        end
        cap = 10 * round(Int, sum(zs.N)) + 1000   # vertices: ~5 times what the counts asked need
        refine!(tri; min_angle=D.meshing.min_angle, custom_constraint=coarse, max_points=cap, rng=Random.Xoshiro(0))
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
