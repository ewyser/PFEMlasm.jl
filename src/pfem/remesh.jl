export min_angle, remesh!

"""
    min_angle(mesh) -> T2

The smallest corner angle of any element's straight triangle (its vertices) [°], negative if an element is inverted.
It is ESPFEM2D's remeshing criterion (`mesh/mesh_quality.m`, Zhang et al. 2024): remesh when it falls below a
threshold (20° there).
"""
function min_angle(mesh::TriMesh{T2}) where {T2}
    θ = T2(180.0)
    for e ∈ axes(mesh.e2n, 2)
        a, b, c = mesh.x[mesh.e2n[1, e]], mesh.x[mesh.e2n[2, e]], mesh.x[mesh.e2n[3, e]]
        A2 = cross2(b - a, c - a)
        A2 ≤ 0 && return -one(T2)
        la, lb, lc = norm(b - c), norm(c - a), norm(a - b)
        θ  = min(θ, asind(min(one(T2), A2 / (lb * lc))), asind(min(one(T2), A2 / (lc * la))), asind(min(one(T2), A2 / (la * lb))))
    end
    return θ
end

"""
    alpha_triangles(xv, α, h) -> Matrix{Int}

The alpha shape of the points `xv`: their Delaunay triangulation (DelaunayTriangulation.jl) without the triangles whose
circumradius exceeds `α h`. `h` is the particles' spacing, one value or one per point (then the mean of the triangle's
three). Returns the triangles, 3 × triangles, anticlockwise. The alpha shape recovers the discretum's outline from its
particles, as PFEM does (Zhang, Sloan & Oñate 2018, Fig 4; ESPFEM2D's `mesh/mesh_alpha_shape.m`; after Edelsbrunner &
Mücke 1994, not yet in `reference/library/`). The circumradius test is Cremonesi et al.'s scheme as Zhang et al.
(2013, Comput Geotech 54:133, §2.1) describe it.

`remesh!`'s `α = 1.2` is a stated choice. Zhang et al. (2013) show it in their illustration (§2.1.1, Fig 3: 0.9–1.3
gives the expected boundaries, above 1.3 separate groups of points merge), but found 1.4–1.6 right for their own
static and dynamic problems (Oñate et al.: 1.3–1.5). With 1.5 (ESPFEM2D's), a remesh of a drawn slope bridged a
concave kink of its free surface with a new triangle (0.07 m² added, its state extrapolated). Here `h` is each zone's
element size, not a mean particle distance, so the values are not directly comparable.

The insertion order's random generator is seeded, so a remesh is reproducible: where four particles lie on a circle (a
regular grid) either diagonal is Delaunay, and an unseeded run picked one at random (the §4.3 block remeshed every step
varied by 2e-5 between runs).
"""
function alpha_triangles(xv::Vector{SVector{2,T2}}, α::Real, h::Union{Real,AbstractVector}) where {T2}
    tri  = triangulate([(p[1], p[2]) for p ∈ xv]; rng=Random.Xoshiro(0))   # seeded: reproducible (see above)
    keep = NTuple{3,Int}[]
    for T ∈ each_solid_triangle(tri)
        i, j, k = triangle_vertices(T)
        a, b, c = xv[i], xv[j], xv[k]
        A2 = cross2(b - a, c - a)
        A2 > 0 || continue
        R  = norm(b - c) * norm(c - a) * norm(a - b) / (2A2)  # abc / (4 area)
        hT = h isa Real ? h : (h[i] + h[j] + h[k]) / 3
        R ≤ α * hT && push!(keep, (i, j, k))
    end
    return [keep[e][r] for r ∈ 1:3, e ∈ eachindex(keep)]
end

"""
    body_mass(D) -> T2

The body's mass `∫ ρ₀/J dΩ` over the current mesh [kg/m] (`reference_density`). The solve conserves it; a remesh
changes it only through the alpha shape (area added or removed) and the state's mapping.
"""
function body_mass(D)
    geo = FiniteElements(D.mesh)
    return sum(geo.dΩ .* reference_density(D) ./ D.state.J)
end

"""
    remesh!(D; conditions=standing(D), α=1.2, h=D.particles.spacing, smooth=0.2, rmin=0.5, lmax=1.5) -> D

Rebuilds the mesh of `D` from its particles (the vertices, `D.mesh.x[1:nv]`) and carries the state over. `h` is the
particles' spacing, one value or one per particle (`D.particles.spacing`, each zone's element size from `case_mesh`).
Each threshold takes the mean `h` of the particles concerned, so zones meshed at different sizes keep their sizes.

1. A vertex closer than `smooth h` to another is smoothed (Laplacian, ESPFEM2D's `mesh/mesh_lap_smoothing.m`,
   threshold 0.2; 0 = off).
2. Of two vertices joined by an edge shorter than `rmin h`, the one with fewer held components (`vertex_held`) is
   removed.
3. A vertex is added at the midpoint of every edge of the old mesh longer than `lmax h`.
4. The particles are triangulated (`alpha_triangles`). Edges still longer than `lmax h` are split the same way and the
   triangulation is redone. Particles left in no triangle are dropped (`detached!`).
5. The new edge and bubble nodes are made (`TriMesh`), the state is carried over, and the held components' velocities
   are set to zero (`node_fixed`).

An added particle takes the mean of its edge's ends for every particle field (`particle_fields`: the displacement,
the spacing, the temperature, the pore pressure) and belongs to the places both ends are in.

Steps 2 to 4 keep the spacing near `h` as the body deforms: without them, Delaunay on the §4.3 block's squashed and
stretched particles left 9° triangles that inverted under any load increment. Step 3 splits the old mesh's edges
before the alpha shape, which assumes a spacing near `h`. Splitting only the edges of the triangles it kept missed a
stretched edge whose triangle it dropped, and cut a notch into the body under a shear band (a drawn slope: every step
after the remesh inverted an element). Removing and adding particles is PFEM practice (Oñate, Idelsohn et al.); the
thresholds are a stated choice until their procedure is in `reference/library/`.

The quadrature-point state is carried over by the unique element method (UEM) as Zhang et al. (2017, §5, after Hu &
Randolph 1998, not in `reference/library/`) describe it: (a) the old mesh is moved by the displacement, (b) the old
element containing each new quadrature point is found, (c) its state is interpolated from that element. How (c)
interpolates is Hu & Randolph's, so here a stated choice (`map_state`):
- an element whose three vertices formed an old element keeps that element's state and, if isoparametric, its edge
  and bubble nodes, so nothing changes where the triangulation does not;
- an edge that existed keeps its node's position (isoparametric elements; a straight element's are at the midpoints);
- a new element's quadrature points take, field by field, a linear least-squares fit (`p1_fit`) over the quadrature
  points of the old element containing the point (at the free surface, the one it lies most inside). The fit is exact
  for T3's linear fields; for the 6- and 7-point elements it drops the quadratic part, a smoothing at each remesh.
  Projecting every field onto the vertices instead (lumped L2) left 0.56‖fᵉˣᵗ‖ out of balance after a remesh that
  changed nothing (the §4.3 block at g = 7.5).

The fields carried are the elastic strain, the Kirchhoff stress, the plastic strain and `J`. The properties are the
nearest old point's. The nodes' displacements and velocities are interpolated (`remesh_displacement`,
`remesh_velocity`).
"""
function remesh!(D; conditions::Conditions=standing(D), α::Real=1.2, h=D.particles.spacing, smooth::Real=0.2,
                 rmin::Real=0.5, lmax::Real=1.5)
    T2   = eltype(eltype(D.mesh.x))
    old  = D.mesh
    geo  = FiniteElements(old)
    ix   = old_mesh_index(old)
    fits = Vector{Tuple{SMatrix{3,16,T2,48},SVector{2,T2}}}(undef, size(old.e2n, 2))   # 3 × 16 coefficients about
    Threads.@threads for e ∈ axes(old.e2n, 2)                                            # the element's centroid
        fits[e] = p1_fit(geo, e, state_fields(D, geo, e))
    end
    P, ids = resample_particles(D, h, conditions; smooth, rmin, lmax)   # steps 1–3
    P, ids, tri = retriangulate!(P, ids, α, lmax)           # step 4
    mesh, same, from = new_mesh(old, P.x, tri, ids, ix)     # step 5: the nodes
    unbend_inverted!(mesh, from)
    state, src = map_state(D, geo, fits, mesh, same, ids, ix.around)
    u = remesh_displacement(D, old, mesh, ids, ix.around, P.u, from)
    v = remesh_velocity(D, old, mesh, ids, ix.around)
    D.mesh, D.state, D.properties = mesh, state, Properties(D.properties, src)
    D.particles  = Particles(P.h, P.member, D.particles.places)
    D.unknowns   = map((k, U) -> k === :u ? MechanicalUnknown(u, v) : getfield(P, k),
                       keys(D.unknowns), values(D.unknowns)) |> NamedTuple{keys(D.unknowns)}
    fixed = node_fixed(D, conditions)
    D.unknowns.u.v .= [v[n] .* .!fixed[n] for n ∈ eachindex(v)]
    return D
end

# the old mesh's indexes: its elements by vertex set, its edge nodes by vertex pair, the elements around each vertex
function old_mesh_index(old::TriMesh)
    byset  = Dict{NTuple{3,Int},Int}()
    edge   = Dict{Tuple{Int,Int},Int}()
    around = [Int[] for _ ∈ 1:old.nv]
    for e ∈ axes(old.e2n, 2)
        a, b, c = old.e2n[1, e], old.e2n[2, e], old.e2n[3, e]
        byset[Tuple(sort(SVector(a, b, c)))] = e
        if size(old.e2n, 1) ≥ 6
            edge[minmax(a, b)], edge[minmax(b, c)], edge[minmax(c, a)] = old.e2n[4, e], old.e2n[5, e], old.e2n[6, e]
        end
        push!(around[a], e); push!(around[b], e); push!(around[c], e)
    end
    return (; byset, edge, around)
end

# what follows the particles through a remesh, one vector each: positions, displacement, spacing, places, and the
# temperature and pore pressure if the discretum has them. A new particle field is added here
function particle_fields(D, xv, hv)
    f = (; x=xv, u=D.unknowns.u.u[1:D.mesh.nv], h=hv, member=D.particles.member)
    for (k, U) ∈ pairs(D.unknowns)                        # the unknowns at the vertices, by their field's name
        k === :u || (f = merge(f, NamedTuple{(k,)}((U,))))
    end
    return f
end

# a particle added at the midpoint of particles a and b: each field the mean of theirs, its places (bits) those both
# are in
@inline function midpoint_value(x::UInt64, y::UInt64)
    return x & y
end
@inline function midpoint_value(x, y)
    return (x + y) / 2
end
function add_midpoint!(P, ids, a::Int, b::Int)
    foreach(f -> push!(f, midpoint_value(f[a], f[b])), P)
    push!(ids, 0)
    return P
end

# steps 1–3: the particles smoothed, those too close to another dropped, the old mesh's stretched edges split; the
# particles' fields and `ids` (new particle k is old vertex ids[k], 0 for an added one)
function resample_particles(D, h, c::Conditions; smooth, rmin, lmax)
    T2  = eltype(eltype(D.mesh.x))
    old = D.mesh
    nv  = old.nv
    xv  = old.x[1:nv]
    hv  = h isa Real ? fill(T2(h), nv) : T2.(h)
    length(hv) == nv && all(>(0), hv) || throw(ArgumentError("remesh!: h must be positive, one value or one per particle ($nv)"))
    if smooth > 0                                         # 1.
        laplacian_smooth!(xv, old, T2(smooth) .* hv, vertex_held(D, c, xv))
    end
    keep = trues(nv)                                      # 2. too close: drop one
    pv   = vertex_held(D, c, xv)
    for e ∈ axes(old.e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = old.e2n[i, e], old.e2n[j, e]
        keep[a] && keep[b] && norm(xv[a] - xv[b]) < rmin * (hv[a] + hv[b]) / 2 || continue
        keep[count(pv[a]) ≥ count(pv[b]) ? b : a] = false
    end
    ids = findall(keep)
    P   = map(f -> f[ids], particle_fields(D, xv, hv))
    k   = zeros(Int, nv)                                  # old vertex → new
    k[ids] .= eachindex(ids)
    long = Set{Tuple{Int,Int}}()                          # 3. the old mesh's stretched edges: split
    for e ∈ axes(old.e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = k[old.e2n[i, e]], k[old.e2n[j, e]]
        a > 0 && b > 0 && norm(P.x[a] - P.x[b]) > lmax * (P.h[a] + P.h[b]) / 2 && push!(long, minmax(a, b))
    end
    for (a, b) ∈ long
        add_midpoint!(P, ids, a, b)
    end
    return P, ids
end

# step 4: the alpha-shape triangulation of the particles, its edges still longer than `lmax·h` split and the
# triangulation redone; the particles then in no triangle dropped (`detached!`). Returns the triangles and `P`, `ids`
# without the dropped particles
function retriangulate!(P, ids, α, lmax)
    tri  = alpha_triangles(P.x, α, P.h)
    mids = Dict{Tuple{Int,Int},Nothing}()
    for e ∈ axes(tri, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = tri[i, e], tri[j, e]
        norm(P.x[a] - P.x[b]) > lmax * (P.h[a] + P.h[b]) / 2 && (mids[minmax(a, b)] = nothing)
    end
    if !isempty(mids)
        for (a, b) ∈ keys(mids)
            add_midpoint!(P, ids, a, b)
        end
        tri = alpha_triangles(P.x, α, P.h)
    end
    return detached!(P, ids, tri)
end

# drops the particles the alpha shape leaves in no triangle: detached from the body (ejected, or the midpoint of a
# stretched edge the alpha shape then cut), a free particle as PFEM treats one (Oñate et al.). It belongs to no element,
# so it carries no mass, stress or stiffness: kept, it was a node with a zero Jacobi diagonal, and every later
# relaxation stopped at once (`λmax` 0/0). Its fields go with it; the triangles are renumbered
function detached!(P, ids, tri)
    used = falses(length(P.x))
    used[vec(tri)] .= true
    all(used) && return P, ids, tri
    keep = findall(used)
    @info "remesh!: $(length(used) - length(keep)) particle(s) in no element dropped (detached from the body)"
    k = zeros(Int, length(used))
    k[keep] .= eachindex(keep)
    return map(f -> f[keep], P), ids[keep], k[tri]
end

# step 5: the new mesh, the positions of the edge and bubble nodes that existed kept (isoparametric elements), for
# each new element the old one with the same vertices (0 if none), and for each new node the old node it is (0 if none:
# a vertex is `ids`', an edge or bubble node one kept here)
function new_mesh(old::TriMesh, xk, tri, ids, ix)
    mesh   = TriMesh(xk, tri; element=old.element)
    curved = !is_straight(old.element)                    # a straight element's nodes stay on its edges
    NN     = nodes_per_element(old.element)
    same   = zeros(Int, size(tri, 2))
    from   = zeros(Int, length(mesh.x))
    for e ∈ eachindex(same)
        a, b, c = ids[mesh.e2n[1, e]], ids[mesh.e2n[2, e]], ids[mesh.e2n[3, e]]
        for (k, (i, j)) ∈ enumerate(((a, b), (b, c), (c, a)))
            if NN ≥ 6 && curved && i > 0 && j > 0 && haskey(ix.edge, minmax(i, j))
                n, no = mesh.e2n[3 + k, e], ix.edge[minmax(i, j)]
                mesh.x[n], from[n] = old.x[no], no
            end
        end
        same[e] = a > 0 && b > 0 && c > 0 ? get(ix.byset, Tuple(sort(SVector(a, b, c))), 0) : 0
        if curved && NN == 7 && same[e] > 0
            n, no = mesh.e2n[7, e], old.e2n[7, same[e]]
            mesh.x[n], from[n] = old.x[no], no
        end
    end
    return mesh, same, from
end

# an element that a kept curved edge inverts (the edge bulging into a thinner triangle than the one it bulged into
# before; Sutcliffe et al.'s §4.3 block at g ≈ 9) made straight: its edge nodes back at the midpoints, its bubble node
# at the centroid, their displacements then interpolated as a new node's (`from` 0). Repeated until no element is
# inverted: a straight element on the triangulation's vertices has a positive area, and each pass straightens at least
# one more element. A stated choice: the least change that keeps every element valid.
function unbend_inverted!(mesh::TriMesh, from)
    NN = nodes_per_element(mesh.element)
    (NN ≥ 6 && !is_straight(mesh.element)) || return mesh
    x, n = mesh.x, mesh.e2n
    for _ ∈ axes(n, 2)
        bad = inverted_elements(mesh)
        isempty(bad) && break
        for e ∈ bad
            for (k, (i, j)) ∈ enumerate(((1, 2), (2, 3), (3, 1)))
                x[n[3 + k, e]], from[n[3 + k, e]] = (x[n[i, e]] + x[n[j, e]]) / 2, 0
            end
            NN == 7 && ((x[n[7, e]], from[n[7, e]]) = ((x[n[1, e]] + x[n[2, e]] + x[n[3, e]]) / 3, 0))
        end
    end
    return mesh
end

# the old element around the new element `e`'s vertices (`around` the old ones) that the point `x` lies most inside
function containing_element(old::TriMesh, mesh::TriMesh, ids, around, e::Int, x)
    cand = unique(vcat((ids[k] > 0 ? around[ids[k]] : Int[] for k ∈ mesh.e2n[1:3, e])...))
    isempty(cand) && (cand = collect(axes(old.e2n, 2)))   # vertices no old element held
    return cand[argmax([inside(old, k, x) for k ∈ cand])]
end

# the quadrature-point state on the new mesh (UEM): an element that existed keeps its points' state, a new element's
# points take the fit (`fits`) of the old element containing them. Also returns, per new point, the old point its
# properties come from (`src`)
function map_state(D, geo::FiniteElements{T2,NN0,NQ}, fits, mesh, same, ids, around) where {T2,NN0,NQ}
    old  = D.mesh
    ne   = size(mesh.e2n, 2)
    ngeo = FiniteElements(mesh)
    ϵ    = Matrix{eltype(D.state.ϵ)}(undef, NQ, ne)
    τ    = Matrix{KirchhoffStress{T2}}(undef, NQ, ne)
    ϵp, J = (Matrix{T2}(undef, NQ, ne) for _ ∈ 1:2)
    src  = Matrix{Tuple{Int,Int}}(undef, NQ, ne)           # the old point each new one's properties come from
    Threads.@threads for e ∈ 1:ne                        # each new element's points, in parallel
        eo = same[e]
        if eo > 0                                         # the same element: its state, point by point (its
            for q ∈ 1:NQ                                  # vertices may be listed in another order: match by position)
                qo = argmin([norm(geo.xq[k, eo] - ngeo.xq[q, e]) for k ∈ 1:NQ])
                ϵ[q, e], τ[q, e], ϵp[q, e], J[q, e] = D.state.ϵ[qo, eo], D.state.τ[qo, eo], D.state.ϵp[qo, eo], D.state.J[qo, eo]
                src[q, e] = (qo, eo)
            end
            continue
        end
        for q ∈ 1:NQ
            x  = ngeo.xq[q, e]
            eo = containing_element(old, mesh, ids, around, e, x)
            C, xc = fits[eo]
            f  = C' * SVector(one(T2), x[1] - xc[1], x[2] - xc[2])
            ϵ[q, e]  = eltype(D.state.ϵ)(f[1], trace_free(f[SVector(2, 3, 4, 5, 6, 7)]))
            τ[q, e]  = KirchhoffStress(f[8], trace_free(f[SVector(9, 10, 11, 12, 13, 14)]))
            ϵp[q, e], J[q, e] = max(f[15], zero(T2)), f[16]
            src[q, e] = (argmin([norm(geo.xq[k, eo] - x) for k ∈ 1:NQ]), eo)   # the nearest old point's properties,
                                                          # not fitted, so a field varying point by point keeps its
                                                          # values (as a material point carries its own)
        end
    end
    return State(ϵ, τ, ϵp, J), src
end

# each new node's velocity: a kept particle keeps its own; an added vertex, an edge or a bubble node takes the old
# field at its position (`interpolate_nodes!`). The nodal counterpart of the UEM's step (c) (Zhang et al. 2017, §5:
# "similar steps apply for mapping variables at mesh nodes"); a rigid motion (a linear field) is carried exactly
function remesh_velocity(D, old::TriMesh{T2}, mesh::TriMesh{T2}, ids, around) where {T2}
    v = zeros(SVector{2,T2}, length(mesh.x))
    any(!iszero, D.unknowns.u.v) || return v
    for k ∈ 1:mesh.nv                                     # particles keep theirs
        ids[k] > 0 && (v[k] = D.unknowns.u.v[ids[k]])
    end
    return interpolate_nodes!(v, D.unknowns.u.v, old, mesh, ids, around, n -> n ≤ mesh.nv && ids[n] > 0)
end

# each new node's total displacement: a particle's (`P.u`, an added one its edge's ends' mean); an edge or bubble node
# kept from the old mesh (`from`) its own; any other node the old field at its position (`interpolate_nodes!`). So
# `x − u` stays each node's initial position, which `initial_zones` reads, and a rigid motion is carried exactly
function remesh_displacement(D, old::TriMesh{T2}, mesh::TriMesh{T2}, ids, around, uv, from) where {T2}
    u = zeros(SVector{2,T2}, length(mesh.x))
    u[1:mesh.nv] .= uv
    for n ∈ mesh.nv+1:length(mesh.x)
        from[n] > 0 && (u[n] = D.unknowns.u.u[from[n]])
    end
    return interpolate_nodes!(u, D.unknowns.u.u, old, mesh, ids, around, n -> n ≤ mesh.nv || from[n] > 0)
end

# the new nodes not `given(n)` take the old nodal field `f` at their position, interpolated in the old element
# containing it (found from the first new element listing the node). The shape functions are evaluated at the
# reference coordinates of the straight triangle: exact for a straight element, the curvature neglected for a curved one
function interpolate_nodes!(v, f, old::TriMesh{T2}, mesh::TriMesh{T2}, ids, around, given) where {T2}
    ref   = ReferenceElement(shape_element(old.element, T2))
    NN    = nodes_per_element(old.element)
    owner = zeros(Int, length(mesh.x))
    for e ∈ axes(mesh.e2n, 2), a ∈ 1:size(mesh.e2n, 1)
        n = mesh.e2n[a, e]
        given(n) || owner[n] > 0 || (owner[n] = e)
    end
    Threads.@threads for n ∈ eachindex(owner)
        e = owner[n]
        e > 0 || continue
        x    = mesh.x[n]
        eo   = containing_element(old, mesh, ids, around, e, x)
        p, q, r = old.x[old.e2n[1, eo]], old.x[old.e2n[2, eo]], old.x[old.e2n[3, eo]]
        ξη   = SMatrix{2,2,T2}(hcat(q - p, r - p)) \ (x - p)
        N    = eval_shape_function(ref, (ξη[1], ξη[2]))
        v[n] = sum(N[b] * f[old.e2n[b, eo]] for b ∈ 1:NN)
    end
    return v
end

# an element's 16 quadrature-point fields, `NQ × 16`: the elastic strain (vol, dev), the Kirchhoff stress (p, dev), ϵp,
# J; what a remesh fits (the density is derived, `reference_density`)
function state_fields(D, ::FiniteElements{T2,NN,NQ}, e::Int) where {T2,NN,NQ}
    return hcat(ntuple(q -> vcat(SVector(D.state.ϵ[q, e].vol), D.state.ϵ[q, e].dev, SVector(D.state.τ[q, e].p), D.state.τ[q, e].dev,
                                 SVector(D.state.ϵp[q, e], D.state.J[q, e])), Val(NQ))...)'
end

# how far inside old element `e`'s straight triangle the point is: its smallest barycentric coordinate
function inside(mesh::TriMesh, e::Int, x)
    a, b, c = mesh.x[mesh.e2n[1, e]], mesh.x[mesh.e2n[2, e]], mesh.x[mesh.e2n[3, e]]
    A2 = cross2(b - a, c - a)
    return min(cross2(b - x, c - x), cross2(c - x, a - x), cross2(a - x, b - x)) / A2
end

# a Voigt deviator made exactly trace-free again (an interpolation of trace-free ones is, up to round-off)
@inline function trace_free(d::SVector{6,T2}) where {T2}
    m = (d[1] + d[2] + d[3]) / 3
    return SVector(d[1] - m, d[2] - m, d[3] - m, d[4], d[5], d[6])
end

# move a vertex closer than its `dmin` to another one to the mean of its neighbours (its `held` components kept:
# `vertex_held`)
function laplacian_smooth!(xv, mesh::TriMesh, dmin, held)
    nv  = length(xv)
    nbr = [Int[] for _ ∈ 1:nv]
    for e ∈ axes(mesh.e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = mesh.e2n[i, e], mesh.e2n[j, e]
        push!(nbr[a], b); push!(nbr[b], a)
    end
    for i ∈ 1:nv
        isempty(nbr[i]) && continue
        minimum(j -> norm(xv[j] - xv[i]), nbr[i]) < dmin[i] || continue
        c  = sum(xv[j] for j ∈ unique(nbr[i])) / length(unique(nbr[i]))
        fx = held[i]
        xv[i] = SVector(fx[1] ? xv[i][1] : c[1], fx[2] ? xv[i][2] : c[2])
    end
    return xv
end
