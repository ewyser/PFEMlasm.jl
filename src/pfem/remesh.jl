export min_angle, alpha_triangles, remesh!, body_mass

"""
    min_angle(mesh) -> T2

The smallest corner angle of any element's straight triangle (its vertices), in degrees; negative if one is inverted.
ESPFEM2D's remeshing criterion (`mesh/mesh_quality.m`, Zhang et al. 2024): remesh when it falls below a threshold
(20° there).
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

The Delaunay triangulation of the points `xv` (DelaunayTriangulation.jl), without the triangles whose circumradius
exceeds `α·h` (`h` the particles' spacing, one value or one per point: then the mean of the triangle's three): the alpha shape that recovers the body's outline from its
particles, as PFEM does (Zhang, Sloan & Oñate 2018, Fig 4; ESPFEM2D's `mesh/mesh_alpha_shape.m`; after
Edelsbrunner & Mücke 1994, not yet in `refs/`); the circumradius test is Cremonesi et al.'s scheme as Zhang et al.
(2013, Comput Geotech 54:133, §2.1) describe it. `remesh!`'s `α = 1.2` is a stated choice: Zhang et al. show it in their
illustration (§2.1.1, Fig 3: 0.9–1.3 gives the boundaries expected, above 1.3 separate groups of points merge), but for
their own static and dynamic problems they found 1.4–1.6 appropriate (Oñate et al.: 1.3–1.5). Chosen because with 1.5
(ESPFEM2D's) a remesh of the user's drawn slope bridged a concave kink of its free surface with a new triangle
(0.07 m² added, its state extrapolated); with its spacing `h` from each zone's element size here, not a mean particle
distance, the values are not directly comparable. 3 × triangles,
anticlockwise. The insertion order's random generator
is seeded, so that a remesh is reproducible: where four particles lie on a circle (a regular grid) either diagonal is
Delaunay, and an unseeded run picked one at random (the §4.3 block remeshed every step varied by 2e-5 between runs).
"""
function alpha_triangles(xv::Vector{SVector{2,T2}}, α::Real, h::Union{Real,AbstractVector}) where {T2}
    tri  = triangulate([(p[1], p[2]) for p ∈ xv]; rng=Random.Xoshiro(0))   # seeded: cocircular points (a square
                                                                          # grid) have two Delaunay diagonals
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
    body_mass(B) -> T2

`∫ ρ₀/J dΩ` over the current mesh [kg/m]: conserved by the solve, changed by a remesh only through the alpha shape (area
added or removed) and the state's mapping.
"""
function body_mass(B)
    geo = Geometry(B.mesh)
    return sum(geo.dΩ .* B.ρ₀ ./ B.J)
end

"""
    remesh!(B; α=1.2, h=B.spacing, smooth=0.2, rmin=0.5, lmax=1.5) -> B

Rebuild `B`'s mesh from its particles (the vertices, `B.mesh.x[1:nv]`), with `h` their spacing: one value, or one per
particle (`B.spacing`, a zone's element size from `case_mesh`), where every threshold below takes the mean of the
particles concerned, so that zones meshed at different sizes keep them; `B.spacing` follows the particles (an added one
takes the mean of its edge's):
1. optional Laplacian smoothing of a vertex closer than `smooth·h` to another (ESPFEM2D's `mesh/mesh_lap_smoothing.m`,
   threshold 0.2; 0 = off);
2. one of two vertices joined by an edge shorter than `rmin·h` removed (the one with fewer fixed components, its
   position's and its groups');
3. a vertex added at the midpoint of every edge of the old mesh longer than `lmax·h` (both ends kept);
4. the alpha-shape Delaunay triangulation (`alpha_triangles`), then a vertex at the midpoint of every edge of it still
   longer than `lmax·h`, and the triangulation redone;
5. new edge and bubble nodes (`TriMesh`), the fixed components from their positions (`B.fixity`) and the particles'
   groups (`B.member`, which follow the particles as the spacing does: an added one belongs to the groups both its edge's ends
   are; `node_fixed`) and temperatures (`B.T`: an added one its edge's ends' mean), and the
   quadrature-point state carried over.

Steps 2 to 4 keep the particles' spacing near `h` as the body deforms: without them, Delaunay on the §4.3 block's
squashed and stretched particles left 9° triangles that inverted under any load increment. Step 3 splits the old mesh's
edges *before* the alpha shape, which assumes a spacing near `h`: splitting only the edges of the triangles it kept
missed a stretched edge whose triangle it dropped, a flat triangle inside the body (two base particles 0.94 m apart at
h = 0.5 m: circumradius 0.79 m > 0.75 m), and so cut a notch into the body, under a shear band (the user's drawn slope at
g = 8.75: out-of-balance 1.9‖fᵉˣᵗ‖ after the remesh, every later step inverted an element). Removing and adding
particles is PFEM practice (Oñate, Idelsohn et al.); the thresholds are a stated choice until their procedure is in
`refs/`. The state lives at the quadrature points, so particles carry only positions (and `u`, averaged for an added
one).

What is carried over: the unique element method (UEM) as Zhang et al. (2017, §5, after Hu & Randolph 1998, not in
`refs/`) describe it: (a) the old mesh moved by the displacement, (b) the old element containing each new quadrature
point found, (c) its state interpolated from that element. How (c) interpolates is Hu & Randolph's, so here a stated
choice:
- an element whose three vertices formed an old element keeps that element's state and, for an isoparametric element,
  its edge and bubble nodes' positions (curved edges included), so where the triangulation does not change nothing
  changes;
- an edge that existed keeps its node's position (isoparametric elements; a straight element's are at the midpoints);
- a new element's quadrature points take, field by field, the value of a linear least-squares fit (`p1_fit`) over the
  quadrature points of the old element containing the point (exact for T3's linear fields; for the 6- and 7-point
  elements it drops the field's quadratic part within the element, a smoothing at each remesh) (searched among the old elements around its vertices;
  the one it lies most inside when none contains it, at the free surface). A first version projected every field onto
  the vertices (lumped L2) and interpolated linearly: on the §4.3 block at g = 7.5 a remesh that changed nothing left
  an out-of-balance force of 0.56‖fᵉˣᵗ‖.

Carried: the elastic strain (`vol`, `dev`), the Kirchhoff stress (`p`, `dev`), the plastic strain, `J`, `ρ₀`, and the
constitutive model (the containing old element's). Vertices left in no triangle by the alpha shape keep their position
and take no part until a later remesh includes them.
"""
function remesh!(B; α::Real=1.2, h=B.spacing, smooth::Real=0.2, rmin::Real=0.5, lmax::Real=1.5)
    T2   = eltype(eltype(B.mesh.x))
    old  = B.mesh
    nv   = old.nv
    geo  = Geometry(old)
    NQ   = size(geo.dΩ, 1)
    neo  = size(old.e2n, 2)
    # the old mesh: elements by vertex set, edge nodes by vertex pair, elements around each vertex
    byset = Dict{NTuple{3,Int},Int}()
    edge  = Dict{Tuple{Int,Int},Int}()
    around = [Int[] for _ ∈ 1:nv]
    for e ∈ 1:neo
        a, b, c = old.e2n[1, e], old.e2n[2, e], old.e2n[3, e]
        byset[Tuple(sort(SVector(a, b, c)))] = e
        if size(old.e2n, 1) ≥ 6
            edge[minmax(a, b)], edge[minmax(b, c)], edge[minmax(c, a)] = old.e2n[4, e], old.e2n[5, e], old.e2n[6, e]
        end
        push!(around[a], e); push!(around[b], e); push!(around[c], e)
    end
    fits = Vector{Tuple{SMatrix{3,17,T2,51},SVector{2,T2}}}(undef, neo)   # 3 × 17 coefficients about the element's centroid
    Threads.@threads for e ∈ 1:neo
        fits[e] = p1_fit(geo, e, state_fields(B, geo, e))
    end
    mp    = B.mp                                          # a micropolar body: F, Fᵉ, Γ, Γᵖ, τ, ν (54 fields) alike
    mfits = mp === nothing ? nothing : Vector{Tuple{SMatrix{3,54,T2,162},SVector{2,T2}}}(undef, neo)
    if mp !== nothing
        Threads.@threads for e ∈ 1:neo
            mfits[e] = p1_fit(geo, e, micropolar_fields(mp, geo, e))
        end
    end
    xv = old.x[1:nv]
    hv = h isa Real ? fill(T2(h), nv) : T2.(h)
    length(hv) == nv && all(>(0), hv) || throw(ArgumentError("remesh!: h must be positive, one value or one per particle ($nv)"))
    if smooth > 0
        laplacian_smooth!(xv, old, T2(smooth) .* hv, vertex_held(B, xv))
    end
    keep = trues(nv)                                      # 2. too close: drop one
    pv   = vertex_held(B, xv)
    for e ∈ 1:neo, (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = old.e2n[i, e], old.e2n[j, e]
        keep[a] && keep[b] && norm(xv[a] - xv[b]) < rmin * (hv[a] + hv[b]) / 2 || continue
        keep[count(pv[a]) ≥ count(pv[b]) ? b : a] = false
    end
    ids = findall(keep)                                   # new vertex k is old vertex ids[k] (0: added)
    xk  = xv[ids]
    uk  = B.u[ids]
    hk  = hv[ids]
    mk  = B.member[ids]
    Tk  = B.T[ids]                                        # the temperature follows the particles
    pk  = B.pw[ids]                                       # the pore pressure follows the particles
    k   = zeros(Int, nv)                                  # old vertex → new
    k[ids] .= eachindex(ids)
    long = Set{Tuple{Int,Int}}()                          # 3. the old mesh's stretched edges: split
    for e ∈ 1:neo, (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = k[old.e2n[i, e]], k[old.e2n[j, e]]
        a > 0 && b > 0 && norm(xk[a] - xk[b]) > lmax * (hk[a] + hk[b]) / 2 && push!(long, minmax(a, b))
    end
    for (a, b) ∈ long
        push!(xk, (xk[a] + xk[b]) / 2); push!(uk, (uk[a] + uk[b]) / 2); push!(hk, (hk[a] + hk[b]) / 2); push!(ids, 0)
        push!(mk, mk[a] & mk[b]); push!(Tk, (Tk[a] + Tk[b]) / 2); push!(pk, (pk[a] + pk[b]) / 2)
    end
    tri = alpha_triangles(xk, α, hk)                      # 4.
    mids = Dict{Tuple{Int,Int},Nothing}()                 # still too long: split
    for e ∈ axes(tri, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = tri[i, e], tri[j, e]
        norm(xk[a] - xk[b]) > lmax * (hk[a] + hk[b]) / 2 && (mids[minmax(a, b)] = nothing)
    end
    if !isempty(mids)
        for (a, b) ∈ keys(mids)
            push!(xk, (xk[a] + xk[b]) / 2); push!(uk, (uk[a] + uk[b]) / 2); push!(hk, (hk[a] + hk[b]) / 2); push!(ids, 0)
            push!(mk, mk[a] & mk[b]); push!(Tk, (Tk[a] + Tk[b]) / 2); push!(pk, (pk[a] + pk[b]) / 2)
        end
        tri = alpha_triangles(xk, α, hk)
    end
    mesh = TriMesh(xk, tri; element=old.element)
    curved = !is_straight(old.element)            # a straight element's nodes stay on its edges
    NN   = nodes_per_element(old.element)
    ne   = size(tri, 2)
    same = zeros(Int, ne)                                 # the old element with the same vertices, or 0
    for e ∈ 1:ne                                          # positions of the edge and bubble nodes that existed
        a, b, c = ids[mesh.e2n[1, e]], ids[mesh.e2n[2, e]], ids[mesh.e2n[3, e]]
        for (k, (i, j)) ∈ enumerate(((a, b), (b, c), (c, a)))
            NN ≥ 6 && curved && i > 0 && j > 0 && haskey(edge, minmax(i, j)) && (mesh.x[mesh.e2n[3 + k, e]] = old.x[edge[minmax(i, j)]])
        end
        same[e] = a > 0 && b > 0 && c > 0 ? get(byset, Tuple(sort(SVector(a, b, c))), 0) : 0
        curved && NN == 7 && same[e] > 0 && (mesh.x[mesh.e2n[7, e]] = old.x[old.e2n[7, same[e]]])
    end
    ngeo = Geometry(mesh)
    ϵ    = Matrix{eltype(B.ϵ)}(undef, NQ, ne)
    τ    = Matrix{KirchhoffStress{T2}}(undef, NQ, ne)
    ϵp, J, ρ₀ = (Matrix{T2}(undef, NQ, ne) for _ ∈ 1:3)
    cmp  = Matrix{eltype(B.cmp)}(undef, NQ, ne)
    M3   = SMatrix{3,3,T2,9}
    mpF, mpFe, mpΓ, mpΓp, mpτ, mpν = (Matrix{M3}(undef, NQ, ne) for _ ∈ 1:6)
    Threads.@threads for e ∈ 1:ne                        # each new element's points, in parallel
        eo = same[e]
        if eo > 0                                         # the same element: its state, point by point (the
            for q ∈ 1:NQ                                  # vertices may be listed from another one: match by place)
                qo = argmin([norm(geo.xq[k, eo] - ngeo.xq[q, e]) for k ∈ 1:NQ])
                ϵ[q, e], τ[q, e], ϵp[q, e], J[q, e], ρ₀[q, e], cmp[q, e] = B.ϵ[qo, eo], B.τ[qo, eo], B.ϵp[qo, eo], B.J[qo, eo], B.ρ₀[qo, eo], B.cmp[qo, eo]
                if mp !== nothing
                    mpF[q, e], mpFe[q, e], mpΓ[q, e] = mp.F[qo, eo], mp.Fe[qo, eo], mp.Γ[qo, eo]
                    mpΓp[q, e], mpτ[q, e], mpν[q, e] = mp.Γp[qo, eo], mp.τ[qo, eo], mp.ν[qo, eo]
                end
            end
            continue
        end
        cand = unique(vcat((ids[k] > 0 ? around[ids[k]] : Int[] for k ∈ mesh.e2n[1:3, e])...))
        isempty(cand) && (cand = collect(1:neo))          # vertices no old element held
        for q ∈ 1:NQ
            x  = ngeo.xq[q, e]
            eo = cand[argmax([inside(old, k, x) for k ∈ cand])]
            C, xc = fits[eo]
            f  = C' * SVector(one(T2), x[1] - xc[1], x[2] - xc[2])   # not `v`: the function's later velocities
            ϵ[q, e]  = eltype(B.ϵ)(f[1], trace_free(f[SVector(2, 3, 4, 5, 6, 7)]))
            τ[q, e]  = KirchhoffStress(f[8], trace_free(f[SVector(9, 10, 11, 12, 13, 14)]))
            ϵp[q, e], J[q, e], ρ₀[q, e] = max(f[15], zero(T2)), f[16], f[17]
            cmp[q, e] = B.cmp[1, eo]
            if mp !== nothing
                Cm, xm = mfits[eo]
                g = Cm' * SVector(one(T2), x[1] - xm[1], x[2] - xm[2])
                mpF[q, e], mpFe[q, e], mpΓ[q, e] = M3(g[1:9]), M3(g[10:18]), M3(g[19:27])
                mpΓp[q, e], mpτ[q, e], mpν[q, e] = M3(g[28:36]), M3(g[37:45]), M3(g[46:54])
                τ[q, e]  = symmetric_stress(mpτ[q, e])
                J[q, e]  = det(mpF[q, e])
            end
        end
    end
    u = zeros(SVector{2,T2}, length(mesh.x))
    u[1:mesh.nv] .= uk
    v = remesh_velocity(B, old, mesh, ids, around)
    if mp !== nothing                                     # θ as the velocity: particles keep theirs, others the old
        θ    = nodal_transfer(mp.θ, old, mesh, ids, around)   # field at their position; a held θ stays with its particle
        held = falses(length(mesh.x))
        for k ∈ 1:mesh.nv
            ids[k] > 0 && (held[k] = mp.held[ids[k]])
        end
        B.mp = MicropolarState{T2}(θ, held, mpF, mpFe, mpΓ, mpΓp, mpτ, mpν)
    end
    B.mesh, B.ϵ, B.τ, B.ϵp, B.J, B.ρ₀, B.cmp = mesh, ϵ, τ, ϵp, J, ρ₀, cmp
    B.fixed  = node_fixed(mesh, B.fixity, mk, B.held; force=B.force)
    B.member = mk
    B.T      = Tk
    B.u     = u
    B.v     = [v[n] .* .!B.fixed[n] for n ∈ eachindex(v)]
    B.spacing = hk
    B.pw      = pk
    return B
end

# each new node's velocity: a particle (a kept vertex) keeps its own; an added vertex, an edge or a bubble node takes the
# old field at its position, interpolated in the old element containing it (its shape functions, at the reference
# coordinates of the straight triangle: exact for a straight element; for a curved one, the curvature neglected). The
# nodal counterpart of the UEM's step (c) (Zhang et al. 2017, §5: "similar steps apply for mapping variables at mesh
# nodes"); a rigid motion (a linear field) is carried exactly
function remesh_velocity(B, old::TriMesh{T2}, mesh::TriMesh{T2}, ids, around) where {T2}
    any(!iszero, B.v) || return zeros(SVector{2,T2}, length(mesh.x))
    return nodal_transfer(B.v, old, mesh, ids, around)
end

# a nodal field through a remesh (`remesh_velocity`'s rule, for any field: the velocity, a micropolar body's θ)
function nodal_transfer(f::AbstractVector{V}, old::TriMesh{T2}, mesh::TriMesh{T2}, ids, around) where {V,T2}
    v   = zeros(V, length(mesh.x))
    ref = ReferenceElement(shape_element(old.element, T2))
    NN  = nodes_per_element(old.element)
    for k ∈ 1:mesh.nv                                     # particles keep theirs
        ids[k] > 0 && (v[k] = f[ids[k]])
    end
    owner = zeros(Int, length(mesh.x))                    # the first new element listing a node interpolates it
    for e ∈ axes(mesh.e2n, 2), a ∈ 1:size(mesh.e2n, 1)
        n = mesh.e2n[a, e]
        (n ≤ mesh.nv && ids[n] > 0) || owner[n] > 0 || (owner[n] = e)
    end
    Threads.@threads for n ∈ eachindex(owner)
        e = owner[n]
        e > 0 || continue
        x    = mesh.x[n]
        cand = unique(vcat((ids[k] > 0 ? around[ids[k]] : Int[] for k ∈ mesh.e2n[1:3, e])...))
        isempty(cand) && (cand = collect(axes(old.e2n, 2)))
        eo   = cand[argmax([inside(old, c, x) for c ∈ cand])]
        p, q, r = old.x[old.e2n[1, eo]], old.x[old.e2n[2, eo]], old.x[old.e2n[3, eo]]
        ξη   = SMatrix{2,2,T2}(hcat(q - p, r - p)) \ (x - p)
        N    = eval_shape_function(ref, (ξη[1], ξη[2]))
        v[n] = sum(N[b] * f[old.e2n[b, eo]] for b ∈ 1:NN)
    end
    return v
end

# a micropolar element's 54 quadrature-point fields, `NQ × 54`: F, Fᵉ, Γ, Γᵖ, τ, ν (each 3×3, column-major)
function micropolar_fields(mp, ::Geometry{T2,NN,NQ}, e::Int) where {T2,NN,NQ}
    return hcat(ntuple(q -> vcat(vec(mp.F[q, e]), vec(mp.Fe[q, e]), vec(mp.Γ[q, e]), vec(mp.Γp[q, e]), vec(mp.τ[q, e]),
                                 vec(mp.ν[q, e])), Val(NQ))...)'
end

# an element's 17 quadrature-point fields, `NQ × 17`: the elastic strain (vol, dev), the Kirchhoff stress (p, dev), ϵp,
# J, ρ₀; what a remesh carries over
function state_fields(B, ::Geometry{T2,NN,NQ}, e::Int) where {T2,NN,NQ}
    return hcat(ntuple(q -> vcat(SVector(B.ϵ[q, e].vol), B.ϵ[q, e].dev, SVector(B.τ[q, e].p), B.τ[q, e].dev,
                                 SVector(B.ϵp[q, e], B.J[q, e], B.ρ₀[q, e])), Val(NQ))...)'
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
