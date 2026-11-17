export TriMesh, rectangle_triangles, boundary_edges

"""
    TriMesh{T2,K}

A mesh of triangles of one element (`K<:AbstractTriangleElement`): FEMTools' node order, corners 1–3 anticlockwise, edge
nodes 4 (on 1–2), 5 (on 2–3), 6 (on 3–1), the bubble node 7 at the centroid, as many as the element has.

# Fields
- `x ::Vector{SVector{2,T2}}`: node coordinates [m], x then z (vertical): the `nv` vertices first (PFEM's particles),
  then the edge nodes (6- and 7-node elements), then the bubble nodes (7-node elements).
- `e2n ::Matrix{Int}`: the nodes of each element, local nodes in rows, elements in columns (FEMTools' `el2n`
  convention), `nodes_per_element × elements`.
- `nv ::Int`: the number of vertices.
- `element ::K`: the element (`get_elements`: `T3Element`, `T6Element`, `T6StraightElement`, `T7Element`,
  `T7StraightElement`).

# Constructors
- `TriMesh(xv, tri; element=T7Element())`: from vertex coordinates and triangles (3 × elements, vertex indices, either
  orientation); edge and bubble nodes are placed on straight edges and at the centroid.

# Examples
```julia
xv, tri = rectangle_triangles((8.0, 8.0), (16, 16))
mesh    = TriMesh(xv, tri; element=T7StraightElement())
```
"""
struct TriMesh{T2,K<:AbstractTriangleElement}
    x       ::Vector{SVector{2,T2}}
    e2n     ::Matrix{Int}
    nv      ::Int
    element ::K
end

function TriMesh(xv::Vector{SVector{2,T2}}, tri::AbstractMatrix{<:Integer}; element::AbstractTriangleElement=T7Element()) where {T2}
    size(tri, 1) == 3 || throw(ArgumentError("tri must be 3 × elements, got $(size(tri))"))
    nv, ne = length(xv), size(tri, 2)
    NN     = nodes_per_element(element)
    x      = copy(xv)
    e2n    = zeros(Int, NN, ne)
    edges  = Dict{Tuple{Int,Int},Int}()
    for e ∈ 1:ne
        a, b, c = tri[1, e], tri[2, e], tri[3, e]
        area2 = cross2(xv[b] - xv[a], xv[c] - xv[a])
        area2 == 0 && throw(ArgumentError("element $e is degenerate"))
        area2 < 0 && ((b, c) = (c, b))                    # anticlockwise, as the reference triangle
        e2n[1, e], e2n[2, e], e2n[3, e] = a, b, c
        NN ≥ 6 || continue
        for (k, (i, j)) ∈ enumerate(((a, b), (b, c), (c, a)))
            key = minmax(i, j)
            id  = get!(edges, key) do
                push!(x, (xv[i] + xv[j]) / 2)
                length(x)
            end
            e2n[3 + k, e] = id
        end
    end
    if NN == 7
        for e ∈ 1:ne
            push!(x, (x[e2n[1, e]] + x[e2n[2, e]] + x[e2n[3, e]]) / 3)
            e2n[7, e] = length(x)
        end
    end
    return TriMesh(x, e2n, nv, element)
end

"""
    straighten!(mesh) -> mesh

For an element with straight edges (`is_straight`), its edge nodes put back at the midpoints of the corners and its
bubble node at the centroid, after the nodes moved by a displacement; nothing for the others.

Our extension: Popov et al. (2025, §3.7) keep the edges straight on a mesh that does not follow the material; here the
mesh moves with it (updated Lagrangian), so each step's quadratic displacement is straightened away. The geometry of a
straight element comes from its corners only, so the next step's reference is the straight triangle while the step
balanced the curved one: it starts slightly out of balance, by an amount that grows with the curvature. Measured on
the elastic §4.3 block (h = 1 m, one step, `dump/audit/straighten.jl`): ‖r‖/‖fᵉˣᵗ‖ at the next step's start 8e-4 after
g = 2 and 4e-3 after g = 10 (T7, curved: 1e-9, the solver's tolerance).
"""
function straighten!(mesh::TriMesh)
    is_straight(mesh.element) || return mesh
    NN = nodes_per_element(mesh.element)
    x, n = mesh.x, mesh.e2n
    for e ∈ axes(n, 2)
        if NN ≥ 6
            x[n[4, e]] = (x[n[1, e]] + x[n[2, e]]) / 2
            x[n[5, e]] = (x[n[2, e]] + x[n[3, e]]) / 2
            x[n[6, e]] = (x[n[3, e]] + x[n[1, e]]) / 2
        end
        NN == 7 && (x[n[7, e]] = (x[n[1, e]] + x[n[2, e]] + x[n[3, e]]) / 3)
    end
    return mesh
end

@inline function cross2(u::SVector{2}, v::SVector{2})
    return u[1] * v[2] - u[2] * v[1]
end

"""
    rectangle_triangles(L, nel) -> (xv, tri)

Vertices on a regular grid over `[0, L[1]] × [0, L[2]]` with `nel` cells per axis, each cell split into two triangles
along a diagonal that alternates from cell to cell (a checkerboard), so that the mesh has no preferred direction.
"""
function rectangle_triangles(L::NTuple{2,Real}, nel::NTuple{2,Int})
    nx, nz = nel
    hx, hz = L[1] / nx, L[2] / nz
    function id(i, k)
        return k * (nx + 1) + i + 1
    end
    xv  = [SVector(i * hx, k * hz) for k ∈ 0:nz for i ∈ 0:nx]
    tri = zeros(Int, 3, 2nx * nz)
    e   = 0
    for k ∈ 0:nz-1, i ∈ 0:nx-1
        p1, p2, p3, p4 = id(i, k), id(i + 1, k), id(i + 1, k + 1), id(i, k + 1)
        if iseven(i + k)
            tri[:, e + 1] = [p1, p2, p3]
            tri[:, e + 2] = [p1, p3, p4]
        else
            tri[:, e + 1] = [p1, p2, p4]
            tri[:, e + 2] = [p2, p3, p4]
        end
        e += 2
    end
    return xv, tri
end

"""
    boundary_edges(mesh) -> Vector{NTuple{2,Int}}

The edges between corners that belong to one element only (the boundary), as vertex pairs in the element's
anticlockwise order (`boundary_slots`).
"""
function boundary_edges(mesh::TriMesh)
    return [(a, b) for (_, _, a, b) ∈ boundary_slots(mesh)]
end

# the boundary edges as `(e, k, a, b)`: the element `e` holding the edge, its edge `k` (1: corners 1–2, 2: 2–3, 3: 3–1;
# its edge node `3 + k`), its corners `a`, `b` in the element's anticlockwise order; element by element. What
# `boundary_edges` and the tractions' consistent forces (`traction_forces!`) read (until 2026-11-17 each counted the
# edges itself)
function boundary_slots(mesh::TriMesh)
    cnt = Dict{NTuple{2,Int},Int}()
    for e ∈ axes(mesh.e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        k = minmax(mesh.e2n[i, e], mesh.e2n[j, e])
        cnt[k] = get(cnt, k, 0) + 1
    end
    out = NTuple{4,Int}[]
    for e ∈ axes(mesh.e2n, 2), (k, (i, j)) ∈ enumerate(((1, 2), (2, 3), (3, 1)))
        a, b = mesh.e2n[i, e], mesh.e2n[j, e]
        cnt[minmax(a, b)] == 1 && push!(out, (e, k, a, b))
    end
    return out
end
