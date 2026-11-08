export TriMesh, rectangle_triangles

"""
    TriMesh{T2}

A mesh of T7 triangles: FEMTools' `QuadraticElement{2,7}`, corners 1–3 anticlockwise, edge midpoints 4 (on 1–2), 5
(on 2–3), 6 (on 3–1), the bubble node 7 at the centroid (`shape_functions.jl`).

# Fields
- `x ::Vector{SVector{2,T2}}`: node coordinates [m], x then z (vertical): the `nv` vertices first (PFEM's particles),
  then the edge nodes, then the bubble nodes.
- `e2n ::Matrix{Int}`: the nodes of each element, local nodes in rows, elements in columns (FEMTools' `el2n`
  convention), 7 × elements.
- `nv ::Int`: the number of vertices.

# Constructors
- `TriMesh(xv, tri)`: from vertex coordinates and triangles (3 × elements, vertex indices, either orientation); edge
  and bubble nodes are placed on straight edges and at the centroid.

# Examples
```julia
xv, tri = rectangle_triangles((8.0, 8.0), (16, 16))
mesh    = TriMesh(xv, tri)
```
"""
struct TriMesh{T2}
    x   ::Vector{SVector{2,T2}}
    e2n ::Matrix{Int}
    nv  ::Int
end

function TriMesh(xv::Vector{SVector{2,T2}}, tri::AbstractMatrix{<:Integer}) where {T2}
    size(tri, 1) == 3 || throw(ArgumentError("tri must be 3 × elements, got $(size(tri))"))
    nv, ne = length(xv), size(tri, 2)
    x      = copy(xv)
    e2n    = zeros(Int, 7, ne)
    edges  = Dict{Tuple{Int,Int},Int}()
    for e ∈ 1:ne
        a, b, c = tri[1, e], tri[2, e], tri[3, e]
        area2 = cross2(xv[b] - xv[a], xv[c] - xv[a])
        area2 == 0 && throw(ArgumentError("element $e is degenerate"))
        area2 < 0 && ((b, c) = (c, b))                    # anticlockwise, as the reference triangle
        e2n[1, e], e2n[2, e], e2n[3, e] = a, b, c
        for (k, (i, j)) ∈ enumerate(((a, b), (b, c), (c, a)))
            key = minmax(i, j)
            id  = get!(edges, key) do
                push!(x, (xv[i] + xv[j]) / 2)
                length(x)
            end
            e2n[3 + k, e] = id
        end
    end
    for e ∈ 1:ne
        push!(x, (x[e2n[1, e]] + x[e2n[2, e]] + x[e2n[3, e]]) / 3)
        e2n[7, e] = length(x)
    end
    return TriMesh{T2}(x, e2n, nv)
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
