export quadrature_field, recover, field_triangles, plot_field, plot_field!

"""
    quadrature_field(B, name) -> Matrix{T2}

A field at the quadrature points, `NQ × elements`, by name:
- `:p` (Cauchy pressure, positive in compression [Pa]);
- `:σxx`, `:σzz`, `:σxz` (Cauchy stress [Pa]);
- `:ϵp` (equivalent plastic strain);
- `:J` (`det F`).
"""
function quadrature_field(B::Body{T2}, name::Symbol) where {T2}
    if name === :p
        return [B.τ[i].p / B.J[i] for i ∈ CartesianIndices(B.τ)]
    elseif name ∈ (:σxx, :σzz, :σxz)
        a, b = name === :σxx ? (1, 1) : name === :σzz ? (2, 2) : (1, 2)
        return [get_tensor(B.τ[i], Val(2))[a, b] / B.J[i] for i ∈ CartesianIndices(B.τ)]
    elseif name === :ϵp
        return copy(B.ϵp)
    elseif name === :J
        return copy(B.J)
    end
    throw(ArgumentError("quadrature_field: unknown field $name; use :p, :σxx, :σzz, :σxz, :ϵp or :J"))
end

"""
    recover(B, v; smooth=true) -> Matrix{T2}

The values of the quadrature-point field `v` (`NQ × elements`) at each element's six quadratic nodes (corners 1–3, edge
nodes 4–6, the midpoints for a `T3Element`), `6 × elements`: per element, the least-squares fit of the quadratic triangle
(P2, FEMTools' `N1`–`N6` without the bubble) to its 6 or 7 quadrature values, exact when `v` is quadratic in the
element; for the 3-point rule of a `T3Element`, the linear fit (exact for a linear `v`). With `smooth`, the values
of a node shared by elements are averaged, weighted by the elements' areas, so the field is continuous across the mesh.
A stated choice for display: the nodal recovery of Zienkiewicz & Zhu (1992) fits over a patch of elements instead.
"""
function recover(B::Body{T2}, v::AbstractMatrix; smooth::Bool=true) where {T2}
    ip = quadrature_rule(B.mesh.element, T2)
    NQ = length(ip.ω)
    size(v, 1) == NQ || throw(ArgumentError("recover: v must be $NQ × elements, got $(size(v))"))
    if NQ ≥ 6
        A = [p2_shape(ip.ξ[q], ip.η[q])[a] for q ∈ 1:NQ, a ∈ 1:6]
        P = pinv(A)                                          # 6 × NQ: the least-squares fit's node values
    else                                                     # linear: the corners, then the edges' midpoints
        A = [(1 - ip.ξ[q] - ip.η[q], ip.ξ[q], ip.η[q])[a] for q ∈ 1:NQ, a ∈ 1:3]
        M = [1 0 0; 0 1 0; 0 0 1; 0.5 0.5 0; 0 0.5 0.5; 0.5 0 0.5]
        P = M * pinv(A)
    end
    w6 = P * v                                               # 6 × elements
    smooth || return w6
    geo = Geometry(B.mesh)
    id  = display_nodes(B.mesh)                              # a T3 mesh's midpoints numbered by edge
    s   = zeros(T2, maximum(id))
    a   = zeros(T2, maximum(id))
    for e ∈ axes(id, 2)
        Ae = sum(view(geo.dΩ, :, e))
        for k ∈ 1:6
            s[id[k, e]] += Ae * w6[k, e]
            a[id[k, e]] += Ae
        end
    end
    for e ∈ axes(id, 2), k ∈ 1:6
        w6[k, e] = s[id[k, e]] / a[id[k, e]]
    end
    return w6
end

"""
    element_points(mesh, e) -> SVector{6,SVector{2,T2}}

Element `e`'s corners and edge nodes (the edges' midpoints for a `T3Element`), what the plots draw it through.
"""
function element_points(mesh::TriMesh{T2}, e::Int) where {T2}
    x, n = mesh.x, mesh.e2n
    a, b, c = x[n[1, e]], x[n[2, e]], x[n[3, e]]
    size(n, 1) ≥ 6 && return SVector(a, b, c, x[n[4, e]], x[n[5, e]], x[n[6, e]])
    return SVector(a, b, c, (a + b) / 2, (b + c) / 2, (c + a) / 2)
end

# the six display points' shared numbering, `6 × elements`: the mesh's nodes, with a T3 mesh's edges numbered after its
# vertices
function display_nodes(mesh::TriMesh)
    n = mesh.e2n
    size(n, 1) ≥ 6 && return n[1:6, :]
    id    = zeros(Int, 6, size(n, 2))
    edges = Dict{Tuple{Int,Int},Int}()
    for e ∈ axes(n, 2)
        id[1:3, e] = n[1:3, e]
        for (k, (i, j)) ∈ enumerate(((1, 2), (2, 3), (3, 1)))
            id[3 + k, e] = get!(edges, minmax(n[i, e], n[j, e]), length(mesh.x) + length(edges) + 1)
        end
    end
    return id
end

# the quadratic triangle's shape functions at (ξ, η): corners 1–3 at (0,0), (1,0), (0,1), edge nodes 4 (1–2), 5 (2–3),
# 6 (3–1), as FEMTools' QuadraticElement{2,6} (`shape_functions.jl`)
@inline function p2_shape(ξ, η)
    L = 1 - ξ - η
    return SVector(L * (2L - 1), ξ * (2ξ - 1), η * (2η - 1), 4L * ξ, 4ξ * η, 4η * L)
end

"""
    field_triangles(mesh, w6) -> (points, faces, values)

What a plot needs to draw the field given at each element's six quadratic nodes (`w6`, from `recover`): every element
split into four sub-triangles through its edge nodes (`element_points`), `(1,4,6)`, `(4,2,5)`, `(6,5,3)`, `(4,5,6)`, so that its curved
edges are followed piecewise (as FEMTools' `plot_triangles` splits its Q4 and Q9 elements for Makie's `mesh!`, example
`2D_Elasticiy_DR_KA.jl` @ 13837c7). The vertices are repeated per element, so a discontinuous field (`recover(…;
smooth=false)`) shows as one; the plot interpolates linearly within each sub-triangle.
- `points ::Vector{SVector{2,T2}}`: 6 per element, its nodes 1–6.
- `faces ::Matrix{Int}`: 4 per element, `faces × 3`, anticlockwise.
- `values ::Vector{T2}`: the field at `points`.
"""
function field_triangles(mesh::TriMesh{T2}, w6::AbstractMatrix) where {T2}
    ne     = size(mesh.e2n, 2)
    points = Vector{SVector{2,T2}}(undef, 6ne)
    values = Vector{T2}(undef, 6ne)
    faces  = Matrix{Int}(undef, 4ne, 3)
    sub    = ((1, 4, 6), (4, 2, 5), (6, 5, 3), (4, 5, 6))
    for e ∈ 1:ne
        o  = 6(e - 1)
        x6 = element_points(mesh, e)
        for k ∈ 1:6
            points[o + k] = x6[k]
            values[o + k] = w6[k, e]
        end
        for (j, (a, b, c)) ∈ enumerate(sub)
            faces[4(e - 1) + j, :] .= (o + a, o + b, o + c)
        end
    end
    return points, faces, values
end

"""
    plot_field(B, v; smooth=true, edges=true, colormap=:viridis, colorrange=automatic, title="", label="") -> Figure
    plot_field!(ax, B, v; smooth=true, edges=true, kwargs...) -> the mesh plot (for a `Colorbar`)

The field `v` over the body's mesh, as FEMTools draws its fields (Makie's `mesh!` with the values at the vertices, no
shading): `v` a name (`quadrature_field`: `:p`, `:σzz`, `:ϵp`, …) or a quadrature-point matrix (`NQ × elements`),
recovered at the elements' nodes (`recover`, continuous with `smooth`) and drawn on their sub-triangles
(`field_triangles`); with `edges`, the elements' outlines through their edge nodes. `kwargs` go to `mesh!`. Needs a
Makie backend loaded (`using CairoMakie` or `GLMakie`: the extension `PFEMlasmMakieExt`).

# Examples
```julia
using PFEMlasm, CairoMakie
save("p.png", plot_field(B, :p; title="p [Pa]"))
```
"""
function plot_field end

"""
    plot_field!(ax, B, v; kwargs...)

Draw the field into the Makie axis `ax`; see `plot_field`.
"""
function plot_field! end
