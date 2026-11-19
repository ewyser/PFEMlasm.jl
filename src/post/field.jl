export get_quantities, quadrature_field, recover, field_triangles, plot_field, plot_field!, plot_fields

"""
    get_quantities() -> NamedTuple

What can be shown or plotted of a discretum or a recorded `Frame`, by key, each `(; data, name, unit, scale, colormap,
centred)`: `data(D)` its values at the quadrature points (`NQ × elements`, SI), read alike of either (`D.state`,
`D.unknowns`); those of the fields the body has (`available_quantities`), `name` what it is, `unit` and `scale` how it is shown (`data · scale` in
`unit`), `colormap` Makie's, `centred` whether its colour range is symmetric about zero (a signed quantity). As ElastoPlasm's `quantities()`, the one table of the plots, `quadrature_field` and the
window's quantities (`video_window`).
- `p`: the Cauchy pressure, positive in compression; `σxx`, `σzz`, `σxz`: the Cauchy stress;
- `ϵp`: the equivalent plastic strain; `J`: `det F`; `T`: the temperature, `pw`: the pore pressure (positive in
  compression), both linear in each element from the vertices, at the points;
- `u`, `ux`, `uz`: the displacement, its magnitude and components (the nodes' interpolated to the points).
"""
function get_quantities()
    return (; p   = (; data=D -> [D.state.τ[i].p / D.state.J[i] for i ∈ CartesianIndices(D.state.τ)], name="pressure", unit="kPa", scale=1.0e-3, colormap=:viridis, centred=false),
              σxx = (; data=D -> stress(D, 1, 1), name="horizontal stress σxx", unit="kPa", scale=1.0e-3, colormap=:viridis, centred=false),
              σzz = (; data=D -> stress(D, 2, 2), name="vertical stress σzz", unit="kPa", scale=1.0e-3, colormap=:viridis, centred=false),
              σxz = (; data=D -> stress(D, 1, 2), name="shear stress σxz", unit="kPa", scale=1.0e-3, colormap=:balance, centred=true),
              ϵp  = (; data=D -> copy(D.state.ϵp), name="plastic strain ϵp", unit="-", scale=1.0, colormap=:inferno, centred=false),
              J   = (; data=D -> copy(D.state.J), name="volume ratio J", unit="-", scale=1.0, colormap=:viridis, centred=false),
              T   = (; data=D -> p1_at_points(D, D.unknowns.T.T), name="temperature", unit="K", scale=1.0, colormap=:thermal, centred=false),
              pw  = (; data=D -> p1_at_points(D, D.unknowns.pw.pw), name="pore pressure pw", unit="kPa", scale=1.0e-3, colormap=:Blues, centred=false),
              u   = (; data=D -> norm.(displacement(D)), name="displacement", unit="m", scale=1.0, colormap=:viridis, centred=false),
              ux  = (; data=D -> getindex.(displacement(D), 1), name="horizontal displacement", unit="m", scale=1.0, colormap=:balance, centred=true),
              uz  = (; data=D -> getindex.(displacement(D), 2), name="vertical displacement", unit="m", scale=1.0, colormap=:balance, centred=true))
end

# a component of the Cauchy stress at the quadrature points
function stress(D, a::Int, b::Int)
    return [get_tensor(D.state.τ[i], Val(2))[a, b] / D.state.J[i] for i ∈ CartesianIndices(D.state.τ)]
end
# a vertex field (the temperature, the pore pressure) at the quadrature points, linear in each element (`point_value`)
function p1_at_points(D, x)
    geo = FiniteElements(D.mesh)
    return [point_value(x, D.mesh.e2n, geo, e, q) for q ∈ axes(D.state.J, 1), e ∈ axes(D.state.J, 2)]
end
# the nodes' total displacement interpolated to the quadrature points
function displacement(D)
    geo = FiniteElements(D.mesh)
    e2n = D.mesh.e2n
    return [sum(geo.N[q][a] * D.unknowns.u.u[e2n[a, e]] for a ∈ axes(e2n, 1)) for q ∈ axes(geo.dΩ, 1), e ∈ axes(e2n, 2)]
end

"""
    quadrature_field(D, name) -> Matrix{T2}

A quantity of `get_quantities()` at the quadrature points, `NQ × elements`, in SI: `:p`, `:σxx`, `:σzz`, `:σxz`, `:ϵp`,
`:J`, `:T`, `:u`, `:ux`, `:uz`.
"""
function quadrature_field(D::Union{Discretum,Frame}, name::Symbol)
    q = get_quantities()
    haskey(q, name) || throw(ArgumentError("quadrature_field: unknown field $name; use one of $(keys(q))"))
    name ∈ available_quantities(D) ||
        throw(ArgumentError("quadrature_field: $name is not a quantity of this body (its fields: $(keys(D.unknowns)))"))
    return q[name].data(D)
end

"""
    available_quantities(D) -> Vector{Symbol}

The quantities of `get_quantities()` a discretum or a recorded `Frame` has, in the table's order: the stress, the
plastic strain and `J` always; the displacement's (`u`, `ux`, `uz`), the temperature, the pore pressure only for a body
with that field (`D.unknowns`), so that a plot or the video window offers `T` only for a body that has it (until
2026-11-19 a frame recorded a field the body had not as zeros, and offered it).
"""
function available_quantities(D::Union{Discretum,Frame})
    needs = (; u=:u, ux=:u, uz=:u, T=:T, pw=:pw)
    return [k for k ∈ keys(get_quantities()) if !haskey(needs, k) || haskey(D.unknowns, getfield(needs, k))]
end

# the quantities `what` asked of a body (`D`, a frame), as symbols, each one it has (`available_quantities`); `who`
# names the caller in the message (`plot_frame`, `animate_frames`, `video_window`)
function shown_quantities(D::Union{Discretum,Frame}, what, who::AbstractString)
    w, have = Symbol.(collect(what)), available_quantities(D)
    odd = setdiff(w, have)
    isempty(odd) || throw(ArgumentError("$who: $(join(odd, ", ")) not a quantity of this body: one of $(join(have, ", "))"))
    return w
end

"""
    recover(D, v; smooth=true, mean=false) -> Matrix{T2}

The values of the quadrature-point field `v` (`NQ × elements`) at each element's six quadratic nodes (corners 1–3, edge
nodes 4–6, the midpoints for a `T3Element`), `6 × elements`: per element, the least-squares fit of the quadratic triangle
(P2, FEMTools' `N1`–`N6` without the bubble) to its 6 or 7 quadrature values, exact when `v` is quadratic in the
element; for the 3-point rule of a `T3Element`, the linear fit (exact for a linear `v`). With `smooth`, the values
of a node shared by elements are averaged, weighted by the elements' areas, so the field is continuous across the mesh.
A stated choice for display: the nodal recovery of Zienkiewicz & Zhu (1992) fits over a patch of elements instead.
With `mean`, each element's six values are its quadrature values' mean (weighted by `dΩ`): one value per element, as
a finite-difference cell's, the usual display of a field localised in bands one element wide (no fit, no overshoot;
`smooth` is then ignored).
"""
function recover(D::Union{Discretum{T2},Frame{T2}}, v::AbstractMatrix; smooth::Bool=true, mean::Bool=false) where {T2}
    ip = quadrature_rule(D.mesh.element, T2)
    NQ = length(ip.ω)
    size(v, 1) == NQ || throw(ArgumentError("recover: v must be $NQ × elements, got $(size(v))"))
    if mean                                                  # one value per element: its quadrature values' mean
        geo = FiniteElements(D.mesh)
        m   = [sum(geo.dΩ[q, e] * v[q, e] for q ∈ 1:NQ) / sum(view(geo.dΩ, :, e)) for e ∈ axes(v, 2)]
        return repeat(permutedims(m), 6)
    end
    if NQ ≥ 6
        ref = ReferenceElement(shape_element(T6Element(), Float64))   # FEMTools' P2 functions (the mesh's node order)
        A = [eval_shape_function(ref, (ip.ξ[q], ip.η[q]))[a] for q ∈ 1:NQ, a ∈ 1:6]
        P = pinv(A)                                          # 6 × NQ: the least-squares fit's node values
    else                                                     # linear: the corners, then the edges' midpoints
        A = [(1 - ip.ξ[q] - ip.η[q], ip.ξ[q], ip.η[q])[a] for q ∈ 1:NQ, a ∈ 1:3]
        P = p1_weights(Val(6), Float64)' * pinv(A)          # the corners' values, and their means at the edges
    end
    w6 = P * v                                               # 6 × elements
    smooth || return w6
    geo = FiniteElements(D.mesh)
    id  = display_nodes(D.mesh)                              # a T3 mesh's midpoints numbered by edge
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
    plot_field(D, v; smooth=true, edges=true, colormap=:viridis, colorrange=automatic, title="", label="") -> Figure
    plot_field!(ax, D, v; smooth=true, mean=false, edges=true, log=false, kwargs...) -> the mesh plot (for a `Colorbar`)

The field `v` over the discretum's mesh, as FEMTools draws its fields (Makie's `mesh!` with the values at the vertices, no
shading): `v` a name (`quadrature_field`: `:p`, `:σzz`, `:ϵp`, …) or a quadrature-point matrix (`NQ × elements`),
recovered at the elements' nodes (`recover`, continuous with `smooth`) and drawn on their sub-triangles
(`field_triangles`); with `edges`, the elements' outlines through their edge nodes; with `log`, a log colour scale
(its range `colorrange`, by default the three decades below the largest value; lower values, zero included, in its
lowest colour). `kwargs` go to `mesh!`. Needs a
Makie backend loaded (`using CairoMakie` or `GLMakie`: the extension `PFEMlasmMakieExt`).

# Examples
```julia
using PFEMlasm, CairoMakie
save("p.png", plot_field(D, :p; title="p [Pa]"))
```
"""
function plot_field end

"""
    plot_field!(ax, D, v; kwargs...)

Draw the field into the Makie axis `ax`; see `plot_field`.
"""
function plot_field! end

"""
    plot_fields(D, names; title="", size, ranges=Dict(), limits=nothing, logscale=[], raw=[], mean=[], edges=true) -> Figure

Several quantities of `get_quantities()` side by side on the deformed mesh of a discretum or a recorded `Frame`, each with
its colour bar in its unit (a frame of `animate_frames`); `ranges` a colour
range by quantity (in its shown unit), `limits` the axes' `(x0, x1, z0, z1)`, `logscale` the quantities on a log colour
scale (`plot_field!`'s `log`), `raw` those drawn per element (`plot_field!`'s `smooth = false`: each element's own fit
of its quadrature values, not averaged at the nodes, so a jump across elements, such as the pressure in a shear band
one or two elements wide, is kept rather than smeared, along with each element's own overshoots), `mean` those drawn
as one colour per element, its quadrature values' mean (`recover`'s `mean`: the usual display of a localised field,
no overshoot), `edges` whether the
elements' outlines are drawn (on a fine mesh they hide narrow features: the bands show without them even smoothed).
Needs a Makie backend loaded.
"""
function plot_fields end

