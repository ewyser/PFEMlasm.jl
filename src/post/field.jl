export get_quantities, quadrature_field, recover, field_triangles, plot_field, plot_field!, plot_fields, plot_steps

"""
    get_quantities() -> NamedTuple

What can be shown or plotted of a body, by key, each `(; data, name, unit, scale, colormap, centred)`: `data(B)` its values at
the quadrature points (`NQ × elements`, SI), `name` what it is, `unit` and `scale` how it is shown (`data · scale` in
`unit`), `colormap` Makie's, `centred` whether its colour range is symmetric about zero (a signed quantity). As ElastoPlasm's `quantities()`, the one table of the plots, `quadrature_field` and the
window's quantities (`video_window`).
- `p`: the Cauchy pressure, positive in compression; `σxx`, `σzz`, `σxz`: the Cauchy stress;
- `ϵp`: the equivalent plastic strain; `J`: `det F`; `T`: the temperature, `pw`: the pore pressure (positive in
  compression), both linear in each element from the vertices, at the points;
- `u`, `ux`, `uz`: the displacement, its magnitude and components (the nodes' interpolated to the points).
"""
function get_quantities()
    return (; p   = (; data=B -> [B.τ[i].p / B.J[i] for i ∈ CartesianIndices(B.τ)], name="pressure", unit="kPa", scale=1.0e-3, colormap=:viridis, centred=false),
              σxx = (; data=B -> stress(B, 1, 1), name="horizontal stress σxx", unit="kPa", scale=1.0e-3, colormap=:viridis, centred=false),
              σzz = (; data=B -> stress(B, 2, 2), name="vertical stress σzz", unit="kPa", scale=1.0e-3, colormap=:viridis, centred=false),
              σxz = (; data=B -> stress(B, 1, 2), name="shear stress σxz", unit="kPa", scale=1.0e-3, colormap=:balance, centred=true),
              ϵp  = (; data=B -> copy(B.ϵp), name="plastic strain ϵp", unit="-", scale=1.0, colormap=:inferno, centred=false),
              J   = (; data=B -> copy(B.J), name="volume ratio J", unit="-", scale=1.0, colormap=:viridis, centred=false),
              T   = (; data=temperature_at_points, name="temperature", unit="°C", scale=1.0, colormap=:thermal, centred=false),
              pw  = (; data=pore_at_points, name="pore pressure pw", unit="kPa", scale=1.0e-3, colormap=:Blues, centred=false),
              u   = (; data=B -> norm.(displacement(B)), name="displacement", unit="m", scale=1.0, colormap=:viridis, centred=false),
              ux  = (; data=B -> getindex.(displacement(B), 1), name="horizontal displacement", unit="m", scale=1.0, colormap=:balance, centred=true),
              uz  = (; data=B -> getindex.(displacement(B), 2), name="vertical displacement", unit="m", scale=1.0, colormap=:balance, centred=true))
end

# a component of the Cauchy stress at the quadrature points
function stress(B, a::Int, b::Int)
    return [get_tensor(B.τ[i], Val(2))[a, b] / B.J[i] for i ∈ CartesianIndices(B.τ)]
end
# the temperature at the quadrature points, linear in each element from its vertices (`p1_weights`)
function temperature_at_points(B)
    geo = Geometry(B.mesh)
    W   = p1_weights(Val(size(B.mesh.e2n, 1)), eltype(B.J))
    e2n = B.mesh.e2n
    return [dot(W * geo.N[q], SVector(B.T[e2n[1, e]], B.T[e2n[2, e]], B.T[e2n[3, e]])) for q ∈ axes(B.J, 1), e ∈ axes(B.J, 2)]
end

# the pore pressure at the quadrature points, linear in each element from its vertices (`p1_weights`)
function pore_at_points(B)
    geo = Geometry(B.mesh)
    W   = p1_weights(Val(size(B.mesh.e2n, 1)), eltype(B.J))
    e2n = B.mesh.e2n
    return [dot(W * geo.N[q], SVector(B.pw[e2n[1, e]], B.pw[e2n[2, e]], B.pw[e2n[3, e]])) for q ∈ axes(B.J, 1), e ∈ axes(B.J, 2)]
end
# the nodes' total displacement interpolated to the quadrature points
function displacement(B)
    geo = Geometry(B.mesh)
    e2n = B.mesh.e2n
    return [sum(geo.N[q][a] * B.u[e2n[a, e]] for a ∈ axes(e2n, 1)) for q ∈ axes(geo.dΩ, 1), e ∈ axes(e2n, 2)]
end

"""
    quadrature_field(B, name) -> Matrix{T2}

A quantity of `get_quantities()` at the quadrature points, `NQ × elements`, in SI: `:p`, `:σxx`, `:σzz`, `:σxz`, `:ϵp`,
`:J`, `:T`, `:u`, `:ux`, `:uz`.
"""
function quadrature_field(B::Union{Body,Frame}, name::Symbol)
    q = get_quantities()
    haskey(q, name) || throw(ArgumentError("quadrature_field: unknown field $name; use one of $(keys(q))"))
    return q[name].data(B)
end

"""
    recover(B, v; smooth=true, mean=false) -> Matrix{T2}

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
function recover(B::Union{Body{T2},Frame{T2}}, v::AbstractMatrix; smooth::Bool=true, mean::Bool=false) where {T2}
    ip = quadrature_rule(B.mesh.element, T2)
    NQ = length(ip.ω)
    size(v, 1) == NQ || throw(ArgumentError("recover: v must be $NQ × elements, got $(size(v))"))
    if mean                                                  # one value per element: its quadrature values' mean
        geo = Geometry(B.mesh)
        m   = [sum(geo.dΩ[q, e] * v[q, e] for q ∈ 1:NQ) / sum(view(geo.dΩ, :, e)) for e ∈ axes(v, 2)]
        return repeat(permutedims(m), 6)
    end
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
    plot_field!(ax, B, v; smooth=true, mean=false, edges=true, log=false, kwargs...) -> the mesh plot (for a `Colorbar`)

The field `v` over the body's mesh, as FEMTools draws its fields (Makie's `mesh!` with the values at the vertices, no
shading): `v` a name (`quadrature_field`: `:p`, `:σzz`, `:ϵp`, …) or a quadrature-point matrix (`NQ × elements`),
recovered at the elements' nodes (`recover`, continuous with `smooth`) and drawn on their sub-triangles
(`field_triangles`); with `edges`, the elements' outlines through their edge nodes; with `log`, a log colour scale
(its range `colorrange`, by default the three decades below the largest value; lower values, zero included, in its
lowest colour). `kwargs` go to `mesh!`. Needs a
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

"""
    plot_fields(B, names; title="", size, ranges=Dict(), limits=nothing, logscale=[], raw=[], mean=[], edges=true) -> Figure

Several quantities of `get_quantities()` side by side on the deformed mesh of a body or a recorded `Frame`, each with
its colour bar in its unit (the figure `plot_steps` shows and saves, a frame of `animate_frames`); `ranges` a colour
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

"""
    plot_steps(what=[:p, :ϵp]; folder=nothing, show=true) -> Function

What `load!(B; after)` calls after each accepted load step, as ElastoPlasm plots at its checkpoints, or `run!(B; after)`
after each time step: the quantities `what` (`get_quantities`) on the deformed mesh (`plot_fields`), titled with the
step and the gravity or the time reached, shown (`show`, in the plot pane or window of the Makie backend) and saved as
`<folder>/step_<k>.png` (a load step) or `<folder>/time_<k>.png` (a time step) (with a `folder`).
Needs a Makie backend loaded (`using CairoMakie` or `GLMakie`); `run_case` uses it when the case's `plot.status` is on.

# Examples
```julia
using PFEMlasm, CairoMakie
load!(B; G=10.0, lstps=10, after=plot_steps([:p, :ϵp]; folder="run"))
```
"""
function plot_steps end
