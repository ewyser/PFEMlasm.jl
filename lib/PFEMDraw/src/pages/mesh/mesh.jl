# PFEM: new in PFEMDraw (not in EasyDraw). The Mesh page: the element, picked from the catalog's option `mesh.element`
# and drawn on its reference triangle in the panel, and the host's mesh of the case on the canvas.

"""
    MeshPage

The Mesh page: the element (the catalog's option `mesh.element`), drawn on its reference triangle in the panel with
its nodes, quadrature points and pressure points, and the host's mesh of the case on the canvas: the elements' edges,
their vertices, edge and bubble nodes. The host's `mesh(case)` (`draw(case; mesh)`) returns
`(; vertices, triangles, edge, bubble, element, info)`:

- `vertices`: the mesh's vertices, `[x, z]` each; `triangles`: each element's three vertices (indices: tuples,
  vectors, or the columns of a 3 × elements matrix);
- `edge`, `bubble`: the positions `[x, z]` of the edge and bubble nodes (empty for an element without);
- `element`: `(; label, text, nodes, points, pressure)`: its name, lines describing it, its nodes `(ξ, η, kind)` (kind
  `"corner"`, `"edge"` or `"bubble"`, in local order), its quadrature points `(ξ, η)` and its pressure points
  `(ξ, η)`, on the reference triangle `(0,0)`, `(1,0)`, `(0,1)`;
- `info`: lines about the mesh (its numbers of elements and nodes).
"""
struct MeshPage <: AbstractPage end
page_name(::MeshPage)  = :mesh
page_label(::MeshPage) = "Mesh"
page_qml(::MeshPage)   = joinpath(@__DIR__, "MeshPage.qml")
needs_values(::MeshPage) = true
page_part(::MeshPage, e) = e.values                          # the element is an option: the values' undo
page_points(::MeshPage)  = false                             # the mesh's vertices are the particles

# the catalog option the page picks the element with
element_option() = "mesh.element"

function page_json(::MeshPage, e)
    v = e.values
    i = findfirst(f -> f.key == element_option(), v.catalog.options)
    f = isnothing(i) ? nothing : v.catalog.options[i]
    choices = isnothing(f) ? String[] : isempty(f.names) ? string.(f.values) : f.names
    index = isnothing(f) ? -1 : qml_index(something(findfirst(==(string(current(v, f.key))), string.(f.values)), 1))
    m = case_mesh(e)
    haskey(m, :error) && return (; choices, index, error=m.error, element=nothing, info="")
    return (; choices, index, error="", element=m.element, info=join(m.info, "\n"))
end

# the mesh in pixels, flat lists (x1, y1, x2, y2, … for the edges, each once; x, y for the nodes), cached until the mesh
# or the view changes
function page_background(::MeshPage, e, t)
    m = case_mesh(e)
    haskey(m, :error) && return nothing
    return cached!(e, :mesh_px, hash((objectid(m), e.view, t.box))) do
        px(p) = round.(collect(t.topx(p[1], p[2])); digits=1)
        tris  = m.triangles isa AbstractMatrix ? collect(eachcol(m.triangles)) : m.triangles
        seen  = Set{Tuple{Int,Int}}()
        edges = Float64[]
        for tr ∈ tris, (a, b) ∈ ((1, 2), (2, 3), (3, 1))
            k = minmax(tr[a], tr[b])
            k ∈ seen && continue
            push!(seen, k)
            append!(edges, px(m.vertices[k[1]]), px(m.vertices[k[2]]))
        end
        flat(ps) = isempty(ps) ? Float64[] : reduce(vcat, px.(ps))
        (; edges, vertices=flat(m.vertices), edge=flat(m.edge), bubble=flat(m.bubble))
    end
end

function page_calls(::MeshPage)
    return (; set_element = act((e, j) -> set_option!(e.values, element_option(), julia_index(j))))
end
