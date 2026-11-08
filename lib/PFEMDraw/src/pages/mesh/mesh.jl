# PFEM: new in PFEMDraw (not in EasyDraw). The Mesh page: the element, picked from the catalog's option `mesh.element`
# and drawn on its reference triangle in the panel, and the host's mesh of the case on the canvas, made when asked
# (Generate mesh): meshing on opening the page froze the window on a case whose meshing did not end.

"""
    MeshPage

The Mesh page: the element (the catalog's option `mesh.element`), drawn on its reference triangle in the panel with
its nodes, quadrature points and pressure points, and the host's mesh of the case on the canvas once generated
(**Generate mesh**, `generate_mesh!`; an edit afterwards marks it out of date): the elements' edges, their vertices,
edge and bubble nodes. The host's `mesh(case)` (`draw(case; mesh, element)`) returns
`(; vertices, triangles, edge, bubble, info)`, and its `element(case)` the element:

- `vertices`: the mesh's vertices, `[x, z]` each; `triangles`: each element's three vertices (indices: tuples,
  vectors, or the columns of a 3 × elements matrix);
- `edge`, `bubble`: the positions `[x, z]` of the edge and bubble nodes (empty for an element without);
- `element(case)`: `(; label, text, nodes, points, pressure)`: its name, lines describing it, its nodes `(ξ, η, kind)` (kind
  `"corner"`, `"edge"` or `"bubble"`, in local order), its quadrature points `(ξ, η)` and its pressure points
  `(ξ, η)`, on the reference triangle `(0,0)`, `(1,0)`, `(0,1)`;
- `info`: lines about the mesh (its numbers of elements and nodes).

The groups of nodes and the sides' conditions are set on the Boundaries page (`BoundariesPage`), on this mesh.
"""
struct MeshPage <: AbstractPage end
page_name(::MeshPage)  = :mesh
page_label(::MeshPage) = "Mesh"
page_qml(::MeshPage)   = joinpath(@__DIR__, "MeshPage.qml")
needs_values(::MeshPage) = true
page_part(::MeshPage, e) = e.values                          # the element is an option: the values' undo
page_points(::MeshPage)  = false                             # the mesh's vertices are the particles

# the catalog option the page picks the element with, and the zone property it sets the number of elements with
element_option() = "mesh.element"
elements_field() = "mesh.elements"
# a zone property the Mesh page shows rather than the Physics page: its key starts with "mesh."
mesh_field(f::Field) = startswith(f.key, "mesh.")

function page_json(::MeshPage, e)
    v = e.values
    i = findfirst(f -> f.key == element_option(), v.catalog.options)
    f = isnothing(i) ? nothing : v.catalog.options[i]
    choices = isnothing(f) ? String[] : isempty(f.names) ? string.(f.values) : f.names
    index = isnothing(f) ? -1 : qml_index(something(findfirst(==(string(current(v, f.key))), string.(f.values)), 1))
    zones = zone_counts(e)
    el = case_element(e)
    err = haskey(el, :error) ? el.error : ""
    element = haskey(el, :error) ? nothing : el
    state, info = mesh_state(e)
    return (; choices, index, error=err, element, state, info, zones)
end
# the mesh's state (`none`, `stale`, `error`, `ready`) and what to say of it
function mesh_state(e)
    m = case_mesh(e)
    return isnothing(m) ? ("none", "No mesh yet: Generate mesh.") :
           haskey(m, :stale) ? ("stale", "The case changed since the mesh was generated: Generate mesh again.") :
           haskey(m, :error) ? ("error", m.error) : ("ready", join(m.info, "\n"))
end

# the mesh in pixels, flat lists (x1, y1, x2, y2, … for the edges, each once; x, y for the nodes), cached until the mesh
# or the view changes
function page_background(::MeshPage, e, t)
    return mesh_px(e, t)
end
function mesh_px(e, t)
    mesh_ready(e) || return nothing
    m = case_mesh(e)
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
        (; edges, vertices=flat(m.vertices), edge=flat(m.edge), bubble=flat(m.bubble), marks=[])
    end
end
# PFEM: whether the mesh is generated and current
function mesh_ready(e)
    m = case_mesh(e)
    return !(isnothing(m) || haskey(m, :stale) || haskey(m, :error))
end

# each zone's number of elements (the zone property `mesh.elements`): its name, colour, value (blank: the default) and
# the default
function zone_counts(e)
    v, g = e.values, e.geometry
    i = findfirst(f -> f.key == elements_field(), v.catalog.zone)
    isnothing(i) && return []
    d = get(zone_defaults(v), elements_field(), nothing)
    return map(enumerate(g.regions)) do (k, rg)
        x = get(zone_values(v, rg.id), elements_field(), nothing)
        (; name=rg.name, color=zone_color(k), value=x isa Real ? string(round(Int, x)) : "",
           default=d isa Real ? "default $(round(Int, d))" : "")
    end
end

function page_calls(::MeshPage)
    return (; generate_mesh = act(e -> generate_mesh!(e)),
              set_element  = act((e, j) -> set_option!(e.values, element_option(), julia_index(j))),
              set_elements = act((e, k, text) -> set_prop!(e.values, e.geometry.regions[julia_index(k)].id, elements_field(), text)))
end
