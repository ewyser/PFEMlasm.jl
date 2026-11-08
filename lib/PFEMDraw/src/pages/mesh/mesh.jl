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

Groups of nodes, when the catalog has group kinds (`Catalog`'s `groups`): once the mesh is generated, a click on the
canvas picks the boundary vertex nearest to it within the snap radius (elsewhere it clears the pick), a drag the boundary vertices in a box or, with *Lasso* chosen, in the
outline drawn (`group_members` among `boundary_vertices`: a node held inside the material is not a boundary condition); **New group** keeps the pick as a group of the kind chosen, its shape stored (a `Spot`, `Block` or
`Polygon`), so that it outlives the mesh. The groups are listed (name, kind, number of nodes, delete) and drawn on the
mesh in their kind's colour, the pick in orange. A drag no longer pans here: the middle button or a trackpad does.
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

# PFEM: picking nodes on the generated mesh, for groups of them
function mesh_ready(e)
    m = case_mesh(e)
    return !(isnothing(m) || haskey(m, :stale) || haskey(m, :error))
end
function can_pick(e)
    return mesh_ready(e) && !isnothing(e.values) && !isempty(e.values.catalog.groups)
end
# a box's members within round-off of it
pick_tol(e) = 1.0e-9 * maximum(e.geometry.L)
# the mesh's boundary vertices, cached with the mesh
function mesh_boundary(e)
    m = case_mesh(e)
    return cached!(e, :boundary, UInt(objectid(m))) do
        boundary_vertices(m.triangles, length(m.vertices))
    end
end
# a pick's members: the mesh's boundary vertices it holds
pick_members(e, shape) = group_members(shape, case_mesh(e).vertices, mesh_boundary(e); tol=pick_tol(e))
function group_color(v::Values, kind)
    j = something(findfirst(==(kind), v.catalog.groups), 1)
    return isempty(v.catalog.group_colors) ? zone_color(j) : v.catalog.group_colors[j]
end
function press!(::MeshPage, e, p; right::Bool=false)
    right && return e
    can_pick(e) || return grab!(e, p)
    e.pick = [p]
    return e
end
function move!(::MeshPage, e, p)
    e.cursor, e.readout = nothing, "x = $(round(p[1]; digits=3)) m, z = $(round(p[2]; digits=3)) m"
    isnothing(e.pick) && return e
    if e.pickmode == :box
        e.pick = [e.pick[1], p]
    elseif dist(p, e.pick[end]) > 0.2tol(e)
        push!(e.pick, p)
    end
    return e
end
function release!(::MeshPage, e)
    isnothing(e.pick) && return e
    path, e.pick = e.pick, nothing
    a = path[1]
    shape = if maximum(q -> dist(q, a), path) < 0.5tol(e)       # a click: the nearest vertex
        Spot(a)
    elseif e.pickmode == :box
        b = path[end]
        Block(min.(a, b), max.(a, b))
    else
        length(path) ≥ 3 ? Polygon(path) : nothing
    end
    nodes = isnothing(shape) ? Int[] : pick_members(e, shape)
    if shape isa Spot && !isempty(nodes) && dist(case_mesh(e).vertices[nodes[1]], a) > tol(e)
        nodes = Int[]                                         # a click away from the boundary picks nothing
    end
    e.selection = isempty(nodes) ? nothing : (shape, nodes)
    e.status[] = isempty(nodes) ? "No boundary node picked (only nodes on the boundary can be held; a click picks within the snap radius)." :
                 "$(length(nodes)) node$(length(nodes) == 1 ? "" : "s") picked: New group keeps them."
    return e
end
# the drag being made: the box, or the lasso closed back to its start
function page_overlay(::MeshPage, e, P)
    d = e.pick
    sketch = if isnothing(d) || length(d) < 2
        []
    elseif e.pickmode == :box
        a, b = d[1], d[end]
        [P(a...), P(b[1], a[2]), P(b...), P(a[1], b[2]), P(a...)]
    else
        [[P(q...) for q ∈ d]; [P(d[1]...)]]
    end
    return (; handles=false, sketch, cursor=nothing, handle=nothing, picked=nothing, calib=[])
end
# each group's nodes on the mesh (and the pick's), with its colour
function group_marks(e)
    v = e.values
    marks = [(; color=group_color(v, get(v.kinds, g.name, "")), nodes=pick_members(e, g.shape)) for g ∈ v.groups]
    isnothing(e.selection) || push!(marks, (; color="#ff8c00", nodes=e.selection[2]))
    return marks
end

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
    m = case_mesh(e)
    state, info = isnothing(m) ? ("none", "No mesh yet: Generate mesh.") :
                  haskey(m, :stale) ? ("stale", "The case changed since the mesh was generated: Generate mesh again.") :
                  haskey(m, :error) ? ("error", m.error) : ("ready", join(m.info, "\n"))
    pick = can_pick(e)
    groups = []
    if !isnothing(v)
        counts = pick ? [length(mk.nodes) for mk ∈ group_marks(e)] : Int[]
        groups = [(; name=g.name, kind=qml_index(something(findfirst(==(get(v.kinds, g.name, "")), v.catalog.groups), 1)),
                     color=group_color(v, get(v.kinds, g.name, "")), count=pick ? string(counts[k]) : "")
                  for (k, g) ∈ enumerate(v.groups)]
    end
    kinds = isnothing(v) ? String[] : v.catalog.groups
    picked = isnothing(e.selection) ? 0 : length(e.selection[2])
    return (; choices, index, error=err, element, state, info, zones, kinds, groups, pick, picked,
              lasso=e.pickmode == :lasso)
end

# the mesh in pixels, flat lists (x1, y1, x2, y2, … for the edges, each once; x, y for the nodes), cached until the mesh
# or the view changes
function page_background(::MeshPage, e, t)
    m = case_mesh(e)
    (isnothing(m) || haskey(m, :stale) || haskey(m, :error)) && return nothing
    mesh = cached!(e, :mesh_px, hash((objectid(m), e.view, t.box))) do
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
    return merge(mesh, (; marks=mark_px(e, t)))               # PFEM: the groups' nodes, cached apart: they change alone
end
# each group's nodes and the pick's, in pixels with their colour
function mark_px(e, t)
    can_pick(e) || return []
    m = case_mesh(e)
    px(p) = round.(collect(t.topx(p[1], p[2])); digits=1)
    return cached!(e, :marks_px, hash((objectid(m), e.view, t.box, e.values.groups, e.values.kinds, e.selection))) do
        [(; mk.color, xy=isempty(mk.nodes) ? Float64[] : reduce(vcat, px.(m.vertices[mk.nodes]))) for mk ∈ group_marks(e)]
    end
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
              set_pickmode   = act((e, j) -> (e.pickmode = j == 1 ? :lasso : :box)),
              add_group      = act((e, j) -> isnothing(e.selection) ? (e.status[] = "Pick nodes first: click, or drag a box or a lasso.") :
                                                 (add_group!(e.values, e.selection[1], julia_index(j)); e.selection = nothing)),
              set_group_kind = act((e, k, j) -> set_group_kind!(e.values, julia_index(k), julia_index(j))),
              rename_group   = act((e, k, text) -> rename_group!(e.values, julia_index(k), text)),
              delete_group   = act((e, k) -> delete_group!(e.values, julia_index(k))),
              set_element  = act((e, j) -> set_option!(e.values, element_option(), julia_index(j))),
              set_elements = act((e, k, text) -> set_prop!(e.values, e.geometry.regions[julia_index(k)].id, elements_field(), text)))
end
