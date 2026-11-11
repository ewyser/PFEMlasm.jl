# PFEM: new in PFEMDraw (not in EasyDraw). The Boundaries page: the conditions on the case's boundary, on the mesh the
# Mesh page generated: a kind per side of the domain, and groups of nodes picked on the mesh, each with a kind; every
# boundary node drawn with the condition it ends up with (the host's `boundary(case, mesh)`).

"""
    BoundariesPage

The Boundaries page, once the mesh is generated (the Mesh page's **Generate mesh**, or this page's): the boundary kind
of each side of the domain (the catalog's `boundary` kinds; on the Physics page in a window without this page), and the
groups of nodes. A click on the canvas picks the boundary vertex nearest to it within the snap radius (elsewhere it
clears the pick), a drag the boundary vertices in a box or, with *Lasso* chosen, in the outline drawn
(`group_members` among `boundary_vertices`: a node held inside the material is not a boundary condition); **New group**
keeps the pick as a group of the kind chosen (the catalog's `group` kinds), its shape stored (a `Spot`, `Block` or
`Polygon`), so that it outlives the mesh. The groups are listed (name, kind, number of nodes, delete), each with the values its kind takes (the catalog's
`group_fields`, e.g. a prescribed displacement; blank: not set).

On the canvas, with the host's `boundary(case, mesh)` (`draw(case; boundary)`: each mesh vertex's held components,
`(x, z)`), every boundary vertex is drawn with its condition: free (a grey ring), x held (a horizontal purple bar: it
slides along z), z held (a vertical purple bar: it slides along x), fixed (a red square); the pick in orange. Without it, each group's
nodes are ringed in its kind's colour. A drag picks rather than pans here: the middle button or a trackpad pans.
"""
struct BoundariesPage <: AbstractPage end
page_name(::BoundariesPage)  = :boundaries
page_label(::BoundariesPage) = "Boundaries"
page_qml(::BoundariesPage)   = joinpath(@__DIR__, "BoundariesPage.qml")
needs_values(::BoundariesPage) = true
page_part(::BoundariesPage, e) = e.values                    # the sides and the groups: the values' undo
page_points(::BoundariesPage)  = false                       # the mesh's vertices are the particles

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

function press!(::BoundariesPage, e, p; right::Bool=false)
    right && return e
    can_pick(e) || return grab!(e, p)
    e.pick = [p]
    return e
end
function move!(::BoundariesPage, e, p)
    e.cursor, e.readout = nothing, "x = $(round(p[1]; digits=3)) m, z = $(round(p[2]; digits=3)) m"
    isnothing(e.pick) && return e
    if e.pickmode == :box
        e.pick = [e.pick[1], p]
    elseif dist(p, e.pick[end]) > 0.2tol(e)
        push!(e.pick, p)
    end
    return e
end
function release!(::BoundariesPage, e)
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
function page_overlay(::BoundariesPage, e, P)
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

"""
    node_conditions(editor) -> NamedTuple or nothing

The host's condition of each vertex of the generated mesh (`editor.boundary`): `(; held, kinds)`, each vertex's held
components `(x, z)` and (PFEM) the names of its other conditions (a heat flux, a drained node, a load: the host's
words, drawn in the group kind's colour of that name), or `(; error)` when the host refuses the case (a group it
cannot hold); `nothing` without a host function or a mesh. The host returns the held components alone, or a
`(; held, kinds)`. Cached until the mesh, the sides, the groups or the options change.
"""
function node_conditions(e)
    (isnothing(e.boundary) || !mesh_ready(e)) && return nothing
    v, m = e.values, case_mesh(e)
    return cached!(e, :conditions, hash((objectid(m), v.groups, v.kinds, v.gvalues, v.sides, v.options))) do
        try
            r = e.boundary(current_case(e), m)
            held = [(Bool(h[1]), Bool(h[2])) for h ∈ (r isa NamedTuple ? r.held : r)]
            kinds = r isa NamedTuple && haskey(r, :kinds) ? [String.(collect(k)) for k ∈ r.kinds] : [String[] for _ ∈ held]
            (; held, kinds)
        catch err
            (; error=sprint(showerror, err))
        end
    end
end
# the names of the other conditions the boundary vertices have (PFEM), in the order first met, and each one's vertices
function other_conditions(e, c)
    bnd = mesh_boundary(e)
    names = unique(k for n ∈ eachindex(c.kinds) if bnd[n] for k ∈ c.kinds[n])
    return [(; name, nodes=[n for n ∈ eachindex(c.kinds) if bnd[n] && name ∈ c.kinds[n]]) for name ∈ names]
end
# the conditions drawn, each a symbol, a colour and its legend: a roller's bar along the component held (the reaction),
# so that it crosses the boundary it slides along rather than vanishing into it
function condition_kinds()
    return [(; held=(false, false), shape="ring",   color="#8c8c8c", label="free"),
            (; held=(true, false),  shape="hbar",   color="#7b2cbf", label="x held, slides along z"),
            (; held=(false, true),  shape="vbar",   color="#7b2cbf", label="z held, slides along x"),
            (; held=(true, true),   shape="square", color="#b22222", label="fixed")]
end
# what the canvas marks: each boundary vertex by its condition (or, without the host's, each group's nodes in its
# kind's colour), then the pick; vertex indices
function boundary_marks(e)
    v, c = e.values, node_conditions(e)
    marks = if !isnothing(c) && haskey(c, :held)
        bnd = mesh_boundary(e)
        [[(; k.color, k.shape, offset=0, nodes=[n for n ∈ eachindex(c.held) if bnd[n] && c.held[n] == k.held]) for k ∈ condition_kinds()];
         [(; color=group_color(v, o.name), shape="diamond", offset=j, o.nodes) for (j, o) ∈ enumerate(other_conditions(e, c))]]
    else
        [(; color=group_color(v, get(v.kinds, g.name, "")), shape="ring", offset=0, nodes=pick_members(e, g.shape)) for g ∈ v.groups]
    end
    isnothing(e.selection) || push!(marks, (; color="#ff8c00", shape="pick", offset=0, nodes=e.selection[2]))
    return marks
end
function page_background(::BoundariesPage, e, t)
    mesh = mesh_px(e, t)
    isnothing(mesh) && return nothing
    m = case_mesh(e)
    px(p) = round.(collect(t.topx(p[1], p[2])); digits=1)
    marks = cached!(e, :marks_px, hash((objectid(m), e.view, t.box, e.values.groups, e.values.kinds, e.values.gvalues, e.values.sides, e.values.options, e.selection))) do
        [(; mk.color, mk.shape, mk.offset, xy=isempty(mk.nodes) ? Float64[] : reduce(vcat, px.(m.vertices[mk.nodes]))) for mk ∈ boundary_marks(e)]
    end
    return merge(mesh, (; vertices=Float64[], edge=Float64[], bubble=Float64[], marks))   # the edges only: the symbols stand out
end

function page_json(::BoundariesPage, e)
    v = e.values
    c = v.catalog
    sides = isempty(c.boundary) ? [] :
            [(; side=n, index=qml_index(findfirst(==(get(v.sides, n, c.side)), c.boundary)), color=side_color(e, n)) for n ∈ side_names(2)]
    state, info = mesh_state(e)
    pick = can_pick(e)
    counts = pick ? [length(pick_members(e, g.shape)) for g ∈ v.groups] : Int[]
    function fields(g)                                       # the group's values its kind takes, as typed
        kind = get(v.kinds, g.name, "")
        vals = get(v.gvalues, g.name, Dict{String,Any}())
        return [(; f.key, f.label, text=haskey(vals, f.key) ? fmt(vals[f.key] * f.scale) : "")
                for f ∈ c.group_fields if group_field_shown(v, f, kind)]
    end
    groups = [(; name=g.name, kind=qml_index(something(findfirst(==(get(v.kinds, g.name, "")), c.groups), 1)),
                 color=group_color(v, get(v.kinds, g.name, "")), count=pick ? string(counts[k]) : "", fields=fields(g))
              for (k, g) ∈ enumerate(v.groups)]
    cond = node_conditions(e)
    legend = if !isnothing(cond) && haskey(cond, :held)
        bnd = mesh_boundary(e)
        [[(; k.shape, k.color, text="$(k.label): $(count(n -> bnd[n] && cond.held[n] == k.held, eachindex(cond.held)))")
          for k ∈ condition_kinds()];
         [(; shape="diamond", color=group_color(v, o.name), text="$(o.name): $(length(o.nodes))") for o ∈ other_conditions(e, cond)]]
    else
        []
    end
    error = !isnothing(cond) && haskey(cond, :error) ? cond.error : ""
    picked = isnothing(e.selection) ? 0 : length(e.selection[2])
    return (; sidekinds=c.boundary, sides, state, ready=state == "ready", info=state == "ready" ? "" : info,
              kinds=c.groups, groups, pick, picked, lasso=e.pickmode == :lasso, legend, error, job=job_json(e),
              options=option_groups(v, "boundaries"))                # PFEM: the catalog's options of page "boundaries"
end

function page_calls(::BoundariesPage)
    return (; set_side       = act((e, side, j) -> set_bc!(e.values, side, e.values.catalog.boundary[julia_index(j)])),
              boundary_mesh  = act(e -> start_mesh!(e)),
              boundary_poll  = act(e -> poll_mesh!(e)),
              set_pickmode   = act((e, j) -> (e.pickmode = j == 1 ? :lasso : :box)),
              add_group      = act((e, j) -> isnothing(e.selection) ? (e.status[] = "Pick nodes first: click, or drag a box or a lasso.") :
                                                 (add_group!(e.values, e.selection[1], julia_index(j)); e.selection = nothing)),
              set_group_kind = act((e, k, j) -> set_group_kind!(e.values, julia_index(k), julia_index(j))),
              rename_group   = act((e, k, text) -> rename_group!(e.values, julia_index(k), text)),
              delete_group   = act((e, k) -> delete_group!(e.values, julia_index(k))),
              set_group_value = act((e, k, key, text) -> set_group_value!(e.values, julia_index(k), key, text)))
end
