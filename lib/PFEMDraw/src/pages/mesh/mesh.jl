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
  `(ξ, η)`, on the reference triangle `(0,0)`, `(1,0)`, `(0,1)`; optionally `mixed`, whether the pressure is used (if
  `false`, drawn faded and the legend says so);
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

# the catalog option the page picks the element with, and the zone property it sets the number of elements with (PFEM:
# by part since 2026-11-20, the discretization's; until then `mesh.element`, `mesh.elements`)
element_option() = "discretization.element"
elements_field() = "discretization.elements"
# PFEM: the catalog options choosing how the zones are sized: `elements` (each zone's `discretization.elements`) or `h`
# (one element size, `discretization.h` [m], each zone's count following from its area); the page shows both, the
# Options page neither
sizing_option() = "discretization.sizing"
size_option()   = "discretization.h"
# PFEM: the formulation (it decides whether the element's pressure is used) and the mixed one's penalty, chosen with the
# element on this page rather than on the Options page
formulation_option() = "discretization.formulation"
penalty_option()     = "sequence.gamma"
# the options this page shows, left out of the Options page
mesh_page_options() = [element_option(), sizing_option(), size_option(), formulation_option(), penalty_option()]
function sizing_field(v::Values, key)
    i = findfirst(f -> f.key == key, v.catalog.options)
    return isnothing(i) ? nothing : v.catalog.options[i]
end
# whether the zones are sized by one element size h
function uniform_size(v::Values)
    return !isnothing(sizing_field(v, sizing_option())) && !isnothing(sizing_field(v, size_option())) &&
           string(current(v, sizing_option())) == "h"
end
# a zone property the Mesh page shows rather than the Physics page: its key starts with "discretization." (PFEM)
mesh_field(f::Field) = startswith(f.key, "discretization.")

function page_json(::MeshPage, e)
    v = e.values
    f = sizing_field(v, element_option())
    keep = element_choices(e)
    names = isnothing(f) ? String[] : isempty(f.names) ? string.(f.values) : f.names
    choices = names[keep]
    index = isnothing(f) ? -1 : qml_index(something(findfirst(k -> string(f.values[k]) == string(current(v, f.key)), keep), 1))
    zones = zone_counts(e)
    el = case_element(e)
    err = haskey(el, :error) ? el.error : ""
    element = haskey(el, :error) ? nothing : el
    state, info = mesh_state(e)
    return (; choices, index, error=err, element, state, info, zones, sizing=sizing_json(v), formulation=formulation_json(v),
              job=job_json(e))
end
# PFEM: the element option's values offered (their indices): those the host's element description allows (`allowed`,
# e.g. for the formulation picked), else all
function element_choices(e)
    f = sizing_field(e.values, element_option())
    isnothing(f) && return Int[]
    el = case_element(e)
    allowed = haskey(el, :allowed) ? string.(el.allowed) : string.(f.values)
    keep = [k for (k, x) ∈ enumerate(f.values) if string(x) ∈ allowed]
    return isempty(keep) ? collect(eachindex(f.values)) : keep
end
# PFEM: pick the formulation; an element it does not allow becomes the first it does (said in the status line)
function set_formulation!(e, j)
    set_option!(e.values, formulation_option(), j)
    f = sizing_field(e.values, element_option())
    isnothing(f) && return e
    keep = element_choices(e)
    now  = string(current(e.values, f.key))
    if !any(k -> string(f.values[k]) == now, keep)
        set_option!(e.values, f.key, keep[1])
        name = isempty(f.names) ? string(f.values[keep[1]]) : f.names[keep[1]]
        e.status[] = "This formulation cannot use $now: the element is now $name."
    end
    return e
end
# the formulation: its names, the one picked, whether it is mixed, and the penalty (shown when mixed)
function formulation_json(v::Values)
    f, fg = sizing_field(v, formulation_option()), sizing_field(v, penalty_option())
    isnothing(f) && return (; has=false, names=String[], index=-1, mixed=false, gamma="", label="", haspenalty=false)
    vals = string.(f.values)
    index = qml_index(something(findfirst(==(string(current(v, f.key))), vals), 1))
    return (; has=true, names=isempty(f.names) ? vals : f.names, index, mixed=string(current(v, f.key)) == "mixed",
              gamma=isnothing(fg) ? "" : fmt(current(v, fg.key)), label=isnothing(fg) ? "" : fg.label, haspenalty=!isnothing(fg))
end
# the sizing choice: its names, the one picked, and h (blank: no such options in the catalog)
function sizing_json(v::Values)
    f, fh = sizing_field(v, sizing_option()), sizing_field(v, size_option())
    (isnothing(f) || isnothing(fh)) && return (; has=false, names=String[], index=-1, uniform=false, h="")
    names = isempty(f.names) ? string.(f.values) : f.names
    index = qml_index(something(findfirst(==(string(current(v, f.key))), string.(f.values)), 1))
    return (; has=true, names, index, uniform=uniform_size(v), h=fmt(current(v, fh.key)), label=fh.label)
end
# the mesh's state (`none`, `stale`, `error`, `ready`) and what to say of it
function mesh_state(e)
    isnothing(e.job) || return ("meshing", "Meshing…")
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

# each zone's number of elements (the zone property `discretization.elements`): its name, colour, value (blank: the default) and
# the default; PFEM: with one element size h, the count it gives instead (`derived`, about 2A/h², not editable)
function zone_counts(e)
    v, g = e.values, e.geometry
    i = findfirst(f -> f.key == elements_field(), v.catalog.zone)
    isnothing(i) && return []
    d = get(zone_defaults(v), elements_field(), nothing)
    area = uniform_size(v) ? editor_zone_areas(e) : nothing
    h = uniform_size(v) ? Float64(current(v, size_option())) : NaN
    return map(enumerate(g.regions)) do (k, rg)
        x = get(zone_values(v, rg.id), elements_field(), nothing)
        derived = isnothing(area) ? "" : "≈ $(max(1, round(Int, 2 * area[k] / h^2))) elements"
        (; name=rg.name, color=zone_color(k), value=x isa Real ? string(round(Int, x)) : "",
           default=d isa Real ? "default $(round(Int, d))" : "", derived)
    end
end
# PFEM: the zones' areas where they apply (`zone_areas`), cached until the geometry changes; nothing while the
# geometry cannot be partitioned
function editor_zone_areas(e)
    g = e.geometry
    key = hash((g.L, g.nel, g.width, [(rg.id, rg.vertices, rg.sizes, rg.centre, rg.radius) for rg ∈ g.regions]))
    return cached!(e, :zone_areas, key) do
        try
            zone_areas(partition(current_layout(g); background=false), length(g.regions))
        catch
            nothing
        end
    end
end

function page_calls(::MeshPage)
    return (; generate_mesh = act(e -> start_mesh!(e)),
              mesh_poll     = act(e -> poll_mesh!(e)),
              set_element  = act((e, j) -> set_option!(e.values, element_option(), element_choices(e)[julia_index(j)])),
              set_elements = act((e, k, text) -> set_prop!(e.values, e.geometry.regions[julia_index(k)].id, elements_field(), text)),
              set_sizing   = act((e, j) -> set_option!(e.values, sizing_option(), julia_index(j))),
              set_size     = act((e, text) -> type_option!(e.values, size_option(), text)),
              set_formulation = act((e, j) -> set_formulation!(e, julia_index(j))),
              set_penalty  = act((e, text) -> type_option!(e.values, penalty_option(), text)))
end
