# Copied from EasyDraw.jl @ 7cca3ad : src/pages/physics/physics.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Physics page: the values assigned to the geometry (PFEM: first the catalog's options of page "physics", e.g. which
# physics the problem has and their constants): each zone's (the selected one's), their defaults, a boundary
# kind per side (PFEM: unless the window has a Boundaries page, which has them). Its canvas selects a zone; its undo is the values'. The shapes are the Layout page's, or the layout's
# when the window only assigns (`assign`).

"The Physics page: each zone's values, their defaults and the sides (`Values`)."
struct PhysicsPage <: AbstractPage end
page_name(::PhysicsPage)  = :physics
page_label(::PhysicsPage) = "Physics"
page_qml(::PhysicsPage)   = joinpath(@__DIR__, "PhysicsPage.qml")
needs_values(::PhysicsPage) = true
page_part(::PhysicsPage, e) = e.values

# PFEM: no Defaults rows (EasyDraw lists every zone field a second time for them); each zone field shows its default
# beside it, and the settings' own defaults (a file's) still apply
function page_json(::PhysicsPage, e)
    g, v = e.geometry, e.values
    c, i = v.catalog, g.selected
    zd = zone_defaults(v)
    default(f) = (d = get(zd, f.key, nothing); d isa Real ? "default $(round(d*f.scale; sigdigits=6))" : "")
    fields = [f for f ∈ c.zone if shown(v, f) && !mesh_field(f)]   # PFEM: the mesh's are on the Mesh page
    zv = i == 0 ? Dict{String,Any}() : zone_values(v, g.regions[i].id)
    value(f) = (x = get(zv, f.key, nothing); x isa Real ? num(x*f.scale) : "")
    props = i == 0 ? [] : [(; key=f.key, label=f.label, default=default(f), value=value(f)) for f ∈ fields]
    D = isnothing(g.width) ? 2 : 3
    apart = any(p -> p isa BoundariesPage, e.pages)           # PFEM: the sides on the Boundaries page, when there is one
    kinds = apart ? String[] : c.boundary
    bcs = isempty(kinds) ? [] : [(; side=n, index=qml_index(findfirst(==(get(v.sides, n, c.side)), kinds))) for n ∈ side_names(D)]
    drawn = any(p -> p isa LayoutPage, e.pages)
    notes = String[]
    isempty(c.zone) && push!(notes, "This catalog has no zone properties.")
    isempty(kinds) && !apart && push!(notes, "This catalog has no boundary kinds.")
    isempty(g.regions) && !isempty(c.zone) && push!(notes, drawn ? "No zones yet: draw them on Layout." : "The layout has no zones.")
    return (; zones=(; names=zone_names(g), selected=qml_index(i == 0 ? nothing : i), color=i == 0 ? "" : zone_color(i)),
              props, kinds, bcs, note=join(notes, " "), options=option_groups(v, "physics"))   # PFEM: the catalog's physics options
end

function page_calls(::PhysicsPage)
    return (;
        set_prop    = act((e, key, text) -> set_prop!(e.values, zone_id(e.geometry), key, text)),
        set_bc      = act((e, side, j) -> set_bc!(e.values, side, e.values.catalog.boundary[julia_index(j)])),
    )
end
