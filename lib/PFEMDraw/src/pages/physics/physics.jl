# Copied from EasyDraw.jl @ 7cca3ad : src/pages/physics/physics.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Physics page: the values assigned to the geometry: each zone's (the selected one's; PFEM: by the catalog's
# sections, each switched on or off, e.g. which physics the problem has, with its options), their defaults, a boundary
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
# beside it, and the settings' own defaults (a file's) still apply. PFEM: the zone first, its properties in no section
# under it, then the catalog's sections (`Catalog.sections`), each a check box (its switch option) unrolling, while on,
# its options and the zone's properties of that section
function page_json(::PhysicsPage, e)
    g, v = e.geometry, e.values
    c, i = v.catalog, g.selected
    zd = zone_defaults(v)
    default(f) = (d = get(zd, f.key, nothing); d isa Real ? "default $(round(d*f.scale; sigdigits=6))" : "")
    zv = i == 0 ? Dict{String,Any}() : zone_values(v, g.regions[i].id)
    value(f) = (x = get(zv, f.key, nothing); x isa Real ? num(x*f.scale) : "")
    function props(section)                                  # PFEM: the mesh's are on the Mesh page
        fields = [f for f ∈ c.zone if f.section == section && shown(v, f) && !mesh_field(f)]
        return i == 0 ? [] : [(; key=f.key, label=f.label, default=default(f), value=value(f)) for f ∈ fields]
    end
    sections = map(c.sections) do sec
        on = string(current(v, sec.switch)) == "on"
        rows = on ? option_rows_json(v, f -> f.section == sec.key && f.key != sec.switch) : []
        (; sec.key, sec.label, sec.switch, on, options=isempty(rows) ? [] : [(; name="", rows)], props=on ? props(sec.key) : [])
    end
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
              props=props(""), sections, kinds, bcs, note=join(notes, " "), options=option_groups(v, "physics"))
end

"""
    switch_section!(values, key, on)

Switch the catalog's section option `key` (a menu of `"on"` and `"off"`) on or off (PFEM); refused, with a status
message, when the sections then on are not one of the catalog's `combinations`.
"""
function switch_section!(v::Values, key, on::Bool)
    c = v.catalog
    now = Set(sec.key for sec ∈ c.sections if (sec.switch == key ? on : string(current(v, sec.switch)) == "on"))
    if !isempty(c.combinations) && sort(collect(now)) ∉ c.combinations
        labels(keys) = join([sec.label for sec ∈ c.sections if sec.key ∈ keys], " + ")   # in the sections' order
        offered = join(labels.(c.combinations), ", ")
        v.status[] = (isempty(now) ? "At least one is needed" : labels(now) * " together: not offered") *
                     " (offered: $offered)."
        return v
    end
    setoption!(v.options, key_path(key)..., on ? "on" : "off")
    return v
end

function page_calls(::PhysicsPage)
    return (;
        set_prop    = act((e, key, text) -> set_prop!(e.values, zone_id(e.geometry), key, text)),
        set_bc      = act((e, side, j) -> set_bc!(e.values, side, e.values.catalog.boundary[julia_index(j)])),
        switch_section = act((e, key, on) -> switch_section!(e.values, key, Bool(on))),
    )
end
