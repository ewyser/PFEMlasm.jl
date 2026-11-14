# Copied from EasyDraw.jl @ 7cca3ad : src/pages/options/options.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Options page (PFEM: no Load catalog…, the host's catalog is fixed; `load_catalog!` stays, tested): its options, page by page (the first part of their
# keys): a drop-down, a numeric field with presets or a list of check boxes each, ticked to override the default.

"The Options page: the catalog and its options (`Values`)."
struct OptionsPage <: AbstractPage end
page_name(::OptionsPage)  = :options
page_label(::OptionsPage) = "Options"
page_qml(::OptionsPage)   = joinpath(@__DIR__, "OptionsPage.qml")
needs_values(::OptionsPage) = true

# PFEM: every section at once, under its heading (EasyDraw shows one section, picked from a drop-down); the element,
# the formulation and the sizing are left out when the window has a Mesh page, which picks them
function page_json(::OptionsPage, e)
    v = e.values
    skip = any(p -> p isa MeshPage, e.pages) ? mesh_page_options() : String[]
    groups = option_groups(v, "options", skip)
    return (; sections=sections(v.catalog, "options"), groups, none=isempty(groups))
end
# PFEM: the option rows a page shows (the catalog's fields of `page` in no Physics section, shown by `show_if`, but the
# keys in `skip`), by the first part of their keys, each under its heading; the Physics and Boundaries pages show theirs
# too (their calls are the frame's)
function option_groups(v::Values, page, skip=String[])
    groups = [(; name=sec, rows=option_rows_json(v, f -> key_path(f.key)[1] == sec && f.key ∉ skip && f.page == page && isempty(f.section)))
              for sec ∈ sections(v.catalog, page)]
    return filter(g -> !isempty(g.rows), groups)
end
# the rows of the options `pick` keeps (and `show_if` shows), the lists last: a drop-down, a numeric field (with presets)
# or a list of values (shown by their names, when the catalog gives them)
function option_rows_json(v::Values, pick)
    page = sort(filter(f -> pick(f) && shown(v, f), v.catalog.options); by=f -> f.kind == :list)
    return map(page) do f
        sec, path = key_path(f.key)
        vals = string.(f.values)
        cur  = getoption(v.options, sec, path)
        now  = something(cur, Some(f.default))
        row  = (; key=f.key, label=f.label, checked=!isnothing(cur), values=isempty(f.names) ? vals : f.names)
        f.kind == :list ? (; row..., kind="list", text="", index=-1, picks=vals .∈ Ref(string.(now))) :
        f.kind == :menu ? (; row..., kind="menu", text="", index=qml_index(something(findfirst(==(string(now)), vals), 1))) :
                          (; row..., kind="numeric", text=fmt(now), index=-1)
    end
end

# PFEM: the option rows' calls are the frame's (`frame_calls`), since the Physics and Boundaries pages show rows too
page_calls(::OptionsPage) = (;)
