# Copied from EasyDraw.jl @ 7cca3ad : src/pages/options/options.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Options page (PFEM: no Load catalog…, the host's catalog is fixed; `load_catalog!` stays, tested): its options, page by page (the first part of their
# keys): a drop-down, a numeric field with presets or a list of check boxes each, ticked to override the default.

"The Options page: the catalog and its options (`Values`)."
struct OptionsPage <: AbstractPage end
page_name(::OptionsPage)  = :options
page_label(::OptionsPage) = "Options"
page_qml(::OptionsPage)   = joinpath(@__DIR__, "OptionsPage.qml")
needs_values(::OptionsPage) = true

# PFEM: every section at once, under its heading (EasyDraw shows one section, picked from a drop-down); the element and
# the sizing are left out when the window has a Mesh page, which picks them
function page_json(::OptionsPage, e)
    v = e.values
    secs = sections(v.catalog)
    skip = any(p -> p isa MeshPage, e.pages) ? [element_option(), sizing_option(), size_option()] : String[]
    groups = [(; name=sec, rows=option_rows_json(v, sec, skip)) for sec ∈ secs]
    return (; sections=secs, groups=filter(g -> !isempty(g.rows), groups), none=isempty(secs))
end
# the rows of section `sec` (but the keys in `skip`), the lists last: a drop-down, a numeric field (with presets)
# or a list of values (shown by their names, when the catalog gives them)
function option_rows_json(v::Values, sec, skip)
    page = sort(filter(f -> key_path(f.key)[1] == sec && f.key ∉ skip, v.catalog.options); by=f -> f.kind == :list)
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

function page_calls(::OptionsPage)
    return (;
        set_option   = act((e, k, j) -> set_option!(e.values, k, julia_index(j))),
        type_option  = act((e, k, text) -> type_option!(e.values, k, text)),
        tick_option  = act((e, k, on) -> tick_option!(e.values, k, Bool(on))),
        tick_value   = act((e, k, i, on) -> tick_value!(e.values, k, julia_index(i), Bool(on))),
    )
end
