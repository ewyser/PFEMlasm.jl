# Copied from EasyDraw.jl @ 7cca3ad : src/pages/options/options.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Options page: the catalog (Load catalog… replaces it), then its options, page by page (the first part of their
# keys): a drop-down, a numeric field with presets or a list of check boxes each, ticked to override the default.

"The Options page: the catalog and its options (`Values`)."
struct OptionsPage <: AbstractPage end
page_name(::OptionsPage)  = :options
page_label(::OptionsPage) = "Options"
page_qml(::OptionsPage)   = joinpath(@__DIR__, "OptionsPage.qml")
needs_values(::OptionsPage) = true

function page_json(::OptionsPage, e)
    v = e.values
    secs = sections(v.catalog)
    return (; sections=secs, section=qml_index(findfirst(==(v.section), secs)), rows=option_rows_json(v), none=isempty(secs))
end
# the rows of the current options page (its section), the lists last: a drop-down, a numeric field (with presets)
# or a list of values (shown by their names, when the catalog gives them)
function option_rows_json(v::Values)
    page = sort(filter(f -> key_path(f.key)[1] == v.section, v.catalog.options); by=f -> f.kind == :list)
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
        set_section  = act((e, i) -> set_section!(e.values, julia_index(i))),
        set_option   = act((e, k, j) -> set_option!(e.values, k, julia_index(j))),
        type_option  = act((e, k, text) -> type_option!(e.values, k, text)),
        tick_option  = act((e, k, on) -> tick_option!(e.values, k, Bool(on))),
        tick_value   = act((e, k, i, on) -> tick_value!(e.values, k, julia_index(i), Bool(on))),
        load_catalog = act((e, url) -> load_catalog!(e.values, localpath(url))),       # Load catalog…
    )
end
