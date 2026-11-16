# PFEM: new in PFEMDraw (not in EasyDraw). The Workflow page: the sequence, the entries the model goes through in order
# (a program's periods, …, as its catalog names them, `Catalog.entry`), each a box with the settings the catalog's
# sequence fields offer (`Catalog.sequence`), shown by their `show_if` (the entry's own values, then the options).

"The Workflow page: the sequence's entries (`Values`: `sequence`), added, removed, moved and set."
struct WorkflowPage <: AbstractPage end
page_name(::WorkflowPage)  = :workflow
page_label(::WorkflowPage) = "Workflow"
page_qml(::WorkflowPage)   = joinpath(@__DIR__, "WorkflowPage.qml")
needs_values(::WorkflowPage) = true

function page_json(::WorkflowPage, e)
    v = e.values
    function row(entry, f)                                    # a drop-down (menu) or a text field, as the run settings
        x = entry_value(entry, f)
        f.kind == :menu && return (; key=f.key, label=f.label, kind="menu", values=isempty(f.names) ? string.(f.values) : f.names,
                                     index=qml_index(something(findfirst(==(x), f.values), 1)), value="")
        return (; key=f.key, label=f.label, kind="text", values=String[], index=-1, value=isnothing(x) ? "" : fmt(x))
    end
    name    = uppercasefirst(v.catalog.entry)
    entries = [(; title="$name $k", rows=[row(v.sequence[k], f) for f ∈ v.catalog.sequence if entry_shown(v, k, f)])
               for k ∈ eachindex(v.sequence)]
    return (; entries, heading="$(name)s", add="+ Add $(v.catalog.entry)", none=isempty(v.catalog.sequence))
end

function page_calls(::WorkflowPage)
    return (;
        add_entry    = act(e -> add_entry!(e.values)),
        remove_entry = act((e, i) -> remove_entry!(e.values, julia_index(i))),
        move_entry   = act((e, i, d) -> move_entry!(e.values, julia_index(i), Int(d))),
        set_entry    = act((e, i, key, text) -> set_entry!(e.values, julia_index(i), key, text)),
        pick_entry   = act((e, i, key, j) -> pick_entry!(e.values, julia_index(i), key, julia_index(j))),
    )
end
