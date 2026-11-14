# PFEM: new in PFEMDraw (not in EasyDraw). The Workflow page: the run's stages, in order, each with the settings the
# catalog's stage fields offer (`Catalog.stage`), shown by their `show_if` (the stage's own values, then the options).

"The Workflow page: the run's stages (`Values`: `run[\"stage\"]`), added, removed, moved and set."
struct WorkflowPage <: AbstractPage end
page_name(::WorkflowPage)  = :workflow
page_label(::WorkflowPage) = "Workflow"
page_qml(::WorkflowPage)   = joinpath(@__DIR__, "WorkflowPage.qml")
needs_values(::WorkflowPage) = true

function page_json(::WorkflowPage, e)
    v = e.values
    function row(st, f)                                       # a drop-down (menu) or a text field, as the run settings
        x = stage_value(st, f)
        f.kind == :menu && return (; key=f.key, label=f.label, kind="menu", values=isempty(f.names) ? string.(f.values) : f.names,
                                     index=qml_index(something(findfirst(==(x), f.values), 1)), value="")
        return (; key=f.key, label=f.label, kind="text", values=String[], index=-1, value=isnothing(x) ? "" : fmt(x))
    end
    stages_json = [(; title="Stage $k", rows=[row(st, f) for f ∈ v.catalog.stage if stage_shown(v, st, f)])
                   for (k, st) ∈ enumerate(stages(v))]
    return (; stages=stages_json, none=isempty(v.catalog.stage))
end

function page_calls(::WorkflowPage)
    return (;
        add_stage    = act(e -> add_stage!(e.values)),
        remove_stage = act((e, i) -> remove_stage!(e.values, julia_index(i))),
        move_stage   = act((e, i, d) -> move_stage!(e.values, julia_index(i), Int(d))),
        set_stage    = act((e, i, key, text) -> set_stage!(e.values, julia_index(i), key, text)),
        pick_stage   = act((e, i, key, j) -> pick_stage!(e.values, julia_index(i), key, julia_index(j))),
    )
end
