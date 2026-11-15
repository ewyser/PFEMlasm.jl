# PFEM: new in PFEMDraw (not in EasyDraw). The Workflow page: the model's periods and their steps, paired in order, each
# box a period with the settings the catalog's period fields offer (`Catalog.period`: what happens over it) and its
# steps' (`Catalog.steps`: how finely it is followed), shown by their `show_if` (the period's and its steps' own values,
# then the options).

"The Workflow page: the periods (`Values`: `time[\"period\"]`) and their steps (`run[\"steps\"]`), added, removed, moved and set together."
struct WorkflowPage <: AbstractPage end
page_name(::WorkflowPage)  = :workflow
page_label(::WorkflowPage) = "Workflow"
page_qml(::WorkflowPage)   = joinpath(@__DIR__, "WorkflowPage.qml")
needs_values(::WorkflowPage) = true

function page_json(::WorkflowPage, e)
    v = e.values
    function row(st, f)                                       # a drop-down (menu) or a text field, as the run settings
        x = entry_value(st, f)
        f.kind == :menu && return (; key=f.key, label=f.label, kind="menu", values=isempty(f.names) ? string.(f.values) : f.names,
                                     index=qml_index(something(findfirst(==(x), f.values), 1)), value="")
        return (; key=f.key, label=f.label, kind="text", values=String[], index=-1, value=isnothing(x) ? "" : fmt(x))
    end
    entry(list, k) = k ≤ length(list) ? list[k] : Dict{String,Any}()
    periods_json = [(; title="Period $k",
                       rows=[[row(entry(periods(v), k), f) for f ∈ v.catalog.period if period_shown(v, k, f)];
                             [row(entry(period_steps(v), k), f) for f ∈ v.catalog.steps if period_shown(v, k, f)]])
                    for k ∈ 1:workflow_length(v)]
    return (; periods=periods_json, none=isempty(v.catalog.steps) && isempty(v.catalog.period))
end

function page_calls(::WorkflowPage)
    return (;
        add_period    = act(e -> add_period!(e.values)),
        remove_period = act((e, i) -> remove_period!(e.values, julia_index(i))),
        move_period   = act((e, i, d) -> move_period!(e.values, julia_index(i), Int(d))),
        set_period    = act((e, i, key, text) -> set_period!(e.values, julia_index(i), key, text)),
        pick_period   = act((e, i, key, j) -> pick_period!(e.values, julia_index(i), key, julia_index(j))),
    )
end
