# Copied from EasyDraw.jl @ 7cca3ad : src/pages/create/create.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Create page: the run settings (when the window assigns values and the catalog has some), the host's checks, and
# Create… (a folder: the host's `save` writes the case there) or Cancel.

"The Create page: the run settings, the checks, Create… and Cancel."
struct CreatePage <: AbstractPage end
page_name(::CreatePage)  = :create
page_label(::CreatePage) = "Create"
page_qml(::CreatePage)   = joinpath(@__DIR__, "CreatePage.qml")

function page_json(::CreatePage, e)
    v = e.values
    fields = isnothing(v) ? [] : [run_row(v, f) for f ∈ v.catalog.run if shown(v, f)]
    ch = checks(e)
    return (; fields, folder=e.geometry.folder,
              errors=join("✗ " .* ch.errors, "\n"), warnings=join("! " .* ch.warnings, "\n"), info=join(ch.info, "\n"))
end
# a run setting's row: a drop-down (menu) or a text field
function run_row(v::Values, f::Field)
    x = get(v.run, f.key, f.default)
    f.kind == :menu && return (; key=f.key, label=f.label, kind="menu", values=string.(f.values),
                                 index=qml_index(something(findfirst(==(string(x)), string.(f.values)), 1)), value="")
    return (; key=f.key, label=f.label, kind="text", values=String[], index=-1, value=isnothing(x) ? "" : fmt(x))
end

function page_calls(::CreatePage)
    return (;
        pick_run = act((e, key, j) -> pick_run!(e.values, key, julia_index(j))),     # a run setting's drop-down
        set_run  = act((e, key, text) -> set_run!(e.values, key, text)),
        ready    = () -> ready!(EDITOR[]),
        create   = url -> create!(EDITOR[], localpath(String(url))),
    )
end
