# Copied from EasyDraw.jl @ 7cca3ad : src/window/window.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The window of `draw` (Qt Quick, through QML.jl): a thin view of an `Editor` (src/editor/), which holds the state and
# every edit.

# QML (Qt) takes seconds to load, and makes code loaded before it recompile: loaded by the first window, not with
# PFEMDraw or a package using it; its functions, newer than the caller, are called through `invokelatest`
qml() = Base.require(@__MODULE__, :QML)

const EDITOR = Ref{Editor}()                                 # the editor the open window shows
const QMLFILE = joinpath(@__DIR__, "PFEMDraw.qml")

# ---- what QML calls (`Julia.<name>(…)`), on the open window's editor: QML's strings arrive as Julia strings, its
# 0-based indices go through `julia_index`; an action returns nothing (QML needs no editor back)

plain(x) = x isa AbstractString ? String(x) : x
act(f) = (args...) -> (f(EDITOR[], plain.(args)...); nothing)
todata(e, px, py, w, h) = transform(e, w, h).todata(px, py)
# the frame's calls: the canvas (its two layers, the mouse, the wheel, keys), the panel, the tabs, undo and redo (the
# page's part), the zone selected (Layout and Physics both select), the points shown, Start from a file…, closing
function frame_calls()
    return (;
        background = (w, h) -> background_json(EDITOR[], Float64(w), Float64(h)),
        overlay    = (w, h) -> overlay_json(EDITOR[], Float64(w), Float64(h)),
        panel      = () -> panel_json(EDITOR[]),
        press      = act((e, px, py, right, middle, w, h) -> press!(e, todata(e, px, py, w, h)...; right=Bool(right), pan=Bool(middle))),
        move       = act((e, px, py, w, h) -> move!(e, todata(e, px, py, w, h)...)),
        release    = act(release!),
        leave      = act(leave!),
        wheel      = act((e, px, py, angle, dx, dy, zoom, w, h) -> begin                    # a trackpad's pixels: content moves
                         t = transform(e, w, h)
                         wheel!(e, t.todata(px, py)..., Float64(angle), (dx/t.s, -dy/t.s); zoom=Bool(zoom))
                     end),
        pinch      = act((e, px, py, scale, w, h) -> zoom!(e, todata(e, px, py, w, h)..., 1/Float64(scale))),   # about its centre
        fit_view   = act(fit!),
        key        = act((e, name, cmd, shift) -> key!(e, name; cmd=Bool(cmd), shift=Bool(shift))),
        set_page   = act((e, i) -> set_page!(e, julia_index(i))),                     # a tab: its page
        undo       = act(undo!),
        redo       = act(redo!),
        select_zone = act((e, i) -> select_zone!(e.geometry, julia_index(i))),
        show_points = act((e, on) -> e.points = Bool(on)),
        load       = act((e, url) -> load!(e, localpath(url))),
        cancel     = act(cancel!),
        # PFEM: an option row's, on whichever page shows it (Options, Physics, Boundaries)
        set_option  = act((e, k, j) -> set_option!(e.values, k, julia_index(j))),
        type_option = act((e, k, text) -> type_option!(e.values, k, text)),
        tick_option = act((e, k, on) -> tick_option!(e.values, k, Bool(on))),
        tick_value  = act((e, k, i, on) -> tick_value!(e.values, k, julia_index(i), Bool(on))),
    )
end
"""
    qml_calls(editor) -> NamedTuple

What the window's QML may call by name: the frame's (`frame_calls`) and those of the editor's pages (`page_calls`),
whose names are all different.
"""
function qml_calls(e::Editor)
    calls = [frame_calls(); [page_calls(p) for p ∈ e.pages]]
    names = reduce(vcat, collect.(keys.(calls)))
    allunique(names) || throw(ArgumentError("calls named twice: $(unique(filter(n -> count(==(n), names) > 1, names)))"))
    return merge(calls...)
end

# registered for each window: QML.jl forgets them when a window's application ends, so registering once
# (in __init__) left a second window of the same session with none
function register_functions(e::Editor)
    foreach(((name, f),) -> Base.invokelatest(qml().qmlfunction, string(name), f), pairs(qml_calls(e)))
end

"""
    window(editor; shots=nothing, startdir=pwd())

Open the QML window on an `Editor` (`draw` and `assign` make one), blocking until Create…, Cancel or closing it; the
editor's `result` is then the case created, or `nothing`. With `shots = (dir, pages)` (page names, e.g.
`[:layout, :create]`) the window instead saves a PNG of each listed page into `dir` (`layout.png`, …) and closes (for
tests and documentation; run it with `QT_QPA_PLATFORM=offscreen`). Its file and folder dialogs start in `startdir`. The
first window of a session loads QML, which takes a few seconds.
"""
function window(e::Editor; shots=nothing, startdir=pwd())
    EDITOR[] = e
    isnothing(shots) || (ENV["QT_QUICK_CONTROLS_STYLE"] = get(ENV, "QT_QUICK_CONTROLS_STYLE", "Fusion"))
    register_functions(e)
    names = isnothing(shots) ? Symbol[] : filter(n -> any(p -> page_name(p) == n, e.pages), Symbol.(collect(shots[2])))   # the pages it has
    tabs  = [qml_index(findfirst(p -> page_name(p) == n, e.pages)) for n ∈ names]
    Base.invokelatest(qml().loadqml, QMLFILE; shotdir=isnothing(shots) ? "" : shots[1], shotnames=string.(names),
                      shottabs=tabs, startdir=fileurl(startdir))
    @info "Drawing window open: $(join(page_label.(e.pages), ", ")), then click Create… (Cancel or closing the window aborts)"
    Base.invokelatest(qml().exec)
    return e
end
