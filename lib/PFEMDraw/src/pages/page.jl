# Copied from EasyDraw.jl @ 7cca3ad : src/pages/page.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# A page of the window: one Julia file and one QML file each, under src/pages/<page>/. A window shows the pages it is
# given (`draw`, `assign`), as tabs; the frame (window/: the canvas, the tabs, the status line) knows no page.

"""
    AbstractPage

A page of the drawing window: `LayoutPage`, `PhysicsPage`, `OptionsPage`, `CreatePage`. A page defines

- `page_name(p)` (a `Symbol`), `page_label(p)` (its tab) and `page_qml(p)` (its QML file, beside its Julia file);
- `page_json(p, editor)`: what its panel shows (the panel carries the page shown only);
- `page_calls(p)`: what its QML calls, `name => function` (registered for the window's pages only);

and, where it differs from the defaults here:
- `needs_values(p)`: whether it edits values, so that the window needs a catalog (default: no);
- `page_part(p, editor)`: the part of the state it edits, whose undo it has (default: none);
- `press!`, `move!`, `release!`, `key!` on the canvas (default: a drag pans, a click selects a zone; Cmd/Ctrl+Z
  undo, Shift+Cmd/Ctrl+Z or Cmd/Ctrl+Y redo);
- `page_overlay(p, editor, P)`: what it adds to the canvas (default: nothing; the zones' vertices hidden);
- PFEM: `page_points(p)`: whether the canvas shows the points (default: yes); `page_background(p, editor, t)`: what it
  adds to the canvas's background, under the overlay (default: nothing; `t` the pixel transform).
"""
abstract type AbstractPage end

needs_values(::AbstractPage) = false
page_part(::AbstractPage, e) = nothing
page_calls(::AbstractPage) = (;)
function press!(::AbstractPage, e, p; right::Bool=false)
    return right ? e : grab!(e, p)
end
function move!(::AbstractPage, e, p)
    e.cursor, e.readout = nothing, ""
    return e
end
function release!(::AbstractPage, e)
    return e
end
function key!(::AbstractPage, e, key::AbstractString; cmd::Bool=false, shift::Bool=false)
    cmd && (key == "y" || (key == "z" && shift)) && return redo!(e)
    cmd && key == "z" && return undo!(e)
    return e
end
# PFEM: the points shown, and a page's own background layer (the Mesh page's mesh)
page_points(::AbstractPage) = true
page_background(::AbstractPage, e, t) = nothing
function page_overlay(::AbstractPage, e, P)
    return (; handles=false, sketch=[], cursor=nothing, handle=nothing, picked=nothing, calib=[])
end
