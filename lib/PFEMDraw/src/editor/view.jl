# Copied from EasyDraw.jl @ 7cca3ad : src/editor/view.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# What the QML view reads: the canvas and the side panel as JSON strings, in the canvas's pixels.
# Independent of Qt (PFEMDraw's tests check it without a window).

# ---- JSON for QML (the canvas and the panel read their contents as JSON strings)

# QML counts from 0, Julia from 1: every index crosses the boundary here, out with `qml_index` (no item → -1)
# and back with `julia_index`; the QML file does no index arithmetic
qml_index(i) = isnothing(i) ? -1 : i - 1
julia_index(i) = Int(i) + 1

# a local file as a URL for QML (the dialogs' start folder, the picture), and a URL from Qt's dialogs as a local
# file: percent-decoded (Qt sends "#", "%" and the like escaped, UTF-8 bytes when encoded), and Windows'
# "file:///C:/…" as "C:/…"
fileurl(f) = "file://" * replace(abspath(f), "%" => "%25", " " => "%20", "#" => "%23")
percent_decode(s) = replace(s, r"(%[0-9A-Fa-f]{2})+" => m -> String(parse.(UInt8, split(m[2:end], '%'); base=16)))
function localpath(url)
    u = String(url); startswith(u, "file://") || return u
    p = percent_decode(u[8:end])
    return occursin(r"^/[A-Za-z]:", p) ? p[2:end] : p
end

json(x::AbstractString) = "\"" * replace(x, "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n", "\t" => "\\t") * "\""
json(x::Symbol)  = json(string(x))
json(x::Bool)    = x ? "true" : "false"
json(x::Integer) = string(x)
json(x::Real)    = isfinite(x) ? string(round(Float64(x); sigdigits=10)) : "null"
json(::Nothing)  = "null"
json(x::Union{AbstractVector,Tuple}) = "[" * join(json.(x), ",") * "]"
json(x::NamedTuple)   = "{" * join(("$(json(string(k))):$(json(v))" for (k, v) ∈ pairs(x)), ",") * "}"
json(x::AbstractDict) = "{" * join(("$(json(string(k))):$(json(v))" for (k, v) ∈ x), ",") * "}"
struct RawJSON; s::String; end                              # already JSON (the cached points)
json(x::RawJSON) = x.s
# a number as the panel shows it (8 significant digits), and a value or number list as text
num(x) = string(round(x; sigdigits=8))
fmt(v) = v isa AbstractVector ? join(v, ", ") : string(v)
# the colour of the `k`-th zone, from a palette repeated
function zone_color(k)
    colors = ("#2f6fde", "#e0782b", "#2a9d6f", "#c43c6a", "#7a5cc7", "#b58b14", "#1f8fa6", "#6b7280")
    return colors[mod1(k, length(colors))]
end

# ---- pixels ↔ data: equal scales on both axes, margins for the axis labels. The visible area `view` fits the canvas
# and is widened along one axis, about its centre, so the axes fill the canvas: no blank margins outside them (`t.view`)

# the canvas's margins [px] around the axes, room for their labels
function canvas_padding()
    return (; left=48.0, right=12.0, top=28.0, bottom=36.0)
end
function transform(e::Editor, w, h)
    x0, x1, z0, z1 = e.view
    pad = canvas_padding()
    aw, ah = max(w - pad.left - pad.right, 1.0), max(h - pad.top - pad.bottom, 1.0)   # (a canvas not laid out yet: 0 × 0)
    s  = min(aw/(x1 - x0), ah/(z1 - z0))
    x0, z0 = (x0 + x1)/2 - aw/(2s), (z0 + z1)/2 - ah/(2s)
    topx(x, z) = (pad.left + (x - x0)*s, h - pad.bottom - (z - z0)*s)
    todata(px, py) = (x0 + (px - pad.left)/s, z0 + (h - pad.bottom - py)/s)
    return (; topx, todata, s, view=(x0, x0 + aw/s, z0, z0 + ah/s), box=(pad.left, pad.top, aw, ah))
end
nice_tick(r) = (b = 10.0^floor(log10(r/5)); m = r/5/b; b*(m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10))

# the snap cursor: green on the first vertex of the zone being drawn (a click there closes it), red while a zone
# is drawn, grey otherwise; its shape says what it snapped to (a square: a vertex, a diamond: an edge, a ring:
# the lattice, or free)
function cursor_json(e::Editor, P)
    isnothing(e.cursor) && return nothing
    q, kind = e.cursor
    color = kind == :close ? "#2a9d6f" : isnothing(e.geometry.drawing) ? "#9ca3af" : "#dc2626"
    shape = kind == :vertex ? "square" : kind == :edge ? "diamond" : "ring"
    return (; xy=P(q...), r=kind == :close ? 9 : 6, color, shape)
end
# each zone's outlines in pixels, its handles (a polygon's vertices; a circle's centre and radius handle; none where the
# page edits no shape), and the later zones that may cover part of it (`later`, QML indices; their boxes overlap): a
# point belongs to the last zone containing it, so the canvas draws a zone solid only outside those
circle_px(P, c, r; n=96, θ=0.0) = [P(c[1] + r*cos(θ + 2π*j/n), c[2] + r*sin(θ + 2π*j/n)) for j ∈ 0:n-1]
function zone_paths(e::Editor, P; handles::Bool=true)
    g = e.geometry
    boxes = bbox.(g.regions)
    map(enumerate(g.regions)) do (k, rg)
        rings, hs = iscircle(rg) ? ([circle_px(P, rg.centre, rg.radius)], [P(rg.centre...), P(radius_handle(rg)...)]) :
                                   ([[P(v...) for v ∈ r] for r ∈ zone_rings(rg)], [P(v...) for v ∈ rg.vertices])
        later = [qml_index(j) for j ∈ k+1:length(g.regions) if overlap(boxes[k], boxes[j])]
        (; rings, handles=handles ? hs : [], color=zone_color(k), selected=k == g.selected, later)
    end
end
# the zone being drawn: the polygon so far and the cursor (a triangle closed back to its first corner); a rectangle
# from its first corner to the cursor; a circle at the cursor's distance from its centre
function sketch_px(e::Editor, P)
    g = e.geometry
    d = g.drawing
    (isnothing(d) || isempty(d)) && return []
    c = isnothing(e.cursor) ? nothing : e.cursor[1]
    if g.shape == :rectangle
        a = d[1]
        return isnothing(c) ? [P(a...)] : [P(a...), P(c[1], a[2]), P(c...), P(a[1], c[2]), P(a...)]
    end
    if g.shape != :circle
        line = [[P(v...) for v ∈ d]; isnothing(c) ? [] : [P(c...)]]
        return g.shape == :triangle && length(d) == 2 ? [line; [P(d[1]...)]] : line
    end
    isnothing(c) && return [P(d[1]...)]
    ring = circle_px(P, d[1], dist(c, d[1]); θ=atan(c[2] - d[1][2], c[1] - d[1][1]))
    return [ring; [ring[1]]; [P(d[1]...)]]                    # from the cursor round, then the radius to the centre
end
"""
    background_json(editor, w, h) -> String
    overlay_json(editor, w, h) -> String

What the canvas draws, in pixels of a `w`×`h` canvas, in two layers. The background: the axes box,
ticks and title, the grid lines, the domain and its sides (in their boundary kind's colour), the
zones' fills and the points (over the fills, so each shows its zone's colour). The
overlay, on top: the zones' outlines, and what the page shown adds (`page_overlay`: on the Layout page the vertices,
the polygon being drawn, the snap cursor and the domain's resize handle), the cursor's coordinates. A mouse move repaints only the overlay, so the
points (tens of thousands on a fine mesh) are not parsed and drawn again; while vertices are dragged,
the fills and points follow on release (when the background repaints).
"""
function background_json(e::Editor, w, h)
    t = transform(e, w, h)
    P(x, z) = collect(t.topx(x, z))
    g = e.geometry
    L, nel, ni = g.L, g.nel, g.ni
    lines(n, h_, a) = [a == 1 ? [P(i*h_, 0); P(i*h_, L[2])] : [P(0, i*h_); P(L[1], i*h_)] for i ∈ 0:n]
    sub = [lines(nel[1]*ni, L[1]/(nel[1]*ni), 1); lines(nel[2]*ni, L[2]/(nel[2]*ni), 2)]
    el  = [lines(nel[1], L[1]/nel[1], 1); lines(nel[2], L[2]/nel[2], 2)]
    ends = Dict("left" => (0, 0, 0, L[2]), "right" => (L[1], 0, L[1], L[2]), "bottom" => (0, 0, L[1], 0), "top" => (0, L[2], L[1], L[2]))
    sides = [(; seg=[P(ends[n][1:2]...); P(ends[n][3:4]...)], color=side_color(e, n)) for n ∈ side_names(2)]
    fills = zone_paths(e, P)
    pts = e.points && page_points(current_page(e)) ? points_json(e, t, w, h) : RawJSON("[]")   # PFEM: per page
    mesh = page_background(current_page(e), e, t)            # PFEM: the page's own layer (the Mesh page's mesh)
    b = g.picture ? g.backdrop : nothing                     # the picture: its file URL and pixel rectangle
    backdrop = isnothing(b) || b.npx[1] == 0 ? nothing :
               (; url=fileurl(b.file), rect=[P(b.x0, b.z0 + height(b)); b.width*t.s; height(b)*t.s], opacity=b.opacity)
    x0, x1, z0, z1 = t.view
    tx, tz = nice_tick(x1 - x0), nice_tick(z1 - z0)
    ticks = (; x=[(; px=P(v, z0)[1], label=string(round(v; sigdigits=6))) for v ∈ ceil(x0/tx)*tx:tx:x1],
               z=[(; py=P(x0, v)[2], label=string(round(v; sigdigits=6))) for v ∈ ceil(z0/tz)*tz:tz:z1])
    title = "$(num(L[1])) × $(num(L[2])) m"                  # PFEM: no cells or points per cell (the mesh follows the zones)
    return json((; box=collect(t.box), sub, el, domain=[P(0, 0); P(L[1], L[2])], sides, fills, points=pts, mesh, backdrop, ticks, title))
end
function overlay_json(e::Editor, w, h)
    t = transform(e, w, h)
    P(x, z) = collect(t.topx(x, z))
    o = page_overlay(current_page(e), e, P)
    return json((; box=collect(t.box), zones=zone_paths(e, P; o.handles), o.sketch, o.cursor, o.handle, o.picked,
                   readout=e.readout, o.calib))
end

# a side's colour: its boundary kind's (grey without one, or in a window without values)
function side_color(e::Editor, side)
    isnothing(e.values) && return "#cccccc"
    c, k = e.values.catalog, get(e.values.sides, side, "")
    i = findfirst(==(k), c.boundary)
    return isnothing(i) || isempty(c.colors) ? "#cccccc" : c.colors[i]
end

# the points, per zone, as x1, y1, x2, y2, … in pixels (0.1 px): cached until the points, the
# visible area or the canvas size change, since a fine mesh has tens of thousands of them and the cursor
# repaints the canvas at every move
function points_json(e::Editor, t, w, h)
    p = preview_points(e)
    return cached!(e, :points_json, hash((objectid(p), e.view, w, h))) do
        x, z, r = p
        zones = map(unique(r)) do k
            xy = join((string(round(v; digits=1)) for i ∈ findall(==(k), r) for v ∈ t.topx(x[i], z[i])), ",")
            "{\"color\":$(json(zone_color(k))),\"xy\":[$xy]}"
        end
        RawJSON("[" * join(zones, ",") * "]")
    end
end

"""
    panel_json(editor) -> String

What the side panel shows: the title, the tabs (the window's pages, numbered), the tab shown and its QML file, the
status line, whether the points are shown, and the page's own data (`page_json`), for the page shown only.
"""
function panel_json(e::Editor)
    p = current_page(e)
    tabs = ["$k $(page_label(q))" for (k, q) ∈ enumerate(e.pages)]
    return json((; title=e.title, tabs, tab=qml_index(e.page), qml=fileurl(page_qml(p)), page=string(page_name(p)),
                   status=e.status[], finished=e.finished, panning=!isnothing(e.grab), points=e.points, data=page_json(p, e)))
end
