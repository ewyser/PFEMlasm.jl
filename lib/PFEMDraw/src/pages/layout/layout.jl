# Copied from EasyDraw.jl @ 7cca3ad : src/pages/layout/layout.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The Layout page: the geometry, drawn: the domain (sized by hand, or following a picture), the points per cell and the
# zones (polygons, rectangles, triangles, circles). Its canvas edits them; its undo is the geometry's.

"The Layout page: the domain and the zones drawn on it (`Geometry`)."
struct LayoutPage <: AbstractPage end
page_name(::LayoutPage)  = :layout
page_label(::LayoutPage) = "Layout"
page_qml(::LayoutPage)   = joinpath(@__DIR__, "LayoutPage.qml")
page_part(::LayoutPage, e) = e.geometry

# ---- the canvas: draw, drag vertices and circles, resize the domain by its handle, measure a scale bar

function press!(::LayoutPage, e, p; right::Bool=false)
    g, t = e.geometry, tol(e)
    if !isnothing(g.calib) && length(g.calib) < 2 && !right  # a scale bar's end on the picture (not snapped)
        push!(g.calib, p)
        g.status[] = length(g.calib) == 1 ? "Scale bar: click its other end." : "Scale bar: type its length in metres, then Enter."
        return e
    end
    if !right && on_handle(g, p, t)                          # the domain's handle: resize it
        checkpoint!(g); g.resizing = true
        return e
    end
    if right                                                 # delete a vertex
        v = isnothing(g.drawing) ? near_vertex(g, p, t) : nothing
        isnothing(v) || remove_at!(g, v)
        return e
    end
    if !isnothing(g.drawing) && g.shape == :circle          # drawing a circle: its centre, then a point on it
        q, _ = snap(g, p, t)
        if isempty(g.drawing)
            push!(g.drawing, q)
        else
            r = dist(q, g.drawing[1])
            r > 0 && close_circle!(g, g.drawing[1], r)
        end
        return e
    end
    if !isnothing(g.drawing) && g.shape == :rectangle       # drawing a rectangle: a corner, then the opposite one
        q, _ = snap(g, p, t)
        if isempty(g.drawing)
            push!(g.drawing, q)
        else
            a = g.drawing[1]
            (q[1] == a[1] || q[2] == a[2]) && (g.status[] = "A rectangle needs two opposite corners."; return e)
            g.drawing = [a, [q[1], a[2]], q, [a[1], q[2]]]
            append!(g.onedge, g.drawing)                     # every corner on another zone's edge splits it (shared)
            close_drawing!(g)
        end
        return e
    end
    if !isnothing(g.drawing)                                 # drawing: a vertex, or close on the first one
        d = g.drawing
        if closing(g, p, t)
            close_drawing!(g)
        elseif near_first(g, p, t)                           # not the first vertex again
            g.status[] = "A zone needs at least 3 vertices."
        else
            q, kind = snap(g, p, t)
            push!(d, q); kind == :edge && push!(g.onedge, q)
            g.shape == :triangle && length(d) == 3 && close_drawing!(g)   # a triangle closes on its third corner
        end
        return e
    end
    h = near_handle(g, p, t)
    isnothing(h) || (checkpoint!(g); g.ring = h; return e)  # a circle's centre or radius handle: drag it
    v = near_vertex(g, p, t)
    if isnothing(v)                                          # on an edge: insert a vertex there, and drag it
        before = snapshot(g)
        v = insert_on_edge!(g.regions, p, t)
        isnothing(v) && return grab!(e, p)                  # on no vertex or edge: pan, or select the zone clicked in
        checkpoint!(g, before)
    else
        checkpoint!(g)
    end
    g.drag = shared(g.regions, v)
    g.picked = copy(v); g.selected = last(g.drag)[1]         # its row in the panel; its (topmost) zone selected
    return e
end
function move!(::LayoutPage, e, p)
    g, t = e.geometry, tol(e)
    if g.resizing                                            # the domain's handle, off its corner
        q = p .- 1.2t
        s = nice_step(max(q[1], q[2], 1e-6))
        set_domain!(g, [max(s, round(q[1]/s)*s), max(s, round(q[2]/s)*s)])
        e.cursor, e.readout = nothing, "Lx = $(num(g.L[1])) m, Lz = $(num(g.L[2])) m"
        return e
    end
    q, kind = closing(g, p, t) ? (copy(g.drawing[1]), :close) : snap(g, p, t; skip=g.drag)
    e.cursor = (q, kind)
    for (k, i) ∈ g.drag
        g.regions[k].vertices[i] = copy(q)
    end
    isempty(g.drag) || (g.picked = copy(q))
    if !isnothing(g.ring)                                    # a circle: move its centre, or set its radius
        k, what = g.ring; rg = g.regions[k]
        what == :centre ? (rg.centre = copy(q)) :
                          (rg.radius = max(dist(q, rg.centre), minimum(lattice(g))/2))
    end
    e.readout = "x = $(round(q[1]; digits=3)) m, z = $(round(q[2]; digits=3)) m" *
                (kind == :close ? " (click to close the zone)" : kind == :vertex ? " (on a vertex)" : kind == :edge ? " (on an edge)" : "")
    return e
end
function release!(::LayoutPage, e)
    g = e.geometry
    g.resizing && (g.resizing = false; fit!(e))
    empty!(g.drag); g.ring = nothing
    return e
end
function key!(::LayoutPage, e, key::AbstractString; cmd::Bool=false, shift::Bool=false)
    g = e.geometry
    key == "escape" && !isnothing(g.calib) && (g.calib = nothing; g.status[] = ""; return e)
    if cmd && (key == "y" || (key == "z" && shift))
        return redo!(e)
    elseif cmd && key == "z"
        isnothing(g.drawing) && return undo!(e)
        isempty(g.drawing) || (q = pop!(g.drawing); filter!(!=(q), g.onedge))   # drawing: the last vertex
        return e
    end
    isnothing(g.drawing) && return e
    if key == "enter"
        g.shape == :polygon && close_drawing!(g)
    elseif key == "backspace"
        isempty(g.drawing) || (q = pop!(g.drawing); filter!(!=(q), g.onedge))
    elseif key == "escape"
        g.drawing = nothing; g.status[] = ""
    end
    return e
end
# the zones' vertices and handles, the zone being drawn, the snap cursor, the domain's handle, the picked vertex and the
# scale bar
function page_overlay(::LayoutPage, e, P)
    g = e.geometry
    v = picked_vertex(g)
    return (; handles=true, sketch=sketch_px(e, P), cursor=cursor_json(e, P),
              handle=isnothing(g.drawing) ? P(handle_point(g, tol(e))...) : nothing,
              picked=isnothing(v) ? nothing : P(v...),
              calib=isnothing(g.calib) ? [] : [(; xy=P(p...), n=j) for (j, p) ∈ enumerate(g.calib)])
end

# ---- the panel

function page_json(::LayoutPage, e)
    g, i = e.geometry, e.geometry.selected
    domain = (; Lx=num(g.L[1]), Lz=num(g.L[2]), h=num(g.h), width=isnothing(g.width) ? "" : string(g.width),
                nel="→ $(g.nel[1]) × $(g.nel[2]) cells of $(round(g.L[1]/g.nel[1]; sigdigits=4)) × $(round(g.L[2]/g.nel[2]; sigdigits=4)) m" *
                    (isnothing(g.width) ? "" : ", × $(g.nely) along y"),
                ni=qml_index(g.ni), nis=["$(n)×$(n)" for n ∈ 1:max(8, g.ni)])
    x, _, r = preview_points(e)
    zones = (; names=zone_names(g), selected=qml_index(i == 0 ? nothing : i), name=i == 0 ? "" : g.regions[i].name,
               color=i == 0 ? "" : zone_color(i),
               circle=i == 0 || !iscircle(g.regions[i]) ? nothing :
                      (; x=num(g.regions[i].centre[1]), z=num(g.regions[i].centre[2]), r=num(g.regions[i].radius)),
               vertex=(v = picked_vertex(g); isnothing(v) ? nothing : (; x=num(v[1]), z=num(v[2]))),
               grid=g.grid, shapes=g.shapes, drawing=!isnothing(g.drawing), shape=string(g.shape),
               summary="$(length(x)) points" * (isempty(g.regions) ? "" : ": ") *
                       join(("$(rg.name) $(count(==(k), r))" for (k, rg) ∈ enumerate(g.regions)), ", "))
    b = g.backdrop
    backdrop = isnothing(b) ? nothing : (; name=basename(b.file), url=fileurl(b.file), loaded=b.npx[1] > 0,
                                           x0=num(b.x0), z0=num(b.z0), width=num(b.width), opacity=b.opacity)
    calib = isnothing(g.calib) ? nothing :                   # a scale bar being measured: its ends clicked, its length as shown
            (; clicked=length(g.calib), shown=length(g.calib) == 2 ? string(round(dist(g.calib[2], g.calib[1]); sigdigits=6)) : "")
    return (; domain, zones, picture=g.picture, backdrop, calib)
end
# the zones as the panels list them
zone_names(g::Geometry) = ["$k  $(rg.name)" for (k, rg) ∈ enumerate(g.regions)]

# ---- what its QML calls; the domain's and the picture's edits refit the view

function page_calls(::LayoutPage)
    geo(f) = act((e, args...) -> f(e.geometry, args...))
    refit(f) = act((e, args...) -> (f(e.geometry, args...); fit!(e)))
    return (;
        set_field     = refit(set_domain_field!),
        set_ni        = act((e, i) -> set_ni!(e.geometry, julia_index(i))),
        new_zone      = act((e, shape) -> new_zone!(e.geometry, Symbol(shape))),   # "polygon", "rectangle", "triangle", "circle"
        set_circle    = geo(set_circle!),
        rename_zone   = geo(rename_zone!),
        swap_zone     = act((e, d) -> swap_zone!(e.geometry, Int(d))),
        delete_zone   = geo(delete_zone!),
        set_picked    = geo(set_picked!),
        remove_picked = geo(remove_picked!),
        snapping      = act((e, name, on) -> setfield!(e.geometry, Symbol(name), Bool(on))),   # "grid", "shapes"
        use_picture   = act((e, on) -> use_picture!(e.geometry, Bool(on))),
        set_backdrop  = act((e, url) -> set_backdrop!(e.geometry, localpath(url))),
        remove_backdrop = geo(remove_backdrop!),
        backdrop_size = refit(backdrop_size!),
        set_backdrop_field = refit(set_backdrop_field!),
        scale_bar     = geo(scale_bar!),
        apply_scale   = refit(apply_scale!),
    )
end
