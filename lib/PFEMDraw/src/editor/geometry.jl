# Copied from EasyDraw.jl @ 7cca3ad : src/editor/geometry.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The window's geometry: the layout being drawn (the domain and the zones' shapes), its drawing tools, the picture traced
# over and its own undo. It knows no values: those are the `Values` (values.jl), kept by zone id. Coordinates are data
# coordinates (x, z in m).

# a picture to trace the zones over (a scanned section, a map), drawn under the grid: its file, its size in pixels
# (reported by Qt once loaded; (0, 0) until then), its lower-left corner and width in metres (the height follows
# from the aspect), and its opacity. A drawing aid only: not part of the layout.
mutable struct Backdrop
    file    :: String
    npx     :: Tuple{Int,Int}
    x0      :: Float64
    z0      :: Float64
    width   :: Float64
    opacity :: Float64
end
height(b::Backdrop) = b.npx[1] == 0 ? 0.0 : b.width*b.npx[2]/b.npx[1]

# an undo step of the geometry: the zones and the domain as they were
struct GeometrySnapshot
    regions :: Vector{DrawnRegion}
    L       :: Vector{Float64}
    nel     :: Vector{Int}
    h       :: Float64
    ni      :: Int
    width   :: Union{Nothing,Float64}
    nely    :: Union{Nothing,Int}
end

"""
    Geometry(layout; status=Ref(""))

The layout a window draws, or only shows (`assign`), and how it is being drawn.

# Fields
- `regions::Vector{DrawnRegion}`: the zones, in order: each its id (kept through edits, cuts and undo; the window's
  values are kept by it), its name and its shape (a polygon's outlines, or a circle).
- `L::Vector{Float64}`, `nel::Vector{Int}`: the x–z domain [m] and its cells; `h::Float64`: the cell size asked for
  [m] (square cells); `ni::Int`: points per cell and axis; `width`, `nely`: the domain along y and its cells (3D), or
  `nothing` (2D).
- `folder::String`: the layout's folder.
- `selected::Int`: the zone the panels act on (0: none).
- `next::Int`: the id the next zone takes.
- `history`, `future::Vector{GeometrySnapshot}`: undo and redo.
- `drawing`, `onedge`, `shape`: the zone being drawn (its vertices so far, those snapped onto an edge, its shape:
  `:polygon`, `:rectangle`, `:triangle`, `:circle`); `drag`, `ring`, `resizing`: what is being dragged (vertices, a
  circle's centre or radius, the domain's handle); `picked`: the vertex last clicked or dragged.
- `grid`, `shapes::Bool`: snapping to the lattice, and to the zones' vertices and edges.
- `backdrop`, `picture`, `calib`: the picture to trace over, whether it is shown, a scale bar being measured on it.
- `status::Base.RefValue{String}`: where its edits report (the window's status line).
"""
Base.@kwdef mutable struct Geometry
    regions  :: Vector{DrawnRegion}
    L        :: Vector{Float64}
    nel      :: Vector{Int}
    h        :: Float64
    ni       :: Int
    width    :: Union{Nothing,Float64}
    nely     :: Union{Nothing,Int}
    folder   :: String
    selected :: Int
    next     :: Int
    history  :: Vector{GeometrySnapshot}                       = GeometrySnapshot[]
    future   :: Vector{GeometrySnapshot}                       = GeometrySnapshot[]
    drawing  :: Union{Nothing,Vector{Vector{Float64}}}         = nothing
    onedge   :: Vector{Vector{Float64}}                        = Vector{Float64}[]   # vertices of the drawing snapped onto edges
    shape    :: Symbol                                         = :polygon
    drag     :: Vector{Tuple{Int,Int}}                         = Tuple{Int,Int}[]    # (zone, vertex) moving together
    ring     :: Union{Nothing,Tuple{Int,Symbol}}               = nothing   # a circle being dragged: (zone, :centre or :radius)
    resizing :: Bool                                           = false     # the domain's handle is being dragged
    picked   :: Union{Nothing,Vector{Float64}}                 = nothing   # the vertex last clicked or dragged (its position)
    grid     :: Bool                                           = true
    shapes   :: Bool                                           = true
    backdrop :: Union{Nothing,Backdrop}                        = nothing   # the picture under the grid …
    picture  :: Bool                                           = false     # … shown: draw on a picture
    calib    :: Union{Nothing,Vector{Vector{Float64}}}         = nothing   # measuring a scale bar on it: its ends clicked (at most 2)
    status   :: Base.RefValue{String}                          = Ref("")
end
function Geometry(l::Layout; status::Base.RefValue{String}=Ref(""))
    L, nel = xz_domain(l)                                    # the window draws x–z, and keeps a 3D layout's y apart
    width, nely = length(l.L) == 3 ? (l.L[2], l.nel[2]) : (nothing, nothing)
    regions = drawn_regions(l)
    return Geometry(; regions, L, nel, h=minimum(L ./ nel), l.ni, width, nely, folder=l.folder,
                      selected=isempty(regions) ? 0 : 1, next=length(regions) + 1, status)
end

lattice(g::Geometry) = (g.L[1]/(g.nel[1]*g.ni), g.L[2]/(g.nel[2]*g.ni))
# the geometry as it is, for undo
function snapshot(g::Geometry)
    return GeometrySnapshot(deepcopy(g.regions), copy(g.L), copy(g.nel), g.h, g.ni, g.width, g.nely)
end
# an undo step before an edit, or with what was before it (`before`, a snapshot, when the edit may not happen)
function checkpoint!(g::Geometry, before=snapshot(g))
    push!(g.history, before); length(g.history) > 200 && popfirst!(g.history); empty!(g.future)
    return g
end
function restore!(g::Geometry, from, to)
    isempty(from) && return g
    push!(to, snapshot(g)); s = pop!(from)
    empty!(g.regions); append!(g.regions, s.regions)
    g.L, g.nel, g.h, g.ni, g.width, g.nely = s.L, s.nel, s.h, s.ni, s.width, s.nely
    select_zone!(g, g.selected)
    return g
end
undo!(g::Geometry) = restore!(g, g.history, g.future)
redo!(g::Geometry) = restore!(g, g.future, g.history)
function outside(g::Geometry)
    return any(v -> !(0 ≤ v[1] ≤ g.L[1] && 0 ≤ v[2] ≤ g.L[2]), (v for rg ∈ g.regions for v ∈ rg.vertices)) ||
           any(rg -> iscircle(rg) && !all(0 .≤ rg.centre .- rg.radius .&& rg.centre .+ rg.radius .≤ g.L), g.regions)
end
outside!(g::Geometry) = (g.status[] = outside(g) ? "Some zones lie outside the domain." : ""; g)
# the layout drawn: 3D when a width along y is set
function current_layout(g::Geometry)
    if isnothing(g.width)
        L, nel = copy(g.L), copy(g.nel)
    else
        L, nel = [g.L[1], g.width, g.L[2]], [g.nel[1], g.nely, g.nel[2]]
    end
    return Layout(; L, nel, ni=g.ni, folder=g.folder, zones=[Zone(rg.name, shape_of(rg)) for rg ∈ g.regions])
end

# ---- picking and snapping, within `tol` [m] (the window's, which follows the zoom)

# a circle's handles: its centre, and the point east of it that sets the radius
radius_handle(rg::DrawnRegion) = [rg.centre[1] + rg.radius, rg.centre[2]]
function near_handle(g::Geometry, p, tol)                    # (zone, :centre or :radius) of a circle under p, or nothing
    for k ∈ reverse(eachindex(g.regions))
        rg = g.regions[k]; iscircle(rg) || continue
        dist(p, rg.centre) < tol && return (k, :centre)
        dist(p, radius_handle(rg)) < tol && return (k, :radius)
    end
    return nothing
end
snap(g::Geometry, p, tol; skip=()) = snap_point(p, g.regions, lattice(g), g.L, tol; grid=g.grid, shapes=g.shapes, skip)
# the zone being drawn: is `p` on its first vertex (a click there closes it, from 3 vertices on)?
near_first(g::Geometry, p, tol) = !isnothing(g.drawing) && !isempty(g.drawing) && dist(p, g.drawing[1]) < tol
closing(g::Geometry, p, tol) = g.shape == :polygon && near_first(g, p, tol) && length(g.drawing) ≥ 3
function near_vertex(g::Geometry, p, tol)
    for rg ∈ reverse(g.regions), v ∈ rg.vertices
        dist(p, v) < tol && return v
    end
    return nothing
end
# the domain's resize handle: off its upper-right corner, 1.2 `tol` along each axis, so that a press on a zone's
# vertex at the corner edits the zone (their pick areas, 0.5 and 1 `tol` round, do not meet: 1.2√2 > 1.5); inside the
# fitted view; none while a zone is drawn
function handle_point(g::Geometry, tol)
    return g.L .+ 1.2tol
end
function on_handle(g::Geometry, p, tol)
    return isnothing(g.drawing) && dist(p, handle_point(g, tol)) < 0.5tol
end

# ---- the domain

function set_domain!(g::Geometry, L; h=g.h)
    g.h, g.L, g.nel = h, Float64.(collect(L)), nel_for(L, h)
    isnothing(g.width) || (g.nely = nel_for([g.width], h)[1])
    return outside!(g)
end
function set_width!(g::Geometry, text)
    x = number(text)
    g.width = isnothing(x) || x ≤ 0 ? nothing : x
    g.nely  = isnothing(g.width) ? nothing : nel_for([g.width], g.h)[1]
    return g
end
"Set the domain field `name` (`Lx`, `Lz`, the element size `h`, or the `width` along y) to the number in `text` (an undo step)."
function set_domain_field!(g::Geometry, name, text)
    x = number(text)
    if name == "width"
        (isnothing(x) || x ≤ 0 ? nothing : x) == g.width && return g
        checkpoint!(g)
        return set_domain!(set_width!(g, text), g.L)
    end
    (isnothing(x) || x ≤ 0) && return g
    x == (name == "h" ? g.h : name == "Lx" ? g.L[1] : g.L[2]) && return g
    checkpoint!(g)
    name == "h" ? set_domain!(g, g.L; h=x) : set_domain!(g, name == "Lx" ? [x, g.L[2]] : [g.L[1], x])
    return g
end
"Set the points per cell and axis (an undo step)."
function set_ni!(g::Geometry, n)
    n == g.ni && return g
    checkpoint!(g); g.ni = Int(n)
    return g
end

# ---- zones

"Start a new zone of `shape`: `:polygon` (drawn vertex by vertex), `:rectangle`, `:triangle` or `:circle`."
function new_zone!(g::Geometry, shape::Symbol=:polygon)
    hints = (; polygon   = "Draw: click vertices, close on the first one or press Enter.",   # each shape's, in the status line
               rectangle = "Rectangle: click a corner, then the opposite one.",
               triangle  = "Triangle: click its three corners.",
               circle    = "Circle: click its centre, then a point on it.")
    haskey(hints, shape) || throw(ArgumentError("no zone shape $shape; one of $(keys(hints))"))
    g.drawing, g.shape = Vector{Float64}[], shape; empty!(g.onedge)
    g.status[] = getfield(hints, shape)
    return g
end
# a new zone's name: the first "zone k" no zone has (zone names are unique: a zone's values are written under its name)
function fresh_name(g::Geometry)
    k = findfirst(k -> all(rg -> rg.name != "zone $k", g.regions), 1:length(g.regions) + 1)
    return "zone $k"
end
# a new zone's id: one no zone has had in this window (its values, kept by id, may still be there for undo)
function fresh_id!(g::Geometry)
    g.next += 1
    return g.next - 1
end
# the drawing as a zone: its edge-snapped vertices are inserted into the edges they lie on (shared vertices), and it
# is cut out of the earlier zones
function close_drawing!(g::Geometry)
    d = g.drawing
    length(d) < 3 && (g.status[] = "A zone needs at least 3 vertices."; return g)
    checkpoint!(g)
    foreach(q -> insert_on_edge!(g.regions, q, 1e-9*maximum(g.L); exact=true), g.onedge)
    empty!(g.onedge)
    push!(g.regions, DrawnRegion(fresh_id!(g), fresh_name(g), d))
    g.drawing, g.selected = nothing, length(g.regions)
    g.status[] = ""
    return cut_earlier!(g)
end
# a circle drawn: centre `c`, radius `r`
function close_circle!(g::Geometry, c, r)
    checkpoint!(g)
    push!(g.regions, circle_region(fresh_id!(g), fresh_name(g), c, r))
    g.drawing, g.selected = nothing, length(g.regions)
    g.status[] = ""
    return cut_earlier!(g)
end
"""
    cut_earlier!(geometry)

Cut the zone just drawn (the last) out of the earlier zones it overlaps (`cut`): each zone's outline is then where
its points are (a point belongs to the last zone containing it, so the points do not change, but for a cut circle's
next to its arc). An earlier zone may be left in several parts or with holes (several outlines); one covered
entirely is removed; a circle that is cut becomes a polygon (`zone_rings`). Where the new zone's outline crosses
theirs it gets a vertex too, so that the boundary they now share moves together. Part of the same undo step as
drawing the zone.
"""
function cut_earlier!(g::Geometry)
    new, scale = last(g.regions), maximum(g.L)
    cuts, gone = String[], Int[]
    for k ∈ 1:length(g.regions)-1
        rg = g.regions[k]
        overlap(bbox(rg), bbox(new)) || continue
        rs = cut(zone_rings(rg), [zone_rings(new)], scale)
        isnothing(rs) && continue
        isempty(rs) && (push!(gone, k); continue)
        rg.vertices, rg.sizes, rg.centre, rg.radius = reduce(vcat, rs), length.(rs), nothing, 0.0
        push!(cuts, rg.name)
        iscircle(new) && continue
        for v ∈ rg.vertices                                  # where the outlines cross: a vertex of the new zone too
            v ∈ new.vertices || insert_on_edge!([new], v, 1e-9scale; exact=true)
        end
    end
    msg = String[]
    isempty(cuts) || push!(msg, "Cut out of $(join(cuts, ", ")).")
    isempty(gone) || push!(msg, "Covered by it, removed: $(join((g.regions[k].name for k ∈ gone), ", ")).")
    deleteat!(g.regions, gone)
    g.status[], g.selected = join(msg, " "), length(g.regions)
    return g
end
"Set the centre's `x` or `z`, or the radius `r`, of the selected circle to the number in `text` (otherwise ignored)."
function set_circle!(g::Geometry, key, text)
    k = g.selected; (k == 0 || !iscircle(g.regions[k])) && return g
    x = number(text); (isnothing(x) || (key == "r" && x ≤ 0)) && return g
    rg = g.regions[k]
    (key == "r" ? rg.radius : rg.centre[key == "x" ? 1 : 2]) == x && return g
    checkpoint!(g)
    key == "r" ? (rg.radius = x) : (rg.centre[key == "x" ? 1 : 2] = x)
    return outside!(g)
end
function select_zone!(g::Geometry, i)
    g.selected = clamp(Int(i), isempty(g.regions) ? 0 : 1, length(g.regions))
    return g
end
# the selected zone's id, or 0
function zone_id(g::Geometry)
    return g.selected == 0 ? 0 : g.regions[g.selected].id
end
function rename_zone!(g::Geometry, name)
    i = g.selected; (i == 0 || name == g.regions[i].name) && return g
    isempty(strip(name)) && (g.status[] = "A zone needs a name."; return g)
    any(rg -> rg.name == name, g.regions) && (g.status[] = "A zone is already called $name: zone names are unique."; return g)
    checkpoint!(g); g.regions[i].name = String(name)
    return g
end
function swap_zone!(g::Geometry, d)
    i, j = g.selected, g.selected + d
    (i == 0 || !(1 ≤ j ≤ length(g.regions))) && return g
    checkpoint!(g); g.regions[i], g.regions[j] = g.regions[j], g.regions[i]; g.selected = j
    return g
end
function delete_zone!(g::Geometry)
    i = g.selected; i == 0 && return g
    checkpoint!(g); deleteat!(g.regions, i); select_zone!(g, i)
    return g
end

# ---- the vertex last clicked or dragged (`picked`), typed exactly. A vertex shared with other zones moves, or is
# deleted, in all of them, as when dragging or right-clicking it on the canvas.

# the picked vertex, or nothing once no zone has it (undo, deletion)
picked_vertex(g::Geometry) = isnothing(g.picked) || isempty(shared(g.regions, g.picked)) ? nothing : g.picked
"Set coordinate `axis` (\"x\" or \"z\") of the picked vertex to the number in `text` (otherwise ignored)."
function set_picked!(g::Geometry, axis, text)
    v = g.picked; isnothing(v) && return g
    at = shared(g.regions, v); isempty(at) && (g.picked = nothing; return g)   # gone (undo, deletion)
    x = number(text); isnothing(x) && return g
    w = copy(v); w[axis == "x" ? 1 : 2] = x
    w == v && return g
    checkpoint!(g)
    foreach(((k, i),) -> g.regions[k].vertices[i] = copy(w), at)
    g.picked = w
    return outside!(g)
end
"Delete the picked vertex (a zone keeps at least 3)."
function remove_picked!(g::Geometry)
    isnothing(g.picked) && return g
    remove_at!(g, g.picked)
    isempty(shared(g.regions, g.picked)) && (g.picked = nothing)
    return g
end
function remove_at!(g::Geometry, v)                          # the vertex at `v`, from every zone that has it
    before = snapshot(g)
    delete_vertex!(g.regions, v) ? checkpoint!(g, before) : (g.status[] = "A zone keeps at least 3 vertices.")
    return g
end

# ---- the picture to trace over. The Layout page's Domain section starts with a choice: a domain sized by hand, or a
# picture to draw on (`use_picture!`), which has its own panel: load the picture, give its scale (a scale bar: two
# clicks and its length, or its width) and place it; the domain follows it, from the origin to its far corner
# (`fit_domain!`). Its lower-left corner (x0, z0) is where it sits in the domain (0, 0 by default; move it to crop it).

"Draw on the picture (`on`: shown, its panel in the Domain section), or on a domain sized by hand (the picture kept, hidden)."
function use_picture!(g::Geometry, on::Bool)
    g.picture, g.calib = on, nothing
    g.status[] = on && isnothing(g.backdrop) ? "Choose a picture to draw on: a scanned section, a map." : ""
    return g
end
"Show the picture `file` under the grid, across the domain's width until its scale is given."
function set_backdrop!(g::Geometry, file)
    g.backdrop = Backdrop(String(file), (0, 0), 0.0, 0.0, g.L[1], 0.6)
    g.picture, g.calib = true, nothing
    g.status[] = "Loading the picture…"
    return g
end
function remove_backdrop!(g::Geometry)
    g.backdrop, g.calib = nothing, nothing
    return g
end
"The picture's size in pixels, reported by Qt once it has loaded it: the domain is fitted to the picture."
function backdrop_size!(g::Geometry, w, h)
    isnothing(g.backdrop) && return g
    g.backdrop.npx = (Int(w), Int(h))
    fit_domain!(g)
    g.status[] = "Picture loaded: measure a scale bar on it, or type its width."   # after the fit, which resets it
    return g
end
"""
    set_backdrop_field!(geometry, key, text)

Set the picture's `width` [m] (its scale), `x0`/`z0` (its lower-left corner in the domain) or `opacity` (0–1) to
the number in `text`; other text is ignored. The domain is fitted to the picture again, unless the opacity changed.
"""
function set_backdrop_field!(g::Geometry, key, text)
    b = g.backdrop; isnothing(b) && return g
    x = number(text); isnothing(x) && return g
    if key == "width" && x > 0
        b.width = x
    elseif key == "x0"
        b.x0 = x
    elseif key == "z0"
        b.z0 = x
    elseif key == "opacity"
        b.opacity = clamp(x, 0.0, 1.0)
        return g
    else
        return g
    end
    return fit_domain!(g)
end
"""
    fit_domain!(geometry)

Fit the domain to the picture, from the origin to its far corner, in whole square elements of the current size
(the nearest number of them): a measured scale gives an arbitrary picture size, which would make the cells
slightly elongated.
"""
function fit_domain!(g::Geometry)
    b = g.backdrop
    (isnothing(b) || b.npx[1] == 0) && return g
    L = [b.x0 + b.width, b.z0 + height(b)]
    all(>(0), L) || return g
    return set_domain!(g, g.h .* max.(1, round.(L ./ g.h)))
end
"Measure a scale bar on the picture: the next two clicks are its ends, then its length is typed (`apply_scale!`)."
function scale_bar!(g::Geometry)
    isnothing(g.backdrop) && return g
    g.calib = Vector{Float64}[]
    g.status[] = "Scale bar: click one end of it on the picture."
    return g
end
"""
    apply_scale!(geometry, text)

Scale the picture so that the scale bar clicked on it is as long as the number in `text` [m] (other text is
ignored): a uniform scale about the picture's lower-left corner (the aspect is kept), from the ratio of that
length to the clicked one; the domain is then fitted to the picture.
"""
function apply_scale!(g::Geometry, text)
    b, c, len = g.backdrop, g.calib, number(text)
    (isnothing(b) || isnothing(c) || length(c) < 2 || isnothing(len) || len ≤ 0) && return g
    d = dist(c[2], c[1])
    d > 0 || (g.status[] = "The two ends must differ."; return g)
    b.width *= len/d
    g.calib = nothing
    fit_domain!(g); g.status[] = "Picture scaled, domain fitted to it."
    return g
end

"""
    default_check(layout) -> (; errors, warnings, info)

The checks of a layout when its host gives none: warnings for a zone reaching outside the domain or holding no
point (covered by later zones, or thinner than a sub-cell); the number of points and cells.
"""
function default_check(l::Layout)
    L, nel = xz_domain(l)
    x, _, r = drawn_points(L, nel, l.ni, [z.shape for z ∈ l.zones])
    warnings = ["Zone \"$(z.name)\" reaches outside the domain: only the part inside counts." for z ∈ l.zones if outside(z.shape, l.L)]
    append!(warnings, ["Zone \"$(z.name)\" holds no point." for (k, z) ∈ enumerate(l.zones) if k ∉ r])
    plane = length(l.L) == 3 ? " in the x–z plane" : ""
    return (; errors=String[], warnings, info=["$(length(x)) points$(plane), $(join(l.nel, " × ")) cells"])
end
