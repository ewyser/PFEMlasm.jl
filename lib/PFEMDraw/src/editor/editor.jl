# Copied from EasyDraw.jl @ 7cca3ad : src/editor/editor.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The drawing window as plain Julia state: its pages, the layout drawn (`Geometry`), the values assigned (`Values`),
# the canvas's view and the host's functions. A GUI (`window/window.jl`) only shows it and forwards events, so
# everything here is testable without one. Coordinates are data coordinates (x, z in m) unless named `px`.

"""
    Editor(case; pages, catalog=nothing, check, save, load, mesh=nothing, element=nothing, boundary=nothing, title="PFEMDraw")

The state of a drawing window on `case` (a `Case`: a layout and its settings), showing `pages` (`AbstractPage`s, in
order) with what `catalog` (a `Catalog`, or a `Dict` shaped like its TOML) offers. `draw` and `assign` make one.

# Fields
- `pages::Vector{AbstractPage}`: the window's pages, in order (its tabs); `page::Int`: the one shown.
- `geometry::Geometry`: the layout, drawn on the Layout page, shown on the others.
- `values::Union{Nothing,Values}`: the settings assigned (the Physics and Options pages, the Create page's run
  settings); `nothing` in a window that only draws (`draw(layout)`).
- `check`, `save`, `load::Function`: the host's: `check(case)` the checks shown on the Create page
  (`(; errors, warnings, info)`, string lists), `save(case, folder)` what **Create…** writes (it returns the case
  written, which the window returns; anything else: the case as drawn), `load(file)` the case "Start from a file…"
  reads (a window without the Layout page takes its settings, on its own layout).
- PFEM: `mesh::Union{Nothing,Function}`: the host's mesh of a case, for the Mesh page (`MeshPage`), made on request
  (`generate_mesh!`, the page's **Generate mesh**); `nothing` without one. `element::Union{Nothing,Function}`: the
  host's description of a case's element, drawn on the Mesh page (cheap: no mesh). `boundary::Union{Nothing,Function}`:
  the host's held components of each vertex of the mesh, `boundary(case, mesh)`, drawn on the Boundaries page
  (`BoundariesPage`).
- `title::String`: the window's title.
- `view::NTuple{4,Float64}`: the visible area (x0, x1, z0, z1); `grab`: the point grabbed while panning; `clicked`:
  the zone pressed in, selected on release unless the press became a pan.
- `cursor`, `readout`: the snap cursor and its coordinates, drawn on the canvas; `points::Bool`: whether the points
  are shown.
- `cache`: the preview points and the checks, kept until what they depend on changes (`preview_points`, `checks`).
- `status::Base.RefValue{String}`: the status line, which the geometry and the values report to as well.
- PFEM: `job`: the mesh being made on another thread (`start_mesh!`): its task, the case's key and its start time;
  `nothing` when none.
- `confirm`: warnings shown, the next **Create…** goes through; `result`: the case after **Create…**, or `nothing`
  when cancelled; `finished`: whether the window should close.

# Throws
- `ArgumentError`: when a page needs values (Physics, Options) and no catalog is given, the Mesh page and no `mesh`, or
  the case's zones are not drawable (a `Region`, a 3D shape).
"""
Base.@kwdef mutable struct Editor
    pages    :: Vector{AbstractPage}
    page     :: Int
    geometry :: Geometry
    values   :: Union{Nothing,Values}
    check    :: Function
    save     :: Function
    load     :: Function
    title    :: String
    mesh     :: Union{Nothing,Function}                        = nothing   # PFEM: the host's mesh of a case
    element  :: Union{Nothing,Function}                        = nothing   # PFEM: the host's element of a case
    boundary :: Union{Nothing,Function}                        = nothing   # PFEM: the host's conditions on a mesh's vertices
    pickmode :: Symbol                                         = :box      # PFEM: what a drag picks on the Mesh page, :box or :lasso
    pick     :: Union{Nothing,Vector{Vector{Float64}}}         = nothing   # PFEM: the drag being made (its corners, or the lasso's path)
    selection :: Union{Nothing,Tuple{AbstractShape,Vector{Int}}} = nothing # PFEM: the last pick, its shape and the mesh's vertices in it
    view     :: NTuple{4,Float64}                              = (0.0, 1.0, 0.0, 1.0)   # x0, x1, z0, z1
    grab     :: Union{Nothing,Vector{Float64}}                 = nothing   # panning: the point grabbed, kept under the cursor
    clicked  :: Union{Nothing,Tuple{Int,NTuple{4,Float64}}}    = nothing   # the zone pressed in, and the view then
    cursor   :: Union{Nothing,Tuple{Vector{Float64},Symbol}}   = nothing
    readout  :: String                                         = ""        # the cursor's coordinates
    points   :: Bool                                           = true
    cache    :: Dict{Symbol,Tuple{UInt,Any}}                   = Dict{Symbol,Tuple{UInt,Any}}()   # name => (key, value)
    status   :: Base.RefValue{String}                          = Ref("")
    confirm  :: Bool                                           = false
    result   :: Union{Nothing,Case}                            = nothing
    finished :: Bool                                           = false
    job      :: Union{Nothing,NamedTuple}                      = nothing   # PFEM: the mesh being made (start_mesh!)
end
function Editor(c::Case; pages, catalog=nothing, check::Function=c -> default_check(c.layout), save::Function=default_save,
                load::Function=load_case, mesh=nothing, element=nothing, boundary=nothing, title::AbstractString="PFEMDraw")
    pages = collect(AbstractPage, pages)
    isempty(pages) && throw(ArgumentError("a window needs a page"))
    any(needs_values, pages) && isnothing(catalog) &&
        throw(ArgumentError("the pages $(join(page_label.(filter(needs_values, pages)), ", ")) need a catalog: what zones, sides and options offer"))
    any(p -> p isa MeshPage, pages) && (isnothing(mesh) || isnothing(element)) &&
        throw(ArgumentError("the Mesh page needs the host's mesh(case) and element(case)"))   # PFEM
    any(p -> p isa BoundariesPage, pages) && isnothing(mesh) &&
        throw(ArgumentError("the Boundaries page needs the host's mesh(case)"))                # PFEM
    status = Ref("")
    geometry = Geometry(c.layout; status)
    values = isnothing(catalog) ? nothing : Values(c.settings, catalog, ids(geometry); groups=c.layout.groups, status)
    e = Editor(; pages, page=1, geometry, values, check, save, load, mesh, element, boundary, title=String(title), status,
               points=isnothing(mesh))                      # PFEM: with a mesh, its vertices are the particles, not the lattice
    return fit!(e)
end
# each zone's id, by name
ids(g::Geometry) = Dict(rg.name => rg.id for rg ∈ g.regions)
# `save` when the host gives none: the case as `<folder name>_case.toml` in `folder`
function default_save(c::Case, folder)
    save_case(joinpath(folder, "$(basename(folder))_case.toml"), c)
    return c
end

# the page shown, and the part of the state it edits (whose undo it has)
current_page(e::Editor) = e.pages[e.page]
"Show page `k` (its index in the window's pages, or its name: `:layout`, `:physics`, `:options`, `:create`)."
function set_page!(e::Editor, k::Integer)
    e.page = clamp(Int(k), 1, length(e.pages))
    g = e.geometry
    g.drawing, e.confirm, e.cursor = nothing, false, nothing
    return fit!(e)
end
function set_page!(e::Editor, name::Symbol)
    k = findfirst(p -> page_name(p) == name, e.pages)
    isnothing(k) && throw(ArgumentError("this window has no page $name; its pages: $(page_name.(e.pages))"))
    return set_page!(e, k)
end

# ---- the view

tol(e::Editor) = 0.015*max(e.view[2] - e.view[1], e.view[4] - e.view[3])   # pick and snap radius [m]: follows the zoom
"Zoom by `f` (< 1: in) about the point `(x, z)`, which stays where it is on screen."
function zoom!(e::Editor, x, z, f)
    x0, x1, z0, z1 = e.view
    e.view = (x + (x0 - x)*f, x + (x1 - x)*f, z + (z0 - z)*f, z + (z1 - z)*f)
    return e
end
"Move the visible area by `d` (x, z) [m]."
function pan!(e::Editor, d)
    x0, x1, z0, z1 = e.view
    e.view = (x0 + d[1], x1 + d[1], z0 + d[2], z1 + d[2])
    return e
end
"""
    wheel!(editor, x, z, angle, shift; zoom=false)

The wheel at `(x, z)`: a trackpad's two-finger scroll (`shift`, how far the content moves, x and z [m], non-zero)
pans the view; a mouse wheel (`angle`, in eighths of a degree, 120 a notch), or any scroll with `zoom` (Cmd/Ctrl
held), zooms about the pointer.
"""
function wheel!(e::Editor, x, z, angle, shift; zoom::Bool=false)
    !zoom && any(!=(0), shift) && return pan!(e, .-shift)
    return zoom!(e, x, z, 0.9^(angle/120))
end
"Fit the visible area to the domain, with a small margin (room for the domain's handle, `handle_point`)."
function fit!(e::Editor)
    L = e.geometry.L
    e.view = (-0.04L[1], 1.04L[1], -0.04L[2], 1.04L[2])
    return e
end

# ---- the canvas: the page shown decides what a press, a move and a key do (`AbstractPage`'s defaults: pan, select a
# zone, undo the page's part)

function press!(e::Editor, x, z; right::Bool=false, pan::Bool=false)
    p = [Float64(x), Float64(z)]
    pan && (e.grab = p; return e)                           # the middle button: pan, whatever is under it
    return press!(current_page(e), e, p; right)
end
function move!(e::Editor, x, z)
    p = [Float64(x), Float64(z)]
    isnothing(e.grab) || return pan!(e, e.grab .- p)         # panning: the grabbed point follows the cursor
    return move!(current_page(e), e, p)
end
function release!(e::Editor)
    release!(current_page(e), e)
    if !isnothing(e.clicked)                                 # a click inside a zone, not a pan (within a few pixels), selects it
        k, view = e.clicked
        maximum(abs.(e.view .- view)) < 0.2tol(e) && select_zone!(e.geometry, k)
    end
    e.grab, e.clicked = nothing, nothing
    return e
end
leave!(e::Editor) = (e.cursor = nothing; e.readout = ""; e)
function key!(e::Editor, key::AbstractString; cmd::Bool=false, shift::Bool=false)
    return key!(current_page(e), e, key; cmd, shift)
end
# a press that edits nothing: pan, and select the zone pressed in (the topmost, whose values a point there gets) unless
# the press becomes a pan (`release!`)
function grab!(e::Editor, p)
    e.grab = p
    k = findlast(rg -> inside(shape_of(rg), (p[1], p[2])), e.geometry.regions)
    isnothing(k) || (e.clicked = (k, e.view))
    return e
end
"Undo (or redo) the last edit of the part the page shown edits (the geometry on Layout, the values on Physics)."
function undo!(e::Editor)
    q = page_part(current_page(e), e)
    isnothing(q) || undo!(q)
    return e
end
function redo!(e::Editor)
    q = page_part(current_page(e), e)
    isnothing(q) || redo!(q)
    return e
end

# ---- the case drawn, and finishing

# PFEM: the geometry's layout with the groups of nodes picked (kept with the values; none without a catalog)
function current_layout(e::Editor)
    l = current_layout(e.geometry)
    return isnothing(e.values) ? l : with_groups(l, e.values.groups)
end
function with_groups(l::Layout, groups)
    return Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups, folder=l.folder)
end
function current_settings(e::Editor)
    isnothing(e.values) && return Settings()
    return current_settings(e.values, e.geometry.regions, isnothing(e.geometry.width) ? 2 : 3)
end
current_case(e::Editor) = Case(current_layout(e), current_settings(e))

# cached: the preview points and the checks, recomputed only when what they depend on changes (a mouse move repaints
# the canvas, so a fine mesh would otherwise redo them at every move)
function cached!(f, e::Editor, name::Symbol, key::UInt)
    c = get(e.cache, name, nothing)
    !isnothing(c) && c[1] == key && return c[2]
    x = f()
    e.cache[name] = (key, x)
    return x
end
"""
    preview_points(editor) -> (x, z, zone)

The points the zones hold (`drawn_points`). While vertices are dragged, the last ones: they follow on release.
"""
function preview_points(e::Editor)
    g = e.geometry
    (!isempty(g.drag) || !isnothing(g.ring)) && haskey(e.cache, :points) && return e.cache[:points][2]
    return cached!(() -> drawn_points(g.L, g.nel, g.ni, g.regions), e, :points,
                   hash((g.L, g.nel, g.ni, [(rg.vertices, rg.sizes, rg.centre, rg.radius) for rg ∈ g.regions])))
end
# what the edited case depends on, as a cache key (PFEM: shared by the checks and the mesh; the mesh's without the
# sides, which do not change it: setting them on the Boundaries page keeps the mesh)
function case_key(e::Editor; sides::Bool=true)
    g, v = e.geometry, e.values
    return hash((g.folder, g.L, g.nel, g.ni, g.width, g.nely, [(rg.id, rg.name, rg.vertices, rg.sizes, rg.centre, rg.radius) for rg ∈ g.regions],
                 isnothing(v) ? nothing : (v.catalog, v.zones, v.defaults, sides ? v.sides : nothing, v.options, v.run)))
end
"The host's checks of the edited case (errors, warnings, info)."
function checks(e::Editor)
    v = e.values                                              # PFEM: the groups too (not the mesh's key: a group
    key = hash((case_key(e), isnothing(v) ? nothing : (v.groups, v.kinds, v.gvalues)))   # does not change the mesh)
    return cached!(e, :checks, key) do
        try e.check(current_case(e)) catch err
            (; errors=[sprint(showerror, err)], warnings=String[], info=String[])
        end
    end
end
"""
    case_mesh(editor) -> NamedTuple or nothing

PFEM: the host's mesh of the edited case (`editor.mesh`) as last generated (`generate_mesh!`): `nothing` before,
`(; stale=true)` once the case has changed since, `(; error)` when it failed.
"""
function case_mesh(e::Editor)
    c = get(e.cache, :mesh, nothing)
    isnothing(c) && return nothing
    c[1] == case_key(e; sides=false) || return (; stale=true)
    return c[2]
end
"""
    generate_mesh!(editor)

PFEM: the Mesh page's **Generate mesh**: the host's mesh of the edited case, kept until the case changes (`case_mesh`).
"""
function generate_mesh!(e::Editor)
    m = try e.mesh(current_case(e)) catch err
        (; error=sprint(showerror, err))
    end
    return mesh_done!(e, case_key(e; sides=false), m)
end
function mesh_done!(e::Editor, key, m)
    e.cache[:mesh] = (key, m)
    e.status[] = haskey(m, :error) ? "Mesh not generated: $(m.error)" : "Mesh generated."
    return e
end

# PFEM: what a host reports while it works on a long call (the mesh), read by the window's progress bar
const PROGRESS = Ref((; text="", k=0, n=0))
"""
    progress!(text, k=0, n=0)

PFEM: a host reporting a stage of a long call (its `mesh(case)`) to the window: `text`, stage `k` of `n` (`n = 0`:
their number unknown). The window shows it while it meshes on another thread (`start_mesh!`); elsewhere it costs
nothing (one assignment).
"""
function progress!(text::AbstractString, k::Integer=0, n::Integer=0)
    PROGRESS[] = (; text=String(text), k=Int(k), n=Int(n))
    return nothing
end
"""
    start_mesh!(editor)

PFEM: **Generate mesh** in the window: the host's mesh of the edited case made on another thread, so that the window
keeps drawing and shows its progress (`progress!`, polled by `poll_mesh!`); with Julia on one thread, at once
(`generate_mesh!`). The case may be edited meanwhile: the mesh, kept with the case it was made of, is then out of date.
"""
function start_mesh!(e::Editor)
    isnothing(e.job) || return e
    Threads.nthreads() > 1 || return generate_mesh!(e)
    c, key = current_case(e), case_key(e; sides=false)
    progress!("starting", 0, 0)
    task = Threads.@spawn try
        e.mesh(c)
    catch err
        (; error=sprint(showerror, err))
    end
    e.job = (; task, key, t0=time())
    e.status[] = "Meshing…"
    return e
end
"PFEM: the mesh job's end, if it has ended (its mesh kept); called by the window while it runs."
function poll_mesh!(e::Editor)
    isnothing(e.job) && return e
    istaskdone(e.job.task) || return e
    job, e.job = e.job, nothing
    return mesh_done!(e, job.key, fetch(job.task))
end
# PFEM: the job's state for a page: running, the stage, the fraction done (NaN: unknown), the seconds elapsed
function job_json(e::Editor)
    isnothing(e.job) && return (; running=false, text="", fraction=0.0, elapsed="")
    p = PROGRESS[]
    return (; running=true, text=p.text, fraction=p.n > 0 ? p.k / p.n : -1.0,
              elapsed="$(round(time() - e.job.t0; digits=1)) s")
end
"PFEM: the host's description of the edited case's element (`editor.element`), cached until the case changes."
function case_element(e::Editor)
    return cached!(e, :element, case_key(e)) do
        try e.element(current_case(e)) catch err
            (; error=sprint(showerror, err))
        end
    end
end
"""
    ready!(editor) -> Bool

**Create…**, before its folder dialog: whether the case may be created, i.e. it has no errors and its warnings,
shown on a first click, are accepted by a second.
"""
function ready!(e::Editor)
    c = checks(e)
    if !isempty(c.errors)
        e.status[] = join(c.errors, "\n"); return false
    elseif !isempty(c.warnings) && !e.confirm
        e.status[] = join(c.warnings, "\n") * "\nClick Create… again to continue anyway."; e.confirm = true; return false
    end
    return true
end
"""
    create!(editor, folder) -> Bool

**Create…** in `folder` (made if missing): the layout's folder becomes it, the host's `save` writes the case there,
and the window closes with the case it wrote as its result.
"""
function create!(e::Editor, folder)
    dir  = rstrip(normpath(abspath(String(folder))), ['/', '\\'])
    name = basename(dir)
    isempty(name) && (e.status[] = "Choose a folder."; return false)
    e.geometry.folder = dir
    c = current_case(e)
    written = try
        mkpath(dir); e.save(c, dir)
    catch err
        e.status[] = "Not created: " * sprint(showerror, err); return false
    end
    e.result, e.finished, e.status[] = written isa Case ? written : c, true, "Created in $dir."
    return true
end
function cancel!(e::Editor)                                  # once: closing the window after Create… cancels nothing
    e.finished || ((e.result, e.finished) = (nothing, true); e.status[] = "Cancelled.")
    return e
end
"""
    load!(editor, file)

"Start from a file…": the case the host's `load` reads from `file` replaces what the window edits: the layout and
its values, or, in a window without the Layout page (`assign`), its values on the window's own layout. The picture
traced over stays.
"""
function load!(e::Editor, file)
    endswith(lowercase(file), ".toml") || (e.status[] = "Not a .toml file: $file"; return e)
    try
        c = e.load(file)
        drawn = any(p -> p isa LayoutPage, e.pages)
        c = drawn ? c : Case(with_groups(current_layout(e.geometry), c.layout.groups), c.settings)
        g = Geometry(c.layout; e.status)
        g.backdrop, g.picture = e.geometry.backdrop, e.geometry.picture   # the picture stays: the layout is drawn on it
        e.geometry = g
        isnothing(e.values) || (e.values = Values(c.settings, e.values.catalog, ids(g); groups=c.layout.groups, e.status))
        fit!(e)
        e.status[] = "Loaded $file"
    catch err
        e.status[] = "Not loaded: " * sprint(showerror, err)
    end
    return e
end
