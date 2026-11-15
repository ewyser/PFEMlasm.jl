# Copied from EasyDraw.jl @ 7cca3ad : src/draw.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
"""
    draw(layout::Layout; check, save, load, title="PFEMDraw", shots=nothing, startdir=pwd()) -> Layout or nothing
    draw(; L=[10, 5], nel=[20, 10], ni=2, kwargs...) -> Layout or nothing
    draw(case::Case; catalog, check, save, load, title="PFEMDraw", shots=nothing, startdir=pwd()) -> Case or nothing

Open the drawing window and wait until it closes. Its pages follow what it is given:

- a **layout** (or a new domain): **Layout** (the domain and the zones drawn on it) and **Create**; it returns the
  layout drawn;
- a **case** (a layout with its settings): **Layout**, **Physics** (each zone's values, their defaults, the boundary
  kinds; PFEM: the catalog's options of page `"physics"` first), **Options**, **Workflow** (PFEM: the periods and their steps,
  when the catalog has period or steps fields) and **Create**, with what `catalog` offers; it returns the case.

It returns `nothing` after **Cancel** or when the window is closed. To assign other values to a case's layout without
changing it, see [`assign`](@ref). See [Drawing in the window](@ref). The first window of a session takes about
20 s, while Qt loads; the next ones open at once.

# Arguments
- `catalog`: what the Physics and Options pages offer: a [`Catalog`](@ref), a `Dict` shaped like its TOML, or a
  catalog file.
- `check`: the checks shown on the Create page, `(; errors, warnings, info)`, vectors of strings: an error blocks
  Create…, a warning needs a second click. `check(layout)`, or `check(case)`; by default the number of points, and the
  zones that reach outside the domain or hold no point.
- `save`: what Create… writes into the folder chosen: `save(layout, folder)`, by default `<folder name>_layout.toml`
  ([`save_layout`](@ref)); or `save(case, folder)`, returning the case written, by default `<folder name>_case.toml`
  ([`save_case`](@ref)).
- `load`: what "Start from a file…" opens: `load(file)` returns a layout ([`load_layout`](@ref) by default) or a case
  ([`load_case`](@ref)).
- PFEM: `mesh`, `element`: for a case, the host's mesh of it, `mesh(case)`, and its element, `element(case)`, which
  add the **Mesh** page (`MeshPage`): the element picked and drawn, the mesh on the canvas once generated; and the
  **Boundaries** page (`BoundariesPage`) after it: the sides' kinds (then not on Physics) and the groups of nodes
  picked on the mesh. `boundary`: the host's held components of each mesh vertex, `boundary(case, mesh)`, which the
  Boundaries page draws on each boundary node.
- `title`: the window's title.
- `shots`: `(dir, pages)`: instead of waiting, save a picture of each listed page (`:layout`, `:physics`, `:mesh`,
  `:boundaries`, `:options`, `:create`) into `dir` (`layout.png`, …) and close. For tests and documentation, offscreen
  (`QT_QPA_PLATFORM=offscreen`).
- `startdir`: the folder the file and folder dialogs start in.

# Throws
- `ArgumentError`: when a zone is a [`Region`](@ref) or a 3D shape, which the window cannot draw.

# Examples
```julia
l = draw()                                                          # a new domain: its layout
c = draw(load_case("model_case.toml"); catalog="catalog.toml")      # a case, with a host's catalog
```
"""
function draw(l::Layout; check::Function=default_check, save::Function=(l, folder) -> default_save(Case(l), folder),
              load::Function=load_layout, title::AbstractString="PFEMDraw", shots=nothing, startdir=pwd())
    e = Editor(Case(l); pages=[LayoutPage(), CreatePage()], check=c -> check(c.layout),
               save=(c, folder) -> (save(c.layout, folder); c), load=file -> Case(load(file)), title)
    window(e; shots, startdir)
    return isnothing(e.result) ? nothing : e.result.layout
end
function draw(; L=[10.0, 5.0], nel=[20, 10], ni::Integer=2, kwargs...)
    return draw(Layout(; L, nel, ni); kwargs...)
end
function draw(c::Case; catalog, check::Function=c -> default_check(c.layout), save::Function=default_save,
              load::Function=load_case, mesh=nothing, element=nothing, boundary=nothing, title::AbstractString="PFEMDraw",
              shots=nothing, startdir=pwd())
    flow  = isempty(Catalog(catalog).steps) && isempty(Catalog(catalog).period) ? AbstractPage[] : AbstractPage[WorkflowPage()]   # PFEM: with period or steps fields, the Workflow page
    pages = isnothing(mesh) ? [LayoutPage(); PhysicsPage(); OptionsPage(); flow; CreatePage()] :   # PFEM: Mesh and Boundaries, with a mesh
                              [LayoutPage(); PhysicsPage(); MeshPage(); BoundariesPage(); OptionsPage(); flow; CreatePage()]
    e = Editor(c; pages, catalog, check, save, load, mesh, element, boundary, title)
    window(e; shots, startdir)
    return e.result
end

"""
    assign(case::Case; catalog, check, save, load, title="PFEMDraw", shots=nothing, startdir=pwd()) -> Case or nothing

Open the window on a case's settings, its layout shown but not edited: the pages **Physics**, **Options**, **Workflow**
(with period or steps fields) and **Create**, with what `catalog` offers. It returns the case with the settings assigned, or `nothing` after **Cancel**
or when the window is closed. For another set of values on the same geometry: `assign(Case(layout); catalog)`.

The arguments are [`draw`](@ref)'s for a case; `load(file)` returns a case whose settings are taken (by default
[`load_settings`](@ref) of the file), checked against the layout.

# Examples
```julia
soft = assign(Case(load_layout("slope_layout.toml")); catalog="catalog.toml")
```
"""
function assign(c::Case; catalog, check::Function=c -> default_check(c.layout), save::Function=default_save,
                load::Function=file -> Case(c.layout, load_settings(file)), title::AbstractString="PFEMDraw", shots=nothing,
                startdir=pwd())
    flow = isempty(Catalog(catalog).steps) && isempty(Catalog(catalog).period) ? AbstractPage[] : AbstractPage[WorkflowPage()]
    e = Editor(c; pages=[PhysicsPage(); OptionsPage(); flow; CreatePage()], catalog, check, save, load, title)
    window(e; shots, startdir)
    return e.result
end
