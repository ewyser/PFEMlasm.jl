# What the drawing window shows of a case (the previews) and how it opens (`draw_case`).

"""
    element_preview(case) -> NamedTuple

What the drawing window's Mesh page draws of the case's element (PFEMDraw's `MeshPage`, its `element` hook), without
meshing: its name, a few lines, its nodes on the reference triangle, its quadrature points, and, for an element with a
pressure (T7, T7straight), the discontinuous linear pressure's three points (where it is drawn, not nodes): `mixed`
whether the formulation uses it (with the displacement formulation it is drawn faded; it used to be left out, which
hid the Crouzeix–Raviart pair's pressure); `allowed`, the elements (`get_elements`'s names) the formulation can use:
all of them, or for the mixed one those with a pressure (the page offers only these).
"""
function element_preview(case::Case)
    el   = case_element(case)
    ip   = quadrature_rule(el, Float64)
    kind = ["corner", "corner", "corner", "edge", "edge", "edge", "bubble"]
    mix  = case_option(case, "solver.formulation") == "mixed"
    return (; label=element_label(el), text=element_text(el),
              nodes=[(n[1], n[2], kind[a]) for (a, n) ∈ enumerate(reference_nodes(el))],
              points=[(ip.ξ[q], ip.η[q]) for q ∈ eachindex(ip.ω)],
              pressure=has_pressure(el) ? [(1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3)] : Tuple{Float64,Float64}[], mixed=mix,
              allowed=[string(k) for (k, x) ∈ pairs(get_elements()) if !mix || has_pressure(x)])
end

# the mesh's degrees of freedom: two displacement components per node (those not held by the sides and groups: free),
# and with the mixed formulation the pressure's three per element (discontinuous, `P1disc`)
function dofs_line(case::Case, m::TriMesh, xv, tri)
    n    = 2length(m.x)
    free = try
        g = case_groups(case, xv, tri)
        n - sum(h -> count(h), node_fixed(m, side_fixity(case_space(case), case_sides(case)), g.member, g.held; force=g.force))
    catch
        nothing                                              # groups the case cannot hold: the checks say why
    end
    line = "$n displacement degrees of freedom" * (isnothing(free) ? "" : " ($free free)")
    if case_option(case, "solver.formulation") == "mixed" && has_pressure(m.element)
        line *= ", $(3size(tri, 2)) pressure (3 per element): $(n + 3size(tri, 2)) in all"
    end
    return line
end

"""
    mesh_preview(case) -> NamedTuple

What the drawing window's Mesh page shows once **Generate mesh** is clicked (PFEMDraw's `MeshPage`, its `mesh` hook):
the case's mesh (`case_mesh`) with its element's edge and bubble nodes, and its numbers.
"""
function mesh_preview(case::Case)
    xv, tri, zone, _ = case_mesh(case)
    PFEMDraw.progress!("the element's nodes, the checks", 2, 3)
    el   = case_element(case)
    m    = TriMesh(xv, tri; element=el)
    ne   = size(tri, 2)
    NN   = nodes_per_element(el)
    nb   = NN == 7 ? ne : 0
    edge = NN ≥ 6 ? m.x[m.nv+1:end-nb] : SVector{2,Float64}[]
    ip   = quadrature_rule(el, Float64)
    zs   = zone_sizes(case)
    info = ["$ne elements, $(m.nv) vertices (particles), $(length(m.x)) nodes, $(ne * length(ip.ω)) quadrature points;" *
            " smallest angle $(round(min_angle(m); digits=1))°";
            dofs_line(case, m, xv, tri);
            ["$(z.name): $(count(==(k), zone)) elements (asked $(round(Int, zs.N[k]))), h = $(round(zs.h[k]; sigdigits=3)) m"
             for (k, z) ∈ enumerate(case.layout.zones)]]
    return (; vertices=[collect(v) for v ∈ xv], triangles=[tri[:, e] for e ∈ 1:ne], edge=[collect(v) for v ∈ edge],
              bubble=[collect(v) for v ∈ m.x[end-nb+1:end]], info)
end

"""
    boundary_preview(case, mesh) -> Vector{NTuple{2,Bool}}

What the drawing window's Boundaries page draws on each vertex of its mesh (`mesh_preview`'s `vertices` and
`triangles`, PFEMDraw's `boundary` hook): the components held, `(x, z)`, by the rule `case_discretum` builds the discretum with
(`node_fixed`): a vertex in a group of nodes takes its groups' (`case_groups`), else its sides' (`side_fixity`).

# Throws
- `ArgumentError`: as `case_groups` (a roller group of one node, an unknown kind).
"""
function boundary_preview(case::Case, mesh)
    xv  = [SVector{2,Float64}(v[1], v[2]) for v ∈ mesh.vertices]
    tri = reduce(hcat, [collect(Int, t) for t ∈ mesh.triangles])
    g   = case_groups(case, xv, tri)
    fix = side_fixity(case_space(case), case_sides(case))
    hm  = holding(g.held, g.force)                           # a load's group holds nothing of its own
    held = map(eachindex(xv)) do k
        m = g.member[k] & hm
        h = m == 0 ? fix(xv[k]) : group_pin(m, g.held)
        (h[1], h[2])
    end
    return (; held, kinds=node_kinds(case, xv, tri))
end
# each vertex's conditions other than a held displacement, by the group kind's name (`get_group_kinds`): a load
# (`force`, `traction`), a held temperature or convection (with the thermal physics), a drained node (with the
# hydraulic one: a `drained` group or a side in `hydraulic.drained`)
function node_kinds(case::Case, xv, tri)
    kinds = [String[] for _ ∈ xv]
    bnd   = PFEMDraw.boundary_vertices(tri, length(xv))
    tol   = case_tol(case)
    hot, wet = case_option(case, "thermal.status") == "on", case_option(case, "hydraulic.status") == "on"
    shown(kind) = kind ∈ condition_kinds(LoadCondition) || (hot && kind ∈ condition_kinds(ThermalCondition)) ||
                  (wet && kind ∈ condition_kinds(HydraulicCondition))
    for g ∈ case.layout.groups
        kind = group_kind(case, g)
        shown(kind) || continue
        foreach(k -> kind ∈ kinds[k] || push!(kinds[k], kind), PFEMDraw.group_members(g.shape, xv, bnd; tol))
    end
    if wet
        sides, L = String.(case_option(case, "hydraulic.drained")), case.layout.L
        foreach(k -> bnd[k] && on_sides(xv[k], sides, L, tol) && !("drained" ∈ kinds[k]) && push!(kinds[k], "drained"), eachindex(xv))
    end
    return kinds
end

"""
    draw_case(case=block_case(); kwargs...) -> Case or nothing

PFEMDraw's window on a case, with PFEMlasm's catalog (`get_catalog`), checks (`check_case`), mesh (`mesh_preview`) and
boundary conditions on the mesh (`boundary_preview`): the pages Layout, Physics, Mesh (the element picked and drawn,
`element_preview`; the mesh on the canvas once generated), Boundaries, Options, Workflow (the periods and their steps) and Create. `kwargs` go to
`PFEMDraw.draw` (`shots`, `startdir`, …).

# Examples
```julia
case = draw_case()            # the §4.3 block to start from
D, its = run_case(case)
```

With GLMakie loaded (`separate`, by default then), the window opens in another Julia process: GLMakie and Qt share
macOS's event loop, and in one process the window hung or Qt's script engine overflowed its stack ("Maximum call stack
size exceeded"). The case goes there as a TOML file (`save_case`) and comes back as the file Create… wrote, so its
folder is the one chosen; it takes that process's start (~20 s, the first window's). `kwargs` must then be written as
Julia literals (strings, numbers, tuples, vectors of symbols).
"""
function draw_case(case::Case=block_case(); separate::Bool=glmakie_loaded(), kwargs...)
    separate && return draw_apart(case; kwargs...)
    return PFEMDraw.draw(case; catalog=get_catalog(), check=check_case, mesh=mesh_preview, element=element_preview,
                         boundary=boundary_preview, title="PFEMlasm", kwargs...)
end
function glmakie_loaded()
    return any(id -> id.name == "GLMakie", keys(Base.loaded_modules))
end
# draw_case in another Julia process, of this project: the case written there and the case file Create… wrote read back
function draw_apart(case::Case; kwargs...)
    dir = mktempdir()
    src, res = joinpath(dir, "case.toml"), joinpath(dir, "created.txt")
    save_case(src, case)
    kws  = join(("$k=$(repr(v))" for (k, v) ∈ kwargs), ", ")
    code = """
           using PFEMlasm
           c = draw_case(load_case(ARGS[1]); separate=false, $kws)
           if !isnothing(c)
               f = joinpath(c.layout.folder, basename(c.layout.folder) * "_case.toml")
               isfile(f) || save_case(f, c)
               write(ARGS[2], f)
           end
           """
    @info "draw_case: GLMakie is loaded, so the drawing window opens in another Julia process (its start takes a while)"
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --startup-file=no -e $code $src $res`
    run(addenv(cmd, "PFEMLASM_QUIET" => "1"))
    return isfile(res) ? load_case(read(res, String)) : nothing
end
