# A case for PFEMlasm: PFEMDraw's `Case` (a layout, its zones, and its settings), drawn in PFEMDraw's window or written
# in code. PFEMlasm gives the settings their meaning (the catalog, `get_catalog`), meshes the zones, and builds the body
# and the run from them.
export Layout, Settings, Case, Zone, Polygon, Block, Ball, save_case, load_case
export get_catalog, case_option, case_mesh, case_body, run_case, check_case, mesh_preview, draw_case, block_case

"""
    get_catalog() -> Dict

What PFEMlasm's drawing window offers, as plain data shaped like PFEMDraw's catalog TOML:
- zone properties (SI; shown scaled): `E` [Pa], `nu`, `rho0` [kg/m³], and for plasticity `c0` [Pa] and, for
  Drucker–Prager, `phi` [rad];
- boundary kinds: `free`, `roller` (the normal component fixed), `fixed` (both);
- options: `mesh.element` (`get_elements`), `mesh.alpha` (the alpha shape's `α`), `mesh.remesh` (remesh below this
  smallest angle [°], 0 never), `material.law` (`hencky`, `hypoelastic`), `material.behaviour` (`elastic`,
  `plastic`), `material.model` (`VM`, `DP`), `solver.formulation` (`displacement`, `mixed`), `solver.gamma` (the mixed
  penalty `γ/G`), `plot.status` (`on`, `off`) and `plot.what` (the quantities plotted, `get_quantities`);
- run settings: `G` [m/s²] and `lstps`, the load steps.
"""
function get_catalog()
    els = get_elements()
    plastic = Dict("material.behaviour" => ["plastic"])
    return Dict(
        "zone" => [Dict("key" => "E", "label" => "E [MPa]", "scale" => 1.0e-6, "default" => 1.0e6),
                   Dict("key" => "nu", "label" => "ν", "default" => 0.3),
                   Dict("key" => "rho0", "label" => "ρ₀ [kg/m³]", "default" => 1000.0),
                   Dict("key" => "c0", "label" => "c₀ [kPa]", "scale" => 1.0e-3, "default" => 2.0e4, "show_if" => plastic),
                   Dict("key" => "phi", "label" => "φ [°]", "scale" => 180 / π, "default" => 20π / 180,
                        "show_if" => Dict("material.behaviour" => ["plastic"], "material.model" => ["DP"]))],
        "boundary" => Dict("kinds" => ["free", "roller", "fixed"], "colors" => ["#cccccc", "#4682b4", "#b22222"], "default" => "free"),
        "options" => [Dict("key" => "mesh.element", "kind" => "menu", "values" => collect(string.(keys(els))),
                           "names" => [element_label(e) for e ∈ els], "default" => "T7"),
                      Dict("key" => "mesh.alpha", "label" => "α [h]", "values" => [1.0, 1.2, 1.5], "default" => 1.2, "min" => 0.9),
                      Dict("key" => "mesh.remesh", "label" => "remesh below [°]", "values" => [0.0, 20.0, 90.0], "default" => 20.0, "min" => 0.0),
                      Dict("key" => "material.law", "kind" => "menu", "values" => ["hencky", "hypoelastic"], "default" => "hencky"),
                      Dict("key" => "material.behaviour", "kind" => "menu", "values" => ["elastic", "plastic"], "default" => "elastic"),
                      Dict("key" => "material.model", "kind" => "menu", "values" => ["VM", "DP"],
                           "names" => ["von Mises", "Drucker–Prager"], "default" => "VM"),
                      Dict("key" => "solver.formulation", "kind" => "menu", "values" => ["displacement", "mixed"], "default" => "displacement"),
                      Dict("key" => "solver.gamma", "label" => "γ / G (mixed)", "values" => [3.0, 10.0, 30.0], "default" => 10.0, "min" => 0.0),
                      Dict("key" => "plot.status", "kind" => "menu", "values" => ["on", "off"], "default" => "on"),
                      Dict("key" => "plot.what", "kind" => "list", "values" => collect(string.(keys(get_quantities()))),
                           "names" => [q.name for q ∈ get_quantities()], "default" => ["p", "ϵp"])],
        "run" => [Dict("key" => "G", "label" => "g [m/s²]", "default" => 9.81, "min" => 0.0),
                  Dict("key" => "lstps", "kind" => "integer", "label" => "load steps", "default" => 10, "min" => 1)])
end

"""
    case_option(case, key) -> value

An option (`"mesh.element"`, …) or a run setting (`"G"`, `"lstps"`) of the case: its value, else the catalog's default.
"""
function case_option(case::Case, key::AbstractString)
    cat = PFEMDraw.Catalog(get_catalog())
    i   = findfirst(f -> f.key == key, cat.options)
    if isnothing(i)
        f = PFEMDraw.field(cat.run, key)
        return get(case.settings.run, key, f.default)
    end
    return something(PFEMDraw.getoption(case.settings.options, PFEMDraw.key_path(key)...), Some(cat.options[i].default))
end

# a zone property of zone `k`: the zone's value, else the case's default, else the catalog's
function zone_value(case::Case, k::Int, key::String)
    s = case.settings
    v = get(get(s.zones, case.layout.zones[k].name, Dict{String,Any}()), key, nothing)
    isnothing(v) || return Float64(v)
    haskey(s.defaults, key) && return Float64(s.defaults[key])
    return Float64(PFEMDraw.field(PFEMDraw.Catalog(get_catalog()).zone, key).default)
end

# the case's element and its typical element size, `h = min(L ./ nel)` (the layout's grid)
function case_element(case::Case)
    return getfield(get_elements(), Symbol(case_option(case, "mesh.element")))
end
function case_h(case::Case)
    l = case.layout
    length(l.L) == 2 || throw(ArgumentError("PFEMlasm is 2D (x–z): this layout is $(length(l.L))D"))
    return minimum(l.L ./ l.nel)
end

"""
    case_mesh(case) -> (xv, tri, zone)

The zones meshed: the partition of the layout into disjoint regions (`PFEMDraw.partition`, without the background), its
edges as constraints of a Delaunay triangulation (DelaunayTriangulation.jl), refined (Ruppert's refinement, its
`refine!`) to triangles of area at most `h²/2` and angles of at least 25°, `h` the layout's cell size; the triangles
outside every zone dropped. `xv` the vertices (the particles), `tri` 3 × elements, `zone` each element's zone (its
centroid's, `zone_at`). Interfaces between zones and the zones' outlines are edges of the mesh. The sizes and the
angle are a stated choice; the insertion order is seeded, so the mesh is reproducible.
"""
function case_mesh(case::Case)
    h   = case_h(case)
    p   = PFEMDraw.partition(case; background=false)
    isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
    pts = [(v[1], v[2]) for v ∈ p.vertices]
    seg = Set{NTuple{2,Int}}(minmax(a, b) for (a, b) ∈ p.edges)
    tri = triangulate(pts; segments=seg, rng=Random.Xoshiro(0))
    refine!(tri; max_area=h^2 / 2, min_angle=25.0, rng=Random.Xoshiro(0))
    P   = get_points(tri)
    keep, zone = NTuple{3,Int}[], Int[]
    for T ∈ each_solid_triangle(tri)
        i, j, k = triangle_vertices(T)
        c = ((P[i][1] + P[j][1] + P[k][1]) / 3, (P[i][2] + P[j][2] + P[k][2]) / 3)
        z = PFEMDraw.zone_at(case, c)
        z == 0 && continue
        push!(keep, (i, j, k)); push!(zone, z)
    end
    used = sort(unique(Iterators.flatten(keep)))
    id   = Dict(v => n for (n, v) ∈ enumerate(used))
    xv   = [SVector{2,Float64}(P[i][1], P[i][2]) for i ∈ used]
    return xv, [id[keep[e][r]] for r ∈ 1:3, e ∈ eachindex(keep)], zone
end

# a node's fixed components from the domain's sides it lies on: a roller side fixes the normal component, a fixed one
# both, a free one none
function case_fixity(case::Case)
    L   = case.layout.L
    tol = 1.0e-9 * maximum(L)
    kind(side) = get(case.settings.sides, side, PFEMDraw.Catalog(get_catalog()).side)
    k   = Dict(s => kind(s) for s ∈ ("left", "right", "bottom", "top"))
    function fixed(x)
        fx, fz = false, false
        for (side, on, normal) ∈ (("left", x[1] < tol, 1), ("right", x[1] > L[1] - tol, 1),
                                  ("bottom", x[2] < tol, 2), ("top", x[2] > L[2] - tol, 2))
            on || continue
            if k[side] == "fixed" || (k[side] == "roller" && normal == 1)
                fx = true
            end
            if k[side] == "fixed" || (k[side] == "roller" && normal == 2)
                fz = true
            end
        end
        return SVector(fx, fz)
    end
    return fixed
end

"""
    case_body(case) -> Body

The case's body: its zones meshed (`case_mesh`) with its element (`mesh.element`), each quadrature point's material
from its zone (`E`, `nu`, `rho0`, `c0`, `phi`; `material.model`), the elastic law (`material.law`), and the nodes
fixed by the sides they lie on (`roller`: the normal component, `fixed`: both).
"""
function case_body(case::Case)
    xv, tri, _ = case_mesh(case)
    mesh  = TriMesh(xv, tri; element=case_element(case))
    law   = case_option(case, "material.law") == "hypoelastic" ? HypoelasticSolid() : HenckySolid()
    dp    = case_option(case, "material.model") == "DP"
    zones = case.layout.zones
    function model(x)
        k = max(PFEMDraw.zone_at(case, (x[1], x[2])), 1)
        K, G = get_elastic_moduli(zone_value(case, k, "E"), zone_value(case, k, "nu"))
        c = zone_value(case, k, "c0")
        return dp ? DruckerPrager{Float64,2}(G, K, 0.0, c, c, zone_value(case, k, "phi")) : VonMises{Float64,2}(G, K, 0.0, c, c)
    end
    function density(x)
        return zone_value(case, max(PFEMDraw.zone_at(case, (x[1], x[2])), 1), "rho0")
    end
    isempty(zones) && throw(ArgumentError("no zone"))
    return Body(mesh, model, density; law, fixed=case_fixity(case))
end

"""
    run_case(case; kwargs...) -> (B, iterations)

The case solved: its body (`case_body`) under self-weight `G` in `lstps` load steps (`load!`), elastic or plastic
(`material.behaviour`), displacement or mixed (`solver.formulation`, `γ = solver.gamma · G_max`), remeshed below the
smallest angle `mesh.remesh` with the alpha shape's `mesh.alpha` and the layout's cell size as `h`; with `plot.status`
on and a Makie backend loaded, the quantities `plot.what` shown after each step and saved in the case's folder
(`plot_steps`). `kwargs` go to `load!`, over these.
"""
function run_case(case::Case; kwargs...)
    B     = case_body(case)
    mixed = case_option(case, "solver.formulation") == "mixed"
    γ     = Float64(case_option(case, "solver.gamma")) * maximum(c -> c.Gc, B.cmp)
    after = nothing
    if case_option(case, "plot.status") == "on"
        if isempty(methods(plot_steps))                      # the Makie extension not loaded
            @warn "plot.status is on: load a Makie backend (using CairoMakie or GLMakie) to plot"
        else
            folder = case.layout.folder
            after  = plot_steps(Symbol.(case_option(case, "plot.what")); folder=isempty(folder) ? nothing : folder)
        end
    end
    its   = load!(B; G=Float64(case_option(case, "G")), lstps=Int(case_option(case, "lstps")),
                  plastic=case_option(case, "material.behaviour") == "plastic", mixed, γ,
                  remesh_angle=Float64(case_option(case, "mesh.remesh")), α=Float64(case_option(case, "mesh.alpha")),
                  h=case_h(case), after, kwargs...)
    return B, its
end

"""
    check_case(case) -> (; errors, warnings, info)

What the drawing window's Create page lists: an error for the mixed formulation on an element without a pressure (T3,
T6) or for nothing to mesh; the mesh's numbers.
"""
function check_case(case::Case)
    errors, warnings, info = String[], String[], String[]
    el = case_element(case)
    if case_option(case, "solver.formulation") == "mixed" && !has_pressure(el)
        push!(errors, "the mixed formulation needs a P2+ element (T7 or T7straight), not $(element_label(el))")
    end
    try
        xv, tri, _ = case_mesh(case)
        push!(info, "$(size(tri, 2)) elements of $(element_label(el)), $(length(xv)) particles")
    catch err
        push!(errors, sprint(showerror, err))
    end
    return (; errors, warnings, info)
end

"""
    mesh_preview(case) -> NamedTuple

What the drawing window's Mesh page shows (PFEMDraw's `MeshPage`): the case's mesh (`case_mesh`) with its element's
edge and bubble nodes, the element on its reference triangle (nodes, quadrature points, and the discontinuous linear
pressure's three points when the formulation is mixed: where it is drawn, not nodes), and the mesh's numbers.
"""
function mesh_preview(case::Case)
    xv, tri, _ = case_mesh(case)
    el   = case_element(case)
    m    = TriMesh(xv, tri; element=el)
    ne   = size(tri, 2)
    NN   = nodes_per_element(el)
    nb   = NN == 7 ? ne : 0
    edge = NN ≥ 6 ? m.x[m.nv+1:end-nb] : SVector{2,Float64}[]
    ip   = quadrature_rule(el, Float64)
    kind = ["corner", "corner", "corner", "edge", "edge", "edge", "bubble"]
    mix  = case_option(case, "solver.formulation") == "mixed" && has_pressure(el)
    element = (; label=element_label(el), text=element_text(el),
                 nodes=[(n[1], n[2], kind[a]) for (a, n) ∈ enumerate(reference_nodes(el))],
                 points=[(ip.ξ[q], ip.η[q]) for q ∈ eachindex(ip.ω)],
                 pressure=mix ? [(1 / 6, 1 / 6), (2 / 3, 1 / 6), (1 / 6, 2 / 3)] : Tuple{Float64,Float64}[])
    info = ["$ne elements, $(m.nv) vertices (particles), $(length(m.x)) nodes, $(ne * length(ip.ω)) quadrature points",
            "h = $(round(case_h(case); sigdigits=4)) m; smallest angle $(round(min_angle(m); digits=1))°"]
    return (; vertices=[collect(v) for v ∈ xv], triangles=[tri[:, e] for e ∈ 1:ne], edge=[collect(v) for v ∈ edge],
              bubble=[collect(v) for v ∈ m.x[end-nb+1:end]], element, info)
end

"""
    draw_case(case=block_case(); kwargs...) -> Case or nothing

PFEMDraw's window on a case, with PFEMlasm's catalog (`get_catalog`), checks (`check_case`) and mesh (`mesh_preview`):
the pages Layout, Physics, Mesh (the element picked and drawn, the mesh on the canvas), Options and Create. `kwargs` go to
`PFEMDraw.draw` (`shots`, `startdir`, …).

# Examples
```julia
case = draw_case()            # the §4.3 block to start from
B, its = run_case(case)
```
"""
function draw_case(case::Case=block_case(); kwargs...)
    return PFEMDraw.draw(case; catalog=get_catalog(), check=check_case, mesh=mesh_preview, title="PFEMlasm", kwargs...)
end

"""
    block_case(; h=0.5, element="T7", plastic=true) -> Case

Sutcliffe et al.'s §4.3 block (2026): an 8 × 8 m block on a smooth base (roller) beside a symmetry plane (roller), in a
20 × 10 m domain with cells of `h`, von Mises with `c₀ = 20` kPa (the Lode reading), `E = 1` MPa, `ν = 0.3`,
`ρ₀ = 1000` kg/m³, `g = 10` m/s² in 10 load steps.
"""
function block_case(; h::Real=0.5, element::AbstractString="T7", plastic::Bool=true)
    layout = Layout(; L=[20.0, 10.0], nel=[round(Int, 20 / h), round(Int, 10 / h)], ni=1,
                      zones=[Zone("block", Block([0.0, 0.0], [8.0, 8.0]))])
    settings = Settings(; zones=Dict("block" => Dict("E" => 1.0e6, "nu" => 0.3, "rho0" => 1000.0, "c0" => 2.0e4)),
                          sides=Dict("left" => "roller", "bottom" => "roller"),
                          options=Dict("mesh" => Dict("element" => element),
                                       "material" => Dict("behaviour" => plastic ? "plastic" : "elastic")),
                          run=Dict("G" => 10.0, "lstps" => 10))
    return Case(layout, settings)
end
