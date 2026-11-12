# A case for PFEMlasm: PFEMDraw's `Case` (a layout, its zones, and its settings), drawn in PFEMDraw's window or written
# in code. PFEMlasm gives the settings their meaning (the catalog, `get_catalog`), meshes the zones, and builds the body
# and the run from them.
export Layout, Settings, Case, Zone, Polygon, Block, Ball, Spot, save_case, load_case
export get_catalog, get_group_kinds, get_stage_solvers, case_option, case_physics, case_stages, stage_option, case_mesh, case_groups, case_body, case_thermal, case_temperature, case_fluid, run_case, check_case, mesh_preview, element_preview, boundary_preview, draw_case, block_case, slump_case

"""
    get_catalog() -> Dict

What PFEMlasm's drawing window offers, as plain data shaped like PFEMDraw's catalog TOML:
- zone properties (SI; shown scaled): `mesh.elements` (about how many triangles the zone is meshed with: the Mesh
  page shows it, the Physics page the others; used when `mesh.sizing` is `elements`), `E` [Pa], `nu`, `rho0` [kg/m³], and for plasticity `c0` [Pa] and, for
  Drucker–Prager, `phi` [rad], and for its capped form also `psi` [rad] (dilation) and `sigma_t` [Pa] (the tensile
  strength, positive: the cap's tip is at the pressure `−sigma_t`; its default, half the default `c0`, is the ratio of
  Popov et al.'s 0D test); for the micropolar Drucker–Prager (`MDP`, O'Hare et al. 2026) `phi`, `psi`, the internal
  length `ell` [m] (bending and plastic, ℓb = ℓp as their examples) and `kappa_ratio` (κ/μ, 0.1 as theirs);
- boundary kinds: `free`, `roller` (the normal component fixed), `fixed` (both);
- group kinds, for nodes picked on the Boundaries page (`get_group_kinds`): `free`, `roller`, `fixed` in the sides'
  colours, `displacement`, with its values `ux`, `uz` [m] (blank: that component free), and `force`, with `fx`, `fz`
  [N/m] (shown in kN/m; blank: zero);
- the problem's physics, on the Physics page (`page = "physics"`, `case_physics`): `mechanical.status` (`on`; `off`: a
  rigid body), `thermal.status`, `hydraulic.status` (`off`, `on`), each with its constants shown while it is on; the
  material's: `material.law` (`hencky`, `hypoelastic`), `material.behaviour` (`elastic`, `plastic`), `material.model`
  (`VM`, `DP`, `DPC`: Drucker–Prager with Popov et al.'s (2025) tensile cap, `CappedDruckerPrager`);
- the numerics, on the Options page: `mesh.element` (`get_elements`), `mesh.sizing` (`elements`: each zone's
  `mesh.elements`; `h`: one element size `mesh.h` [m], each zone's count following from its area, `zone_sizes`),
  `mesh.alpha` (the alpha shape's `α`), `mesh.remesh` (remesh below this smallest angle [°], 0 never),
  `solver.formulation` (`displacement`, `mixed`), `solver.gamma` (the mixed penalty `γ/G`; both hidden with pore water,
  whose `consolidate!` is always the mixed three-field form with its own penalty), `plot.status` (`on`,
  `off`: record the run's frames, `run_case`), `plot.every` (the steps in time's frame interval [s]). Only what must
  be decided before the run: the frames hold the whole state, so what is shown (quantities, colour scales, extent,
  video format) is picked after it, in `video_window` (or `animate_frames`);
- run settings: `G` [m/s²]; the run's stages (the Workflow page, `settings.run["stage"]`, `run_case`), each with its
  `analysis` (`static`: load steps, no time; `quasi-static`: in time, without inertia; `dynamic`: in time, with
  inertia), `elastic` (plasticity off for the stage; shown when plastic), `lstps` (a static stage's load steps), and
  for a stage in time `t_end` [s] (its duration), `dt` [s] (its first and largest time step) and, with pore water,
  `ramp` [s] (the load's ramp).

Hydraulic (`hydraulic.status` on): zone properties `n0`, `kw` [m/s]; options `hydraulic.Kw`, `hydraulic.rho_w`, and on the
Boundaries page `hydraulic.drained` (the drained sides); the group kind `drained`.

Thermal (`thermal.status` on; `thermal.jl`, after Yu et al. 2024, NAG): zone properties `T0` [K] (the initial
temperature), `n0` (porosity), `rho_s` [kg/m³] and `cs` [J/(kg K)] (the grains' density and specific heat), `kappa_s`
[W/(m K)] (the grains' conductivity), `beta_s` [1/K] (the skeleton's linear expansivity), `dc_max` [Pa], `dphi_max`
[rad], `eta_c` (the ice cementation, their Eqs 36–37); options `thermal.sfcc` (`none`, `exponential`: Eq B15 with
`thermal.Tf`, `thermal.M`, `thermal.Sres`; `vanGenuchten`: Eq 25 with `thermal.lambda`, `thermal.P0`), `thermal.chi` (the
plastic work turned into heat), the water's and ice's constants (`thermal.rho_l`, `cl`, `kappa_l`, `rho_c`, `cc`,
`kappa_c`, `Lf`; their Table 1); group kinds `temperature` (`T` [K], the group's nodes held at it) and `convection`
(`h` [W/(m² K)], `Ta` [K], on the boundary edges between the group's nodes), neither holding a displacement.
"""
function get_catalog()
    els = get_elements()
    plastic = Dict("mechanical.status" => ["on"], "material.behaviour" => ["plastic"])
    wet     = Dict("hydraulic.status" => ["on"])
    intime  = Dict("analysis" => ["quasi-static", "dynamic"])
    return Dict(
        "zone" => [Dict("key" => "mesh.elements", "kind" => "integer", "label" => "elements", "default" => 200, "min" => 1),
                   Dict("key" => "E", "section" => "mechanical", "label" => "E [MPa]", "scale" => 1.0e-6, "default" => 1.0e6),
                   Dict("key" => "nu", "section" => "mechanical", "label" => "ν", "default" => 0.3),
                   Dict("key" => "rho0", "label" => "ρ₀ [kg/m³]", "default" => 1000.0),
                   Dict("key" => "c0", "section" => "mechanical", "label" => "c₀ [kPa]", "scale" => 1.0e-3, "default" => 2.0e4, "show_if" => plastic),
                   Dict("key" => "phi", "section" => "mechanical", "label" => "φ [°]", "scale" => 180 / π, "default" => 20π / 180,
                        "show_if" => merge(plastic, Dict("material.model" => ["DP", "DPC", "MDP"]))),
                   Dict("key" => "psi", "section" => "mechanical", "label" => "ψ [°]", "scale" => 180 / π, "default" => 0.0,
                        "show_if" => merge(plastic, Dict("material.model" => ["DPC", "MDP"]))),
                   Dict("key" => "ell", "section" => "mechanical", "label" => "ℓ [mm]", "scale" => 1.0e3, "default" => 5.0e-3, "min" => 0.0,
                        "show_if" => merge(plastic, Dict("material.model" => ["MDP"]))),
                   Dict("key" => "kappa_ratio", "section" => "mechanical", "label" => "κ/μ", "default" => 0.1, "min" => 0.0,
                        "show_if" => merge(plastic, Dict("material.model" => ["MDP"]))),
                   Dict("key" => "sigma_t", "section" => "mechanical", "label" => "σₜ [kPa]", "scale" => 1.0e-3, "default" => 1.0e4, "min" => 0.0,
                        "show_if" => merge(plastic, Dict("material.model" => ["DPC"]))),
                   Dict("key" => "T0", "section" => "thermal", "label" => "T₀ [K]", "default" => 273.15),
                   Dict("key" => "n0", "label" => "porosity n₀", "default" => 0.0, "min" => 0.0),
                   Dict("key" => "rho_s", "section" => "thermal", "label" => "ρₛ [kg/m³]", "default" => 2650.0, "min" => 0.0),
                   Dict("key" => "cs", "section" => "thermal", "label" => "cₛ [J/(kg K)]", "default" => 835.0, "min" => 0.0),
                   Dict("key" => "kappa_s", "section" => "thermal", "label" => "κₛ [W/(m K)]", "default" => 2.0, "min" => 0.0),
                   Dict("key" => "beta_s", "section" => "thermal", "label" => "βₛ [1/K]", "default" => 0.0),
                   Dict("key" => "dc_max", "section" => "thermal", "label" => "Δc_max [kPa]", "scale" => 1.0e-3, "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "dphi_max", "section" => "thermal", "label" => "Δφ_max [°]", "scale" => 180 / π, "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "eta_c", "section" => "thermal", "label" => "η_c", "default" => 0.05, "min" => 0.0,
                        "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "kw", "section" => "hydraulic", "label" => "k [m/s]", "default" => 1.0e-5, "min" => 0.0)],
        "boundary" => Dict("kinds" => ["free", "roller", "fixed"], "colors" => ["#cccccc", "#4682b4", "#b22222"], "default" => "free"),
        "group" => Dict("kinds" => get_group_kinds(), "colors" => ["#cccccc", "#4682b4", "#b22222", "#2e8b57", "#d2691e", "#8b4513", "#1e90ff", "#00008b", "#ff8c00", "#9932cc"],
                        "fields" => [[Dict("key" => k, "label" => "$k [m]", "show_if" => Dict("kind" => ["displacement"])) for k ∈ ("ux", "uz")];
                                     [Dict("key" => k, "label" => "$k [kN/m]", "scale" => 1.0e-3, "show_if" => Dict("kind" => ["force"]))
                                      for k ∈ ("fx", "fz")];
                                     [Dict("key" => k, "label" => "$k [kPa]", "scale" => 1.0e-3, "show_if" => Dict("kind" => ["traction"]))
                                      for k ∈ ("tx", "tz")];
                                     [Dict("key" => "p", "label" => "p [kPa]", "scale" => 1.0e-3, "show_if" => Dict("kind" => ["pressure"]))];
                                     [Dict("key" => "T", "label" => "T [K]", "show_if" => Dict("kind" => ["temperature"])),
                                      Dict("key" => "h", "label" => "h [W/(m² K)]", "show_if" => Dict("kind" => ["convection"])),
                                      Dict("key" => "Ta", "label" => "Tₐ [K]", "show_if" => Dict("kind" => ["convection"]))]]),
        "options" => [Dict("key" => "mesh.element", "kind" => "menu", "values" => collect(string.(keys(els))),
                           "names" => [element_label(e) for e ∈ els], "default" => "T7"),
                      Dict("key" => "mesh.sizing", "label" => "sizing", "kind" => "menu", "values" => ["elements", "h"],
                           "names" => ["elements per zone", "one element size h"], "default" => "elements"),
                      Dict("key" => "mesh.h", "label" => "h [m]", "values" => [0.25, 0.5, 1.0], "default" => 1.0, "min" => 1.0e-6),
                      Dict("key" => "mesh.alpha", "label" => "α [h]", "values" => [1.0, 1.2, 1.5], "default" => 1.2, "min" => 0.9),
                      Dict("key" => "mesh.remesh", "label" => "remesh below [°]", "values" => [0.0, 20.0, 90.0], "default" => 20.0, "min" => 0.0),
                      Dict("key" => "mechanical.status", "section" => "mechanical", "label" => "mechanical", "kind" => "menu", "values" => ["on", "off"], "default" => "on",
                           "page" => "physics"),
                      Dict("key" => "material.law", "section" => "mechanical", "label" => "law", "kind" => "menu", "values" => ["hencky", "hypoelastic"], "default" => "hencky",
                           "page" => "physics"),
                      Dict("key" => "material.behaviour", "section" => "mechanical", "label" => "behaviour", "kind" => "menu", "values" => ["elastic", "plastic"], "default" => "elastic",
                           "page" => "physics"),
                      Dict("key" => "material.model", "section" => "mechanical", "label" => "model", "kind" => "menu", "values" => ["VM", "DP", "DPC", "MDP"],
                           "names" => ["von Mises", "Drucker–Prager", "Drucker–Prager, tensile cap", "micropolar Drucker–Prager"], "default" => "VM",
                           "page" => "physics", "show_if" => plastic),
                      Dict("key" => "solver.formulation", "label" => "formulation", "kind" => "menu", "values" => ["displacement", "mixed"], "default" => "displacement",
                           "show_if" => Dict("hydraulic.status" => ["off"])),   # with pore water always mixed (consolidate!)
                      Dict("key" => "solver.gamma", "label" => "γ / G (mixed)", "values" => [3.0, 10.0, 30.0], "default" => 10.0, "min" => 0.0,
                           "show_if" => Dict("hydraulic.status" => ["off"])),
                      Dict("key" => "thermal.status", "section" => "thermal", "label" => "thermal", "kind" => "menu", "values" => ["off", "on"], "default" => "off",
                           "page" => "physics"),
                      Dict("key" => "thermal.sfcc", "section" => "thermal", "label" => "freezing curve", "kind" => "menu", "values" => ["none", "exponential", "vanGenuchten"],
                           "names" => ["no ice", "exponential (Eq B15)", "van Genuchten (Eq 25)"], "default" => "none", "page" => "physics"),
                      Dict("key" => "thermal.Tf", "section" => "thermal", "label" => "T_f [K]", "values" => [273.15], "default" => 273.15,
                           "show_if" => Dict("thermal.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "thermal.M", "section" => "thermal", "label" => "M [K]", "values" => [0.5], "default" => 0.5, "min" => 1.0e-6,
                           "show_if" => Dict("thermal.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "thermal.Sres", "section" => "thermal", "label" => "S_res", "values" => [0.05], "default" => 0.05, "min" => 0.0,
                           "show_if" => Dict("thermal.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "thermal.lambda", "section" => "thermal", "label" => "λ", "values" => [0.4, 0.5], "default" => 0.5, "min" => 1.0e-6,
                           "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"]), "page" => "physics"),
                      Dict("key" => "thermal.P0", "section" => "thermal", "label" => "P₀ [kPa]", "scale" => 1.0e-3, "values" => [1.0e5], "default" => 1.0e5, "min" => 1.0,
                           "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"]), "page" => "physics"),
                      Dict("key" => "thermal.chi", "section" => "thermal", "label" => "plastic work to heat χ", "values" => [0.0, 0.5, 1.0], "default" => 0.0, "min" => 0.0,
                           "show_if" => plastic, "page" => "physics"),
                      Dict("key" => "thermal.rho_l", "section" => "thermal", "label" => "ρ_l [kg/m³]", "values" => [1000.0], "default" => 1000.0, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "thermal.cl", "section" => "thermal", "label" => "c_l [J/(kg K)]", "values" => [4200.0, 4182.0], "default" => 4200.0, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "thermal.kappa_l", "section" => "thermal", "label" => "κ_l [W/(m K)]", "values" => [0.6], "default" => 0.6, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "thermal.rho_c", "section" => "thermal", "label" => "ρ_c [kg/m³]", "values" => [917.0, 920.0], "default" => 917.0, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "thermal.cc", "section" => "thermal", "label" => "c_c [J/(kg K)]", "values" => [2060.0], "default" => 2060.0, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "thermal.kappa_c", "section" => "thermal", "label" => "κ_c [W/(m K)]", "values" => [2.2, 2.14], "default" => 2.2, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "thermal.Lf", "section" => "thermal", "label" => "L_f [J/kg]", "values" => [3.34e5], "default" => 3.34e5, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "hydraulic.status", "section" => "hydraulic", "label" => "hydraulic", "kind" => "menu", "values" => ["off", "on"],
                           "default" => "off", "page" => "physics"),
                      Dict("key" => "hydraulic.drained", "label" => "drained sides", "kind" => "list", "values" => ["left", "right", "bottom", "top"],
                           "default" => String[], "page" => "boundaries", "show_if" => wet),
                      Dict("key" => "hydraulic.Kw", "section" => "hydraulic", "label" => "Kw [Pa]", "values" => [2.2e9], "default" => 2.2e9, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "hydraulic.impedance", "section" => "hydraulic", "label" => "ice impedance Ω (Eq B16)",
                           "values" => [0.0, 50.0], "default" => 0.0, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "hydraulic.rho_w", "section" => "hydraulic", "label" => "ρw [kg/m³]", "values" => [1000.0], "default" => 1000.0, "min" => 0.0, "page" => "physics"),
                      Dict("key" => "plot.status", "label" => "record", "kind" => "menu", "values" => ["on", "off"], "default" => "on"),
                      Dict("key" => "plot.every", "label" => "frame every [s]", "values" => [0.05, 0.1, 0.25], "default" => 0.1, "min" => 0.0)],
        "run" => [Dict("key" => "G", "label" => "g [m/s²]", "default" => 9.81, "min" => 0.0)],
        "stage" => [Dict("key" => "analysis", "kind" => "menu", "label" => "analysis", "values" => ["static", "quasi-static", "dynamic"],
                         "default" => "static"),
                    Dict("key" => "elastic", "kind" => "menu", "label" => "elastic (plasticity off)", "values" => [false, true],
                         "names" => ["no", "yes"], "default" => false, "show_if" => plastic),
                    Dict("key" => "lstps", "kind" => "integer", "label" => "load steps", "default" => 10, "min" => 1,
                         "show_if" => Dict("analysis" => ["static"])),
                    Dict("key" => "t_end", "label" => "duration [s]", "default" => 1.0, "min" => 0.0, "show_if" => intime),
                    Dict("key" => "dt", "label" => "Δt [s] (largest)", "default" => 0.05, "min" => 0.0, "show_if" => intime),
                    Dict("key" => "ramp", "label" => "load ramp [s]", "default" => 0.0, "min" => 0.0, "show_if" => merge(intime, wet))],
        "sections" => [Dict("key" => k, "label" => uppercasefirst(k), "switch" => "$k.status") for k ∈ ("mechanical", "thermal", "hydraulic")],
        "combinations" => physics_combinations())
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

# the case's element
function case_element(case::Case)
    return getfield(get_elements(), Symbol(case_option(case, "mesh.element")))
end

"""
    zone_sizes(case, p=partition(case)) -> (; h, area, N)

Each zone's element size `h` [m] and number of elements `N`, from its area `A` where it applies (`zone_areas`: the
partition's regions, holes taken out), a right triangle of legs `h` having area `h²/2`. By the option `mesh.sizing`:
`elements`, `N` is the zone value `mesh.elements` and `h = √(2A/N)`; `h`, every zone has the option `mesh.h` and
`N = 2A/h²` (at least 1).
"""
function zone_sizes(case::Case, p=PFEMDraw.partition(case; background=false))
    nz   = length(case.layout.zones)
    area = PFEMDraw.zone_areas(p, nz)
    if case_option(case, "mesh.sizing") == "h"
        H = Float64(case_option(case, "mesh.h"))
        N = max.(1.0, 2 .* area ./ H^2)
    else
        N = [max(1.0, zone_value(case, k, "mesh.elements")) for k ∈ 1:nz]
    end
    return (; h=sqrt.(2 .* area ./ N), area, N)
end

"""
    case_mesh(case) -> (xv, tri, zone, spacing)

The zones meshed: the partition of the layout into disjoint regions (`PFEMDraw.partition`, without the background), its
edges as constraints of a Delaunay triangulation (DelaunayTriangulation.jl), refined (Ruppert's refinement, its
`refine!`) until each zone's triangles have an area of at most `a`, and angles of at least 25°; the triangles outside
every zone dropped. `a` starts at the zone's `h²/2` (`zone_sizes`: its area over its `mesh.elements`), but the refinement
stops below that bound (1.5 times the elements asked on the §4.3 block), so the zone is meshed again with `a` scaled by
the count it got over the count asked: then within about 10% of `mesh.elements`. `xv` the
vertices (the particles), `tri` 3 × elements, `zone` each element's zone (its centroid's, `zone_at`), `spacing` each
particle's: the smallest `h` of the zones around it (what the remesh keeps, `remesh!`). Interfaces between zones and the
zones' outlines are edges of the mesh. The area rule and the angle are a stated choice; the insertion order is seeded,
so the mesh is reproducible.
"""
function case_mesh(case::Case)
    length(case.layout.L) == 2 || throw(ArgumentError("PFEMlasm is 2D (x–z): this layout is $(length(case.layout.L))D"))
    p   = PFEMDraw.partition(case; background=false)
    isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
    zs  = zone_sizes(case, p)
    hz  = zs.h
    L   = case.layout.L
    tol = 1.0e-9 * maximum(L)
    side(x, l) = abs(x) < tol ? 0.0 : abs(x - l) < tol ? Float64(l) : Float64(x)
    # a vertex within round-off of a side put on it: a circle's point at sin(π) = 1.2e-16 r left a sliver between the
    # side and the zone's edge, which the refinement split without end
    pts = [(side(v[1], L[1]), side(v[2], L[2])) for v ∈ p.vertices]
    seg = Set{NTuple{2,Int}}(minmax(a, b) for (a, b) ∈ p.edges)
    function centroid(P, T)
        i, j, k = triangle_vertices(T)
        return ((P[i][1] + P[j][1] + P[k][1]) / 3, (P[i][2] + P[j][2] + P[k][2]) / 3)
    end
    function mesh(amax)                                      # the triangulation refined to each zone's area bound
        tri = triangulate(copy(pts); segments=copy(seg), rng=Random.Xoshiro(0))   # refine! adds to both
        function coarse(tri, T)
            P = get_points(tri)
            z = PFEMDraw.zone_at(case, centroid(P, T))
            z == 0 && return false
            i, j, k = triangle_vertices(T)
            return abs((P[j][1] - P[i][1]) * (P[k][2] - P[i][2]) - (P[k][1] - P[i][1]) * (P[j][2] - P[i][2])) / 2 > amax[z]
        end
        cap = 10 * round(Int, sum(zs.N)) + 1000   # vertices: ~5 times what the counts asked need
        refine!(tri; min_angle=25.0, custom_constraint=coarse, max_points=cap, rng=Random.Xoshiro(0))
        num_solid_vertices(tri) ≥ cap && throw(ArgumentError("the mesh did not converge ($cap vertices): " *
                                                               "zones' edges nearly touch or meet at a very small angle"))
        P = get_points(tri)
        keep, zone = NTuple{3,Int}[], Int[]
        for T ∈ each_solid_triangle(tri)
            z = PFEMDraw.zone_at(case, centroid(P, T))
            z == 0 && continue
            push!(keep, triangle_vertices(T)); push!(zone, z)
        end
        return P, keep, zone
    end
    amax = hz .^ 2 ./ 2
    PFEMDraw.progress!("triangulating to the element sizes asked (1 of 2)", 0, 3)   # the window's progress bar
    _, _, zone = mesh(amax)                                  # once, then scaled to the count asked
    amax = [amax[k] * max(1, count(==(k), zone)) / zs.N[k] for k ∈ eachindex(amax)]
    PFEMDraw.progress!("triangulating to the number of elements asked (2 of 2)", 1, 3)
    P, keep, zone = mesh(amax)
    used = sort(unique(Iterators.flatten(keep)))
    id   = Dict(v => n for (n, v) ∈ enumerate(used))
    xv   = [SVector{2,Float64}(P[i][1], P[i][2]) for i ∈ used]
    t    = [id[keep[e][r]] for r ∈ 1:3, e ∈ eachindex(keep)]
    sp   = fill(Inf, length(xv))
    for e ∈ eachindex(keep), r ∈ 1:3
        sp[t[r, e]] = min(sp[t[r, e]], hz[zone[e]])
    end
    return xv, t, zone, sp
end

"""
    get_group_kinds() -> Vector{String}

The kinds a group of picked nodes may be, in the order offered, the sides' kinds: `free` (nothing held), `roller` (one
component held: which one from how the group's nodes lie, `case_groups`) and `fixed` (both); then `displacement`: the
components the group's values give (`ux`, `uz` [m], the group's settings, `case.settings.group_values`) held at those
values at full load, `load!` applying them in proportion to the load (a blank one is free); `force`: a dead load, the
force `fx`, `fz` [N/m, per unit thickness] (the group's values) on the group at full load, shared equally by its nodes
(`node_force`), applied likewise; it holds nothing, so its nodes keep what the sides give them; `traction`: a
distributed dead load `tx`, `tz` [Pa] on the group's boundary edges, as consistent nodal forces (`node_force`), holding
nothing either; `drained` (saturated cases, `hydraulic.status`): its nodes' pore pressure held at zero (`case_fluid`); `pressure`
likewise, held at its value `p` [Pa] (an inflow's head; shown in kPa); for both the
skeleton's conditions left to the sides. A group replaces what the
sides give its nodes (`node_fixed`), so a `free` group releases nodes on a held side. Thermal kinds (`case_thermal`):
`temperature`, the group's nodes held at the temperature `T` [K], and `convection`, the boundary edges between the
group's nodes exchanging heat with the ambient temperature `Ta` [K] through the coefficient `h` [W/(m² K)] (Yu et al.
2024, Eq 24); they hold no displacement and leave the sides' and other groups' conditions as they are.
"""
function get_group_kinds()
    return ["free", "roller", "fixed", "displacement", "force", "traction", "drained", "pressure", "temperature", "convection"]
end

"""
    case_groups(case, xv, tri) -> (; member, held, shift, force, traction)

The case's groups of nodes (`case.layout.groups`, their kinds in `case.settings.groups`, `get_group_kinds`) on the
particles (vertices `xv` of the triangles `tri`, 3 × triangles), as `Body` takes them: `member`, each particle's groups
as bits (group `g`: bit `g`), found among the boundary vertices as the window shows them
(`PFEMDraw.boundary_vertices`, `PFEMDraw.group_members`: a `Spot`'s nearest boundary vertex, a `Block`'s within
round-off, a `Polygon`'s inside): a node held inside the material is not a boundary condition, so a group never holds
one; `held`, the components each group holds; `shift`, the displacement [m] each holds them at, at full load (zero but
for a `displacement` group); `force`, the force [N/m] on each at full load (zero but for a `force` group), or its traction [Pa] (a `traction`
group, flagged in `traction`). The
particles keep their groups through every remesh:
a group follows the material. A group's nodes take its condition instead of their sides' (`node_fixed`).

A `free` group holds nothing, a `fixed` one both components, a `displacement` one those it has a value for (`ux`, `uz`). A `roller` group slides along the direction its nodes spread over most: wider in
x than in z (nodes on a horizontal surface), z is held; otherwise (a vertical one) x is. A node's two components are
held separately, so a roller slides along x or z only; a group along a slope takes the nearer one (a stated choice).

# Throws
- `ArgumentError`: when a group's kind is not one of `get_group_kinds()`, a roller group has fewer than two nodes
  (no direction: use `fixed`), a displacement group has neither `ux` nor `uz`, a force group neither `fx` nor `fz`, or
  there are more than 64 groups.
"""
function case_groups(case::Case, xv, tri)
    member = zeros(UInt64, length(xv))
    held   = SVector{2,Bool}[]
    shift  = SVector{2,Float64}[]
    force  = SVector{2,Float64}[]
    traction = Bool[]
    tol    = 1.0e-9 * maximum(case.layout.L)
    bnd    = PFEMDraw.boundary_vertices(tri, length(xv))
    length(case.layout.groups) ≤ 64 || throw(ArgumentError("at most 64 groups of nodes, got $(length(case.layout.groups))"))
    j      = 0                                                # the mechanical groups' bits
    for g ∈ case.layout.groups
        kind = get(case.settings.groups, g.name, "")
        kind ∈ get_group_kinds() || throw(ArgumentError("group \"$(g.name)\": kind \"$kind\" is not one of $(get_group_kinds())"))
        kind ∈ thermal_group_kinds() && continue              # thermal only: case_thermal's
        j += 1
        ks = PFEMDraw.group_members(g.shape, xv, bnd; tol)
        h = kind ∈ ("free", "force", "traction", "drained", "pressure") ? SVector(false, false) : SVector(true, true)
        s = SVector(0.0, 0.0)
        f = SVector(0.0, 0.0)
        if kind ∈ ("force", "traction")                     # a dead load: nothing held, the sides' kept
            vals = get(case.settings.group_values, g.name, Dict{String,Any}())
            a, b = kind == "force" ? ("fx", "fz") : ("tx", "tz")
            fx, fz = get(vals, a, nothing), get(vals, b, nothing)
            (isnothing(fx) && isnothing(fz)) &&
                throw(ArgumentError("group \"$(g.name)\": a $kind group needs a value for $a or $b (or both)"))
            f = SVector(Float64(something(fx, 0.0)), Float64(something(fz, 0.0)))
        end
        if kind == "displacement"
            vals = get(case.settings.group_values, g.name, Dict{String,Any}())
            ux, uz = get(vals, "ux", nothing), get(vals, "uz", nothing)
            (isnothing(ux) && isnothing(uz)) &&
                throw(ArgumentError("group \"$(g.name)\": a displacement group needs a value for ux or uz (or both)"))
            h = SVector(!isnothing(ux), !isnothing(uz))
            s = SVector(Float64(something(ux, 0.0)), Float64(something(uz, 0.0)))
        end
        if kind == "roller"
            length(ks) ≥ 2 || throw(ArgumentError("group \"$(g.name)\": a roller needs at least two nodes to slide along; " *
                                                  "it has $(length(ks)) (use fixed)"))
            dx = maximum(k -> xv[k][1], ks) - minimum(k -> xv[k][1], ks)
            dz = maximum(k -> xv[k][2], ks) - minimum(k -> xv[k][2], ks)
            h = dx ≥ dz ? SVector(false, true) : SVector(true, false)
        end
        push!(held, h)
        push!(shift, s)
        push!(force, f)
        push!(traction, kind == "traction")
        kind ∈ ("drained", "pressure") && continue           # a hydraulic condition only: no member, the sides kept
        for k ∈ ks
            member[k] |= one(UInt64) << (j - 1)
        end
    end
    return (; member, held, shift, force, traction)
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
from its zone (`E`, `nu`, `rho0`, `c0`, `phi`, `psi`, `sigma_t`, `ell`, `kappa_ratio`; `material.model`; `MDP` makes a micropolar
body, `MicropolarDruckerPrager` on the Saint-Venant–Kirchhoff Biot law), the elastic law (`material.law`), and the nodes
fixed by the sides they lie on (`roller`: the normal component, `fixed`: both) and the particles pinned by its groups of
nodes (`case_groups`).
"""
# the group kinds that are thermal boundary conditions only (`case_thermal`), not mechanical (`case_groups`)
function thermal_group_kinds()
    return ("temperature", "convection")
end

function case_body(case::Case)
    xv, tri, _, sp = case_mesh(case)
    mesh  = TriMesh(xv, tri; element=case_element(case))
    law   = case_option(case, "material.law") == "hypoelastic" ? HypoelasticSolid() : HenckySolid()
    kind  = case_option(case, "material.model")
    zones = case.layout.zones
    function model(x)
        k = max(PFEMDraw.zone_at(case, (x[1], x[2])), 1)
        K, G = get_elastic_moduli(zone_value(case, k, "E"), zone_value(case, k, "nu"))
        c = zone_value(case, k, "c0")
        kind == "VM" && return VonMises{Float64,2}(G, K, 0.0, c, c)
        φ = zone_value(case, k, "phi")
        kind == "DP" && return DruckerPrager{Float64,2}(G, K, 0.0, c, c, φ)
        kind == "MDP" && return MicropolarDruckerPrager{Float64}(; E=zone_value(case, k, "E"), ν=zone_value(case, k, "nu"),
                                                                  κ=zone_value(case, k, "kappa_ratio") * G, ℓ=zone_value(case, k, "ell"),
                                                                  c, φ, ψ=zone_value(case, k, "psi"))
        return CappedDruckerPrager{Float64,2}(G, K, 0.0, c, c, φ, zone_value(case, k, "psi"), -zone_value(case, k, "sigma_t"))
    end
    hydro = case_option(case, "hydraulic.status") == "on"
    ρw    = Float64(case_option(case, "hydraulic.rho_w"))
    function density(x)                                     # saturated: rho0 is the grains', the body's the mixture's
        k = max(PFEMDraw.zone_at(case, (x[1], x[2])), 1)
        hydro || return zone_value(case, k, "rho0")
        n0 = zone_value(case, k, "n0")
        return (1 - n0) * zone_value(case, k, "rho0") + n0 * ρw
    end
    isempty(zones) && throw(ArgumentError("no zone"))
    B = Body(mesh, model, density; law, fixed=case_fixity(case), spacing=sp, groups=case_groups(case, xv, tri))
    case_option(case, "thermal.status") == "on" && (B.T .= case_temperature(case, B))
    return B
end

"""
    case_thermal(case) -> Function

The case's thermal properties as `run!`'s `thermal` takes them, a function of the body returning its `Thermal`, built
at each step: each point's zone's `n0` (the porosity `n = 1 − (1 − n₀)/J`, incompressible grains, clamped to [0, 1)),
`rho_s`·`cs`, `kappa_s`, `beta_s`, `dc_max`, `dphi_max`, `eta_c`; the freezing curve `thermal.sfcc`; the water's and ice's
constants `thermal.*`; `thermal.chi`; held temperatures and convective edges from the `temperature` and `convection`
groups. Zones and groups found at the initial positions `x − u` (a deformed boundary stays the group's).
"""
function case_thermal(case::Case)
    opt(k) = Float64(case_option(case, "thermal.$k"))
    sfcc   = case_sfcc(case)
    tol    = 1.0e-9 * maximum(case.layout.L)
    zone(x) = max(PFEMDraw.zone_at(case, (x[1], x[2])), 1)
    groups = [(g, kind, get(case.settings.group_values, g.name, Dict{String,Any}())) for g ∈ case.layout.groups
              for kind ∈ (get(case.settings.groups, g.name, ""),) if kind ∈ thermal_group_kinds()]
    function thermal(B)
        geo = Geometry(B.mesh)
        nv  = B.mesh.nv
        X   = [B.mesh.x[i] - B.u[i] for i ∈ eachindex(B.mesh.x)]
        zq  = zone.(initial_points(B, geo, X))
        at(key) = [zone_value(case, zq[i], key) for i ∈ CartesianIndices(B.J)]
        n   = [clamp(1 - (1 - zone_value(case, zq[i], "n0")) / B.J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(B.J)]
        held, Tb = falses(nv), zeros(nv)
        conv = Dict{Int,NTuple{2,Float64}}()
        bnd  = PFEMDraw.boundary_vertices(B.mesh.e2n[1:3, :], nv)
        for (g, kind, vals) ∈ groups, k ∈ PFEMDraw.group_members(g.shape, X[1:nv], bnd; tol)
            if kind == "temperature"
                held[k], Tb[k] = true, Float64(vals["T"])
            else
                conv[k] = (Float64(vals["h"]), Float64(vals["Ta"]))
            end
        end
        edges = [(a, b) for (a, b) ∈ boundary_edges(B.mesh) if haskey(conv, a) && haskey(conv, b)]
        return Thermal(n, at("rho_s") .* at("cs"), at("kappa_s"), opt("rho_l"), opt("cl"), opt("kappa_l"), opt("rho_c"),
                       opt("cc"), opt("kappa_c"), opt("Lf"), sfcc, collect(held), Tb, edges,
                       [conv[a][1] for (a, _) ∈ edges], [conv[a][2] for (a, _) ∈ edges],
                       at("beta_s"), at("dc_max"), at("dphi_max"), at("eta_c"), opt("chi"))
    end
    return thermal
end

# the case's freezing curve (`thermal.sfcc`)
function case_sfcc(case::Case)
    kind = case_option(case, "thermal.sfcc")
    opt(k) = Float64(case_option(case, "thermal.$k"))
    kind == "exponential" && return ExponentialSFCC(; Sres=opt("Sres"), Tf=opt("Tf"), M=opt("M"))
    kind == "vanGenuchten" && return VanGenuchtenSFCC(; λ=opt("lambda"), P0=opt("P0"), ρc=opt("rho_c"), Lf=opt("Lf"))
    return NoFreezing()
end

"""
    case_temperature(case, B) -> Vector{Float64}

The initial temperature [K] of each vertex of `B`: its elements' zone's `T0` (each element's zone at its centroid),
and where it lies between zones the temperature of their mean heat content, one value per zone whatever the number of
its elements, with the zones' mean porosity and grains (`mean_enthalpy_temperature`, a stated choice: a vertex on a
frozen inclusion's edge then holds half its share of ice, so the inclusion holds its own ice, `dump/thermal/th2.jl`).
"""
function case_temperature(case::Case, B)
    zs = [Set{Int}() for _ ∈ 1:B.mesh.nv]
    for e ∈ axes(B.mesh.e2n, 2)
        v = B.mesh.e2n[1:3, e]
        c = sum(B.mesh.x[v] .- B.u[v]) / 3
        z = max(PFEMDraw.zone_at(case, (c[1], c[2])), 1)
        foreach(i -> push!(zs[i], z), v)
    end
    th = case_thermal(case)(B)
    function initial(z)
        isempty(z) && return 0.0
        length(z) == 1 && return zone_value(case, first(z), "T0")
        mean(key) = sum(k -> zone_value(case, k, key), z) / length(z)
        return mean_enthalpy_temperature(th, mean("n0"), mean("rho_s") * mean("cs"), [zone_value(case, k, "T0") for k ∈ z])
    end
    return [initial(z) for z ∈ zs]
end

# the quadrature points' initial positions: the element's shape functions on its nodes' initial positions
function initial_points(B, geo::Geometry{T2,NN,NQ}, X) where {T2,NN,NQ}
    e2n = B.mesh.e2n
    return [sum(geo.N[q][a] * X[e2n[a, e]] for a ∈ 1:NN) for q ∈ 1:NQ, e ∈ axes(e2n, 2)]
end

"""
    run_case(case; kwargs...) -> (B, results)

The case solved, stage after stage (`case_stages`), on one body (`case_body`), each stage from the state the previous
one left: what a stage solves is the problem's physics (`case_physics`: mechanical, thermal, hydraulic) under the
stage's analysis, through `get_stage_solvers()`; `results` holds each stage's, in order. Time runs on across the stages
in time (a static stage takes none). `kwargs` go to every stage's solver.

- `static`: the self-weight `G` in `lstps` load steps (`load!`), the temperature and pore pressure as they are; the
  stage's result the DR iterations of each load step.
- `quasi-static`, `dynamic` (in time, for `t_end` seconds from `Δt = dt`, also the largest): the mechanics by `run!`
  (with inertia when dynamic; adaptive, the strain increment limited to `β = 0.05`, `limit = :strain`, the plastic
  slump's), thermo-mechanical with the temperature (`case_thermal`); heat alone through the rigid body by `heat!`;
  heat and water through the rigid body together by `thermo_flow!` (thermal and hydraulic, no mechanics: frozen
  soil's flow, `hydraulic.impedance`); with pore water, `consolidate!` (`ramp`: the load ramped over it; the stage first, since it applies the load from rest);
  the result `run!`'s time series or the DR iterations of each step.

Plastic as `material.behaviour` says, unless the stage is `elastic` (the plastic slump's start: its static state found
elastic, a stated choice, plastic flow then happening in time); displacement or mixed (`solver.formulation`, `γ =
solver.gamma · G_max`); remeshed below the smallest angle `mesh.remesh` with the alpha shape's `mesh.alpha` and each
particle's zone's element size as spacing. The initial temperature is each zone's `T0` (`case_temperature`).

With `plot.status` on, the run is recorded (`record_frames`) into `<folder>/frames.jld2`, `folder` the case's (its
layout's folder, else `run` in the current directory): every load step, and the steps in time every `plot.every`
seconds: the whole state of each (`Frame`), from which every quantity (`get_quantities`) is drawn afterwards. No
video is made: what to show is chosen after the run, in `video_window(<folder>/frames.jld2)` (GLMakie: quantities,
colour scales, extent, Save video) or with `animate_frames` from code (any Makie backend); a line says so. Nothing
is shown during the run.

# Throws
- `ArgumentError`: when `check_case` finds an error (a stage the problem's physics cannot run yet, …).
"""
function run_case(case::Case; kwargs...)
    errors = check_case(case).errors
    isempty(errors) || throw(ArgumentError("run_case: " * join(errors, "; ")))
    B      = case_body(case)
    stages = case_stages(case)
    γ      = Float64(case_option(case, "solver.gamma")) * maximum(c -> c.Gc, B.cmp)
    record = case_option(case, "plot.status") == "on"
    folder = isempty(case.layout.folder) ? joinpath(pwd(), "run") : case.layout.folder
    frames = joinpath(folder, "frames.jld2")
    timed  = [Float64(stage_option(case, st, "t_end")) for st ∈ stages if stage_option(case, st, "analysis") != "static"]
    after  = record ? record_frames(frames; every=Float64(case_option(case, "plot.every")), t_end=isempty(timed) ? Inf : sum(timed)) : nothing
    ctx    = (; mixed=case_option(case, "solver.formulation") == "mixed", γ, after,
               remesh=(; remesh_angle=Float64(case_option(case, "mesh.remesh")), α=Float64(case_option(case, "mesh.alpha"))))
    physics = case_physics(case)
    results = Any[]
    t = 0.0
    for (k, st) ∈ enumerate(stages)
        analysis = stage_option(case, st, "analysis")
        @info "run_case: stage $k of $(length(stages)), $analysis ($(physics_name(physics)))"
        res, t = get_stage_solvers()[(physics, analysis)](case, B, st, t, ctx; kwargs...)
        push!(results, res)
    end
    if record
        @info "run_case: frames recorded in $frames; to look at them, using GLMakie and video_window(\"$frames\") " *
              "(quantities, colour scales, extent, Save video), or animate_frames(\"$frames\"; what, logscale) from code"
    end
    return B, results
end

"""
    case_physics(case) -> String

The problem's physics, by its letters in the usual order: `T` (thermal, `thermal.status`), `H` (hydraulic,
`hydraulic.status`), `M` (mechanical, `mechanical.status`): `"M"`, `"TM"`, `"HM"`, `"THM"`, `"T"`, `"H"`, …; mechanical off,
the body is rigid.
"""
function case_physics(case::Case)
    on(key) = case_option(case, key) == "on"
    return (on("thermal.status") ? "T" : "") * (on("hydraulic.status") ? "H" : "") * (on("mechanical.status") ? "M" : "")
end
"""
    physics_combinations() -> Vector{Vector{String}}

The physics a problem may have together: those a stage can solve (`get_stage_solvers`), as the catalog's section
keys (`"mechanical"`, `"thermal"`, `"hydraulic"`); the drawing window refuses switching to another set.
"""
function physics_combinations()
    names = Dict('T' => "thermal", 'H' => "hydraulic", 'M' => "mechanical")
    return sort(unique([sort([names[c] for c ∈ p]) for (p, _) ∈ keys(get_stage_solvers())]))
end
# the physics in words, for messages
function physics_name(p::AbstractString)
    names = Dict('T' => "thermal", 'H' => "hydraulic", 'M' => "mechanical")
    isempty(p) && return "no physics"
    return length(p) == 1 ? "$(names[p[1]]) problem" : "$p problem (" * join([names[c] for c ∈ p], ", ") * ")"
end

"""
    case_stages(case) -> Vector{Dict{String,Any}}

The run's stages (`settings.run["stage"]`, each its values by key, those not set taking the catalog's stage defaults:
`stage_option`), in order; none written: one static stage.
"""
function case_stages(case::Case)
    return collect(get(case.settings.run, "stage", [Dict{String,Any}("analysis" => "static")]))
end
"A stage's setting `key`: the stage's value, else the catalog's stage default."
function stage_option(case::Case, st::AbstractDict, key::AbstractString)
    haskey(st, key) && return st[key]
    return PFEMDraw.field(PFEMDraw.Catalog(get_catalog()).stage, key).default
end

"""
    get_stage_solvers() -> Dict

What solves a stage, by the problem's physics (`case_physics`) and the stage's analysis: a function `(case, B, stage,
t, ctx; kwargs...) -> (result, t)` advancing the body from time `t`. A pair not listed cannot run yet (`check_case`
says so): the thermo-hydro-mechanical coupling, load steps with pore water, a static stage of heat or flow alone (no
time, nothing evolves).
"""
function get_stage_solvers()
    return Dict(("M", "static") => stage_load, ("M", "quasi-static") => stage_time, ("M", "dynamic") => stage_time,
                ("TM", "static") => stage_load, ("TM", "quasi-static") => stage_time, ("TM", "dynamic") => stage_time,
                ("T", "quasi-static") => stage_heat,
                ("HM", "quasi-static") => stage_consolidation, ("HM", "dynamic") => stage_consolidation,
                ("H", "quasi-static") => stage_flow, ("TH", "quasi-static") => stage_thermo_flow)
end
# whether the stage is plastic: the material's behaviour, unless the stage is elastic
function stage_plastic(case, st)
    return case_option(case, "material.behaviour") == "plastic" && !stage_option(case, st, "elastic")
end
# the stage's time span and first (largest) step
stage_time_span(case, st) = (Float64(stage_option(case, st, "t_end")), Float64(stage_option(case, st, "dt")))
# a solver's `after` for a stage starting at `t`: its own times shifted by `t`
function shifted(after, t)
    isnothing(after) && return nothing
    return (B, s) -> after(B, haskey(s, :t) ? merge(s, (; t=s.t + t)) : s)
end

# static: the self-weight in load steps (load!)
function stage_load(case, B, st, t, ctx; kwargs...)
    its = load!(B; G=Float64(case_option(case, "G")), lstps=Int(stage_option(case, st, "lstps")), plastic=stage_plastic(case, st),
                mixed=ctx.mixed, ctx.γ, ctx.remesh..., ctx.after, kwargs...)
    return its, t
end
# in time, the mechanics (run!): with inertia when dynamic, thermo-mechanical with the temperature
function stage_time(case, B, st, t, ctx; kwargs...)
    te, dt  = stage_time_span(case, st)
    thermal = case_option(case, "thermal.status") == "on" ? case_thermal(case) : nothing
    out = run!(B; t, t_end=t + te, Δt=dt, Δt_max=dt, G=Float64(case_option(case, "G")), plastic=stage_plastic(case, st),
               mixed=ctx.mixed, ctx.γ, ctx.remesh..., limit=:strain, β=0.05, ctx.after, thermal,
               inertia=stage_option(case, st, "analysis") == "dynamic", kwargs...)
    return out, t + te
end
# in time, heat through the rigid body (heat!)
function stage_heat(case, B, st, t, ctx; kwargs...)
    te, dt = stage_time_span(case, st)
    after  = shifted(ctx.after, t)
    isnothing(after) || after(B, (; step=0, t=0.0))
    its = heat!(B.T, B.mesh, case_thermal(case)(B); t_end=te, Δt=dt, after=isnothing(after) ? nothing : (T, s) -> after(B, s), kwargs...)
    return its, t + te
end
# in time, pore water through the rigid body (darcy!)
function stage_flow(case, B, st, t, ctx; kwargs...)
    te, dt = stage_time_span(case, st)
    after  = shifted(ctx.after, t)
    isnothing(after) || after(B, (; step=0, t=0.0))
    its = darcy!(B.pw, B.mesh, case_fluid(case)(B); t_end=te, Δt=dt, g=SVector(0.0, -Float64(case_option(case, "G"))),
                 after=isnothing(after) ? nothing : (pw, s) -> after(B, s), kwargs...)
    return its, t + te
end
# in time, heat and water through the rigid body together (thermo_flow!)
function stage_thermo_flow(case, B, st, t, ctx; kwargs...)
    te, dt = stage_time_span(case, st)
    after  = shifted(ctx.after, t)
    isnothing(after) || after(B, (; step=0, t=0.0))
    its = thermo_flow!(B.T, B.pw, B.mesh, case_thermal(case)(B), case_fluid(case)(B);
                       impedance=Float64(case_option(case, "hydraulic.impedance")), t_end=te, Δt=dt,
                       g=SVector(0.0, -Float64(case_option(case, "G"))),
                       after=isnothing(after) ? nothing : (T, pw, s) -> after(B, s), kwargs...)
    return its, t + te
end
# in time, the saturated body's consolidation (consolidate!), with the mixture's inertia when dynamic: the load
# (gravity G, the groups' forces and tractions) from rest, ramped over `ramp` seconds; its penalty consolidate!'s own
# (`hydro_penalty`, measured for consolidation), not the mixed formulation's `solver.gamma`: with `10 G` Tang et al.'s
# soft self-weight block (E = 100 kPa, dynamic, Kw = 2.2 GPa) reached 108 kPa at its base at 0.1 s (21 kPa theirs), then
# NaN; the default is 10⁵ times larger there
function stage_consolidation(case, B, st, t, ctx; kwargs...)
    te, dt = stage_time_span(case, st)
    its = consolidate!(B, case_fluid(case); t_end=te, Δt=dt, G=Float64(case_option(case, "G")),
                       ramp=Float64(stage_option(case, st, "ramp")), plastic=stage_plastic(case, st),
                       after=shifted(ctx.after, t), dynamic=stage_option(case, st, "analysis") == "dynamic", kwargs...)
    return its, t + te
end

"""
    case_fluid(case) -> Function

The case's pore fluid as `consolidate!` takes it, a function of the body returning its `Darcy`, built at each step:
the porosity `n = 1 − (1 − n₀)/J` (incompressible grains, clamped to [0, 1)) with each point's zone's `n0`, the
conductivity its zone's `kw` [m/s], the water's `hydraulic.Kw` and `hydraulic.rho_w`; the drained vertices those on a side
listed in `hydraulic.drained` and those in a `drained` group of nodes (its shape on the boundary, as `case_groups` picks),
held at zero, and those in a `pressure` group, held at its `p` [Pa] (an inflow's head; a later group wins).
Sides, groups and zones are found at each point's **initial** position, `x − u` (the material's, as the case
describes it): at the current one, a column that settled 1 cm had no vertex left on its drained top, which then
stopped draining after the first step.
"""
function case_fluid(case::Case)
    Kw, ρw = Float64(case_option(case, "hydraulic.Kw")), Float64(case_option(case, "hydraulic.rho_w"))
    sides  = String.(case_option(case, "hydraulic.drained"))
    L      = case.layout.L
    tol    = 1.0e-9 * maximum(L)
    shapes = [(g.shape, kind == "drained" ? 0.0 : Float64(get(get(case.settings.group_values, g.name, Dict{String,Any}()), "p", 0.0)))
              for g ∈ case.layout.groups for kind ∈ (get(case.settings.groups, g.name, ""),) if kind ∈ ("drained", "pressure")]
    on_side(x) = ("left" ∈ sides && x[1] < tol) || ("right" ∈ sides && x[1] > L[1] - tol) ||
                 ("bottom" ∈ sides && x[2] < tol) || ("top" ∈ sides && x[2] > L[2] - tol)
    zone(x) = max(PFEMDraw.zone_at(case, (x[1], x[2])), 1)
    function fluid(B)
        geo = Geometry(B.mesh)
        nv  = B.mesh.nv
        X   = [B.mesh.x[i] - B.u[i] for i ∈ eachindex(B.mesh.x)]   # the nodes' initial positions
        Xq  = initial_points(B, geo, X)
        n   = [clamp(1 - (1 - zone_value(case, zone(Xq[i]), "n0")) / B.J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(B.J)]
        k   = [zone_value(case, zone(Xq[i]), "kw") for i ∈ CartesianIndices(B.J)]
        dr  = [on_side(X[i]) for i ∈ 1:nv]
        hp  = zeros(nv)
        if !isempty(shapes)
            xv  = X[1:nv]
            bnd = PFEMDraw.boundary_vertices(B.mesh.e2n[1:3, :], nv)
            for (sh, p) ∈ shapes, i ∈ PFEMDraw.group_members(sh, xv, bnd; tol)   # in order: a later group wins
                dr[i], hp[i] = true, p
            end
        end
        return Darcy{Float64}(n, k, Kw, ρw, dr; held=hp)
    end
    return fluid
end

"""
    check_case(case) -> (; errors, warnings, info)

What the drawing window's Create page lists, without meshing (the Mesh page meshes on request): an error for the
mixed formulation on an element without a pressure (T3, T6), for a 3D layout, for nothing to mesh, for a group of nodes
of an unknown kind and for a roller group picked by a click (one node: no direction; a box or lasso holding one node is
found only once meshed, by `case_groups`); for no physics, for a stage whose analysis the problem's physics cannot
run yet (`get_stage_solvers`; a static stage of heat or flow alone: nothing evolves), a consolidation after another
stage, no stage, and the old keys `run.analysis` (the run is its stages), `options.hydro` and `options.mechanics`
(now `hydraulic`, `mechanical`); a warning for a stage's settings no stage
reads; each zone's number of elements asked and its element size.
"""
function check_case(case::Case)
    errors, warnings, info = String[], String[], String[]
    el = case_element(case)
    if case_option(case, "solver.formulation") == "mixed" && !has_pressure(el)
        push!(errors, "the mixed formulation needs a P2+ element (T7 or T7straight), not $(element_label(el))")
    end
    physics = case_physics(case)
    'H' ∈ physics && 'M' ∈ physics && !has_pressure(el) &&
        push!(errors, "a saturated case needs a P2+ element (T7 or T7straight: displacement, total and pore pressure), not $(element_label(el))")
    isempty(physics) && push!(errors, "no physics: turn on the mechanical, thermal or hydraulic one (Physics page)")
    if case_option(case, "material.model") == "MDP" && case_option(case, "material.behaviour") == "plastic"
        physics == "M" || push!(errors, "the micropolar model is mechanical only (not yet with heat or pore water)")
        case_option(case, "solver.formulation") == "mixed" && push!(errors, "the micropolar model runs in the displacement formulation, not mixed")
        all(st -> stage_option(case, st, "analysis") == "static", case_stages(case)) ||
            push!(errors, "the micropolar model runs in static stages only (load steps), not yet in time")
    end
    for (was, now) ∈ (("hydro", "hydraulic"), ("mechanics", "mechanical"))
        haskey(case.settings.options, was) && push!(errors, "options.$was is now options.$now")
    end
    haskey(case.settings.run, "analysis") &&
        push!(errors, "run.analysis is no longer read: the run is its stages, [[settings.run.stage]] (analysis = static, quasi-static or dynamic)")
    stages = case_stages(case)
    isempty(stages) && push!(errors, "no stage: add one (Workflow page)")
    solvers = get_stage_solvers()
    for (k, st) ∈ enumerate(stages)
        analysis = stage_option(case, st, "analysis")
        if analysis ∉ ("static", "quasi-static", "dynamic")
            push!(errors, "stage $k: analysis \"$analysis\" is not static, quasi-static or dynamic")
        elseif !haskey(solvers, (physics, analysis))
            why = analysis == "static" && 'M' ∉ physics ? ": no time elapses in a static stage, so nothing evolves" : ""
            isempty(physics) || push!(errors, "stage $k: a $analysis analysis of a $(physics_name(physics)): not yet$why")
        elseif solvers[(physics, analysis)] === stage_consolidation && k > 1
            push!(errors, "stage $k: a consolidation applies its load from rest, so it is the first stage (not yet after another)")
        end
        unknown = setdiff(keys(st), [f.key for f ∈ PFEMDraw.Catalog(get_catalog()).stage])
        isempty(unknown) || push!(warnings, "stage $k: $(join(sort(collect(unknown)), ", ")) not read")
    end
    for g ∈ case.layout.groups                                # what case_groups refuses, as far as known without the mesh
        kind = get(case.settings.groups, g.name, "")
        vals = get(case.settings.group_values, g.name, Dict{String,Any}())
        if kind == "displacement" && !haskey(vals, "ux") && !haskey(vals, "uz")
            push!(errors, "group \"$(g.name)\": a displacement group needs a value for ux or uz (or both)")
        end
        if kind == "force" && !haskey(vals, "fx") && !haskey(vals, "fz")
            push!(errors, "group \"$(g.name)\": a force group needs a value for fx or fz (or both)")
        end
        if kind == "temperature" && !haskey(vals, "T")
            push!(errors, "group \"$(g.name)\": a temperature group needs its temperature T")
        end
        if kind == "pressure" && !haskey(vals, "p")
            push!(errors, "group \"$(g.name)\": a pressure group needs its pore pressure p")
        end
        if kind == "convection" && !(haskey(vals, "h") && haskey(vals, "Ta"))
            push!(errors, "group \"$(g.name)\": a convection group needs h and Ta")
        end
        if kind ∉ get_group_kinds()
            push!(errors, "group \"$(g.name)\": kind \"$kind\" is not one of $(join(get_group_kinds(), ", "))")
        elseif kind == "roller" && g.shape isa Spot
            push!(errors, "group \"$(g.name)\": a roller on one node has no direction to slide along (use fixed, or pick several nodes)")
        end
    end
    hot = case_option(case, "thermal.status") == "on"
    if !hot && any(g -> get(case.settings.groups, g.name, "") ∈ thermal_group_kinds(), case.layout.groups)
        push!(warnings, "thermal groups (temperature, convection) are ignored with thermal.status off")
    end
    try
        length(case.layout.L) == 2 || throw(ArgumentError("PFEMlasm is 2D (x–z): this layout is $(length(case.layout.L))D"))
        p = PFEMDraw.partition(case; background=false)
        isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
        zs = zone_sizes(case, p)
        N  = sum(zs.N)                                     # nodes of a large mesh: V ≈ N/2, edges ≈ 3N/2, one bubble each
        NN = nodes_per_element(el)
        nn = round(Int, N / 2 + (NN ≥ 6 ? 3N / 2 : 0) + (NN == 7 ? N : 0))
        np = case_option(case, "solver.formulation") == "mixed" && has_pressure(el) ? round(Int, 3N) : 0
        push!(info, "$(round(Int, N)) elements of $(element_label(el)) asked: ≈ $nn nodes, ≈ $(2nn + np) degrees of freedom" *
                    (np > 0 ? " ($np pressure)" : ""))
        for (k, z) ∈ enumerate(case.layout.zones)
            push!(info, "$(z.name): $(round(Int, zs.N[k])) elements, h ≈ $(round(zs.h[k]; sigdigits=3)) m")
        end
    catch err
        push!(errors, sprint(showerror, err))
    end
    return (; errors, warnings, info)
end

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
        n - sum(h -> count(h), node_fixed(m, case_fixity(case), g.member, g.held; force=g.force))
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
`triangles`, PFEMDraw's `boundary` hook): the components held, `(x, z)`, by the rule `case_body` builds the body with
(`node_fixed`): a vertex in a group of nodes takes its groups' (`case_groups`), else its sides' (`case_fixity`).

# Throws
- `ArgumentError`: as `case_groups` (a roller group of one node, an unknown kind).
"""
function boundary_preview(case::Case, mesh)
    xv  = [SVector{2,Float64}(v[1], v[2]) for v ∈ mesh.vertices]
    tri = reduce(hcat, [collect(Int, t) for t ∈ mesh.triangles])
    g   = case_groups(case, xv, tri)
    fix = case_fixity(case)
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
    tol   = 1.0e-9 * maximum(case.layout.L)
    hot, wet = case_option(case, "thermal.status") == "on", case_option(case, "hydraulic.status") == "on"
    shown(kind) = kind ∈ ("force", "traction") || (hot && kind ∈ thermal_group_kinds()) || (wet && kind ∈ ("drained", "pressure"))
    for g ∈ case.layout.groups
        kind = get(case.settings.groups, g.name, "")
        shown(kind) || continue
        foreach(k -> kind ∈ kinds[k] || push!(kinds[k], kind), PFEMDraw.group_members(g.shape, xv, bnd; tol))
    end
    if wet
        sides, L = String.(case_option(case, "hydraulic.drained")), case.layout.L
        on_side(x) = ("left" ∈ sides && x[1] < tol) || ("right" ∈ sides && x[1] > L[1] - tol) ||
                     ("bottom" ∈ sides && x[2] < tol) || ("top" ∈ sides && x[2] > L[2] - tol)
        foreach(k -> bnd[k] && on_side(xv[k]) && !("drained" ∈ kinds[k]) && push!(kinds[k], "drained"), eachindex(xv))
    end
    return kinds
end

"""
    draw_case(case=block_case(); kwargs...) -> Case or nothing

PFEMDraw's window on a case, with PFEMlasm's catalog (`get_catalog`), checks (`check_case`) and mesh (`mesh_preview`):
the pages Layout, Physics, Mesh (the element picked and drawn, `element_preview`; the mesh on the canvas once generated), Options and Create. `kwargs` go to
`PFEMDraw.draw` (`shots`, `startdir`, …).

# Examples
```julia
case = draw_case()            # the §4.3 block to start from
B, its = run_case(case)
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

"""
    block_case(; h=0.5, element="T7", plastic=true) -> Case

Sutcliffe et al.'s §4.3 block (2026): an 8 × 8 m block on a smooth base (roller) beside a symmetry plane (roller), in a
20 × 10 m domain, meshed at element size `h` (`2·64/h²` elements), von Mises with `c₀ = 20` kPa (the Lode reading), `E = 1` MPa, `ν = 0.3`,
`ρ₀ = 1000` kg/m³, `g = 10` m/s² in 10 load steps (one static stage).
"""
function block_case(; h::Real=0.5, element::AbstractString="T7", plastic::Bool=true)
    layout = Layout(; L=[20.0, 10.0], nel=[round(Int, 20 / h), round(Int, 10 / h)], ni=1,
                      zones=[Zone("block", Block([0.0, 0.0], [8.0, 8.0]))])
    settings = Settings(; zones=Dict("block" => Dict("mesh.elements" => round(Int, 2 * 64 / h^2), "E" => 1.0e6, "nu" => 0.3,
                                                     "rho0" => 1000.0, "c0" => 2.0e4)),
                          sides=Dict("left" => "roller", "bottom" => "roller"),
                          options=Dict("mesh" => Dict("element" => element),
                                       "material" => Dict("behaviour" => plastic ? "plastic" : "elastic")),
                          run=Dict("G" => 10.0, "stage" => [Dict{String,Any}("analysis" => "static", "lstps" => 10)]))
    return Case(layout, settings)
end

"""
    slump_case(; L=[64.1584, 16.0396], nel=[40, 10], ni=2, lz=12.8, h=1.0, element="T7straight", E=1.0e6, nu=0.3,
               rho=2430.0, plastic=true, c0=20.0e3, phi=20π/180, phi_base=7.5π/180, remesh=0.0) -> Case

ElastoPlasm's slump (`ElastoPlasm/src/home/script/example/slump.jl`, `slump(L, nel)`), its geometry copied: a slope
`z = 0.625 Lx − 1.25 x` cut into a layer up to the highest boundary of ElastoPlasm's sub-cells (`nel`, `ni` per cell)
below `lz`, on a base layer below `0.3 lz` (a second zone, elastically the same; in ElastoPlasm it differs only in its
friction angle and temperature), rollers on the left, right and bottom (ElastoPlasm's default `bcs`). Hencky,
`E = 1 MPa`, `ν = 0.3`, and `ρ = (1 − n₀)ρ₀ = 2430 kg/m³`: ElastoPlasm's solid mass with its default `ρ₀ = 2700`,
`n₀ = 0.1`. Each zone meshed at element size `h` (`2·area/h²` elements). Drucker–Prager (`plastic`, the default; `plastic=false`: elastic)
with ElastoPlasm's default cohesion `c0` and friction angles (`phi`, `phi_base` in the base layer) and no softening
(ElastoPlasm's default softens, `Hp = −30 kPa` to `cᵣ = 4 kPa`, regularised by its nonlocal plastic strain, which
PFEMlasm does not have); `remesh` is the case's `mesh.remesh` [°]. Plastic, it is solved in two stages: the slope
cannot stand under full gravity (a static analysis stalls near g ≈ 3.4 m/s², no equilibrium beyond), so a static stage
loads it elastic, then a dynamic one lets it flow for `t_end = 5` s, ElastoPlasm's plastic stage (`tep`), from `dt =
0.05` s (the plastic slump's, `dump/plastic/slump.jl`); elastic, one static stage.
"""
function slump_case(; L=[64.1584, 16.0396], nel=[40, 10], ni::Integer=2, lz::Real=12.8, h::Real=1.0,
                    element::AbstractString="T7straight", E::Real=1.0e6, nu::Real=0.3, rho::Real=2430.0,
                    plastic::Bool=true, c0::Real=20.0e3, phi::Real=20π / 180, phi_base::Real=7.5π / 180, remesh::Real=0.0)
    Lx, sub = L[1], L[end] / (nel[end] * ni)
    wl   = 0.15 * lz
    top  = min(sub * floor(lz / sub), 0.625 * Lx)
    xs(z) = (0.625 * Lx - z) / 1.25
    slope = [[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(top), top], [0.0, top]]
    base  = [[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(2wl), 2wl], [0.0, 2wl]]
    area(p) = abs(sum(p[i][1] * p[mod1(i + 1, end)][2] - p[mod1(i + 1, end)][1] * p[i][2] for i ∈ eachindex(p))) / 2
    N(a) = round(Int, 2a / h^2)
    values(n, φ) = Dict{String,Any}("mesh.elements" => n, "E" => Float64(E), "nu" => Float64(nu), "rho0" => Float64(rho),
                                    "c0" => Float64(c0), "phi" => Float64(φ))
    layout = Layout(; L=Float64.(L), nel, ni, zones=[Zone("slope", Polygon(slope)), Zone("base", Polygon(base))])
    behaviour = plastic ? Dict("behaviour" => "plastic", "model" => "DP") : Dict("behaviour" => "elastic")
    settings = Settings(; zones=Dict("slope" => values(N(area(slope) - area(base)), phi), "base" => values(N(area(base)), phi_base)),
                          sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller", "top" => "free"),
                          options=Dict("mesh" => Dict("element" => element, "remesh" => Float64(remesh)), "material" => behaviour),
                          run=Dict("G" => 9.81, "stage" => plastic ? [Dict{String,Any}("analysis" => "static", "elastic" => true, "lstps" => 10),
                                                                      Dict{String,Any}("analysis" => "dynamic", "t_end" => 5.0, "dt" => 0.05)] :
                                                                     [Dict{String,Any}("analysis" => "static", "lstps" => 10)]))
    return Case(layout, settings)
end
