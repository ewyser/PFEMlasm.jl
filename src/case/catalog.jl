# What PFEMlasm offers the drawing window (`get_catalog`), as plain data.

"""
    get_catalog() -> Dict

What PFEMlasm's drawing window offers, as plain data shaped like PFEMDraw's catalog TOML:
- zone properties (SI; shown scaled): `mesh.elements` (about how many triangles the zone is meshed with: the Mesh
  page shows it, the Physics page the others; used when `mesh.sizing` is `elements`), `E` [Pa], `nu`, `rho_s` [kg/m³] (the grains' density; the discretum's is
  `(1 − n0) rho_s + n0 ρw`, the `Skeleton`'s), `n0` (the porosity), and for plasticity `c0` [Pa] and, for
  Drucker–Prager, `phi` [rad], and for its capped form also `psi` [rad] (dilation) and `sigma_t` [Pa] (the tensile
  strength, positive: the cap's tip is at the pressure `−sigma_t`; its default, half the default `c0`, is the ratio of
  Popov et al.'s 0D test);
- boundary kinds: `free`, `roller` (the normal component fixed), `fixed` (both);
- group kinds, for nodes picked on the Boundaries page (`get_group_kinds`): `free`, `roller`, `fixed` in the sides'
  colours, `displacement`, with its values `ux`, `uz` [m] (blank: that component free), and `force`, with `fx`, `fz`
  [N/m] (shown in kN/m; blank: zero);
- the problem's physics, on the Physics page (`page = "physics"`, `case_unknowns`): `mechanical.status` (`on`; `off`: a
  rigid body), `thermal.status`, `hydraulic.status` (`off`, `on`), each with its constants shown while it is on; the
  material's: `material.law` (`hencky`, `hypoelastic`), `material.behaviour` (`elastic`, `plastic`), `material.model`
  (`VM`, `DP`, `DPC`: Drucker–Prager with Popov et al.'s (2025) tensile cap, `CappedDruckerPrager`);
- the numerics, on the Options page: `mesh.element` (`get_elements`), `mesh.sizing` (`elements`: each zone's
  `mesh.elements`; `h`: one element size `mesh.h` [m], each zone's count following from its area, `zone_sizes`),
  `mesh.alpha` (the alpha shape's `α`), `mesh.remesh` (`on`, `off`: PFEM's remesh, on by default), `mesh.remesh_angle` (remesh below this smallest
  angle [°], 20 by default, ESPFEM2D's; at most 90, before every step),
  `solver.formulation` (`displacement`, `mixed`), `solver.gamma` (the mixed penalty `γ/G`; both hidden with pore water,
  whose consolidation is always the mixed three-field form with its own penalty), `plot.status` (`on`,
  `off`: record the run's frames, `run_case`), `plot.every` (the steps in time's frame interval [s]). Only what must
  be decided before the run: the frames hold the whole state, so what is shown (quantities, colour scales, extent,
  video format) is picked after it, in `video_window` (or `animate_frames`);
- run settings: `G` [m/s²];
- the sequence, the model's periods (`settings.sequence`, the case's `Evolution`; an entry is a `"period"`), each with
  how it is discretized in time in its table `steps`, edited on the Workflow page (`run_case`): a period's `analysis`
  (`static`: an equilibrium, load steps, no time; `quasi-static`: in time, without inertia; `dynamic`: in time, with
  inertia), `elastic` (plasticity off over it; shown when plastic), for a period in time its `duration` [s] and `ramp`
  [s] (the gravity's and the groups' load ramped over it, the first period only); its `steps.load_steps` (an equilibrium's) or
  `steps.dt` [s] (a period in time's first and largest time step).

Hydraulic (`hydraulic.status` on): zone property `kw` [m/s]; the water's `water.Kw` and `water.rho` (`Water`), and on the
Boundaries page `hydraulic.drained` (the drained sides); the group kind `drained`.

Thermal (`thermal.status` on; `thermal.jl`, after Yu et al. 2024, NAG): zone properties `T0` [K] (the initial
temperature), `cs` [J/(kg K)] (the grains' specific heat), `kappa_s`
[W/(m K)] (the grains' conductivity), `beta_s` [1/K] (the skeleton's linear expansivity), `dc_max` [Pa], `dphi_max`
[rad], `eta_c` (the ice cementation, their Eqs 36–37); options `thermal.sfcc` (`none`, `exponential`: Eq B15 with
`thermal.M`, `thermal.Sres`, the water's `water.Tm`; `vanGenuchten`: Eq 25 with `thermal.lambda`, `thermal.P0`), `thermal.chi` (the
plastic work turned into heat), the water's and ice's constants (`water.rho`, `water.c`, `water.kappa`, `ice.rho`,
`ice.c`, `ice.kappa`, `ice.Lf`; their Table 1: `Water`, `Ice`, the same everywhere); group kinds `temperature` (`T` [K], the group's nodes held at it) and `convection`
(`h` [W/(m² K)], `Ta` [K], on the boundary edges between the group's nodes), neither holding a displacement.
"""
function get_catalog()
    els = get_elements()
    wa, ic, ex, vg = Water(), Ice(), ExponentialSFCC(), VanGenuchtenSFCC()   # the defaults are the constructors' (until
    rm  = get_solver_defaults().run                                         # 2026-11-17 written again here)
    plastic = Dict("mechanical.status" => ["on"], "material.behaviour" => ["plastic"])
    wet     = Dict("hydraulic.status" => ["on"])
    intime  = Dict("analysis" => ["quasi-static", "dynamic"])
    return Dict(
        "zone" => [Dict("key" => "mesh.elements", "kind" => "integer", "label" => "elements", "default" => 200, "min" => 1),
                   Dict("key" => "E", "section" => "mechanical", "label" => "E [MPa]", "scale" => 1.0e-6, "default" => 1.0e6),
                   Dict("key" => "nu", "section" => "mechanical", "label" => "ν", "default" => 0.3),
                   Dict("key" => "c0", "section" => "mechanical", "label" => "c₀ [kPa]", "scale" => 1.0e-3, "default" => 2.0e4, "show_if" => plastic),
                   Dict("key" => "phi", "section" => "mechanical", "label" => "φ [°]", "scale" => 180 / π, "default" => 20π / 180,
                        "show_if" => merge(plastic, Dict("material.model" => ["DP", "DPC"]))),
                   Dict("key" => "psi", "section" => "mechanical", "label" => "ψ [°]", "scale" => 180 / π, "default" => 0.0,
                        "show_if" => merge(plastic, Dict("material.model" => ["DPC"]))),
                   Dict("key" => "sigma_t", "section" => "mechanical", "label" => "σₜ [kPa]", "scale" => 1.0e-3, "default" => 1.0e4, "min" => 0.0,
                        "show_if" => merge(plastic, Dict("material.model" => ["DPC"]))),
                   Dict("key" => "T0", "section" => "thermal", "label" => "T₀ [K]", "default" => 273.15, "min" => 0.0),
                   Dict("key" => "n0", "label" => "porosity n₀", "default" => 0.0, "min" => 0.0),
                   Dict("key" => "rho_s", "label" => "ρₛ grains [kg/m³]", "default" => 2650.0, "min" => 0.0),   # the skeleton's (Skeleton)
                   Dict("key" => "cs", "section" => "thermal", "label" => "cₛ [J/(kg K)]", "default" => 835.0, "min" => 0.0),
                   Dict("key" => "kappa_s", "section" => "thermal", "label" => "κₛ [W/(m K)]", "default" => 2.0, "min" => 0.0),
                   Dict("key" => "beta_s", "section" => "thermal", "label" => "βₛ [1/K]", "default" => 0.0),
                   Dict("key" => "dc_max", "section" => "thermal", "label" => "Δc_max [kPa]", "scale" => 1.0e-3, "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "dphi_max", "section" => "thermal", "label" => "Δφ_max [°]", "scale" => 180 / π, "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "eta_c", "section" => "thermal", "label" => "η_c", "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "kw", "section" => "hydraulic", "label" => "k [m/s]", "default" => 1.0e-5, "min" => 0.0)],
        "boundary" => Dict("kinds" => collect(get_side_kinds()), "colors" => [group_colors()[k] for k ∈ get_side_kinds()], "default" => "free"),
        "group" => Dict("kinds" => get_group_kinds(), "colors" => [group_colors()[k] for k ∈ get_group_kinds()],
                        "fields" => group_fields()),
        "options" => [Dict("key" => "mesh.element", "kind" => "menu", "values" => collect(string.(keys(els))),
                           "names" => [element_label(e) for e ∈ els], "default" => "T7"),
                      Dict("key" => "mesh.sizing", "label" => "sizing", "kind" => "menu", "values" => ["elements", "h"],
                           "names" => ["elements per zone", "one element size h"], "default" => "elements"),
                      Dict("key" => "mesh.h", "label" => "h [m]", "values" => [0.25, 0.5, 1.0], "default" => 1.0, "min" => 1.0e-6),
                      Dict("key" => "mesh.alpha", "label" => "α [h]", "values" => [1.0, 1.2, 1.5], "default" => rm.α, "min" => 0.9),
                      Dict("key" => "mesh.remesh", "label" => "remesh", "kind" => "menu", "values" => ["on", "off"], "default" => "on"),
                      Dict("key" => "mesh.remesh_angle", "label" => "remesh below [°]", "values" => [10.0, 20.0, 30.0], "default" => rm.remesh_angle,
                           "min" => 1.0, "show_if" => Dict("mesh.remesh" => ["on"])),
                      Dict("key" => "mechanical.status", "section" => "mechanical", "label" => "mechanical", "kind" => "menu", "values" => ["on", "off"], "default" => "on",
                           "page" => "physics"),
                      Dict("key" => "material.law", "section" => "mechanical", "label" => "law", "kind" => "menu", "values" => ["hencky", "hypoelastic"], "default" => "hencky",
                           "page" => "physics"),
                      Dict("key" => "material.behaviour", "section" => "mechanical", "label" => "behaviour", "kind" => "menu", "values" => ["elastic", "plastic"], "default" => "elastic",
                           "page" => "physics"),
                      Dict("key" => "material.model", "section" => "mechanical", "label" => "model", "kind" => "menu", "values" => ["VM", "DP", "DPC"],
                           "names" => ["von Mises", "Drucker–Prager", "Drucker–Prager, tensile cap"], "default" => "VM",
                           "page" => "physics", "show_if" => plastic),
                      Dict("key" => "solver.formulation", "label" => "formulation", "kind" => "menu", "values" => ["displacement", "mixed"], "default" => "displacement",
                           "show_if" => Dict("hydraulic.status" => ["off"])),   # with pore water always mixed (the consolidation)
                      Dict("key" => "solver.gamma", "label" => "γ / G (mixed)", "values" => [3.0, 10.0, 30.0], "default" => 10.0, "min" => 0.0,
                           "show_if" => Dict("hydraulic.status" => ["off"])),
                      Dict("key" => "thermal.status", "section" => "thermal", "label" => "thermal", "kind" => "menu", "values" => ["off", "on"], "default" => "off",
                           "page" => "physics"),
                      Dict("key" => "thermal.sfcc", "section" => "thermal", "label" => "freezing curve", "kind" => "menu", "values" => ["none", "exponential", "vanGenuchten"],
                           "names" => ["no ice", "exponential (Eq B15)", "van Genuchten (Eq 25)"], "default" => "none", "page" => "physics"),
                      Dict("key" => "thermal.M", "section" => "thermal", "label" => "M [K]", "values" => [0.5], "default" => ex.M, "min" => 1.0e-6,
                           "show_if" => Dict("thermal.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "thermal.Sres", "section" => "thermal", "label" => "S_res", "values" => [0.05], "default" => ex.Sres, "min" => 0.0,
                           "show_if" => Dict("thermal.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "thermal.lambda", "section" => "thermal", "label" => "λ", "values" => [0.4, 0.5], "default" => vg.λ, "min" => 1.0e-6,
                           "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"]), "page" => "physics"),
                      Dict("key" => "thermal.P0", "section" => "thermal", "label" => "P₀ [kPa]", "scale" => 1.0e-3, "values" => [1.0e5], "default" => vg.P0, "min" => 1.0,
                           "show_if" => Dict("thermal.sfcc" => ["vanGenuchten"]), "page" => "physics"),
                      Dict("key" => "thermal.chi", "section" => "thermal", "label" => "plastic work to heat χ", "values" => [0.0, 0.5, 1.0], "default" => 0.0, "min" => 0.0,
                           "show_if" => plastic, "page" => "physics"),
                      Dict("key" => "ice.rho", "label" => "ice ρ_c [kg/m³]", "values" => [917.0, 920.0], "default" => ic.ρc, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),   # the pore ice (Ice)
                      Dict("key" => "ice.c", "label" => "ice c_c [J/(kg K)]", "values" => [2060.0], "default" => ic.cc, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "ice.kappa", "label" => "ice κ_c [W/(m K)]", "values" => [2.2, 2.14], "default" => ic.κc, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "ice.Lf", "label" => "latent heat L_f [J/kg]", "values" => [3.34e5], "default" => ic.Lf, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "hydraulic.status", "section" => "hydraulic", "label" => "hydraulic", "kind" => "menu", "values" => ["off", "on"],
                           "default" => "off", "page" => "physics"),
                      Dict("key" => "hydraulic.drained", "label" => "drained sides", "kind" => "list", "values" => collect(get_side_names()),
                           "default" => String[], "page" => "boundaries", "show_if" => wet),
                      Dict("key" => "water.rho", "label" => "water ρw [kg/m³]", "values" => [1000.0], "default" => wa.ρw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"], "hydraulic.status" => ["on"])),   # the pore water (Water)
                      Dict("key" => "water.c", "label" => "water c_w [J/(kg K)]", "values" => [4200.0, 4182.0], "default" => wa.cw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "water.kappa", "label" => "water κ_w [W/(m K)]", "values" => [0.6], "default" => wa.κw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "water.Tm", "label" => "water T_m [K] (melting)", "values" => [273.15], "default" => wa.Tm, "min" => 0.0,
                           "page" => "physics", "show_if" => Dict("thermal.sfcc" => ["exponential", "vanGenuchten"])),
                      Dict("key" => "water.Kw", "label" => "water Kw [Pa]", "values" => [2.2e9], "default" => wa.Kw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("hydraulic.status" => ["on"])),
                      Dict("key" => "hydraulic.impedance", "section" => "hydraulic", "label" => "ice impedance Ω (Eq B16)",
                           "values" => [0.0, 50.0], "default" => 0.0, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("thermal.status" => ["on"])),
                      Dict("key" => "plot.status", "label" => "record", "kind" => "menu", "values" => ["on", "off"], "default" => "on"),
                      Dict("key" => "plot.every", "label" => "frame every [s]", "values" => [0.05, 0.1, 0.25], "default" => 0.1, "min" => 0.0)],
        "run" => [Dict("key" => "G", "label" => "g [m/s²]", "default" => 9.81, "min" => 0.0)],
        "entry" => "period",
        "sequence" => [Dict("key" => "analysis", "kind" => "menu", "label" => "analysis", "values" => ["static", "quasi-static", "dynamic"],
                            "default" => "static"),
                       Dict("key" => "elastic", "kind" => "menu", "label" => "elastic (plasticity off)", "values" => [false, true],
                            "names" => ["no", "yes"], "default" => false, "show_if" => plastic),
                       Dict("key" => "duration", "label" => "duration [s]", "default" => 1.0, "min" => 0.0, "show_if" => intime),
                       Dict("key" => "ramp", "label" => "load ramp [s] (first period only)", "default" => 0.0, "min" => 0.0, "show_if" => intime),
                       Dict("key" => "steps.load_steps", "kind" => "integer", "label" => "load steps", "default" => 10, "min" => 1,
                            "show_if" => Dict("analysis" => ["static"])),
                       Dict("key" => "steps.dt", "label" => "Δt [s] (largest)", "default" => 0.05, "min" => 0.0, "show_if" => intime)],
        "sections" => [Dict("key" => k, "label" => uppercasefirst(k), "switch" => "$k.status") for k ∈ (f.word for f ∈ get_unknown_fields())],
        "combinations" => physics_combinations())
end

# each group kind's colour on the Boundaries page (the sides' kinds' first, as `boundary`'s)
function group_colors()
    return Dict("free" => "#cccccc", "roller" => "#4682b4", "fixed" => "#b22222", "displacement" => "#2e8b57",
                "force" => "#d2691e", "traction" => "#8b4513", "drained" => "#1e90ff", "pressure" => "#00008b",
                "hydrostatic" => "#00ced1", "seepage" => "#5f9ea0", "temperature" => "#ff8c00", "convection" => "#9932cc")
end

# the values a group takes, one field each, shown for its kind: the kinds and keys from the conditions' table
# (`get_condition_kinds`), the labels and display scales from here
function group_fields()
    shown = Dict("ux" => ("ux [m]", 1.0), "uz" => ("uz [m]", 1.0), "fx" => ("fx [kN/m]", 1.0e-3), "fz" => ("fz [kN/m]", 1.0e-3),
                 "tx" => ("tx [kPa]", 1.0e-3), "tz" => ("tz [kPa]", 1.0e-3), "p" => ("p [kPa]", 1.0e-3),
                 "surface" => ("water surface [m]", 1.0), "T" => ("T [K]", 1.0), "h" => ("h [W/(m² K)]", 1.0),
                 "Ta" => ("Tₐ [K]", 1.0))
    fields = Dict{String,Any}[]
    for (kind, t) ∈ pairs(get_condition_kinds()), k ∈ t.keys
        label, scale = shown[k]
        f = Dict{String,Any}("key" => k, "label" => label, "show_if" => Dict("kind" => [String(kind)]))
        isone(scale) || (f["scale"] = scale)
        push!(fields, f)
    end
    return fields
end

# the case's catalog (`get_catalog`), as PFEMDraw reads it
function case_catalog()
    return PFEMDraw.Catalog(get_catalog())
end
