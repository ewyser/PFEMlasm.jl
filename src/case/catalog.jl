# What PFEMlasm offers the drawing window (`get_catalog`), as plain data.

"""
    get_catalog() -> Dict

What PFEMlasm's drawing window offers, as plain data shaped like PFEMDraw's catalog TOML. Each key names its part, its
first part (`material`, `fields`, `evolution`, `discretization`, `sequence`, `output`; since 2026-11-20), and a case
file holds each value in its part's table (PFEMDraw's `save_case`: `[material.zone.soil.mechanical]`, `[[evolution.period]]`):
- zone properties (SI; shown scaled): `discretization.elements` (about how many triangles the zone is meshed with: the Mesh
  page shows it, the Physics page the others; used when `discretization.sizing` is `elements`), `material.mechanical.E` [Pa], `material.mechanical.nu`, `material.rho_s` [kg/m³] (the grains' density; the discretum's is
  `(1 − n0) rho_s + n0 ρw`, the `Skeleton`'s), `material.n0` (the porosity), and for plasticity `material.mechanical.c0` [Pa] and, for
  Drucker–Prager, `material.mechanical.phi` [rad], and for its capped form also `material.mechanical.psi` [rad] (dilation) and `material.mechanical.sigma_t` [Pa] (the tensile
  strength, positive: the cap's tip is at the pressure `−sigma_t`; its default, half the default `material.mechanical.c0`, is the ratio of
  Popov et al.'s 0D test);
- boundary kinds: `free`, `roller` (the normal component fixed), `fixed` (both);
- group kinds, for nodes picked on the Boundaries page (`get_group_kinds`): `free`, `roller`, `fixed` in the sides'
  colours, `displacement`, with its values `ux`, `uz` [m] (blank: that component free), and `force`, with `fx`, `fz`
  [N/m] (shown in kN/m; blank: zero);
- the problem's physics, on the Physics page (`page = "physics"`, `case_unknowns`): `fields.u` (`on`; `off`: a
  rigid body), `fields.T`, `fields.pw` (`off`, `on`), each with its constants shown while it is on; the
  material's: `material.mechanical.law` (`hencky`, `hypoelastic`), `material.mechanical.behaviour` (`elastic`, `plastic`), `material.mechanical.model`
  (`VM`, `DP`, `DPC`: Drucker–Prager with Popov et al.'s (2025) tensile cap, `CappedDruckerPrager`);
- the numerics, on the Options page: `discretization.element` (`get_elements`), `discretization.sizing` (`elements`: each zone's
  `discretization.elements`; `h`: one element size `discretization.h` [m], each zone's count following from its area, `zone_sizes`),
  `sequence.alpha` (the alpha shape's `α`), `sequence.remesh` (`on`, `off`: PFEM's remesh, on by default), `sequence.remesh_angle` (remesh below this smallest
  angle [°], 20 by default, ESPFEM2D's; at most 90, before every step),
  `discretization.formulation` (`displacement`, `mixed`), `sequence.gamma` (the mixed penalty `γ/G`; both hidden with pore water,
  whose consolidation is always the mixed three-field form with its own penalty), `output.status` (`on`,
  `off`: record the run's frames, `run_case`), `output.every` (the steps in time's frame interval [s]). Only what must
  be decided before the run: the frames hold the whole state, so what is shown (quantities, colour scales, extent,
  video format) is picked after it, in `video_window` (or `animate_frames`);
- on the Boundaries page, the conditions: the gravity `evolution.G` [m/s²] (until 2026-11-20 a run setting, `G`);
- the sequence, the model's periods (`Settings.sequence`, the case's `Evolution` and `Sequence`; an entry is a `"period"`),
  each its values in the parts `evolution` (what the period is) and `sequence` (how it is discretized in time), edited on
  the Workflow page (`run_case`): a period's `evolution.analysis`
  (`static`: an equilibrium, load steps, no time; `quasi-static`: in time, without inertia; `dynamic`: in time, with
  inertia), `evolution.elastic` (plasticity off over it; shown when plastic), for a period in time its `evolution.duration` [s] and `evolution.ramp`
  [s] (the gravity's and the groups' load ramped over it, the first period only); its `sequence.load_steps` (an equilibrium's) or
  `sequence.dt` [s] (a period in time's first and largest time step).

Hydraulic (`fields.pw` on): zone property `material.hydraulic.kw` [m/s]; the water's `material.water.Kw` and `material.water.rho` (`Water`), and on the
Boundaries page `evolution.drained` (the drained sides); the group kind `drained`.

Thermal (`fields.T` on; `thermal.jl`, after Yu et al. 2024, NAG): zone properties `fields.T0` [K] (the initial
temperature), `material.thermal.cs` [J/(kg K)] (the grains' specific heat), `material.thermal.kappa_s`
[W/(m K)] (the grains' conductivity), `material.thermal.beta_s` [1/K] (the skeleton's linear expansivity), `material.freezing.dc_max` [Pa], `material.freezing.dphi_max`
[rad], `material.freezing.eta_c` (the ice cementation, their Eqs 36–37); options `material.freezing.sfcc` (`none`, `exponential`: Eq B15 with
`material.freezing.M`, `material.freezing.Sres`, the water's `material.water.Tm`; `vanGenuchten`: Eq 25 with `material.freezing.lambda`, `material.freezing.P0`), `material.thermal.chi` (the
plastic work turned into heat), the water's and ice's constants (`material.water.rho`, `material.water.c`, `material.water.kappa`, `material.ice.rho`,
`material.ice.c`, `material.ice.kappa`, `material.ice.Lf`; their Table 1: `Water`, `Ice`, the same everywhere); group kinds `temperature` (`T` [K], the group's nodes held at it) and `convection`
(`h` [W/(m² K)], `Ta` [K], on the boundary edges between the group's nodes), neither holding a displacement.
"""
function get_catalog()
    els = get_elements()
    wa, ic, ex, vg = Water(), Ice(), ExponentialSFCC(), VanGenuchtenSFCC()   # the defaults are the constructors'
    rm  = get_solver_defaults().run
    plastic = Dict("fields.u" => ["on"], "material.mechanical.behaviour" => ["plastic"])
    wet     = Dict("fields.pw" => ["on"])
    intime  = Dict("evolution.analysis" => ["quasi-static", "dynamic"])
    return Dict(
        "zone" => [Dict("key" => "discretization.elements", "kind" => "integer", "label" => "elements", "default" => 200, "min" => 1),
                   Dict("key" => "material.mechanical.E", "section" => "mechanical", "label" => "E [MPa]", "scale" => 1.0e-6, "default" => 1.0e6),
                   Dict("key" => "material.mechanical.nu", "section" => "mechanical", "label" => "ν", "default" => 0.3),
                   Dict("key" => "material.mechanical.c0", "section" => "mechanical", "label" => "c₀ [kPa]", "scale" => 1.0e-3, "default" => 2.0e4, "show_if" => plastic),
                   Dict("key" => "material.mechanical.phi", "section" => "mechanical", "label" => "φ [°]", "scale" => 180 / π, "default" => 20π / 180,
                        "show_if" => merge(plastic, Dict("material.mechanical.model" => ["DP", "DPC"]))),
                   Dict("key" => "material.mechanical.psi", "section" => "mechanical", "label" => "ψ [°]", "scale" => 180 / π, "default" => 0.0,
                        "show_if" => merge(plastic, Dict("material.mechanical.model" => ["DPC"]))),
                   Dict("key" => "material.mechanical.sigma_t", "section" => "mechanical", "label" => "σₜ [kPa]", "scale" => 1.0e-3, "default" => 1.0e4, "min" => 0.0,
                        "show_if" => merge(plastic, Dict("material.mechanical.model" => ["DPC"]))),
                   Dict("key" => "fields.T0", "section" => "thermal", "label" => "T₀ [K]", "default" => 273.15, "min" => 0.0),
                   Dict("key" => "material.n0", "label" => "porosity n₀", "default" => 0.0, "min" => 0.0),
                   Dict("key" => "material.rho_s", "label" => "ρₛ grains [kg/m³]", "default" => 2650.0, "min" => 0.0),   # the skeleton's (Skeleton)
                   Dict("key" => "material.thermal.cs", "section" => "thermal", "label" => "cₛ [J/(kg K)]", "default" => 835.0, "min" => 0.0),
                   Dict("key" => "material.thermal.kappa_s", "section" => "thermal", "label" => "κₛ [W/(m K)]", "default" => 2.0, "min" => 0.0),
                   Dict("key" => "material.thermal.beta_s", "section" => "thermal", "label" => "βₛ [1/K]", "default" => 0.0),
                   Dict("key" => "material.freezing.dc_max", "section" => "thermal", "label" => "Δc_max [kPa]", "scale" => 1.0e-3, "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("material.freezing.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "material.freezing.dphi_max", "section" => "thermal", "label" => "Δφ_max [°]", "scale" => 180 / π, "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("material.freezing.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "material.freezing.eta_c", "section" => "thermal", "label" => "η_c", "default" => 0.0, "min" => 0.0,
                        "show_if" => Dict("material.freezing.sfcc" => ["vanGenuchten"])),
                   Dict("key" => "material.hydraulic.kw", "section" => "hydraulic", "label" => "k [m/s]", "default" => 1.0e-5, "min" => 0.0)],
        "boundary" => Dict("kinds" => collect(get_side_kinds()), "colors" => [group_colors()[k] for k ∈ get_side_kinds()], "default" => "free"),
        "group" => Dict("kinds" => get_group_kinds(), "colors" => [group_colors()[k] for k ∈ get_group_kinds()],
                        "fields" => group_fields()),
        "options" => [Dict("key" => "discretization.element", "kind" => "menu", "values" => collect(string.(keys(els))),
                           "names" => [element_label(e) for e ∈ els], "default" => "T7"),
                      Dict("key" => "discretization.sizing", "label" => "sizing", "kind" => "menu", "values" => ["elements", "h"],
                           "names" => ["elements per zone", "one element size h"], "default" => "elements"),
                      Dict("key" => "discretization.h", "label" => "h [m]", "values" => [0.25, 0.5, 1.0], "default" => 1.0, "min" => 1.0e-6),
                      Dict("key" => "sequence.alpha", "label" => "α [h]", "values" => [1.0, 1.2, 1.5], "default" => rm.α, "min" => 0.9),
                      Dict("key" => "sequence.remesh", "label" => "remesh", "kind" => "menu", "values" => ["on", "off"], "default" => "on"),
                      Dict("key" => "sequence.remesh_angle", "label" => "remesh below [°]", "values" => [10.0, 20.0, 30.0], "default" => rm.remesh_angle,
                           "min" => 1.0, "show_if" => Dict("sequence.remesh" => ["on"])),
                      Dict("key" => "fields.u", "section" => "mechanical", "label" => "mechanical", "kind" => "menu", "values" => ["on", "off"], "default" => "on",
                           "page" => "physics"),
                      Dict("key" => "material.mechanical.law", "section" => "mechanical", "label" => "law", "kind" => "menu", "values" => ["hencky", "hypoelastic"], "default" => "hencky",
                           "page" => "physics"),
                      Dict("key" => "material.mechanical.behaviour", "section" => "mechanical", "label" => "behaviour", "kind" => "menu", "values" => ["elastic", "plastic"], "default" => "elastic",
                           "page" => "physics"),
                      Dict("key" => "material.mechanical.model", "section" => "mechanical", "label" => "model", "kind" => "menu", "values" => ["VM", "DP", "DPC"],
                           "names" => ["von Mises", "Drucker–Prager", "Drucker–Prager, tensile cap"], "default" => "VM",
                           "page" => "physics", "show_if" => plastic),
                      Dict("key" => "discretization.formulation", "label" => "formulation", "kind" => "menu", "values" => ["displacement", "mixed"], "default" => "displacement",
                           "show_if" => Dict("fields.pw" => ["off"])),   # with pore water always mixed (the consolidation)
                      Dict("key" => "sequence.gamma", "label" => "γ / G (mixed)", "values" => [3.0, 10.0, 30.0], "default" => 10.0, "min" => 0.0,
                           "show_if" => Dict("fields.pw" => ["off"])),
                      Dict("key" => "fields.T", "section" => "thermal", "label" => "thermal", "kind" => "menu", "values" => ["off", "on"], "default" => "off",
                           "page" => "physics"),
                      Dict("key" => "material.freezing.sfcc", "section" => "thermal", "label" => "freezing curve", "kind" => "menu", "values" => ["none", "exponential", "vanGenuchten"],
                           "names" => ["no ice", "exponential (Eq B15)", "van Genuchten (Eq 25)"], "default" => "none", "page" => "physics"),
                      Dict("key" => "material.freezing.M", "section" => "thermal", "label" => "M [K]", "values" => [0.5], "default" => ex.M, "min" => 1.0e-6,
                           "show_if" => Dict("material.freezing.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "material.freezing.Sres", "section" => "thermal", "label" => "S_res", "values" => [0.05], "default" => ex.Sres, "min" => 0.0,
                           "show_if" => Dict("material.freezing.sfcc" => ["exponential"]), "page" => "physics"),
                      Dict("key" => "material.freezing.lambda", "section" => "thermal", "label" => "λ", "values" => [0.4, 0.5], "default" => vg.λ, "min" => 1.0e-6,
                           "show_if" => Dict("material.freezing.sfcc" => ["vanGenuchten"]), "page" => "physics"),
                      Dict("key" => "material.freezing.P0", "section" => "thermal", "label" => "P₀ [kPa]", "scale" => 1.0e-3, "values" => [1.0e5], "default" => vg.P0, "min" => 1.0,
                           "show_if" => Dict("material.freezing.sfcc" => ["vanGenuchten"]), "page" => "physics"),
                      Dict("key" => "material.thermal.chi", "section" => "thermal", "label" => "plastic work to heat χ", "values" => [0.0, 0.5, 1.0], "default" => 0.0, "min" => 0.0,
                           "show_if" => plastic, "page" => "physics"),
                      Dict("key" => "material.ice.rho", "label" => "ice ρ_c [kg/m³]", "values" => [917.0, 920.0], "default" => ic.ρc, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),   # the pore ice (Ice)
                      Dict("key" => "material.ice.c", "label" => "ice c_c [J/(kg K)]", "values" => [2060.0], "default" => ic.cc, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),
                      Dict("key" => "material.ice.kappa", "label" => "ice κ_c [W/(m K)]", "values" => [2.2, 2.14], "default" => ic.κc, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),
                      Dict("key" => "material.ice.Lf", "label" => "latent heat L_f [J/kg]", "values" => [3.34e5], "default" => ic.Lf, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),
                      Dict("key" => "fields.pw", "section" => "hydraulic", "label" => "hydraulic", "kind" => "menu", "values" => ["off", "on"],
                           "default" => "off", "page" => "physics"),
                      Dict("key" => "evolution.drained", "label" => "drained sides", "kind" => "list", "values" => collect(get_side_names()),
                           "default" => String[], "page" => "boundaries", "show_if" => wet),
                      Dict("key" => "material.water.rho", "label" => "water ρw [kg/m³]", "values" => [1000.0], "default" => wa.ρw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"], "fields.pw" => ["on"])),   # the pore water (Water)
                      Dict("key" => "material.water.c", "label" => "water c_w [J/(kg K)]", "values" => [4200.0, 4182.0], "default" => wa.cw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),
                      Dict("key" => "material.water.kappa", "label" => "water κ_w [W/(m K)]", "values" => [0.6], "default" => wa.κw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),
                      Dict("key" => "material.water.Tm", "label" => "water T_m [K] (melting)", "values" => [273.15], "default" => wa.Tm, "min" => 0.0,
                           "page" => "physics", "show_if" => Dict("material.freezing.sfcc" => ["exponential", "vanGenuchten"])),
                      Dict("key" => "material.water.Kw", "label" => "water Kw [Pa]", "values" => [2.2e9], "default" => wa.Kw, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.pw" => ["on"])),
                      Dict("key" => "material.freezing.impedance", "section" => "hydraulic", "label" => "ice impedance Ω (Eq B16)",
                           "values" => [0.0, 50.0], "default" => 0.0, "min" => 0.0, "page" => "physics",
                           "show_if" => Dict("fields.T" => ["on"])),
                      Dict("key" => "evolution.G", "label" => "g [m/s²]", "default" => 9.81, "min" => 0.0, "page" => "boundaries"),
                      Dict("key" => "output.status", "label" => "record", "kind" => "menu", "values" => ["on", "off"], "default" => "on"),
                      Dict("key" => "output.every", "label" => "frame every [s]", "values" => [0.05, 0.1, 0.25], "default" => 0.1, "min" => 0.0)],
        "entry" => "period",
        "sequence" => [Dict("key" => "evolution.analysis", "kind" => "menu", "label" => "analysis", "values" => ["static", "quasi-static", "dynamic"],
                            "default" => "static"),
                       Dict("key" => "evolution.elastic", "kind" => "menu", "label" => "elastic (plasticity off)", "values" => [false, true],
                            "names" => ["no", "yes"], "default" => false, "show_if" => plastic),
                       Dict("key" => "evolution.duration", "label" => "duration [s]", "default" => 1.0, "min" => 0.0, "show_if" => intime),
                       Dict("key" => "evolution.ramp", "label" => "load ramp [s] (first period only)", "default" => 0.0, "min" => 0.0, "show_if" => intime),
                       Dict("key" => "sequence.load_steps", "kind" => "integer", "label" => "load steps", "default" => 10, "min" => 1,
                            "show_if" => Dict("evolution.analysis" => ["static"])),
                       Dict("key" => "sequence.dt", "label" => "Δt [s] (largest)", "default" => 0.05, "min" => 0.0, "show_if" => intime)],
        "sections" => [Dict("key" => f.word, "label" => uppercasefirst(f.word), "switch" => "fields.$n") for (n, f) ∈ pairs(get_unknown_fields())],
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
