# The keys a case takes (`get_catalog`), as plain data for the drawing window and the readers.

"""
    get_catalog() -> Dict

The keys a case takes, with their defaults, as plain data shaped like PFEMDraw's catalog TOML: what the drawing window
offers. Each key starts with its part (`material`, `fields`, `evolution`, `discretization`, `sequence`, `output`), and
a case file holds each value in that part's table (`[material.zone.soil.mechanical]`, `[[evolution.period]]`, as
PFEMDraw's `save_case` writes them). Values are in SI units; the window shows some scaled.

A group is the case file's and the window's word for a place (`Place`): nodes picked on the Boundaries page, its shape
under `[[space.group]]`, its kind and values under `[evolution.group.<name>]`.

Mechanics (`fields.u`, on by default; off: a rigid body):
- Zone values `material.mechanical.E` [Pa], `material.mechanical.nu`, `material.rho_s` [kg/m³] (the grains' density;
  the body's is `(1 − n0) rho_s + n0 ρw`, `Skeleton`) and `material.n0` (the porosity).
- `material.mechanical.law` (`hencky`, `hypoelastic`), `material.mechanical.behaviour` (`elastic`, `plastic`) and,
  when plastic, `material.mechanical.model`: `VM` (von Mises), `DP` (Drucker–Prager) or `DPC` (Drucker–Prager with
  Popov et al.'s (2025) tensile cap, `CappedDruckerPrager`).
- Plastic zone values: `material.mechanical.c0` [Pa]; for `DP` and `DPC` the friction angle `material.mechanical.phi`
  [rad]; for `DPC` the dilation angle `material.mechanical.psi` [rad] and the tensile strength
  `material.mechanical.sigma_t` [Pa], positive, the cap's tip at the pressure `−sigma_t`. Its default, half the
  default `c0`, is the ratio of Popov et al.'s 0D test.
- Side kinds: `free`, `roller` (the normal component held), `fixed` (both). Group kinds (`get_group_kinds`): `free`,
  `roller`, `fixed`; `displacement` with `ux`, `uz` [m] (blank: that component free); `force` with `fx`, `fz` [N/m]
  (shown in kN/m; blank: zero); `traction` with `tx`, `tz` [Pa].
- `evolution.G` [m/s²], the gravity, on the Boundaries page.

Thermal (`fields.T`, off by default; `thermal.jl`, after Yu et al. 2024, NAG):
- Zone values `fields.T0` [K] (the initial temperature), `material.thermal.cs` [J/(kg K)] (the grains' specific heat),
  `material.thermal.kappa_s` [W/(m K)] (their conductivity), `material.thermal.beta_s` [1/K] (the skeleton's linear
  expansivity), and the ice cementation `material.freezing.dc_max` [Pa], `material.freezing.dphi_max` [rad],
  `material.freezing.eta_c` (their Eqs 36–37).
- `material.freezing.sfcc`, the freezing curve: `none`; `exponential`, Eq B15 with `material.freezing.M`,
  `material.freezing.Sres` and the water's `material.water.Tm`; `vanGenuchten`, Eq 25 with `material.freezing.lambda`
  and `material.freezing.P0`. `material.thermal.chi` is the plastic work turned into heat, and
  `material.freezing.impedance` the ice's impedance on the hydraulic conductivity (Eq B16; 0: none).
- The water's and the ice's constants, the same everywhere (their Table 1; `Water`, `Ice`): `material.water.rho`,
  `material.water.c`, `material.water.kappa`, `material.ice.rho`, `material.ice.c`, `material.ice.kappa`,
  `material.ice.Lf`.
- Group kinds `temperature` (`T` [K], its nodes held at it) and `convection` (`h` [W/(m² K)], `Ta` [K], on the boundary
  edges between its nodes). Neither holds a displacement.

Hydraulic (`fields.pw`, off by default):
- Zone value `material.hydraulic.kw` [m/s]; the water's `material.water.Kw` [Pa] and `material.water.rho` (`Water`);
  `evolution.drained`, the drained sides, on the Boundaries page.
- Group kinds `drained`, `pressure` (`p` [Pa]), `hydrostatic` (`surface` [m], the water surface's height), `seepage`.

Numerics (Options page):
- `discretization.element` (`get_elements`). `discretization.sizing`: `elements`, each zone meshed with about its zone
  value `discretization.elements` triangles; or `h`, one element size `discretization.h` [m], each zone's count from
  its area (`zone_sizes`).
- `discretization.formulation` (`displacement`, `mixed`) and `sequence.gamma`, the mixed penalty `γ/G`. Both are hidden
  with pore water, whose consolidation is always mixed, with its own penalty.
- `sequence.remesh` (on by default), `sequence.remesh_angle` (remesh below this smallest angle [°]; 20 by default,
  ESPFEM2D's; at most 90, which remeshes before every step) and `sequence.alpha`, the alpha shape's `α`.
- `output.status` (on: record the run's frames, `run_case`) and `output.every` [s], the frame interval in time. The
  frames hold the whole state, so what is shown is picked after the run, in `video_window` or `animate_frames`.

A period, an entry `"period"` of `Settings.sequence`, edited on the Workflow page (`case_period`, `case_time_steps`):
- `evolution.analysis`: `static` (an equilibrium, in load steps), `quasi-static` (in time, without inertia) or `dynamic`
  (in time, with inertia); `evolution.elastic`: plasticity off over the period (shown when plastic).
- For a period in time, `evolution.duration` [s] and `evolution.ramp` [s], over which the gravity and the groups'
  loads are ramped (the first period only).
- Its steps: `sequence.load_steps` for an equilibrium, or `sequence.dt` [s], the first and largest time step.
"""
function get_catalog()
    els = get_elements()
    wa, ic, ex, vg = Water(), Ice(), ExponentialSFCC(), VanGenuchtenSFCC()   # the defaults are the constructors'
    rm  = get_solver_defaults().mechanics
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
                   Dict("key" => "material.rho_s", "label" => "ρₛ grains [kg/m³]", "default" => 2650.0, "min" => 0.0),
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
                           "show_if" => Dict("fields.T" => ["on"])),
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
                           "show_if" => [Dict("fields.T" => ["on"]), Dict("fields.pw" => ["on"])]),   # heat or pore water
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

# the colour of each group kind on the Boundaries page; the side kinds take the same ones (`boundary`)
function group_colors()
    return Dict("free" => "#cccccc", "roller" => "#4682b4", "fixed" => "#b22222", "displacement" => "#2e8b57",
                "force" => "#d2691e", "traction" => "#8b4513", "drained" => "#1e90ff", "pressure" => "#00008b",
                "hydrostatic" => "#00ced1", "seepage" => "#5f9ea0", "temperature" => "#ff8c00", "convection" => "#9932cc")
end

# the group values, one field each, shown for their kind: the kinds and keys from `get_condition_kinds`, the labels
# and display scales from here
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

# the catalog (`get_catalog`) as PFEMDraw reads it
function case_catalog()
    return PFEMDraw.Catalog(get_catalog())
end
