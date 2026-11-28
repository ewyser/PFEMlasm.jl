# Writes the Interfrost TH2 and TH3 cases of Yu et al. (2024, NAG) §5.1 into test/case/th2/ and test/case/th3/, with
# the case layer: Case 1 (∇h = 0 %) a thermal problem, Cases 2–3 (∇h = 3 %, 9 %) thermo-hydraulic.
# julia --project=../validation make_th.jl (from test/case)
using PFEMlasm
using PFEMlasm: case_unknowns   # not exported
root = @__DIR__
soil = Dict{String,Any}("material.n0" => 0.37, "material.rho_s" => 2650.0, "material.thermal.cs" => 835.0, "material.thermal.kappa_s" => 9.0,
                        "material.hydraulic.kw" => 1.3e-10 * 1000 * 9.81 / 1.793e-3)          # Interfrost: k = 1.3e-10 m², μ = 1.793e-3 Pa s
freezing = Dict{String,Any}("fields.T" => "on", "material.freezing.sfcc" => "exponential", "material.freezing.M" => 0.5,
                            "material.freezing.Sres" => 0.05)
water    = Dict{String,Any}("material.water.rho" => 1000.0, "material.water.c" => 4182.0, "material.water.kappa" => 0.6)   # Table 1 [1, 2]
ice      = Dict{String,Any}("material.ice.rho" => 920.0, "material.ice.c" => 2060.0, "material.ice.kappa" => 2.14,
                            "material.ice.Lf" => 3.34e5)
function settings(zones, groups, values, p1, h, duration, dt)
    wet = p1 > 0
    options = merge(Dict{String,Any}("fields.u" => "off", "discretization.element" => "T3", "discretization.sizing" => "h",
                                     "discretization.h" => h, "output.status" => "off", "evolution.G" => 0.0),
                    freezing, water, ice)
    wet && merge!(options, Dict{String,Any}("fields.pw" => "on", "material.freezing.impedance" => 50.0,
                                            "evolution.drained" => ["right"], "material.water.Kw" => 1.0e8))
    wet || (groups = filter(((k, v),) -> v != "pressure", groups))
    return Settings(; zones, groups, group_values=filter(((k, _),) -> haskey(groups, k), values), options,
                      sequence=[Dict{String,Any}("evolution.analysis" => "quasi-static", "evolution.duration" => duration,
                                                 "sequence.dt" => dt)])
end
band(lo, hi) = Block(lo, hi)
header(text) = join("# " .* split(text, "\n"), "\n") * "\n\n"
# TH2: 3 × 1 m, the 0.33 m inclusion centred at (1, 0.5)
for (k, p1) ∈ ((1, 0.0), (2, 882.9), (3, 2648.7))
    groups = [Zone("left_T", band([-0.01, -0.01], [0.01, 1.01])), Zone("left_p", band([-0.01, -0.01], [0.01, 1.01]))]
    layout = Layout(; L=[3.0, 1.0], nel=[30, 10], ni=1,
                      zones=[Zone("soil", Block([0.0, 0.0], [3.0, 1.0])), Zone("inclusion", Block([0.835, 0.335], [1.165, 0.665]))],
                      groups=p1 > 0 ? groups : groups[1:1])
    s = settings(Dict("soil" => merge(soil, Dict("fields.T0" => 278.15)), "inclusion" => merge(soil, Dict("fields.T0" => 268.15))),
                 Dict("left_T" => "temperature", "left_p" => "pressure"),
                 Dict("left_T" => Dict("T" => 278.15), "left_p" => Dict("p" => p1)), p1, 0.02, 2.0e5, 200.0)
    mkpath(joinpath(root, "th2"))
    f = joinpath(root, "th2", "th2_case$(k)_case.toml")
    save_case(f, Case(layout, s))
    write(f, header("""Yu et al. (2024, NAG, reference/library/articles/mpm/hydromechanical/yu-etal-2024-thermo-hydro-mechanical-coupled.pdf) §5.1.1, the Interfrost TH2 frozen inclusion,
    Case $k (∇h = $(round(Int, 100p1 / (1000 * 9.81 * 3))) %): a 3 × 1 m domain at 278.15 K with a 0.33 m square inclusion at 268.15 K centred 1 m from
    the left face, held at 278.15 K there, the other faces insulated$(p1 > 0 ? "; the left face's pore pressure held at p₁ = $p1 Pa, the\nright drained (0), top and base impermeable, no gravity (a horizontal plane)" : ""). n = 0.37, ρs = 2650, cs = 835, κs = 9; water and ice
    their Table 1 [1-2]; the exponential curve (Eq B15, Sres = 0.05, M = 0.5 K)$(p1 > 0 ? "; the ice's impedance Eq B16, Ω = 50; the\nconductivity Interfrost's, k = 1.3e-10 m² × ρw g/μ (μ = 1.793e-3 Pa s) = 7.11e-4 m/s, the paper's \"1.3e-10 m/s\" read as an\nintrinsic permeability (its Appendix B's word); compressibility 1e-8 /Pa (Kw = 1e8 Pa)" : ""). Measured: T_min and the liquid
    volume (Fig 10), the axis profiles (Fig 4)$(p1 > 0 ? ", the fields (Fig 5)" : ""): dump/th/th2_flow.jl. SI.""") * read(f, String))
end
# TH3: 1 × 1 m, two frozen half-discs (r = 0.51 m, centres 0.1 m outside), top and base held at 268.15 K (listed last:
# the corners take it), the left at 278.15 K; p₁ the text's (294.3, 882.9 Pa; its Table 2 repeats TH2's)
for (k, p1) ∈ ((1, 0.0), (2, 294.3), (3, 882.9))
    groups = [Zone("left_T", band([-0.01, -0.01], [0.01, 1.01])), Zone("left_p", band([-0.01, -0.01], [0.01, 1.01])),
              Zone("top", band([-0.01, 0.99], [1.01, 1.01])), Zone("bottom", band([-0.01, -0.01], [1.01, 0.01]))]
    layout = Layout(; L=[1.0, 1.0], nel=[10, 10], ni=1,
                      zones=[Zone("talik", Block([0.0, 0.0], [1.0, 1.0])), Zone("top", Ball([0.5, 1.1], 0.51)),
                             Zone("bottom", Ball([0.5, -0.1], 0.51))],
                      groups=p1 > 0 ? groups : groups[[1, 3, 4]])
    s = settings(Dict("talik" => merge(soil, Dict("fields.T0" => 278.15)), "top" => merge(soil, Dict("fields.T0" => 268.15)),
                      "bottom" => merge(soil, Dict("fields.T0" => 268.15))),
                 Dict("left_T" => "temperature", "left_p" => "pressure", "top" => "temperature", "bottom" => "temperature"),
                 Dict("left_T" => Dict("T" => 278.15), "left_p" => Dict("p" => p1), "top" => Dict("T" => 268.15), "bottom" => Dict("T" => 268.15)),
                 p1, 0.02, 3.0e5, 100.0)
    mkpath(joinpath(root, "th3"))
    f = joinpath(root, "th3", "th3_case$(k)_case.toml")
    save_case(f, Case(layout, s))
    write(f, header("""Yu et al. (2024, NAG) §5.1.2, the Interfrost TH3 talik, Case $k (∇h = $(round(Int, 100p1 / (1000 * 9.81))) %): a 1 × 1 m domain at 278.15 K between
    two frozen half-discs at 268.15 K (r = 0.51 m, centred 0.1 m outside the top and base), top and base held at 268.15 K (also
    at the corners), the left face at 278.15 K, the right insulated$(p1 > 0 ? "; the left face's pore pressure p₁ = $p1 Pa (the text's\nvalue; their Table 2 repeats TH2's), the right drained, top and base impermeable, no gravity" : ""). Material as TH2.
    Measured: T at A (0.5, 0.5), the axis profiles (Fig 8), the fields (Fig 9)$(p1 > 0 ? ", the outflow (Fig 11b)" : ""): dump/th/. SI.""") * read(f, String))
end
for f ∈ [joinpath(root, d, x) for d ∈ ("th2", "th3") for x ∈ readdir(joinpath(root, d))]
    c = load_case(f)
    ch = check_case(c)
    println(basename(f), ": ", PFEMlasm.fields_name(case_unknowns(c)), ", errors ", ch.errors, ", warnings ", ch.warnings)
end
