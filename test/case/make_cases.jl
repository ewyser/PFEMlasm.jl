# Writes the validation cases that the case layer expresses into test/case/<name>/, each from its script's setup (the
# script named in the file's header). The TH2/TH3 cases: make_th.jl. julia --project=../validation make_cases.jl
using PFEMlasm
root = @__DIR__
band(lo, hi) = Block(lo, hi)
stage(a; kw...) = Dict{String,Any}("analysis" => a, (String(k) => v for (k, v) ∈ kw)...)
off = Dict{String,Any}("status" => "off")
# the case file, with a header of comments: what it reproduces, its source, the values not obvious from the file
function write(name, file, case, header)
    mkpath(joinpath(root, name))
    f = joinpath(root, name, file)
    save_case(f, case)
    Base.write(f, join("# " .* split(header, "\n"), "\n") * "\n\n" * read(f, String))
end
# footing, thermal only (Yu et al. 2024 §5.3.2, Fig 24; dump/thermal/footing_heat.jl)
month = 365.25 / 12 * 86400
write("footing", "footing_heat_case.toml",
      Case(Layout(; L=[9.0, 6.0], nel=[9, 6], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [9.0, 6.0]))],
                  groups=[Zone("top", band([-0.01, 5.99], [9.01, 6.01])), Zone("right", band([8.99, -0.01], [9.01, 6.01])),
                          Zone("base", band([-0.01, -0.01], [9.01, 0.01]))]),
           Settings(; zones=Dict("soil" => Dict("n0" => 0.4, "rho_s" => 2650.0, "cs" => 837.0, "kappa_s" => 2.1, "T0" => -5.0)),
                    groups=Dict("top" => "temperature", "right" => "temperature", "base" => "temperature"),
                    group_values=Dict("top" => Dict("T" => 20.0), "right" => Dict("T" => -5.0), "base" => Dict("T" => -5.0)),
                    options=Dict("mechanical" => off, "plot" => off, "mesh" => Dict("element" => "T3", "sizing" => "h", "h" => 0.1),
                                 "thermal" => Dict("status" => "on", "sfcc" => "vanGenuchten", "lambda" => 0.4, "P0" => 1.0e5)),
                    run=Dict("G" => 0.0, "stage" => [stage("quasi-static"; t_end=60month, dt=86400.0)]))), "Yu et al. (2024, NAG 48, refs/ElastoPlasm/hydromechanical/2024-NAG-Jidu.pdf) §5.3.2, the strip footing's thermal-only\ntest (Fig 24): the half domain 9 × 6 m at −5 °C, its top held at 20 °C, the right face and base at −5 °C (they win at\nthe corners, listed last), the axis insulated. n0 = 0.4, ρs = 2650, cs = 837, κs = 2.1; water and ice their Table 1\n[3-6] (the catalog's defaults); Eq 25 with λ = 0.4, P0 = 100 kPa. 60 months (a month 365.25/12 days), daily steps.\nMeasured: T at A (0, 3), B (0, 1.6), the thaw depth on the axis (dump/thermal/footing_heat.jl, nag_heat_plot.jl). SI.")
# rock freezing, temperatures (Yu et al. 2024 §5.2.2, Fig 17a–b; dump/thermal/rock.jl)
r   = 0.023
arc = [[r * cospi(k / 96), r * sinpi(k / 96)] for k ∈ 48:-1:0]
write("rock", "rock_case.toml",
      Case(Layout(; L=[0.225, 0.15], nel=[45, 30], ni=1,
                  zones=[Zone("rock", Polygon([[[r, 0.0], [0.225, 0.0], [0.225, 0.15], [0.0, 0.15]]; arc[1:end-1]]))],
                  groups=[Zone("hole", Ball([0.0, 0.0], 1.01r))]),
           Settings(; zones=Dict("rock" => Dict("n0" => 0.224, "rho_s" => 1830.0, "cs" => 816.0, "kappa_s" => 1.046, "T0" => 22.0)),
                    groups=Dict("hole" => "convection"), group_values=Dict("hole" => Dict("h" => 100.0, "Ta" => -20.0)),
                    options=Dict("mechanical" => off, "plot" => off, "mesh" => Dict("element" => "T3", "sizing" => "h", "h" => 0.002),
                                 "thermal" => Dict("status" => "on", "sfcc" => "vanGenuchten", "lambda" => 0.5, "P0" => 1.0e5)),
                    run=Dict("G" => 0.0, "stage" => [stage("quasi-static"; t_end=5.0e4, dt=100.0)]))), "Yu et al. (2024, NAG) §5.2.2, rock freezing, the temperatures (Fig 17a-b): a quarter of the 45 × 30 cm sample with a\nquarter of its 4.6 cm hole (48 chords), the hole convective, h = 100 W/(m² K), Ta = −20 °C (Eq 24; the group \"hole\"),\nthe other faces insulated, T0 = 22 °C. n0 = 0.224, ρs = 1830, cs = 816, κs = 1.046; Eq 25 with λ = 0.5, P0 = 100 kPa.\nMeasured: T at A (3.3 cm, 0), B (6.3 cm, 0) to 5e4 s (dump/thermal/rock.jl). SI.")
# thaw slump, thermo-mechanical (Yu et al. 2024 §5.3.1, Fig 20; dump/thermal/slump.jl)
top  = [[0.0, 2.5], [0.5, 2.5], [6.5, 0.75], [7.0, 0.75]]
base = [[x, z - 0.7] for (x, z) ∈ top]
function strip(l, w)
    up = [[p[1], p[2] + w] for p ∈ l]
    dn = [[p[1], p[2] - w] for p ∈ reverse(l)]
    up[1][1] -= w; up[end][1] += w; dn[1][1] += w; dn[end][1] -= w
    return [up; dn]
end
write("thaw_slump", "thaw_slump_case.toml",
      Case(Layout(; L=[7.0, 2.6], nel=[70, 26], ni=1, zones=[Zone("soil", Polygon([top; reverse(base)]))],
                  groups=[Zone("surface", Polygon(strip(top, 0.02))), Zone("base", Polygon(strip(base, 0.02)))]),
           Settings(; zones=Dict("soil" => Dict("E" => 2.0e7, "nu" => 0.3, "rho0" => 0.6 * 2650 + 0.4 * 1000, "c0" => 2.0e3,
                                                "phi" => 20π / 180, "T0" => -10.0, "n0" => 0.4, "rho_s" => 2650.0, "cs" => 837.0,
                                                "kappa_s" => 1.0 * 86400, "dc_max" => 2.0e5, "dphi_max" => 15π / 180, "eta_c" => 0.05)),
                    sides=Dict("left" => "roller", "right" => "roller"),
                    groups=Dict("surface" => "temperature", "base" => "fixed"), group_values=Dict("surface" => Dict("T" => 10.0)),
                    options=Dict("plot" => off, "mesh" => Dict("sizing" => "h", "h" => 0.1, "element" => "T6straight", "remesh" => 20.0),
                                 "material" => Dict("behaviour" => "plastic", "model" => "DP"),
                                 "thermal" => Dict("status" => "on", "sfcc" => "vanGenuchten", "lambda" => 0.4,
                                                   "kappa_l" => 0.6 * 86400, "kappa_c" => 2.2 * 86400)),
                    run=Dict("G" => 98.1, "stage" => [stage("static"; elastic=true, lstps=10), stage("dynamic"; t_end=20.0, dt=0.05)]))), "Yu et al. (2024, NAG) §5.3.1, the thaw slump (Harris et al.'s centrifuge Test 6), thermo-mechanical without pore\nwater: a 0.7 m layer, its surface (0, 2.5) → (0.5, 2.5) → (6.5, 0.75) → (7, 0.75) m read off Figs 19-20, on a fixed\nbase; the surface held at 10 °C, −10 °C at first; 10 g; E = 20 MPa, ν = 0.3, DP c' = 2 kPa, φ' = 20°, ice cementation\nΔc_max = 200 kPa, Δφ_max = 15°, η_c = 0.05; conductivities ×86,400 (their scaling: 1 s is a day). Gravity in elastic\nload steps, then 20 s of implicit dynamics (dump/thermal/slump.jl, Fig 20). SI, angles in radians.")
# hydrostatic pore pressure in a rigid column, exact (dump/hydro/darcy_check.jl (c)): one long step to steady state
write("darcy", "darcy_hydrostatic_case.toml",
      Case(Layout(; L=[1.0, 10.0], nel=[1, 10], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [1.0, 10.0]))]),
           Settings(; zones=Dict("soil" => Dict("n0" => 0.3, "kw" => 1.0e-4)),
                    options=Dict("mechanical" => off, "plot" => off, "mesh" => Dict("element" => "T6", "sizing" => "h", "h" => 0.5),
                                 "hydraulic" => Dict("status" => "on", "Kw" => 2.2e9, "drained" => ["top"])),
                    run=Dict("G" => 9.81, "stage" => [stage("quasi-static"; t_end=1.0e6, dt=1.0e6)]))), "A rigid saturated column 1 × 10 m, drained at its top, under gravity: the pore pressure after one long step is\nhydrostatic, ρw g (10 − z), exactly (dump/hydro/darcy_check.jl (c); dump/cases/exact.jl: 4.5e-7 relative). SI.")
# the dry oedometer, exact settlement qH/M (dump/hydro/oedometer.jl)
write("oedometer", "oedometer_case.toml",
      Case(Layout(; L=[1.0, 10.0], nel=[1, 10], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [1.0, 10.0]))],
                  groups=[Zone("load", band([-0.01, 9.99], [1.01, 10.01]))]),
           Settings(; zones=Dict("soil" => Dict("E" => 1.0e7, "nu" => 0.0, "rho0" => 2000.0)),
                    sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller"),
                    groups=Dict("load" => "traction"), group_values=Dict("load" => Dict("tz" => -1.0e4)),
                    options=Dict("plot" => off, "mesh" => Dict("element" => "T6", "sizing" => "h", "h" => 0.5)),
                    run=Dict("G" => 0.0, "stage" => [stage("static"; lstps=1)]))), "The dry oedometer: a column 1 × 10 m, E = 10 MPa, ν = 0, laterally confined (side rollers), on a roller base, under a\ntop traction q = 10 kPa, no gravity: settlement qH/M = 1 cm (M = E), Hencky with Kirchhoff stress giving ε(1 − 1.5ε)\n(dump/hydro/oedometer.jl; dump/cases/exact.jl: 0.99850 qH/M). SI.")
# plastic consolidation: Terzaghi with a von Mises skeleton, c0 = 3 kPa (dump/hydro/plastic_consolidation.jl)
tz = load_case(joinpath(root, "terzaghi", "terzaghi_case.toml"))
tz.settings.options["material"] = Dict{String,Any}("behaviour" => "plastic", "model" => "VM")
tz.settings.zones["soil"]["c0"] = 3.0e3
tz.settings.run["stage"][1]["t_end"] = 4900.0
f = joinpath(root, "terzaghi", "terzaghi_plastic_case.toml")
save_case(f, tz)
Base.write(f, "# Terzaghi's column (terzaghi_case.toml) with a weak von Mises skeleton, c0 = 3 kPa (Lode reading: σ'v ≈ 3.7 kPa at\n# yield, ν = 0), to T ≈ 0.5 (4900 s): plastic consolidation, every point on or inside the surface\n# (dump/hydro/plastic_consolidation.jl). SI.\n\n" * read(f, String))
# Tang et al. (2025) §4.2, consolidation under a strip load (dump/tang/strip.jl)
write("tang", "tang_strip_case.toml",
      Case(Layout(; L=[10.0, 10.0], nel=[20, 20], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [10.0, 10.0]))],
                  groups=[Zone("strip", band([-0.01, 9.99], [3.0, 10.01]))]),
           Settings(; zones=Dict("soil" => Dict("E" => 1.0e7, "nu" => 0.3, "rho0" => 2700.0, "n0" => 0.3, "kw" => 1.0e-4)),
                    sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller"),
                    groups=Dict("strip" => "traction"), group_values=Dict("strip" => Dict("tz" => -2.0e4)),
                    options=Dict("plot" => off, "mesh" => Dict("element" => "T7", "sizing" => "h", "h" => 0.5, "remesh" => 0.0),
                                 "hydraulic" => Dict("status" => "on", "Kw" => 2.2e9, "drained" => ["top"])),
                    run=Dict("G" => 0.0, "stage" => [stage("dynamic"; t_end=0.1, dt=1.0e-3)]))), "Tang et al. (2025, GMD 18:4743, refs/benchmarks/gmd-18-4743-2025.pdf) §4.2, two-dimensional consolidation under a\nstrip load: the half domain 10 × 10 m, rollers on the sides and base (impermeable), the top drained and free, 20 kPa on\nx ≤ 3 m from t = 0, no gravity; ρs = 2700, E = 10 MPa, ν = 0.3, n = 0.3, Kw = 2.2 GPa, k = 1e-4 m/s; dynamic, to\n0.1 s. Theirs: max displacement 6.737 mm at the top-left corner (Fig 11); this file 6.60 mm (dump/cases/tang.jl; the\nscript's structured mesh 6.85 mm, dump/tang/strip.jl). SI.")
# Tang et al. (2025) §4.4, self-weight consolidation of a soft block (dump/tang/selfweight.jl)
write("tang", "tang_selfweight_case.toml",
      Case(Layout(; L=[2.0, 2.0], nel=[16, 16], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [2.0, 2.0]))]),
           Settings(; zones=Dict("soil" => Dict("E" => 1.0e5, "nu" => 0.3, "rho0" => 2650.0, "n0" => 0.4, "kw" => 1.0e-4)),
                    sides=Dict("left" => "roller", "bottom" => "roller"),
                    options=Dict("plot" => off, "mesh" => Dict("element" => "T7", "sizing" => "h", "h" => 0.125, "remesh" => 0.0),
                                 "hydraulic" => Dict("status" => "on", "Kw" => 2.2e9, "drained" => ["top", "right"])),
                    run=Dict("G" => 9.81, "stage" => [stage("dynamic"; t_end=0.5, dt=0.0025, ramp=0.1)]))), "Tang et al. (2025) §4.4, self-weight consolidation of a soft block, the right half 2 × 2 m of a symmetric one: left\n(symmetry) and base rollers, impermeable; top and right free and drained; gravity ramped over 0.1 s, then held; to\n0.5 s, dynamic, no remeshing; ρs = 2650, E = 100 kPa, ν = 0.3, n = 0.4, Kw = 2.2 GPa, k = 1e-4 m/s. Monitored\n(Fig 19): P1 (1, 0), P2 (1, 1): this file P1 23.2 kPa at 0.1 s (theirs 21), 16.7 at 0.5 s (17.2), P2 5.6 at 0.5 s (7.0)\n(dump/cases/tang.jl; the script's structured mesh 23.5, 16.8, 5.9, dump/tang/selfweight.jl). Δt = 2.5 ms: at 5 ms (the script's, on\na structured mesh) this unstructured mesh failed after 0.2 s (dump/cases/selfweight_probe.jl). SI.")
for d ∈ filter(isdir, readdir(root; join=true)), f ∈ filter(endswith(".toml"), readdir(d; join=true))
    c = load_case(f)
    ch = check_case(c)
    println(rpad(basename(f), 32), case_physics(c), " ", [stage_option(c, s, "analysis") for s ∈ case_stages(c)],
            isempty(ch.errors) ? "" : " ERRORS $(ch.errors)", isempty(ch.warnings) ? "" : " warnings $(ch.warnings)")
end
