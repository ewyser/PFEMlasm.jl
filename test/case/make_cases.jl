# Writes the validation cases that the case layer expresses into test/case/<name>/, each from its script's setup (the
# script named in the file's header). The TH2/TH3 cases: make_th.jl. julia --project=../validation make_cases.jl
using PFEMlasm
using PFEMlasm: case_periods, case_unknowns, period_option   # not exported
root = @__DIR__
band(lo, hi) = Block(lo, hi)
period(a; kw...) = Dict{String,Any}("evolution.analysis" => a, (period_key(k) => v for (k, v) ∈ kw)...)
# a period's value by part: its time discretization the sequence's (load_steps, dt), the rest the evolution's
period_key(k) = k ∈ (:load_steps, :dt) ? "sequence.$k" : "evolution.$k"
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
           Settings(; zones=Dict("soil" => Dict("material.n0" => 0.4, "material.rho_s" => 2650.0, "material.thermal.cs" => 837.0, "material.thermal.kappa_s" => 2.1, "fields.T0" => 268.15)),
                    groups=Dict("top" => "temperature", "right" => "temperature", "base" => "temperature"),
                    group_values=Dict("top" => Dict("T" => 293.15), "right" => Dict("T" => 268.15), "base" => Dict("T" => 268.15)),
                    options=Dict("evolution.G" => 0.0, "fields.u" => "off", "output.status" => "off", "discretization.element" => "T3", "discretization.sizing" => "h", "discretization.h" => 0.1, "fields.T" => "on", "material.freezing.sfcc" => "vanGenuchten", "material.freezing.lambda" => 0.4, "material.freezing.P0" => 1.0e5),
                    sequence=[period("quasi-static"; duration=60month, dt=86400.0)])), "Yu et al. (2024, NAG 48, reference/library/articles/mpm/hydromechanical/yu-etal-2024-thermo-hydro-mechanical-coupled.pdf) §5.3.2, the strip footing's thermal-only\ntest (Fig 24): the half domain 9 × 6 m at 268.15 K, its top held at 293.15 K, the right face and base at 268.15 K (they win at\nthe corners, listed last), the axis insulated. n0 = 0.4, ρs = 2650, cs = 837, κs = 2.1; water and ice their Table 1\n[3-6] (the catalog's defaults); Eq 25 with λ = 0.4, P0 = 100 kPa. 60 months (a month 365.25/12 days), daily steps.\nMeasured: T at A (0, 3), B (0, 1.6), the thaw depth on the axis (dump/thermal/footing_heat.jl, nag_heat_plot.jl). SI.")
# rock freezing, temperatures (Yu et al. 2024 §5.2.2, Fig 17a–b; dump/thermal/rock.jl)
r   = 0.023
arc = [[r * cospi(k / 96), r * sinpi(k / 96)] for k ∈ 48:-1:0]
write("rock", "rock_case.toml",
      Case(Layout(; L=[0.225, 0.15], nel=[45, 30], ni=1,
                  zones=[Zone("rock", Polygon([[[r, 0.0], [0.225, 0.0], [0.225, 0.15], [0.0, 0.15]]; arc[1:end-1]]))],
                  groups=[Zone("hole", Ball([0.0, 0.0], 1.01r))]),
           Settings(; zones=Dict("rock" => Dict("material.n0" => 0.224, "material.rho_s" => 1830.0, "material.thermal.cs" => 816.0, "material.thermal.kappa_s" => 1.046, "fields.T0" => 295.15)),
                    groups=Dict("hole" => "convection"), group_values=Dict("hole" => Dict("h" => 100.0, "Ta" => 253.15)),
                    options=Dict("evolution.G" => 0.0, "fields.u" => "off", "output.status" => "off", "discretization.element" => "T3", "discretization.sizing" => "h", "discretization.h" => 0.002, "fields.T" => "on", "material.freezing.sfcc" => "vanGenuchten", "material.freezing.lambda" => 0.5, "material.freezing.P0" => 1.0e5),
                    sequence=[period("quasi-static"; duration=5.0e4, dt=100.0)])), "Yu et al. (2024, NAG) §5.2.2, rock freezing, the temperatures (Fig 17a-b): a quarter of the 45 × 30 cm sample with a\nquarter of its 4.6 cm hole (48 chords), the hole convective, h = 100 W/(m² K), Ta = 253.15 K (Eq 24; the group \"hole\"),\nthe other faces insulated, T0 = 295.15 K. n0 = 0.224, ρs = 1830, cs = 816, κs = 1.046; Eq 25 with λ = 0.5, P0 = 100 kPa.\nMeasured: T at A (3.3 cm, 0), B (6.3 cm, 0) to 5e4 s (dump/thermal/rock.jl). SI.")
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
           Settings(; zones=Dict("soil" => Dict("material.mechanical.E" => 2.0e7, "material.mechanical.nu" => 0.3, "material.mechanical.c0" => 2.0e3,
                                                "material.mechanical.phi" => 20π / 180, "fields.T0" => 263.15, "material.n0" => 0.4, "material.rho_s" => 2650.0, "material.thermal.cs" => 837.0,
                                                "material.thermal.kappa_s" => 1.0 * 86400, "material.freezing.dc_max" => 2.0e5, "material.freezing.dphi_max" => 15π / 180, "material.freezing.eta_c" => 0.05)),
                    sides=Dict("left" => "roller", "right" => "roller"),
                    groups=Dict("surface" => "temperature", "base" => "fixed"), group_values=Dict("surface" => Dict("T" => 283.15)),
                    options=Dict("evolution.G" => 98.1, "output.status" => "off", "discretization.sizing" => "h", "discretization.h" => 0.1, "discretization.element" => "T6straight", "sequence.remesh" => "on", "material.mechanical.behaviour" => "plastic", "material.mechanical.model" => "DP", "fields.T" => "on", "material.freezing.sfcc" => "vanGenuchten", "material.freezing.lambda" => 0.4, "material.water.kappa" => 0.6 * 86400, "material.ice.kappa" => 2.2 * 86400),
                    sequence=[period("static"; elastic=true, load_steps=10), period("dynamic"; duration=20.0, dt=0.05)])), "Yu et al. (2024, NAG) §5.3.1, the thaw slump (Harris et al.'s centrifuge Test 6), thermo-mechanical without pore\nwater: a 0.7 m layer, its surface (0, 2.5) → (0.5, 2.5) → (6.5, 0.75) → (7, 0.75) m read off Figs 19-20, on a fixed\nbase; the surface held at 283.15 K, 263.15 K at first; 10 g; E = 20 MPa, ν = 0.3, DP c' = 2 kPa, φ' = 20°, ice cementation\nΔc_max = 200 kPa, Δφ_max = 15°, η_c = 0.05; conductivities ×86,400 (their scaling: 1 s is a day). Gravity in elastic\nload steps, then 20 s of implicit dynamics (dump/thermal/slump.jl, Fig 20). SI, angles in radians.")
# hydrostatic pore pressure in a rigid column, exact (dump/hydro/darcy_check.jl (c)): one long step to steady state
write("darcy", "darcy_hydrostatic_case.toml",
      Case(Layout(; L=[1.0, 10.0], nel=[1, 10], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [1.0, 10.0]))]),
           Settings(; zones=Dict("soil" => Dict("material.n0" => 0.3, "material.hydraulic.kw" => 1.0e-4)),
                    options=Dict("evolution.G" => 9.81, "fields.u" => "off", "output.status" => "off", "discretization.element" => "T6", "discretization.sizing" => "h", "discretization.h" => 0.5, "fields.pw" => "on", "evolution.drained" => ["top"], "material.water.Kw" => 2.2e9),
                    sequence=[period("quasi-static"; duration=1.0e6, dt=1.0e6)])), "A rigid saturated column 1 × 10 m, drained at its top, under gravity: the pore pressure after one long step is\nhydrostatic, ρw g (10 − z), exactly (dump/hydro/darcy_check.jl (c); dump/cases/exact.jl: 4.5e-7 relative). SI.")
# the dry oedometer, exact settlement qH/M (dump/hydro/oedometer.jl)
write("oedometer", "oedometer_case.toml",
      Case(Layout(; L=[1.0, 10.0], nel=[1, 10], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [1.0, 10.0]))],
                  groups=[Zone("load", band([-0.01, 9.99], [1.01, 10.01]))]),
           Settings(; zones=Dict("soil" => Dict("material.mechanical.E" => 1.0e7, "material.mechanical.nu" => 0.0, "material.rho_s" => 2000.0)),
                    sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller"),
                    groups=Dict("load" => "traction"), group_values=Dict("load" => Dict("tz" => -1.0e4)),
                    options=Dict("evolution.G" => 0.0, "output.status" => "off", "discretization.element" => "T6", "discretization.sizing" => "h", "discretization.h" => 0.5),
                    sequence=[period("static"; load_steps=1)])), "The dry oedometer: a column 1 × 10 m, E = 10 MPa, ν = 0, laterally confined (side rollers), on a roller base, under a\ntop traction q = 10 kPa, no gravity: settlement qH/M = 1 cm (M = E), Hencky with Kirchhoff stress giving ε(1 − 1.5ε)\n(dump/hydro/oedometer.jl; dump/cases/exact.jl: 0.99850 qH/M). SI.")
# Tang et al. (2025) §4.2, consolidation under a strip load (dump/tang/strip.jl)
write("tang", "tang_strip_case.toml",
      Case(Layout(; L=[10.0, 10.0], nel=[20, 20], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [10.0, 10.0]))],
                  groups=[Zone("strip", band([-0.01, 9.99], [3.0, 10.01]))]),
           Settings(; zones=Dict("soil" => Dict("material.mechanical.E" => 1.0e7, "material.mechanical.nu" => 0.3, "material.rho_s" => 2700.0, "material.n0" => 0.3, "material.hydraulic.kw" => 1.0e-4)),
                    sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller"),
                    groups=Dict("strip" => "traction"), group_values=Dict("strip" => Dict("tz" => -2.0e4)),
                    options=Dict("evolution.G" => 0.0, "output.status" => "off", "discretization.element" => "T7", "discretization.sizing" => "h", "discretization.h" => 0.5, "sequence.remesh" => "off", "fields.pw" => "on", "evolution.drained" => ["top"], "material.water.Kw" => 2.2e9),
                    sequence=[period("dynamic"; duration=0.1, dt=1.0e-3)])), "Tang et al. (2025, GMD 18:4743, reference/library/articles/mpm/hydromechanical/tang-etal-2025-stabilized-two-phase-material.pdf) §4.2, two-dimensional consolidation under a\nstrip load: the half domain 10 × 10 m, rollers on the sides and base (impermeable), the top drained and free, 20 kPa on\nx ≤ 3 m from t = 0, no gravity; ρs = 2700, E = 10 MPa, ν = 0.3, n = 0.3, Kw = 2.2 GPa, k = 1e-4 m/s; dynamic, to\n0.1 s. Theirs: max displacement 6.737 mm at the top-left corner (Fig 11); this file 6.60 mm (dump/cases/tang.jl; the\nscript's structured mesh 6.85 mm, dump/tang/strip.jl). SI.")
# Tang et al. (2025) §4.4, self-weight consolidation of a soft block (dump/tang/selfweight.jl)
write("tang", "tang_selfweight_case.toml",
      Case(Layout(; L=[2.0, 2.0], nel=[16, 16], ni=1, zones=[Zone("soil", Block([0.0, 0.0], [2.0, 2.0]))]),
           Settings(; zones=Dict("soil" => Dict("material.mechanical.E" => 1.0e5, "material.mechanical.nu" => 0.3, "material.rho_s" => 2650.0, "material.n0" => 0.4, "material.hydraulic.kw" => 1.0e-4)),
                    sides=Dict("left" => "roller", "bottom" => "roller"),
                    options=Dict("evolution.G" => 9.81, "output.status" => "off", "discretization.element" => "T7", "discretization.sizing" => "h", "discretization.h" => 0.125, "sequence.remesh" => "off", "fields.pw" => "on", "evolution.drained" => ["top", "right"], "material.water.Kw" => 2.2e9),
                    sequence=[period("dynamic"; duration=0.5, dt=0.0025, ramp=0.1)])), "Tang et al. (2025) §4.4, self-weight consolidation of a soft block, the right half 2 × 2 m of a symmetric one: left\n(symmetry) and base rollers, impermeable; top and right free and drained; gravity ramped over 0.1 s, then held; to\n0.5 s, dynamic, no remeshing; ρs = 2650, E = 100 kPa, ν = 0.3, n = 0.4, Kw = 2.2 GPa, k = 1e-4 m/s. Monitored\n(Fig 19): P1 (1, 0), P2 (1, 1): this file P1 23.2 kPa at 0.1 s (theirs 21), 16.7 at 0.5 s (17.2), P2 5.6 at 0.5 s (7.0)\n(dump/cases/tang.jl; the script's structured mesh 23.5, 16.8, 5.9, dump/tang/selfweight.jl). Δt = 2.5 ms: at 5 ms (the script's, on\na structured mesh) this unstructured mesh failed after 0.2 s (dump/cases/selfweight_probe.jl). SI.")
for d ∈ filter(isdir, readdir(root; join=true)), f ∈ filter(endswith(".toml"), readdir(d; join=true))
    c = load_case(f)
    ch = check_case(c)
    println(rpad(basename(f), 32), PFEMlasm.fields_name(case_unknowns(c)), " ", [period_option(c, p, "evolution.analysis") for p ∈ case_periods(c)],
            isempty(ch.errors) ? "" : " ERRORS $(ch.errors)", isempty(ch.warnings) ? "" : " warnings $(ch.warnings)")
end
