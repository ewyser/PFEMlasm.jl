# Moved from dump/thermal/slump.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Yu et al. (2024, NAG) §5.3.1, the thaw slump (Harris et al.'s centrifuge Test 6), thermo-mechanical, without the pore
# water (no pressure, no flow): a 0.7 m layer on a fixed base, its geometry read off Figs 19–20 (stated): surface
# (0, 2.5) → (0.5, 2.5) → (6.5, 0.75) → (7, 0.75) m, the base 0.7 m below; rollers on both ends; the surface held at
# 283.15 K, the base insulated (stated: not given), 263.15 K at first; 10 g; E = 20 MPa, ν = 0.3, n0 = 0.4, ρs = 2650,
# cs = 837, κs = 1.0 ×86,400 (their scaling: 1 s is a day), c′ = 2 kPa, φ′ = 20°, Δc_max = 200 kPa, Δφ_max = 15°,
# η_c = 0.05 (their Eqs 34–37, on Drucker–Prager's plane-strain Mohr–Coulomb fit, stated), no softening, no thermal
# expansion (none given); Eq 25 with λ = 0.4, P0 = 100 kPa. Gravity by load steps (elastic, frozen), then 20 s of
# implicit dynamics, thermo-mechanical. The body's density: grains and ice/water, (1 − n0)ρs + n0·1000 (stated).
# julia -t 4 --project=.. slump.jl [h=0.1] [dt=0.05] [duration=20]
using PFEMlasm, StaticArrays, LinearAlgebra
h     = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.1
dt    = length(ARGS) ≥ 2 ? parse(Float64, ARGS[2]) : 0.05
duration = length(ARGS) ≥ 3 ? parse(Float64, ARGS[3]) : 20.0
c0   = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "thaw_slump", "thaw_slump_case.toml"))   # the case file
l    = c0.layout                                             # its geometry, recorded into out/slump_h<h>/
case = Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups=l.groups, folder=joinpath(@__DIR__, "out", "slump_h$(h)")),
            c0.settings)
case.settings.options["mesh"]["h"] = h
case.settings.options["plot"] = Dict{String,Any}("status" => "on", "every" => 1.0)
case.settings.sequence[2]["duration"] = duration              # static (elastic) load steps, then the dynamics
case.settings.sequence[2]["steps"]["dt"] = dt
println(check_case(case))
t = @elapsed B, res = run_case(case)
println("done in $(round(t, digits=1)) s: max |u| ", round(maximum(norm, B.unknowns.u.u), sigdigits=3), " m, max ϵp ", round(maximum(B.state.ϵp), sigdigits=3),
        ", T in ", extrema(B.unknowns.T.T))
