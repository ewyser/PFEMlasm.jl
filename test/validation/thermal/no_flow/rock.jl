# Moved from dump/thermal/rock.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Yu et al. (2024, NAG) §5.2.2, rock freezing, the temperatures only (Fig 17a–b; the strains need the pore water's
# pressure, not modelled): a quarter of the 45 × 30 cm sample, 22.5 × 15 cm, with a quarter of the 4.6 cm hole at the
# origin (r = 2.3 cm, 48 chords); the hole's surface convective, h = 100 W/(m² K), Tₐ = 253.15 K (their Eq 24); the other
# faces insulated (symmetry, and the thermostat box: adiabatic); T₀ = 295.15 K. n₀ = 0.224, ρs = 1830, cs = 816,
# κs = 1.046; water and ice their Table 1 [3–6]; Eq 25 with λ = 0.5, P₀ = 100 kPa. A (3.3 cm, 0) and B (6.3 cm, 0), to
# 5e4 s. julia -t 4 --project=.. rock.jl [h=0.002] [Δt=100]
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
using PFEMlasm: case_evolution, case_periods   # not exported
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
h  = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.002
Δt = length(ARGS) ≥ 2 ? parse(Float64, ARGS[2]) : 100.0
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "rock", "rock_case.toml"))   # the case file (audit: run from it)
set_option!(case, "discretization.h", h)
only(case_periods(case))["duration"] = 5.0e4; get!(only(case_periods(case)), "steps", Dict{String,Any}())["dt"] = Δt   # the run: 5e4 s in steps Δt
B   = case_discretum(case)
m   = B.mesh
T   = B.unknowns.T                                                                     # the hole convective (h = 100, Ta = 253.15 K), T0 = 295.15 K
AB  = locate(m, [SVector(0.033, 0.0), SVector(0.063, 0.0)])
hist = [0.0 sample(m, T, AB)...]
t0   = time()
S    = sequence(case_evolution(case); steps=[PFEMlasm.case_time_steps(case, p) for p ∈ case_periods(case)])   # the case's steps, the default solver
its  = only(solve!(B, S; after=(B, s) -> s.step > 0 && (global hist = vcat(hist, [B.progress.t sample(m, B.unknowns.T, AB)...])))).iterations
println("$(m.nv) vertices, $(size(m.e2n, 2)) elements; DR iterations per step: mean $(round(Int, sum(its) / length(its))), ",
        "max $(maximum(its)); $(round(time() - t0, digits=1)) s; at 5e4 s: T_A = $(round(hist[end, 2], digits=2)), T_B = $(round(hist[end, 3], digits=2)) K")
writedlm(joinpath(@__DIR__, "out", "rock_h$(h)_dt$(Int(Δt)).csv"), hist, ',')
