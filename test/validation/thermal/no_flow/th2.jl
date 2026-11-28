# Moved from dump/thermal/th2.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Yu et al. (2024, NAG) §5.1.1, the Interfrost TH2 frozen inclusion, Case 1 (∇h = 0%: conduction only, no flow):
# a 3 × 1 m saturated domain at 278.15 K with a 0.33 m square inclusion at 268.15 K centred 1 m from the left face, held at
# 278.15 K there; the other faces insulated (read from Fig 4a, whose x = 3 m values fall below 278.15 K). n = 0.37, ρs = 2650,
# cs = 835, κs = 9; water and ice as their Table 1 [1–2]; the exponential curve (Eq B15, Sres = 0.05, M = 0.5 K).
# Outputs: the profiles along z = 0.5 m (Fig 4a), the minimum temperature and the liquid water volume (Fig 10a–b).
# julia -t 4 --project=.. th2.jl [h=0.04] [Δt=200]
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
using PFEMlasm: case_evolution, case_periods, p1_weights   # not exported
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
const P = PFEMlasm
h  = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.04
Δt = length(ARGS) ≥ 2 ? parse(Float64, ARGS[2]) : 200.0
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "th2", "th2_case1_case.toml"))   # the case file (audit: run from it)
set_option!(case, "discretization.h", h)
only(case_periods(case))["duration"] = 2.0e5; get!(only(case_periods(case)), "steps", Dict{String,Any}())["dt"] = Δt   # the run: 2e5 s in steps Δt
B   = case_discretum(case)                                         # its mesh, its thermal properties, its initial temperature:
m   = B.mesh                                                  # 268.15 K in the inclusion, 278.15 K outside, the edge at the mean
th  = thermal_points(B)                                   # heat content (`case_temperature`, a stated choice: with its
T   = copy(B.unknowns.T)                                               # edge at 268.15 K the elements around it froze too, delaying
                                                              # the thaw by 15–30 %; at 273.15 K it came 14–25 % early)
geo = FiniteElements(m)
W   = p1_weights(Val(3), Float64)
function water(T)                                             # ∫ n S_l dΩ [m³ per m], lumped as the solver holds it
    return sum((W * geo.N[q])[a] * th.n[q, e] * liquid_saturation(th.sfcc, T[m.e2n[a, e]]) * geo.dΩ[q, e]
               for q ∈ axes(geo.dΩ, 1), e ∈ axes(geo.dΩ, 2), a ∈ 1:3)
end
xs   = collect(range(0, 3, 301))
loc  = locate(m, [SVector(x, 0.5) for x ∈ xs])                 # the axis z = 0.5 m
marks = 100 .* [20, 200, 400, 600, 800, 1000, 1200, 1320, 1500, 1700, 1900]          # Fig 4a's times [s]
prof  = [xs sample(m, T, loc)]
hist  = [0.0 minimum(T) water(T) 0]
t0    = time()
B.unknowns.T .= T
S     = sequence(case_evolution(case); steps=[PFEMlasm.case_time_steps(case, p) for p ∈ case_periods(case)])   # the case's steps, the default solver
its   = only(solve!(B, S;
                         after=function (B, s)
    s.step > 0 || return
    T = B.unknowns.T
    global hist = vcat(hist, [B.progress.t minimum(T) water(T) 0])
    any(abs.(B.progress.t .- marks) .< Δt / 2) && (global prof = hcat(prof, sample(m, T, loc)))
    s.step % 100 == 0 && println("t = $(B.progress.t) s: Tmin = $(round(minimum(T), digits=3)) K, water $(round(hist[end, 3], digits=4)) m³, ",
                                 "$(round(time() - t0, digits=1)) s")
end)).iterations
T = B.unknowns.T
hist[2:end, 4] .= its
println("$(m.nv) vertices, $(size(m.e2n, 2)) elements; DR iterations per step: mean $(round(Int, sum(its) / length(its))), max $(maximum(its)); ",
        "$(round(time() - t0, digits=1)) s")
tag = "h$(h)_dt$(Int(Δt))"
writedlm(joinpath(@__DIR__, "out", "th2_hist_$tag.csv"), hist, ',')
writedlm(joinpath(@__DIR__, "out", "th2_prof_$tag.csv"), prof, ',')
