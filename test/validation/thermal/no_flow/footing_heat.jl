# Moved from dump/thermal/footing_heat.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Yu et al. (2024, NAG) §5.3.2, the strip footing's thermal-only test (Fig 24): the half domain 9 × 6 m at 268.15 K, its
# top held at 293.15 K, the right face and the base at 268.15 K (the right face's value at the shared corner, a stated
# choice), the axis x = 0 insulated (symmetry). n0 = 0.4, ρs = 2650, cs = 837, κs = 2.1; water and ice their Table 1
# [3-6]; the van Genuchten-type curve, Eq 25 with p_l = 0, λ = 0.4, P0 = 100 kPa. 60 months (a month 365.25/12 days,
# stated). Outputs: T at A (0, 3) and B (0, 1.6) (Fig 24e; the text says B (0, 1.4)), the thaw depth on the axis
# (Fig 24f), the 273.15 K line at 1, 3, 6, 12, 24, 60 months (Fig 24d). julia -t 4 --project=.. footing_heat.jl [h] [Δt days]
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
using PFEMlasm: case_evolution, case_periods   # not exported
import JLD2
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
h  = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.1
dd = length(ARGS) ≥ 2 ? parse(Float64, ARGS[2]) : 1.0
Δt = dd * 86400
month = 365.25 / 12 * 86400
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "footing", "footing_heat_case.toml"))   # the case file (audit: run from it)
set_option!(case, "discretization.h", h)
only(case_periods(case))["duration"] = 60month; get!(only(case_periods(case)), "steps", Dict{String,Any}())["dt"] = Δt   # the run: 60 months in steps Δt
B   = case_discretum(case)
m   = B.mesh
th  = thermal_points(B)                                   # top 293.15 K, right and base 268.15 K (they win at the corners)
T   = [th.held[i] ? th.value[i] : B.unknowns.T[i] for i ∈ 1:m.nv]
zs  = collect(range(6, 0, 601))
axis = locate(m, [SVector(0.0, z) for z ∈ zs])
AB   = locate(m, [SVector(0.0, 3.0), SVector(0.0, 1.6)])
function depth(T)                                    # the first 273.15 K crossing down the axis, linear between samples
    v = sample(m, T, axis) .- 273.15
    k = findfirst(<(0), v)
    k === nothing && return 6.0
    k == 1 && return 0.0
    z = zs[k - 1] + (zs[k] - zs[k - 1]) * v[k - 1] / (v[k - 1] - v[k])
    return 6 - z
end
hist  = [0.0 sample(m, T, AB)... depth(T)]
marks = month .* [1, 3, 6, 12, 24, 60]
snaps = Dict{Int,Vector{Float64}}()
t0    = time()
B.unknowns.T .= T
S     = sequence(case_evolution(case); steps=[PFEMlasm.case_time_steps(case, p) for p ∈ case_periods(case)])   # the case's steps, the default solver
its   = only(solve!(B, S;
                         after=function (B, s)
    s.step > 0 || return
    T = B.unknowns.T
    global hist = vcat(hist, [B.progress.t sample(m, T, AB)... depth(T)])
    k = findfirst(t -> abs(B.progress.t - t) ≤ Δt / 2, marks)                # ≤: 24 months is 730.5 days
    k === nothing || haskey(snaps, [1, 3, 6, 12, 24, 60][k]) || (snaps[[1, 3, 6, 12, 24, 60][k]] = copy(T))
    s.step % 200 == 0 && println("t = $(round(B.progress.t / month, digits=1)) months: T_A = $(round(hist[end, 2], digits=2)), ",
                                 "T_B = $(round(hist[end, 3], digits=2)) K, depth $(round(hist[end, 4], digits=3)) m, $(round(time() - t0, digits=1)) s")
end)).iterations
T = B.unknowns.T
println("$(m.nv) vertices, $(size(m.e2n, 2)) elements; DR iterations per step: mean $(round(Int, sum(its) / length(its))), max $(maximum(its)); ",
        "$(round(time() - t0, digits=1)) s")
tag = "h$(h)_dt$(dd)d"
writedlm(joinpath(@__DIR__, "out", "footing_heat_$tag.csv"), hist, ',')
JLD2.jldsave(joinpath(@__DIR__, "out", "footing_heat_$tag.jld2"); x=m.x[1:m.nv], tri=m.e2n, snaps)
