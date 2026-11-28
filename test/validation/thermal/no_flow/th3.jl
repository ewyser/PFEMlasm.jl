# Moved from dump/thermal/th3.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Yu et al. (2024, NAG) §5.1.2, the Interfrost TH3 talik, Case 1 (∇h = 0%: conduction only): a 1 × 1 m domain at
# 278.15 K between two frozen half-discs at 268.15 K (r = 0.51 m, centred 0.1 m above the top and below the bottom), the top
# and bottom held at 268.15 K (also at the corners, a stated choice), the left face at 278.15 K, the right insulated (stated:
# Fig 6 gives only its pressure). Material as TH2. Outputs: the profiles along the vertical axis x = 0.5 m (Fig 8a), the
# temperature at A (0.5, 0.5) and fields (Fig 9a). julia -t 4 --project=.. th3.jl [h=0.02] [Δt=100]
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
using PFEMlasm: case_evolution, case_periods   # not exported
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
h  = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.02
Δt = length(ARGS) ≥ 2 ? parse(Float64, ARGS[2]) : 100.0
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "th3", "th3_case1_case.toml"))   # the case file (audit: run from it)
set_option!(case, "discretization.h", h)
only(case_periods(case))["duration"] = 3.6e5; get!(only(case_periods(case)), "steps", Dict{String,Any}())["dt"] = Δt   # the run: 3.6e5 s in steps Δt
B   = case_discretum(case)                                         # the mesh, the thermal properties (top and base held at
m   = B.mesh                                                  # 268.15 K, corners too; the left at 278.15 K), the initial field
th  = thermal_points(B)                                   # (the discs −5, the talik 5, shared vertices at the mean heat
T   = copy(B.unknowns.T)                                               # content, `case_temperature`)
for i ∈ 1:m.nv
    th.held[i] && (T[i] = th.value[i])
end
zs   = collect(range(0, 1, 201))
loc  = locate(m, [SVector(0.5, z) for z ∈ zs])
locA = locate(m, [SVector(0.5, 0.5)])
marks = 100 .* [1, 8, 40, 90, 180, 360, 540, 900, 1260, 1620, 1980, 2340, 1800, 3600]   # Figs 8a and 9a [s]
prof = [zs sample(m, T, loc)]
hist = [0.0 sample(m, T, locA)[1]]
snaps = Dict{Int,Vector{Float64}}()
t0   = time()
B.unknowns.T .= T
S    = sequence(case_evolution(case); steps=[PFEMlasm.case_time_steps(case, p) for p ∈ case_periods(case)])   # the case's steps, the default solver
its  = only(solve!(B, S;
                         after=function (B, s)
    s.step > 0 || return
    T = B.unknowns.T
    global hist = vcat(hist, [B.progress.t sample(m, T, locA)[1]])
    k = findfirst(t -> abs(B.progress.t - t) < Δt / 2, marks)
    if k !== nothing
        global prof = hcat(prof, sample(m, T, loc)); snaps[marks[k]] = copy(T)
    end
    s.step % 500 == 0 && println("t = $(B.progress.t) s: T_A = $(round(hist[end, 2], digits=3)) K, $(round(time() - t0, digits=1)) s")
end)).iterations
T = B.unknowns.T
println("$(m.nv) vertices, $(size(m.e2n, 2)) elements; DR iterations per step: mean $(round(Int, sum(its) / length(its))), max $(maximum(its)); ",
        "$(round(time() - t0, digits=1)) s")
tag = "h$(h)_dt$(Int(Δt))"
writedlm(joinpath(@__DIR__, "out", "th3_hist_$tag.csv"), hist, ',')
writedlm(joinpath(@__DIR__, "out", "th3_prof_$tag.csv"), prof, ',')     # columns: z, then the marks in order of passage
using JLD2: jldsave
jldsave(joinpath(@__DIR__, "out", "th3_fields_$tag.jld2"); x=m.x[1:m.nv], tri=m.e2n, snaps)
