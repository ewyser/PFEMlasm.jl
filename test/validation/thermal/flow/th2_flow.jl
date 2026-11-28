# Moved from dump/th/th2_flow.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Runs a TH2 case file (test/case/th2/th2_case<k>_case.toml, Yu et al. 2024 §5.1.1) solving the temperature and the pore pressure (the
# temperature alone for Case 1)
# and records T_min(t) and the liquid water volume (Fig 10a–b), the axis profiles at z = 0.5 m (Fig 4), the fields at
# Fig 5's times (×100 s: Case 2 100…1000, Case 3 60…600), and the pore pressure. `h` overrides the case's mesh.h.
# julia -t 4 --project=.. th2_flow.jl k [h] [Δt]
using PFEMlasm, StaticArrays, DelimitedFiles
using PFEMlasm: case_evolution, case_periods, liquid_volume, period_option   # not exported
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
k    = parse(Int, ARGS[1])
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "th2", "th2_case$(k)_case.toml"))
length(ARGS) ≥ 2 && set_option!(case, "discretization.h", parse(Float64, ARGS[2]))
per  = only(case_periods(case))
length(ARGS) ≥ 3 && (get!(per, "steps", Dict{String,Any}())["dt"] = parse(Float64, ARGS[3]))
h, Δt, t_end = case_option(case, "discretization.h"), period_option(case, per, "sequence.dt"), period_option(case, per, "evolution.duration")
B    = case_discretum(case)
m    = B.mesh
th   = thermal_points(B)
geo  = FiniteElements(m)
xs   = collect(range(0, 3, 301))
loc  = locate(m, [SVector(x, 0.5) for x ∈ xs])
marks = 100 .* (k == 3 ? [10, 60, 120, 180, 240, 300, 360, 420, 480, 540, 600] :
               k == 2 ? [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000] : [20, 200, 400, 600, 800, 1000, 1200, 1320, 1500, 1700, 1900])
prof = [xs sample(m, B.unknowns.T, loc)]
maps = hcat(getindex.(m.x[1:m.nv], 1), getindex.(m.x[1:m.nv], 2), B.unknowns.T)
hist = [0.0 minimum(B.unknowns.T) liquid_volume(m, th, B.unknowns.T; geo) 0]
t0   = time()
function record(T, pw, s)
    global hist = vcat(hist, [B.progress.t minimum(T) liquid_volume(m, th, T; geo) 0])
    if any(abs.(B.progress.t .- marks) .< Δt / 2)
        global prof = hcat(prof, sample(m, T, loc))
        global maps = hcat(maps, T)
    end
    s.step % 50 == 0 && println("t = $(B.progress.t) s: Tmin = $(round(minimum(T), digits=3)) K, water $(round(hist[end, 3], digits=5)) m³, $(round(time() - t0, digits=1)) s")
end
# the run (t_end, Δt) and Ω: the case's (its steps; the default solver)
S     = sequence(case_evolution(case); steps=[PFEMlasm.case_time_steps(case, p) for p ∈ case_periods(case)])
its   = only(solve!(B, S; after=(B, s) -> s.step > 0 && record(B.unknowns.T, B.unknowns.pw, s))).iterations
hist[2:end, 4] .= its
println("Case $k: $(m.nv) vertices; DR iterations per step: mean $(round(Int, sum(its) / length(its))), max $(maximum(its)); $(round(time() - t0, digits=1)) s")
tag = "case$(k)_h$(h)_dt$(Int(Δt))"
writedlm(joinpath(@__DIR__, "out", "th2_hist_$tag.csv"), hist, ',')
writedlm(joinpath(@__DIR__, "out", "th2_prof_$tag.csv"), prof, ',')
writedlm(joinpath(@__DIR__, "out", "th2_maps_$tag.csv"), maps, ',')
writedlm(joinpath(@__DIR__, "out", "th2_pw_$tag.csv"), hcat(getindex.(m.x[1:m.nv], 1), getindex.(m.x[1:m.nv], 2), B.unknowns.pw), ',')
writedlm(joinpath(@__DIR__, "out", "th2_tri_$tag.csv"), Matrix{Int}(m.e2n[1:3, :]'), ',')
