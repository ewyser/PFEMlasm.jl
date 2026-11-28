# Moved from dump/th/th3_flow.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Runs a TH3 case file (test/case/th3/th3_case<k>_case.toml, Yu et al. 2024 §5.1.2) solving the temperature and the pore pressure (the
# temperature alone for Case 1)
# and records T at A (0.5, 0.5) (Fig 11a), the water leaving through the right side per unit time Q [m²/s] (Fig 11b:
# k_eq, reported both as Q/(L ∇h) and as the paper's Q/(∫ n_l dS)/∇h), the axis profiles at x = 0.5 (Fig 8) and the
# fields at Fig 9's times. `h` overrides the case's mesh.h. julia -t 4 --project=.. th3_flow.jl k [h] [Δt]
using PFEMlasm, StaticArrays, DelimitedFiles, LinearAlgebra
using PFEMlasm: boundary_edges, case_evolution, case_periods, period_option, side_outflow   # not exported
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
k    = parse(Int, ARGS[1])
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "th3", "th3_case$(k)_case.toml"))
length(ARGS) ≥ 2 && set_option!(case, "discretization.h", parse(Float64, ARGS[2]))
per  = only(case_periods(case))
length(ARGS) ≥ 3 && (get!(per, "steps", Dict{String,Any}())["dt"] = parse(Float64, ARGS[3]))
h, Δt, t_end = case_option(case, "discretization.h"), period_option(case, per, "sequence.dt"), period_option(case, per, "evolution.duration")
B    = case_discretum(case)
m    = B.mesh
th   = thermal_points(B)
geo  = FiniteElements(m)
zs   = collect(range(0, 1, 201))
loc  = locate(m, [SVector(0.5, z) for z ∈ zs])
locA = locate(m, [SVector(0.5, 0.5)])
marks = 100 .* sort(unique([1, 8, 40, 70, 90, 120, 180, 360, 540, 720, 900, 1080, 1260, 1440, 1620, 1800, 1980, 2340, 2700, 3000]))
prof = [zs sample(m, B.unknowns.T, loc)]
maps = hcat(getindex.(m.x[1:m.nv], 1), getindex.(m.x[1:m.nv], 2), B.unknowns.T)
hist = [0.0 sample(m, B.unknowns.T, locA)[1] 0.0 0.0 0]
t0   = time()
right = [i for i ∈ 1:m.nv if m.x[i][1] > 1 - 1e-9]
if k == 1
    after = function (B, s)
        s.step > 0 || return
        T = B.unknowns.T
        global hist = vcat(hist, [B.progress.t sample(m, T, locA)[1] 0.0 0.0 0])
        any(abs.(B.progress.t .- marks) .< Δt / 2) && (global prof = hcat(prof, sample(m, T, loc)); global maps = hcat(maps, T))
    end
else
    d  = hydraulic_points(B)
    Ω  = case_option(case, "material.freezing.impedance")
    p1 = maximum(d.value)
    ∇h = p1 / (1000 * 9.81 * 1.0)
    prev = (copy(B.unknowns.T), copy(B.unknowns.pw))
    after = function (B, s)
        s.step > 0 || return
        T, pw = B.unknowns.T, B.unknowns.pw
        Q  = side_outflow(m, th, d, pw, T, prev[2], prev[1], Δt, right; impedance=Ω)
        nl = sum(norm(m.x[a] - m.x[b]) * th.n[1] * (liquid_saturation(th.sfcc, T[a]) + liquid_saturation(th.sfcc, T[b])) / 2
                 for (a, b) ∈ boundary_edges(m) if a ∈ right && b ∈ right)
        global prev = (copy(T), copy(pw))
        global hist = vcat(hist, [B.progress.t sample(m, T, locA)[1] Q / ∇h Q / nl / ∇h 0])
        any(abs.(B.progress.t .- marks) .< Δt / 2) && (global prof = hcat(prof, sample(m, T, loc)); global maps = hcat(maps, T))
        s.step % 100 == 0 && println("t = $(B.progress.t) s: T_A = $(round(hist[end, 2], digits=3)) K, Q/∇h = $(round(hist[end, 3], sigdigits=3)) m²/s, $(round(time() - t0, digits=1)) s")
    end
end
# the run (t_end, Δt) and Ω: the case's (its steps; the default solver)
S     = sequence(case_evolution(case); steps=[PFEMlasm.case_time_steps(case, p) for p ∈ case_periods(case)])
its   = only(solve!(B, S; after)).iterations
hist[2:end, 5] .= its
println("TH3 Case $k: $(m.nv) vertices; DR iterations per step: mean $(round(Int, sum(its) / length(its))), max $(maximum(its)); $(round(time() - t0, digits=1)) s")
tag = "case$(k)_h$(h)_dt$(Int(Δt))"
writedlm(joinpath(@__DIR__, "out", "th3_hist_$tag.csv"), hist, ',')
writedlm(joinpath(@__DIR__, "out", "th3_prof_$tag.csv"), prof, ',')
writedlm(joinpath(@__DIR__, "out", "th3_maps_$tag.csv"), maps, ',')
writedlm(joinpath(@__DIR__, "out", "th3_marks_$tag.csv"), marks, ',')
writedlm(joinpath(@__DIR__, "out", "th3_tri_$tag.csv"), Matrix{Int}(m.e2n[1:3, :]'), ',')
