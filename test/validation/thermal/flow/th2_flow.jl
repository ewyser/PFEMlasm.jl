# Moved from dump/th/th2_flow.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Runs a TH2 case file (test/case/th2/th2_case<k>_case.toml, Yu et al. 2024 §5.1.1) with thermo_flow! (heat! for Case 1)
# and records T_min(t) and the liquid water volume (Fig 10a–b), the axis profiles at z = 0.5 m (Fig 4), the fields at
# Fig 5's times (×100 s: Case 2 100…1000, Case 3 60…600), and the pore pressure. `h` overrides the case's mesh.h.
# julia -t 4 --project=.. th2_flow.jl k [h] [Δt]
using PFEMlasm, StaticArrays, DelimitedFiles
include(joinpath(@__DIR__, "..", "..", "common", "sample.jl"))
k    = parse(Int, ARGS[1])
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "th2", "th2_case$(k)_case.toml"))
length(ARGS) ≥ 2 && (case.settings.options["mesh"]["h"] = parse(Float64, ARGS[2]))
st   = only(case_stages(case))
length(ARGS) ≥ 3 && (st["dt"] = parse(Float64, ARGS[3]))
h, Δt, t_end = case_option(case, "mesh.h"), stage_option(case, st, "dt"), stage_option(case, st, "t_end")
B    = case_body(case)
m    = B.mesh
th   = thermal_points(case_physics(case), B)
geo  = Geometry(m)
xs   = collect(range(0, 3, 301))
loc  = locate(m, [SVector(x, 0.5) for x ∈ xs])
marks = 100 .* (k == 3 ? [10, 60, 120, 180, 240, 300, 360, 420, 480, 540, 600] :
               k == 2 ? [100, 200, 300, 400, 500, 600, 700, 800, 900, 1000] : [20, 200, 400, 600, 800, 1000, 1200, 1320, 1500, 1700, 1900])
prof = [xs sample(m, B.T, loc)]
maps = hcat(getindex.(m.x[1:m.nv], 1), getindex.(m.x[1:m.nv], 2), B.T)
hist = [0.0 minimum(B.T) liquid_volume(m, th, B.T; geo) 0]
t0   = time()
function record(T, pw, s)
    global hist = vcat(hist, [s.t minimum(T) liquid_volume(m, th, T; geo) 0])
    if any(abs.(s.t .- marks) .< Δt / 2)
        global prof = hcat(prof, sample(m, T, loc))
        global maps = hcat(maps, T)
    end
    s.step % 50 == 0 && println("t = $(s.t) s: Tmin = $(round(minimum(T), digits=3)) K, water $(round(hist[end, 3], digits=5)) m³, $(round(time() - t0, digits=1)) s")
end
if k == 1
    its = heat!(B.T, m, th; t_end, Δt, after=(T, s) -> record(T, nothing, s))
else
    d   = hydraulic_points(case_physics(case), B)
    its = thermo_flow!(B.T, B.pw, m, th, d; impedance=case_option(case, "hydraulic.impedance"), t_end, Δt,
                       after=record)
end
hist[2:end, 4] .= its
println("Case $k: $(m.nv) vertices; DR iterations per step: mean $(round(Int, sum(its) / length(its))), max $(maximum(its)); $(round(time() - t0, digits=1)) s")
tag = "case$(k)_h$(h)_dt$(Int(Δt))"
writedlm(joinpath(@__DIR__, "out", "th2_hist_$tag.csv"), hist, ',')
writedlm(joinpath(@__DIR__, "out", "th2_prof_$tag.csv"), prof, ',')
writedlm(joinpath(@__DIR__, "out", "th2_maps_$tag.csv"), maps, ',')
writedlm(joinpath(@__DIR__, "out", "th2_pw_$tag.csv"), hcat(getindex.(m.x[1:m.nv], 1), getindex.(m.x[1:m.nv], 2), B.pw), ',')
writedlm(joinpath(@__DIR__, "out", "th2_tri_$tag.csv"), Matrix{Int}(m.e2n[1:3, :]'), ',')
