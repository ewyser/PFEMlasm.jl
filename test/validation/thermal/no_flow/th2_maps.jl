# Moved from dump/thermal/th2_maps.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# TH2 Case 1 (∇h = 0%) temperature maps in the style of Yu et al. (2024) Fig 5 (stacked panels, ×100 s, −5…278.15 K in
# ten bands). The paper maps only Cases 2–3 (with flow), so their Fig 5a (Case 2) is shown beside for the style only.
# Setup as th2.jl; the fields at Fig 4a's times are kept in th2_maps_h<h>.csv (x, z, then T per time), reused if present.
# julia -t 4 --project=.. th2_maps.jl [h=0.02] [Δt=200]
using PFEMlasm, StaticArrays, DelimitedFiles, CairoMakie
using PFEMlasm: case_mesh, mean_enthalpy_temperature   # not exported
const load = CairoMakie.FileIO.load
d  = @__DIR__
h  = length(ARGS) ≥ 1 ? parse(Float64, ARGS[1]) : 0.02
Δt = length(ARGS) ≥ 2 ? parse(Float64, ARGS[2]) : 200.0
lo, hi = SVector(0.835, 0.335), SVector(1.165, 0.665)
layout = Layout(; L=[3.0, 1.0], nel=[30, 10], ni=1,
                  zones=[Zone("soil", Block([0.0, 0.0], [3.0, 1.0])), Zone("inclusion", Block(collect(lo), collect(hi)))])
case = Case(layout, Settings(; options=Dict("discretization.sizing" => "h", "discretization.h" => h, "discretization.element" => "T3")))
xv, tri, _, _ = case_mesh(case)
m  = TriMesh(xv, tri; element=T3Element())
times = 100 .* [0, 20, 200, 400, 600, 800, 1000, 1200, 1320, 1500, 1700, 1900]      # Fig 4a's times [s]
file  = joinpath(d, "out", "th2_maps_h$(h).csv")
if isfile(file)
    F = readdlm(file, ',')
else
    Pt = Continuum(; space=Space(),
                   material=Material(; skeleton=Skeleton(; n=0.37, ρs=2650.0, thermal=ThermalSkeleton(; cs=835.0, κs=9.0), freezing=Freezing(; curve=ExponentialSFCC(; Sres=0.05, M=0.5))),
                                       water=Water(; ρw=1000.0, cw=4182.0, κw=0.6), ice=Ice(; ρc=920.0, cc=2060.0, κc=2.14)),
                   fields=Fields(; T=x -> 0.0))                # rigid: no mechanics; the temperature set below
    c  = Conditions(Block([0.0, -1e3], [0.0, 1e3]) => HeldTemperature(; T=278.15))
    th = thermal_points(Pt.space, Pt.material, c, m)
    B  = discretize(Pt, m)
    S  = sequence(Evolution([Period(; duration=maximum(times), conditions=c)]); steps=[TimeSteps(Δt)])
    inside(x) = all(lo .- 1e-9 .≤ x .≤ hi .+ 1e-9)
    onedge(x) = inside(x) && !all(lo .+ 1e-9 .< x .< hi .- 1e-9)
    Te = mean_enthalpy_temperature(th, 0.37, 2650 * 835.0, [268.15, 278.15])
    T  = [onedge(x) ? Te : inside(x) ? 268.15 : 278.15 for x ∈ m.x[1:m.nv]]
    F  = hcat(getindex.(m.x[1:m.nv], 1), getindex.(m.x[1:m.nv], 2), T)
    B.unknowns.T .= T
    solve!(B, S; after=(B, s) -> s.step > 0 && any(abs.(B.progress.t .- times[2:end]) .< Δt / 2) && (global F = hcat(F, B.unknowns.T)))
    writedlm(file, F, ',')
end
x, z = F[:, 1], F[:, 2]
tris = Matrix{Int}(m.e2n[1:3, :])
levels = collect(268.15:1.0:278.15)
cmap = [:navy, :blue, :dodgerblue, :teal, :mediumseagreen, :yellowgreen, :gold, :orange, :darkorange, :tomato]
fig = Figure(; size=(1900, 1250))
ax0 = Axis(fig[1:6, 1]; aspect=DataAspect(), title="Yu et al. Fig 5a, Case 2 (flow):\nstyle only")
image!(ax0, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig5a.png"))))); hidedecorations!(ax0); hidespines!(ax0)
for (k, t) ∈ enumerate(times)
    i, j = (k - 1) % 6 + 1, (k - 1) ÷ 6 + 2
    ax = Axis(fig[i, j]; aspect=DataAspect(), limits=(0, 3, 0, 1), title="t = $(round(Int, t / 100)) ×100 s",
              xticksvisible=i == 6, xticklabelsvisible=i == 6, xlabel=i == 6 ? "x [m]" : "", ylabel="z [m]")
    tricontourf!(ax, x, z, clamp.(F[:, 2 + k], 268.15, 278.15); triangulation=tris, levels, colormap=cmap)
    lines!(ax, [lo[1], hi[1], hi[1], lo[1], lo[1]], [lo[2], lo[2], hi[2], hi[2], lo[2]]; color=:white, linewidth=0.8,
           linestyle=:dash)
end
Colorbar(fig[1:6, 4]; colormap=cgrad(cmap, 10; categorical=true), limits=(268.15, 278.15), ticks=268:278, label="T [K]")
Label(fig[0, 2:3], "PFEMlasm, TH2 Case 1 (∇h = 0%, conduction only), T3 h = $h m, Δt = $(Int(Δt)) s; dashed: the initial inclusion";
      fontsize=18)
colsize!(fig.layout, 1, Relative(0.2))
save(joinpath(d, "out", "th2_maps.png"), fig)
println("saved th2_maps.png")
