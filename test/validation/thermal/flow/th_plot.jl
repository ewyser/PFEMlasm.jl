# Moved from dump/th/th_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Figures of the thermo-hydraulic runs against Yu et al. (2024): TH2 T_min and liquid volume (Fig 10; the paper's MPM
# times read off it, nag_fig10_readings.csv, and its panel beside), TH2 maps in Fig 5's layout (the upper half,
# z ∈ [0.5, 1] m, 20 bands of 0.5 K) beside the paper's, TH3 T at A and k_eq (Fig 11, digitized; the paper's °C
# converted to K). Reads the CSVs
# th2_flow.jl / th3_flow.jl wrote (and dump/thermal/'s Case 1). julia --project=.. th_plot.jl [h=0.02]
using CairoMakie, DelimitedFiles
const load = CairoMakie.FileIO.load
d  = @__DIR__
h  = length(ARGS) ≥ 1 ? ARGS[1] : "0.02"
function csv(f)                                              # a run's output (out/), or a given path
    p = isabspath(f) ? f : joinpath(d, "out", f)
    return isfile(p) ? readdlm(p, ',') : nothing
end
col = Dict(1 => :black, 2 => :darkorange, 3 => :royalblue)
# ---- TH2: Fig 10
R = readdlm(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig10_readings.csv")), ','; comments=true)[2:end, :]
fig = Figure(; size=(1700, 520))
a1 = Axis(fig[1, 1]; xlabel="t [10⁴ s]", ylabel="T_min [K]", title="TH2: global minimum temperature")
a2 = Axis(fig[1, 2]; xlabel="t [10⁴ s]", ylabel="liquid water [m³]", title="TH2: total liquid water volume")
for (k, g) ∈ ((1, 0.0), (2, 0.03), (3, 0.09)), hh ∈ ("0.04", "0.02")
    H = k == 1 ? csv(joinpath(d, "..", "no_flow", "out", "th2_hist_h$(hh)_dt200.csv")) : csv("th2_hist_case$(k)_h$(hh)_dt200.csv")
    H === nothing && continue
    ls = hh == "0.02" ? :solid : :dash
    lines!(a1, H[:, 1] ./ 1e4, H[:, 2]; color=col[k], linestyle=ls, label="$(round(Int, 100g)) %, h = $hh")
    lines!(a2, H[:, 1] ./ 1e4, H[:, 3]; color=col[k], linestyle=ls)
end
for k ∈ 1:3
    r = R[findfirst(==(k == 1 ? 0.0 : k == 2 ? 0.03 : 0.09), R[:, 1]), :]
    scatter!(a1, r[2:3] ./ 1e4, [274.15, 275.15]; color=col[k], marker=:xcross, markersize=14)
    scatter!(a2, r[4:6] ./ 1e4, [1.100, 1.105, 1.109]; color=col[k], marker=:xcross, markersize=14)
end
# the other codes (Cast3M … Ginette): their crossings of the same levels, in their dashes' colours (unnamed; some missed)
C = readdlm(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig10_codes.csv")), ','; header=true)[1]
for i ∈ axes(C, 1)
    lev = split(String(C[i, 1]), "_")
    v   = parse(Float64, lev[2]) + (lev[1] == "Tmin" ? 273.15 : 0.0)   # T_min levels in °C
    scatter!(lev[1] == "Tmin" ? a1 : a2, [C[i, 3] / 1e4], [v]; color=CairoMakie.Makie.to_color(String(C[i, 4])),
             marker=:circle, markersize=9, strokecolor=:gray40, strokewidth=0.5)
end
axislegend(a1; position=:rb, framevisible=false)
Label(fig[2, 1:2], "lines: PFEMlasm (solid h = 0.02 m, dashed 0.04 m); ×: Yu et al.'s MPM curve, •: the other codes (their dashes'\n" *
      "colours, unnamed; some missed where lines overlap), where they cross the same levels, read off their Fig 10 (right)"; fontsize=14)
a3 = Axis(fig[1, 3]; aspect=DataAspect()); image!(a3, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig10.png"))))); hidedecorations!(a3); hidespines!(a3)
colsize!(fig.layout, 3, Relative(0.42))
save(joinpath(d, "out", "th2_flow_compare.png"), fig)
# ---- TH2: Fig 5 maps
# their colour bar exactly: its 20 bands sampled off their figure (nag_fig5_colorbar.csv)
cmap = cgrad(CairoMakie.Makie.to_color.(filter(l -> occursin(r"^#[0-9a-f]{6}$", l), readlines(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig5_colorbar.csv"))))),
             20; categorical=true)
function tri_bands!(ax, x, z, T, tris)
    tricontourf!(ax, x, z, clamp.(T, 268.15, 278.15); triangulation=tris, levels=268.15:0.5:278.15, colormap=cmap)
end
times = Dict(2 => 100 .* (100:100:1000), 3 => 100 .* (60:60:600))
fig = Figure(; size=(1900, 1200))
for (j, k) ∈ enumerate((2, 3))
    hk = isfile(joinpath(d, "out", "th2_maps_case$(k)_h$(h)_dt200.csv")) ? h : "0.04"     # the coarse run until the fine one exists
    M = csv("th2_maps_case$(k)_h$(hk)_dt200.csv"); E = csv("th2_tri_case$(k)_h$(hk)_dt200.csv")
    M === nothing && continue
    marks = k == 3 ? 100 .* [10, 60, 120, 180, 240, 300, 360, 420, 480, 540, 600] : 100 .* (100:100:1000)
    tris = Matrix{Int}(E')
    for (i, t) ∈ enumerate(times[k])
        c = findfirst(==(t), marks)
        c === nothing && continue
        ax = Axis(fig[i, j]; aspect=DataAspect(), limits=(0, 3, 0.5, 1), title="Case $k ($(k == 2 ? 3 : 9) %), h = $hk, t = $(round(Int, t / 100)) ×100 s",
                  titlesize=12, xticklabelsvisible=false, yticklabelsvisible=false, xticksvisible=false, yticksvisible=false)
        tri_bands!(ax, M[:, 1], M[:, 2], M[:, 3 + c], tris)
    end
end
Colorbar(fig[1:10, 3]; colormap=cmap, limits=(268.15, 278.15), ticks=268:278, label="T [K]")
ax = Axis(fig[1:10, 4]; aspect=DataAspect(), title="Yu et al. Fig 5: (a) Case 2, (b) Case 3"); image!(ax, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig5.png")))))
hidedecorations!(ax); hidespines!(ax)
colsize!(fig.layout, 4, Relative(0.42))
Label(fig[0, 1:2], "PFEMlasm, TH2 with flow, T3, Δt = 200 s, the upper half z ∈ [0.5, 1] m as theirs"; fontsize=16)
save(joinpath(d, "out", "th2_flow_maps.png"), fig)
# ---- TH3: Fig 11
A, Kq = csv(joinpath(@__DIR__, "ref", "nag_fig11a_digitized.csv")), csv(joinpath(@__DIR__, "ref", "nag_fig11b_digitized.csv"))
fig = Figure(; size=(1700, 520))
b1 = Axis(fig[1, 1]; xlabel="t [10⁴ s]", ylabel="T at A (0.5, 0.5) [K]", title="TH3: temperature at the centre")
b2 = Axis(fig[1, 2]; xlabel="t [10⁴ s]", ylabel="k_eq [m/s]", title="TH3: outflow over the imposed gradient, Q/(L∇h)")
A === nothing || (lines!(b1, A[2:end, 1] ./ 1e4, Float64.(A[2:end, 2]) .+ 273.15; color=:gray, linewidth=4, label="Yu et al. 9 %");
                  lines!(b1, A[2:end, 1] ./ 1e4, Float64.(A[2:end, 3]) .+ 273.15; color=:gray70, linewidth=4, label="Yu et al. 3 %"))
Kq === nothing || (lines!(b2, Kq[2:end, 1] ./ 1e4, Float64.(Kq[2:end, 2]); color=:gray, linewidth=4);
                   lines!(b2, Kq[2:end, 1] ./ 1e4, Float64.(Kq[2:end, 3]); color=:gray70, linewidth=4))
for k ∈ 2:3, hh ∈ ("0.04", "0.02")
    H = csv("th3_hist_case$(k)_h$(hh)_dt100.csv")
    H === nothing && continue
    ls = hh == "0.02" ? :solid : :dash
    lines!(b1, H[:, 1] ./ 1e4, H[:, 2]; color=col[k], linestyle=ls, label="$(k == 2 ? 3 : 9) %, h = $hh")
    lines!(b2, H[2:end, 1] ./ 1e4, H[2:end, 3]; color=col[k], linestyle=ls)
end
axislegend(b1; position=:rt, framevisible=false)
b3 = Axis(fig[1, 3]; aspect=DataAspect()); image!(b3, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig11.png"))))); hidedecorations!(b3); hidespines!(b3)
colsize!(fig.layout, 3, Relative(0.42))
save(joinpath(d, "out", "th3_flow_compare.png"), fig)
println("saved th2_flow_compare.png, th2_flow_maps.png, th3_flow_compare.png")
