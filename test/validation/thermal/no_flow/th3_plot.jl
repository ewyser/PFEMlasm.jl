# Moved from dump/thermal/th3_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# TH3 Case 1 against Yu et al. (2024): Fig 8a/8c (their MPM and Cast3M, cropped) beside our vertical-axis profiles, and
# Fig 9a (their contours, cropped) beside ours at the same times. julia --project=.. th3_plot.jl
using CairoMakie, DelimitedFiles, PFEMlasm
const load = CairoMakie.FileIO.load
import JLD2
d   = @__DIR__
tag = "h0.02_dt100"
fig = Figure(; size=(1900, 1250))
ax0 = Axis(fig[1:2, 1]; aspect=DataAspect(), title="Yu et al. (2024) Fig 8a (MPM) and 8c (Cast3M), Case 1")
image!(ax0, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig8ac.png"))))); hidedecorations!(ax0); hidespines!(ax0)
pr  = readdlm(joinpath(d, "out", "th3_prof_$tag.csv"), ',')
tp  = [0; 100 .* [1, 8, 40, 90, 180, 360, 540, 900, 1260, 1620, 1800, 1980, 2340, 3600]]   # columns in order of passage
ax1 = Axis(fig[1, 2]; xlabel="distance along the vertical axis [m]", ylabel="T [K]", limits=(0, 1, 267.15, 279.15),
           title="PFEMlasm (T3, h = 0.02 m, Δt = 100 s), Case 1")
cm  = cgrad([:blue, :red], 14; categorical=true)
for k ∈ 2:size(pr, 2)
    t = tp[k - 1]
    (t == 180000 || t == 360000) && continue                         # Fig 9a's times, not Fig 8a's
    lines!(ax1, pr[:, 1], pr[:, k]; color=cm[k - 1], label="$(Int(t / 100))")
end
Legend(fig[1, 3], ax1, "t [×100 s]")
hA  = readdlm(joinpath(d, "out", "th3_hist_$tag.csv"), ',')
ax2 = Axis(fig[2, 2]; xlabel="t [10⁴ s]", ylabel="T at A (0.5, 0.5) [K]", title="the talik closes: T at the centre")
lines!(ax2, hA[:, 1] ./ 1e4, hA[:, 2]; color=:black)
ax3 = Axis(fig[1:2, 4]; aspect=DataAspect(), title="Fig 9a (theirs)")
image!(ax3, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig9a.png"))))); hidedecorations!(ax3); hidespines!(ax3)
f   = JLD2.load(joinpath(d, "out", "th3_fields_$tag.jld2"))
x, tri, snaps = f["x"], f["tri"], f["snaps"]
pts = [Point2f(p...) for p ∈ x]
g   = fig[1:2, 5] = GridLayout()
for (k, t) ∈ enumerate(100 .* [40, 90, 180, 360, 1800, 3600])
    a = Axis(g[k, 1]; aspect=DataAspect(), title="t = $(Int(t / 100)) ×100 s (upper half, as theirs)", limits=(0, 1, 0.5, 1))
    hidedecorations!(a)
    tricontourf!(a, getindex.(x, 1), getindex.(x, 2), snaps[t]; levels=range(268.15, 278.15, 21), colormap=:turbo,
                 triangulation=tri[1:3, :])
    tricontourf!(a, getindex.(x, 1), getindex.(x, 2), snaps[t]; levels=[273.1, 273.2], colormap=[:white],
                 triangulation=tri[1:3, :])            # the 273.15 K line, white as theirs
end
Colorbar(fig[1:2, 6]; colormap=:turbo, limits=(268.15, 278.15), label="T [K]")
save(joinpath(d, "out", "th3_compare.png"), fig)
