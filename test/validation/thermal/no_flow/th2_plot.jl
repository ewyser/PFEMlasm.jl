# Moved from dump/thermal/th2_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# TH2 Case 1 against Yu et al. (2024): Fig 4a (their panel, cropped, beside ours) and Fig 10a–b (their MPM's 0% curves,
# digitized, nag_fig10*_digitized.csv). julia --project=.. th2_plot.jl
using CairoMakie, DelimitedFiles
const load = CairoMakie.FileIO.load
d = @__DIR__
fig = Figure(; size=(1700, 900))
ax0 = Axis(fig[1, 1]; aspect=DataAspect(), title="Yu et al. (2024) Fig 4a, Case 1 (∇h = 0%)")
image!(ax0, rotr90(load(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig4a.png"))))); hidedecorations!(ax0); hidespines!(ax0)
pr = readdlm(joinpath(d, "out", "th2_prof_h0.02_dt200.csv"), ',')
times = [0; 100 .* [20, 200, 400, 600, 800, 1000, 1200, 1320, 1500, 1700, 1900]]
ax1 = Axis(fig[1, 2]; xlabel="distance along axis [m]", ylabel="T [K]", limits=(0, 3, 267.15, 279.15),
           title="PFEMlasm, T3 h = 0.02 m, Δt = 200 s: same times")
cm = cgrad([:blue, :red], length(times); categorical=true)
for k ∈ axes(pr, 2)[2:end]
    lines!(ax1, pr[:, 1], pr[:, k]; color=cm[k - 1], label="$(Int(times[k - 1] / 100))")
end
Legend(fig[1, 3], ax1, "t [×100 s]")
a = readdlm(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig10a_mpm0_digitized.csv")), ','; skipstart=1)
b = readdlm(joinpath(d, "ref", joinpath(@__DIR__, "ref", "nag_fig10b_mpm0_digitized.csv")), ','; skipstart=1)
ax2 = Axis(fig[2, 1]; xlabel="t [10⁴ s]", ylabel="minimum temperature [K]", title="Fig 10a, 0%")
ax3 = Axis(fig[2, 2]; xlabel="t [10⁴ s]", ylabel="liquid water volume [m³]", title="Fig 10b, 0%")
lines!(ax2, a[:, 1] ./ 1e4, a[:, 2] .+ 273.15; color=:blue, linewidth=4, label="Yu et al. MPM (digitized)")
lines!(ax3, b[:, 1] ./ 1e4, b[:, 2]; color=:blue, linewidth=4)
vspan!(ax2, 11.8, 14.4; color=(:gray, 0.2), label="other codes' thaw (read off)")
for (tag, c, ls) ∈ (("h0.04_dt200", :orange, :solid), ("h0.02_dt200", :black, :solid))
    h = readdlm(joinpath(d, "out", "th2_hist_$tag.csv"), ',')
    lines!(ax2, h[:, 1] ./ 1e4, h[:, 2]; color=c, linestyle=ls, label="PFEMlasm $tag")
    lines!(ax3, h[:, 1] ./ 1e4, h[:, 3]; color=c, linestyle=ls)
end
axislegend(ax2; position=:rb)
save(joinpath(d, "out", "th2_compare.png"), fig)
