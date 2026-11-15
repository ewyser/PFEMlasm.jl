# Moved from dump/hydro/liu_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Liu et al. (2024) §4.1 against PFEMlasm's dynamic consolidation (u–p, θ-scheme): top displacement and base pore pressure
using Plots, DelimitedFiles
ref = readdlm(joinpath(@__DIR__, "ref", "liu_fig4_digitized.csv"), ',', Any; comments=true)
ra, rb = ref[ref[:, 1] .== "a", 2:3], ref[ref[:, 1] .== "b", 2:3]
runs = [(joinpath(@__DIR__, "out", "liu_dynamic_Kw2.2e9_dt0.002_th0.5.csv"), "θ = 0.5, Δt = 2 ms (unstable)", :gray, :dot),
        (joinpath(@__DIR__, "out", "liu_dynamic_Kw2.2e9_dt0.002_th0.6.csv"), "θ = 0.6, Δt = 2 ms", 1, :solid),
        (joinpath(@__DIR__, "out", "liu_dynamic_Kw2.2e9_dt0.002_th0.55.csv"), "θ = 0.55, Δt = 2 ms", 2, :dash),
        (joinpath(@__DIR__, "out", "liu_dynamic_Kw2.2e9_dt0.001_th0.6.csv"), "θ = 0.6, Δt = 1 ms", 3, :dashdot)]
pa = plot(xlabel="t [s]", ylabel="top displacement u_z [mm]", ylims=(-0.4, 0.02), legend=:bottomleft, title="(a) point A (1, 10)")
pb = plot(xlabel="t [s]", ylabel="base pore pressure [kPa]", ylims=(0, 1.6), legend=:bottomright, title="(b) point B (1, 0)")
for (f, l, c, s) ∈ runs
    d = readdlm(f, ',')
    plot!(pa, d[:, 1], 1e3 .* d[:, 2]; label=l, color=c, ls=s, lw=1.2)
    plot!(pb, d[:, 1], d[:, 3] ./ 1e3; label=l, color=c, ls=s, lw=1.2)
end
scatter!(pa, ra[:, 1], ra[:, 2]; label="Liu et al. Fig 4a (extremes)", color=:black, ms=4)
scatter!(pb, rb[:, 1], rb[:, 2]; label="Liu et al. Fig 4b (extremes)", color=:black, ms=4)
savefig(plot(pa, pb; layout=(1, 2), size=(1300, 480), margin=5Plots.mm), joinpath(@__DIR__, "out", "liu_dynamic.png"))
