# Moved from dump/tang/selfweight_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Tang et al. (2025) Fig 19 against PFEMlasm: pore pressure at the base P1 (1, 0) and mid-height P2 (1, 1)
using Plots, DelimitedFiles
ref = readdlm(joinpath(@__DIR__, "ref", "tang_fig19_digitized.csv"), ',', Any; comments=true)
d   = readdlm(ARGS[1], ',')
p = plot(d[:, 1], d[:, 2] ./ 1e3; label="PFEMlasm P1 (base)", lw=2, color=1, xlabel="t [s]", ylabel="pore pressure [kPa]",
         ylims=(0, 30), title="Self-weight consolidation (Tang Fig 19)", legend=:topright)
plot!(p, d[:, 1], d[:, 3] ./ 1e3; label="PFEMlasm P2 (mid-height)", lw=2, color=2)
for (P, c) ∈ (("P1", 1), ("P2", 2))
    r = ref[ref[:, 1] .== P, 2:3]
    scatter!(p, r[:, 1], r[:, 2]; label="Tang et al. $P", color=c, ms=5, markershape=:diamond)
end
savefig(p, replace(ARGS[1], ".csv" => "_fig19.png"))
