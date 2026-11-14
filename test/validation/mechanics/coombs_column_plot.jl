# Moved from dump/column/coombs_figure.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# The convergence of coombs.jl against Coombs et al. (2018) Fig 4(i): their fully integrated linear (Q4) and quadratic
# (Q8) quadrilaterals, read off the published plot (page 13 rendered at 450 dpi; 131.5 px per decade of error, 391 px
# per decade of 1/h; first point h = 24.6 m ≈ 25, then halving: nz = 2 … 256), so to ±5% or so.
using JLD2, CairoMakie

d   = @__DIR__
res = load(joinpath(d, "out", "coombs.jld2"), "res")
px(y) = 10^(-(y - 135) / 131.5)                                     # the plot's pixel row → error
hc  = 50.0 ./ (2 .^ (1:8))
q4  = px.([245, 286, 326, 365, 404, 444, 485, 522])
q8  = px.([412, 491, 572, 651, 731, 808, 889, 967])
fig = Figure(size=(900, 650))
ax  = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="1/h [1/m]", ylabel="error (Coombs et al. 2018, Eq 44)",
           title="Elastic column under self weight (Coombs et al. 2018 §4.1): PFEMlasm's triangles against their quadrilaterals")
scatterlines!(ax, 1 ./ hc, q4; color=:black, marker=:diamond, label="Coombs Q4 (read off Fig 4i)")
scatterlines!(ax, 1 ./ hc, q8; color=:black, marker=:diamond, linestyle=:dash, label="Coombs Q8 (read off Fig 4i)")
cols = Dict("T3" => :firebrick, "T6" => :royalblue, "T6straight" => :seagreen, "T7" => :darkorange, "T7straight" => :purple)
for name ∈ ("T3", "T6", "T6straight", "T7", "T7straight")
    r = res[name]
    scatterlines!(ax, 1 ./ res["h"], r.err; color=cols[name], label="PFEMlasm $name (slope $(round(r.slopes[end], digits=2)))")
end
axislegend(ax; position=:lb, labelsize=11)
save(joinpath(d, "out", "coombs_convergence.png"), fig)
for (k, nz) ∈ enumerate(res["nz"])
    j = findfirst(≈(50.0 / nz), hc)
    j === nothing && continue
    println("h = $(50 / nz): T3 $(round(res["T3"].err[k], sigdigits=3)) vs Q4 $(round(q4[j], sigdigits=2)); ",
            "T6 $(round(res["T6"].err[k], sigdigits=3)) vs Q8 $(round(q8[j], sigdigits=2)) (ratio $(round(q8[j] / res["T6"].err[k], digits=1)))")
end
