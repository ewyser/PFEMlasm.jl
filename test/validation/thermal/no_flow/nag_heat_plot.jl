# Moved from dump/thermal/nag_heat_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# The footing's thermal test (Fig 24d–f) and the rock-freezing temperatures (Fig 17a–b) against Yu et al. (2024):
# their h = 0.05 m curves and MPM/experiment curves digitized (nag_fig24*, nag_fig17*; in °C as the paper prints them,
# converted to K here), the thaw front's heights on the axis read off Fig 24d. julia --project=.. nag_heat_plot.jl
using CairoMakie, DelimitedFiles
import JLD2
d = @__DIR__
rd(f) = readdlm(isabspath(f) ? f : joinpath(d, "ref", f), ','; skipstart=1)
month = 365.25 / 12 * 86400
# the 273.15 K line through linear triangles: a segment in each triangle whose corners change sign
function isoline(x, tri, T)
    T   = T .- 273.15                                         # relative to the freezing point
    seg = Point2f[]
    for e ∈ axes(tri, 2)
        v = tri[1:3, e]
        p = Point2f[]
        for (a, b) ∈ ((v[1], v[2]), (v[2], v[3]), (v[3], v[1]))
            (T[a] < 0) != (T[b] < 0) || continue
            s = T[a] / (T[a] - T[b])
            push!(p, Point2f(x[a] .+ s .* (x[b] .- x[a])))
        end
        length(p) == 2 && append!(seg, p)
    end
    return seg
end
fig = Figure(; size=(1700, 900))
axd = Axis(fig[1, 1]; xlabel="x [m]", ylabel="z [m]", aspect=DataAspect(), limits=(0, 9, 0, 6),
           title="Fig 24d: the 273.15 K line at 1, 3, 6, 12, 24, 60 months (h = 0.1 m); theirs on the axis (×)")
f = JLD2.load(joinpath(d, "out", "footing_heat_h0.1_dt1.0d.jld2"))
for (k, mo) ∈ enumerate([1, 3, 6, 12, 24, 60])
    haskey(f["snaps"], mo) || continue
    linesegments!(axd, isoline(f["x"], f["tri"], f["snaps"][mo]); color=Makie.wong_colors()[k], label="$mo")
end
scatter!(axd, zeros(6), [4.95, 4.2, 3.55, 2.7, 1.85, 1.6]; marker=:xcross, color=:black, markersize=14)
axislegend(axd, "months"; position=:rb)
axe = Axis(fig[1, 2]; xlabel="t [months]", ylabel="T [K]", title="Fig 24e: A (0, 3) and B (0, 1.6)")
axf = Axis(fig[1, 3]; xlabel="t [months]", ylabel="thaw depth on the axis [m]", title="Fig 24f")
e = rd(joinpath(@__DIR__, "ref", "nag_fig24e_digitized.csv")); fd = rd(joinpath(@__DIR__, "ref", "nag_fig24f_digitized.csv"))
lines!(axe, e[:, 1], e[:, 2] .+ 273.15; color=:red, linewidth=5, alpha=0.4, label="Yu et al. MPM h = 0.05 m (digitized)")
lines!(axe, e[:, 1], e[:, 3] .+ 273.15; color=:red, linewidth=5, alpha=0.4)
lines!(axf, fd[:, 1], fd[:, 2]; color=:magenta, linewidth=5, alpha=0.4, label="Yu et al. h = 0.05 m (digitized)")
for (tag, c, ls) ∈ (("h0.2_dt1.0d", :gray, :dash), ("h0.1_dt1.0d", :black, :solid))
    isfile(joinpath(d, "out", "footing_heat_$tag.csv")) || continue
    h = readdlm(joinpath(d, "out", "footing_heat_$tag.csv"), ',')
    lines!(axe, h[:, 1] ./ month, h[:, 2]; color=c, linestyle=ls, label="PFEMlasm T3 $(split(tag, '_')[1]) m")
    lines!(axe, h[:, 1] ./ month, h[:, 3]; color=c, linestyle=ls)
    lines!(axf, h[:, 1] ./ month, h[:, 4]; color=c, linestyle=ls, label="PFEMlasm T3 $(split(tag, '_')[1]) m")
end
axislegend(axe; position=:rb); axislegend(axf; position=:rb)
for (k, (p, name)) ∈ enumerate((("a", "A (3.3 cm, 0)"), ("b", "B (6.3 cm, 0)")))
    ax = Axis(fig[2, k]; xlabel="t [10⁴ s]", ylabel="T [K]", title="Fig 17$p, rock freezing: $name")
    mp = rd("nag_fig17$(p)_mpm_digitized.csv"); ex = rd("nag_fig17$(p)_exp_digitized.csv")
    lines!(ax, mp[:, 1] ./ 1e4, mp[:, 2] .+ 273.15; color=:red, linewidth=5, alpha=0.4, label="Yu et al. MPM (digitized)")
    scatter!(ax, ex[1:8:end, 1] ./ 1e4, ex[1:8:end, 2] .+ 273.15; color=:blue, markersize=5, label="experiment, Neaupane et al. 1999 (digitized)")
    h = readdlm(joinpath(d, "out", "rock_h0.002_dt100.csv"), ',')
    lines!(ax, h[:, 1] ./ 1e4, h[:, k + 1]; color=:black, label="PFEMlasm T3 h = 2 mm")
    axislegend(ax; position=:rt)
end
save(joinpath(d, "out", "nag_heat_compare.png"), fig)
