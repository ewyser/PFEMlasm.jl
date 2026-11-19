# Moved from dump/thermal/slump_plot.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# The thaw slump (slump.jl) against Yu et al. (2024) Figs 20–21 (cropped beside): the temperature and the plastic
# strain after 20 days (20 s), the 273.15 K line (black), the initial surface (grey dashes).
# julia --project=.. slump_plot.jl [h=0.1]
using PFEMlasm, CairoMakie, LinearAlgebra
const load_png = CairoMakie.FileIO.load
h  = length(ARGS) ≥ 1 ? ARGS[1] : "0.1"
d  = @__DIR__
fr = load_frames(joinpath(d, "out", "slump_h$h", "frames.jld2"))
F  = fr[end]
println("frames ", length(fr), ", last t = ", F.progress.t, " s; max |u| ", round(maximum(norm, F.unknowns.u.u), sigdigits=3), " m, max ϵp ",
        round(maximum(F.state.ϵp), sigdigits=3), "; T ", extrema(F.unknowns.T.T))
function isoline(x, tri, T)                                  # the 273.15 K line through the linear triangles
    T   = T .- 273.15                                         # relative to the freezing point
    seg = Point2f[]
    for e ∈ axes(tri, 2)
        v, p = tri[1:3, e], Point2f[]
        for (a, b) ∈ ((v[1], v[2]), (v[2], v[3]), (v[3], v[1]))
            (T[a] < 0) != (T[b] < 0) || continue
            s = T[a] / (T[a] - T[b]); push!(p, Point2f(x[a] .+ s .* (x[b] .- x[a])))
        end
        length(p) == 2 && append!(seg, p)
    end
    return seg
end
top = Point2f[(0, 2.5), (0.5, 2.5), (6.5, 0.75), (7, 0.75)]
fig = Figure(; size=(1800, 950))
for (k, (name, img, q)) ∈ enumerate((("temperature", joinpath(@__DIR__, "ref", "nag_fig20.png"), :T), ("plastic strain", joinpath(@__DIR__, "ref", "nag_fig21.png"), :ϵp)))
    a0 = Axis(fig[k, 1]; aspect=DataAspect(), title="Yu et al. (2024) Fig $(19 + k): $name at 20 days (with pore water)")
    image!(a0, rotr90(load_png(joinpath(d, img)))); hidedecorations!(a0); hidespines!(a0)
    ax = Axis(fig[k, 2]; aspect=DataAspect(), limits=(0, 7, 0, 2.6), xlabel="x [m]", ylabel="z [m]",
              title="PFEMlasm, no pore water: $name at t = $(round(F.progress.t, digits=2)) s (days)")
    pl = plot_field!(ax, F, q; edges=false)
    lines!(ax, top; color=:gray, linestyle=:dash)
    linesegments!(ax, isoline(F.mesh.x[1:F.mesh.nv], F.mesh.e2n, F.unknowns.T.T); color=:black, linewidth=2)
    Colorbar(fig[k, 3], pl; label=q === :T ? "T [K]" : "ϵp")
end
save(joinpath(d, "out", "slump_compare_h$h.png"), fig)
