# Figures of hidano_slope.jl's snapshots: the degree of saturation (as Hidano et al.'s Fig 13) and the accumulated plastic
# strain (Fig 18B) on the deformed mesh. Usage: julia --project=../env hidano_plot.jl hidano_<tag>.jls
using PFEMlasm, StaticArrays, Serialization, CairoMakie

file  = ARGS[1]
snaps = deserialize(file)
ret   = VanGenuchten(; pref=1 / 0.28e-3, λ=1 - 1 / 12.898, Smin=0.02, Smax=1.0)
want  = [300, 600, 1200, 1800, 2400, 2700, 2940]
picks = length(snaps) ≤ 4 ? snaps : [snaps[argmin(abs.([s.t for s ∈ snaps] .- w))] for w ∈ want if minimum(abs.([s.t for s ∈ snaps] .- w)) < 30]
fig   = Figure(size=(1900, 260 * length(picks)))
for (r, s) ∈ enumerate(picks)
    xy  = [Point2f(x[1], x[2]) for x ∈ s.x[1:s.nv]]
    tri = permutedims(s.e2n[1:3, :])
    Sw  = saturation.(Ref(ret), s.pw[1:s.nv])
    a1  = Axis(fig[r, 1]; aspect=DataAspect(), title="t = $(round(Int, s.t)) s: degree of saturation",
               limits=((0, 0.6), (0, 0.34)))
    m1  = mesh!(a1, xy, tri; color=Sw, colormap=:Blues, colorrange=(0, 1))
    Colorbar(fig[r, 2], m1)
    a2  = Axis(fig[r, 3]; aspect=DataAspect(), title="accumulated plastic strain", limits=((0, 0.6), (0, 0.34)))
    ep  = [sum(s.ϵp[:, e]) / size(s.ϵp, 1) for e ∈ axes(s.e2n, 2)]
    pts = [xy[s.e2n[a, e]] for e ∈ axes(s.e2n, 2) for a ∈ 1:3]
    m2  = mesh!(a2, pts, permutedims(reshape(1:3length(ep), 3, :)); color=repeat(ep, inner=3),
                colormap=:inferno, colorrange=(0, max(maximum(ep), 1e-3)))
    Colorbar(fig[r, 4], m2)
    a3  = Axis(fig[r, 5]; aspect=DataAspect(), title="displacement [mm] since the inflow began", limits=((0, 0.6), (0, 0.34)))
    m3  = mesh!(a3, xy, tri; color=[1e3 * hypot(u...) for u ∈ s.u[1:s.nv]], colormap=:viridis)
    Colorbar(fig[r, 6], m3)
end
save(replace(file, ".jls" => ".png"), fig)
