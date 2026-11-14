# Moved from dump/duretz/plots.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Figures for Test 1 (Duretz et al. 2018) from run.jl's files: the mean √J₂ and plastic strain against the box strain
# (their Fig 3a, b), the total strain εII (log₁₀, from the displacements, linear per triangle on its vertices) at three
# box strains (their Fig 4, which plots the accumulated strain: the same for this monotonic loading), the pressure,
# and the shear bands' angle to the compression axis (x), fitted to the most strained points (Coulomb: π/4 − (φ+ψ)/4 = 35°).
using JLD2, CairoMakie, StaticArrays, LinearAlgebra, Statistics
const L, H, G, C, φ = 4000.0, 2000.0, 1.0e10, 3.0e7, 30π / 180
tags = filter(t -> isfile(joinpath(@__DIR__, "out", "duretz_$t.jld2")), ["h40_T6straight", "h25_T6straight"])
D = Dict(t => load(joinpath(@__DIR__, "out", "duretz_$t.jld2")) for t ∈ tags)
function strain_II(s)                                        # per triangle: centroid, εII of the total displacement
    c, e = SVector{2,Float64}[], Float64[]
    for k ∈ axes(s.e2n, 2)
        v  = s.e2n[:, k]
        X  = [s.x[i] - s.u[i] for i ∈ v]
        A  = hcat(X[2] - X[1], X[3] - X[1])
        Gu = hcat(s.u[v[2]] - s.u[v[1]], s.u[v[3]] - s.u[v[1]]) / A   # ∇u (rows: u components)
        ε  = (Gu + Gu') / 2
        m  = (ε[1, 1] + ε[2, 2]) / 3                            # ε_zz = 0, plane strain
        push!(c, sum(s.x[i] for i ∈ v) / 3)
        push!(e, sqrt(((ε[1, 1] - m)^2 + (ε[2, 2] - m)^2 + m^2) / 2 + ε[1, 2]^2))
    end
    return c, e
end
function band_angle(s)                                       # the most strained 2% of points at least 300 m from the centre
    c, e = strain_II(s)
    far  = [norm(x - SVector(L / 2, H / 2)) > 300 for x ∈ c]
    thr  = quantile(e[far], 0.98)
    sel  = far .& (e .≥ thr)
    θ    = [atand(abs(x[2] - H / 2), abs(x[1] - L / 2)) for x ∈ c[sel]]
    return median(θ), count(sel)
end
fig = Figure(; size=(1800, 1500))
a1 = Axis(fig[1, 1:2]; xlabel="box strain ε [×10⁻³]", ylabel="mean √J₂ [MPa]", title="mean stress (their Fig 3a: plateau ≈ 26 MPa from ε ≈ 1.3e-3)")
a2 = Axis(fig[1, 3]; xlabel="box strain ε [×10⁻³]", ylabel="log₁₀ mean ϵp", title="mean plastic strain (their Fig 3b: from ε ≈ 0.65e-3, ≈ 10⁻³·⁴ at the end)", limits=(nothing, (-10, -2)))
lines!(a1, [0, 1.3], [0, 2G * 1.3e-3 / 1e6]; color=:gray, linestyle=:dot, label="2Gε")
hlines!(a1, [C * cos(φ) / 1e6]; color=:gray, linestyle=:dash, label="C cos φ")
for (t, col) ∈ zip(tags, (:darkorange, :purple))
    s = D[t]["series"]
    n = size(D[t]["series"].σ)
    scatterlines!(a1, s.ε .* 1e3, s.σ ./ 1e6; color=col, label=t, markersize=6)
    ok = s.ϵp .> 0
    scatterlines!(a2, s.ε[ok] .* 1e3, log10.(s.ϵp[ok]); color=col, label=t, markersize=6)
end
axislegend(a1; position=:rb); axislegend(a2; position=:rb)
t = last(filter(t -> length(D[t]["snaps"]) == 3, tags))
snaps = D[t]["snaps"]
ks = sort(collect(keys(snaps)))
for (j, k) ∈ enumerate(ks)
    s = snaps[k]
    c, e = strain_II(s)
    ax = Axis(fig[2, j]; aspect=DataAspect(), title="$t: log₁₀ εII at ε = $(round(k * 5e-5 * 1e3, digits=2))e-3", xlabel="x [km]", ylabel="y [km]")
    sc = scatter!(ax, first.(c) ./ 1e3, last.(c) ./ 1e3; color=log10.(e), colorrange=(-3, -2.4), colormap=:jet, markersize=4)
    j == 2 && Colorbar(fig[3, j], sc; label="log₁₀ εII (their Fig 4's scale)", vertical=false, width=Relative(0.8))
    θ, n = band_angle(s)
    println("$t ε = $(k * 5e-5): band angle to x (median of $n points) = $(round(θ, digits=1))°")
end
s = snaps[last(ks)]
ax = Axis(fig[4, 1]; aspect=DataAspect(), title="$t: pressure P at ε = $(round(last(ks) * 5e-5 * 1e3, digits=2))e-3 [MPa]", xlabel="x [km]", ylabel="y [km]")
sc = scatter!(ax, first.(s.xq) ./ 1e3, last.(s.xq) ./ 1e3; color=s.p ./ 1e6, colormap=:balance, colorrange=(-8, 8), markersize=3)
Colorbar(fig[5, 1], sc; label="P [MPa]", vertical=false, width=Relative(0.8))
ax = Axis(fig[4, 2]; aspect=DataAspect(), title="plastic strain ϵp (log₁₀)", xlabel="x [km]", ylabel="y [km]")
sc = scatter!(ax, first.(s.xq) ./ 1e3, last.(s.xq) ./ 1e3; color=log10.(max.(s.ϵp, 1e-6)), colorrange=(-5, -2), colormap=:inferno, markersize=3)
Colorbar(fig[5, 2], sc; label="log₁₀ ϵp", vertical=false, width=Relative(0.8))
save(joinpath(@__DIR__, "out", "duretz_test1.png"), fig)
for t ∈ tags
    s = D[t]["series"]
    println("$t: σ̄ at the end $(round(s.σ[end] / 1e6, digits=2)) MPa, ϵ̄p $(round(s.ϵp[end], sigdigits=3)); DR iterations $(sum(s.it)), wall $(round(sum(s.wall), digits=0)) s")
end
