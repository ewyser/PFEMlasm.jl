# Moved from dump/hydro/darcy_check.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Step 1 checks: the P1 functions from the element's basis; 1D pore-pressure diffusion out of a column through its
# drained top against the series solution; a hydrostatic steady state under gravity.
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "common", "results.jl"))
const P = PFEMlasm
# (a) P1 weights: partition of unity and the corner linear functions reproduced at the quadrature points
xv, tri = rectangle_triangles((2.0, 1.0), (2, 1))
for el ∈ (T3Element(), T6Element(), T7Element())
    m   = TriMesh(xv, tri; element=el)
    geo = FiniteElements(m)
    NN  = size(m.e2n, 1)
    W   = p1_weights(Val(NN), Float64)
    ip  = P.quadrature_rule(el, Float64)
    err = maximum(abs(sum(W * geo.N[q]) - 1) for q ∈ eachindex(geo.N))
    lin = maximum(maximum(abs.(W * geo.N[q] - SVector(1 - ip.ξ[q] - ip.η[q], ip.ξ[q], ip.η[q]))) for q ∈ eachindex(geo.N))
    println(typeof(el), ": |ΣN̂ − 1| = ", err, ", |N̂ − L| = ", lin)
end
# (b) diffusion: H = 10 m, p0 = 10 kPa, n = 0.3, k = 1e-4 m/s, Kw = 1e7 Pa: c = k Kw/(n ρw g₀)
H, p0, n, k, Kw = 10.0, 1.0e4, 0.3, 1.0e-4, 1.0e7
c = k * Kw / (n * 1000.0 * 9.81)
series(ζ, T) = sum(2p0 / M * sin(M * ζ / H) * exp(-M^2 * T) for M ∈ (π * (2m + 1) / 2 for m ∈ 0:400))
fig = Figure(; size=(1300, 520))
ax = Axis(fig[1, 1]; xlabel="pw / p0", ylabel="z [m]", title="diffusion out of a drained top: series (lines), T6 (points)")
for (nz, el, mk) ∈ ((10, T6Element(), :circle), (20, T6Element(), :rect), (20, T7Element(), :utriangle))
    m  = TriMesh(rectangle_triangles((1.0, H), (1, nz))...; element=el)
    C  = Continuum(; space=Space(; groups=[Group("top", Block([-1e3, H], [1e3, H]))]),
                   material=Material(; skeleton=Skeleton(; n, hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw)), fields=Fields(; pw=p0))   # rigid
    E  = Evolution([Period(; duration=0.5H^2 / c, conditions=Conditions(; G=0.0, groups=[GroupCondition("top", Drained())]))])   # no gravity
    B  = discretize(C, m)
    Ts = [0.05, 0.2, 0.5]
    snaps = Dict{Float64,Vector{Float64}}()
    its = only(solve!(B, sequence(E; steps=[TimeSteps(0.002H^2 / c)]);
                      after=(B, s) -> for T ∈ Ts; abs(B.progress.t - T * H^2 / c) < 1e-6 * H^2 / c && (snaps[T] = copy(B.unknowns.pw.pw)); end)).iterations
    z = getindex.(m.x[1:m.nv], 2)
    for T ∈ Ts
        e = maximum(abs.(snaps[T] .- series.(H .- z, T))) / p0
        println("$(typeof(el)) nz = $nz, T = $T: max |pw − series|/p0 = $(round(e, sigdigits=3)), DR iterations per step ≈ $(round(Int, sum(its)/length(its)))")
        nz == 20 && el isa T6Element && scatter!(ax, snaps[T] ./ p0, z; marker=mk, label="T = $T")
        nz == 20 && el isa T6Element && record_result(@__DIR__, "darcy_check"; Symbol("series_T", round(Int, 100T)) => e)
    end
end
zz = range(0, H, 100)
for T ∈ (0.05, 0.2, 0.5)
    lines!(ax, series.(H .- zz, T) ./ p0, zz; color=:black)
end
axislegend(ax; position=:lb)
# (c) hydrostatic: gravity, top drained, incompressible fluid: one step is the steady state
m  = TriMesh(rectangle_triangles((1.0, H), (1, 10))...; element=T6Element())
d  = Continuum(; space=Space(; groups=[Group("top", Block([-1e3, H], [1e3, H]))]),
               material=Material(; skeleton=Skeleton(; n, hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw=Inf)), fields=Fields(; pw=x -> 0.0))
B  = discretize(d, m)                                   # rigid, under gravity (9.81)
solve!(B, sequence(Evolution([Period(; duration=1.0, conditions=Conditions(; groups=[GroupCondition("top", Drained())]))]); steps=[TimeSteps(1.0)]))
pw = B.unknowns.pw.pw
z  = getindex.(m.x[1:m.nv], 2)
println("hydrostatic: max |pw − ρw g (H − z)| = ", maximum(abs.(pw .- 1000 * 9.81 .* (H .- z))), " Pa (of ", 1000 * 9.81 * H, ")")
record_result(@__DIR__, "darcy_check"; hydrostatic=maximum(abs.(pw .- 1000 * 9.81 .* (H .- z))) / (1000 * 9.81 * H))
ax2 = Axis(fig[1, 2]; xlabel="pw [kPa]", ylabel="z [m]", title="hydrostatic steady state (T6, 10 elements)")
scatter!(ax2, pw ./ 1e3, z); lines!(ax2, 9.81 .* (H .- zz), zz; color=:black)
save(joinpath(@__DIR__, "out", "darcy_check.png"), fig)
