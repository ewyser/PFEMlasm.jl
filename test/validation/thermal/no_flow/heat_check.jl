# Moved from dump/thermal/heat_check.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Thermal step 1 checks on a rigid body (a period solving the temperature alone): (a) conduction from a held face against the series solution, the error's
# order in Δt; (b) the steady state with a convective face (linear profile, exact); (c) the energy balance with latent
# heat: the heat taken up equals the heat in through convective faces, step by step.
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "..", "common", "results.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "period.jl"))
const P = PFEMlasm

# (a) H = 1 m, κ = 2 W/(m K), C = 2e6 J/(m³ K): D = 1e-6 m²/s; T = 0, the top held at 1 K
H, κ, C = 1.0, 2.0, 2.0e6
D = κ / C
series(ζ, τ) = sum(2 / M * sin(M * ζ / H) * exp(-M^2 * τ) for M ∈ (π * (2j + 1) / 2 for j ∈ 0:400))   # (T1 − T)/T1
fig = Figure(; size=(1500, 480))
ax  = Axis(fig[1, 1]; xlabel="T [K]", ylabel="z [m]", title="(a) conduction from a held top: series (lines), T6 nz = 20 (points)")
τs  = [0.02, 0.1, 0.3]
for (nz, el) ∈ ((10, T6Element()), (20, T6Element()), (20, T7Element()), (20, T3Element()))
    m  = TriMesh(rectangle_triangles((0.1, H), (1, nz))...; element=el)
    top = target("top", Block([-1e3, H], [1e3, H]), HeldTemperature(; T=1.0))
    th = continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ), fields=(:T,), conditions=Conditions(; groups=[top.condition])); groups=[top])
    B  = mesh_discretum(m, th)                                                  # rigid: no mechanics
    snaps = Dict{Float64,Vector{Float64}}()
    its = solve_period!(B, (:T,), "quasi-static"; duration=0.3H^2 / D, Δt=0.002H^2 / D,
                       after=(B, s) -> for τ ∈ τs; abs(s.t - τ * H^2 / D) < 1e-6 * H^2 / D && (snaps[τ] = copy(B.thermal.T)); end).iterations
    z = getindex.(m.x[1:m.nv], 2)
    for τ ∈ τs
        e = maximum(abs.(snaps[τ] .- (1 .- series.(H .- z, τ))))
        println("$(typeof(el)) nz = $nz, τ = $τ: max |T − series| = $(round(e, sigdigits=3)) K; DR iterations per step ≈ $(round(Int, sum(its) / length(its)))")
        nz == 20 && el isa T6Element && scatter!(ax, snaps[τ], z; label="τ = $τ")
        nz == 20 && el isa T6Element && record_result(@__DIR__, "heat_check"; Symbol("series_tau", round(Int, 100τ)) => e)
    end
end
zz = range(0, H, 100)
for τ ∈ τs
    lines!(ax, 1 .- series.(H .- zz, τ), zz; color=:black)
end
axislegend(ax; position=:lt)
axdt = Axis(fig[1, 2]; xlabel="Δt H⁻²D", ylabel="max |T − series| at τ = 0.1 [K]", xscale=log10, yscale=log10,
            title="(a) error against Δt (T6, nz = 40)")
m  = TriMesh(rectangle_triangles((0.1, H), (1, 40))...; element=T6Element())
z  = getindex.(m.x[1:m.nv], 2)
dts, errs = Float64[], Float64[]
for dτ ∈ (0.01, 0.005, 0.0025, 0.00125)
    top = target("top", Block([-1e3, H], [1e3, H]), HeldTemperature(; T=1.0))
    th = continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ), fields=(:T,), conditions=Conditions(; groups=[top.condition])); groups=[top])
    B  = mesh_discretum(m, th)
    solve_period!(B, (:T,), "quasi-static"; duration=0.1H^2 / D, Δt=dτ * H^2 / D)
    T  = B.thermal.T
    push!(dts, dτ); push!(errs, maximum(abs.(T .- (1 .- series.(H .- z, 0.1)))))
    println("Δτ = $dτ: error $(round(errs[end], sigdigits=3))")
end
record_result(@__DIR__, "heat_check"; dt_order=log2(errs[1] / errs[end]) / 3)
scatterlines!(axdt, dts, errs); lines!(axdt, dts, errs[1] .* dts ./ dts[1]; color=:gray, linestyle=:dash, label="first order")
axislegend(axdt; position=:lt)

# (b) steady state: the bottom held at 0 K, the top convective (h = 10, Ta = 1 K): T = Ta h z/(κ + h H)
hc, Ta = 10.0, 1.0
m  = TriMesh(rectangle_triangles((0.1, H), (1, 10))...; element=T6Element())
base, conv = target("base", Block([-1e3, 0.0], [1e3, 0.0]), HeldTemperature(; T=0.0)), target("top", Block([-1e3, H], [1e3, H]), Convection(; h=hc, Ta))
th = continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ), fields=(:T,), conditions=Conditions(; groups=[base.condition, conv.condition])); groups=[base, conv])
B  = mesh_discretum(m, th)
its = solve_period!(B, (:T,), "quasi-static"; duration=1.0e12, Δt=1.0e12).iterations
T  = B.thermal.T
z  = getindex.(m.x[1:m.nv], 2)
println("(b) steady convective top: max |T − exact| = ", maximum(abs.(T .- Ta * hc .* z ./ (κ + hc * H))), " K, ", its, " iterations")
record_result(@__DIR__, "heat_check"; steady=maximum(abs.(T .- Ta * hc .* z ./ (κ + hc * H))))
axb = Axis(fig[1, 3]; xlabel="T [K]", ylabel="z [m]", title="(b) steady state, convective top (exact: line)")
scatter!(axb, T, z); lines!(axb, Ta * hc .* zz ./ (κ + hc * H), zz; color=:black)

# (c) energy: a 1 × 1 m frozen block (n = 0.37, the Interfrost curve), every side convective (h = 50, Ta = 278.15 K), from 268.15 K
m   = TriMesh(rectangle_triangles((1.0, 1.0), (8, 8))...; element=T6Element())
all_ = target("all", Block([-1e3, -1e3], [1e3, 1e3]), Convection(; h=50.0, Ta=278.15))
Pc  = continuum(Physics(; skeleton=Skeleton(; n=0.37, ρs=2650.0, cs=835.0, κs=9.0, freezing=ExponentialSFCC()), water=Water(; cw=4182.0),
                          ice=Ice(; ρc=920.0, κc=2.14), fields=(:T,), conditions=Conditions(; groups=[all_.condition])); groups=[all_],
                time=Time(; initial=Initial(; T=268.15)))                   # from 268.15 K
th  = thermal_points(Pc.space, Pc.physics, m)
geo = FiniteElements(m)
W   = p1_weights(Val(6), Float64)
Bc  = mesh_discretum(m, Pc)
T   = Bc.thermal.T
Δt  = 2000.0
ts, Es, Qs = Float64[0.0], Float64[0.0], Float64[0.0]
for k ∈ 1:60
    Tn = copy(T)
    solve_period!(Bc, (:T,), "quasi-static"; duration=Δt, Δt)
    E = heat_content(m, geo, th, T, Tn)
    Q = Δt * sum(th.h[k] * norm(m.x[a] - m.x[b]) * (th.Ta[k] - (T[a] + T[b]) / 2) for (k, (a, b)) ∈ enumerate(th.edges))
    push!(ts, k * Δt); push!(Es, Es[end] + E); push!(Qs, Qs[end] + Q)
end
println("(c) energy: heat taken up ", round(Es[end], sigdigits=6), " J/m, heat in ", round(Qs[end], sigdigits=6), " J/m, relative difference ",
        abs(Es[end] - Qs[end]) / abs(Qs[end]), "; T now in [", round(minimum(T), digits=3), ", ", round(maximum(T), digits=3), "] K")
record_result(@__DIR__, "heat_check"; energy=abs(Es[end] - Qs[end]) / abs(Qs[end]))
axc = Axis(fig[1, 4]; xlabel="t [h]", ylabel="energy [MJ/m]", title="(c) frozen block thawing: heat in (line), taken up (points)")
lines!(axc, ts ./ 3600, Qs ./ 1e6; color=:black); scatter!(axc, ts ./ 3600, Es ./ 1e6; markersize=6)
save(joinpath(@__DIR__, "out", "heat_check.png"), fig)
