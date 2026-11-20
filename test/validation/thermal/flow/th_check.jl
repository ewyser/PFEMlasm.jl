# Moved from dump/th/th_check.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# The thermo-hydraulic step's exact checks (a period solving T and pw): (a) no ice, no flow: the temperature as the heat
# alone gives it;
# (b) unfrozen soil, uniform flow from a held inlet pressure: pw linear, q = K Δp/(ρw g₀ L), and a heated inlet's front
# advected and diffused, against Ogata & Banks's (1961) solution of 1D advection–diffusion, first order in Δt.
# julia -t 4 --project=.. th_check.jl
using PFEMlasm, StaticArrays, SpecialFunctions, CairoMakie
include(joinpath(@__DIR__, "..", "..", "common", "results.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "period.jl"))
d = @__DIR__
L, H = 1.0, 0.05
n, Cs, κs, K = 0.37, 2650 * 835.0, 9.0, 7.11e-4
mk(nx) = TriMesh(rectangle_triangles((L, H), (nx, 1))...; element=T3Element())
# (a)
m  = mk(40)
ends = Space(; groups=[Group("left", Block([0.0, -1e3], [0.0, 1e3])), Group("right", Block([L, -1e3], [L, 1e3]))])
th = [GroupCondition("left", HeldTemperature(; T=1.0))]
sk = Skeleton(; n, ρs=2650.0, thermal=ThermalSkeleton(; cs=835.0, κs), hydraulic=HydraulicSkeleton(; k=K))                                # ρs·cs = Cs
wet(water) = Material(; skeleton=sk, water)
Ba = mesh_discretum(m, Continuum(; space=ends, material=wet(Water(; Kw=1e8)), fields=rest((:T,))), Conditions(; G=0.0, groups=th))   # rigid, a horizontal strip
Bb = mesh_discretum(m, Continuum(; space=ends, material=wet(Water(; Kw=1e8)), fields=rest((:T, :pw))), Conditions(; G=0.0, groups=th))
solve_period!(Ba, (:T,), "quasi-static"; duration=2e4, Δt=1e3)
solve_period!(Bb, (:T, :pw), "quasi-static"; duration=2e4, Δt=1e3)
Ta, Tb = Ba.unknowns.T.T, Bb.unknowns.T.T
println("(a) no flow: max |T(T + H) − T(T)| = ", maximum(abs.(Ta .- Tb)), " K")
record_result(d, "th_check"; no_flow=maximum(abs.(Ta .- Tb)))
# (b) the inlet at 2648.7 Pa (9 % over 3 m, Interfrost's Case 3 gradient, here over L): q = K Δp/(ρw g₀ L)
p1  = 2648.7
q   = K * p1 / (1000 * 9.81 * L)
Cm  = (1 - n) * Cs + n * 1000 * 4200.0
κm  = (1 - n) * κs + n * 0.6
u, D = 1000 * 4200.0 * q / Cm, κm / Cm
ob(x, t) = (erfc((x - u * t) / (2sqrt(D * t))) + exp(u * x / D) * erfc((x + u * t) / (2sqrt(D * t)))) / 2
tend = 0.4 * L / u
println("(b) q = $(round(q, sigdigits=4)) m/s, front speed $(round(u, sigdigits=4)) m/s, Péclet uL/D = $(round(u * L / D, sigdigits=3)), t = $(round(tend)) s")
fig = Figure(; size=(1200, 450))
ax  = Axis(fig[1, 1]; xlabel="x [m]", ylabel="T [K]", title="(b) advected front: Ogata–Banks (line), T + H (points)")
axe = Axis(fig[1, 2]; xlabel="Δt [s]", ylabel="max |T − exact| [K]", xscale=log10, yscale=log10, title="(b) error against Δt (nx = 400)")
xs = range(0, L, 300)
lines!(ax, xs, ob.(xs, tend); color=:black)
dts, errs = Float64[], Float64[]
for (nx, nt) ∈ ((400, 50), (400, 100), (400, 200), (400, 400))
    m  = mk(nx)
    th = [GroupCondition("left", HeldTemperature(; T=1.0))]
    hy = [GroupCondition("right", Drained()), GroupCondition("left", HeldPressure(; p=p1))]
    B  = mesh_discretum(m, Continuum(; space=ends, material=wet(Water(; Kw=1e8, cw=4200.0)), fields=rest((:T, :pw))), Conditions(; G=0.0, groups=[th; hy]))
    its = solve_period!(B, (:T, :pw), "quasi-static"; duration=tend, Δt=tend / nt).iterations
    T, pw = B.unknowns.T.T, B.unknowns.pw.pw
    x = getindex.(m.x[1:m.nv], 1)
    ep = maximum(abs.(pw .- p1 .* (1 .- x ./ L)))
    e  = maximum(abs.(T .- ob.(x, tend)))
    push!(dts, tend / nt); push!(errs, e)
    println("nx = $nx, $nt steps: max |pw − linear| = $(round(ep, sigdigits=3)) Pa, max |T − exact| = $(round(e, sigdigits=3)) K, DR its/step ≈ $(round(Int, sum(its) / length(its)))")
    nt == 400 && record_result(d, "th_check"; ogata_banks=e, pw_linear=ep / p1)
    nt == 400 && scatter!(ax, x[1:4:end], T[1:4:end]; markersize=5)
end
record_result(d, "th_check"; dt_order=log2(errs[1] / errs[end]) / 3)
scatterlines!(axe, dts, errs); lines!(axe, dts, errs[1] .* dts ./ dts[1]; color=:gray, linestyle=:dash, label="first order")
axislegend(axe; position=:lt)
save(joinpath(d, "out", "th_check.png"), fig)
println("saved th_check.png")
