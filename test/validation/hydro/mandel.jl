# Mandel's problem (Verruijt 2015, §3.2.1): a strip 2a wide, drained at its sides, loaded at t = 0 by a rigid,
# frictionless plate, plane strain, incompressible constituents; the pore pressure at the centre first rises above its
# initial value q/2 (the Mandel–Cryer effect). The quarter x ∈ [0, a], z ∈ [0, h] (a = 1 m, h = 0.5 m), symmetry
# rollers at x = 0 and z = 0 (impermeable), the side x = a free and drained, the top impermeable; E = 10 MPa, ν = 0.1
# (Verruijt's Fig 3.3), n = 0.3, k = 1e-5 m/s, q = 10 kPa; T7 elements.
#
# The plate is driven by its settlement: the top's vertical displacement held at h ε_zz(t), Mandel's (`mandel_strain`,
# `verruijt.jl`), its horizontal one free, through a `displacement` group following the period's `History`. The
# problem's solution under that settlement is Mandel's (the same boundary values), so the pore pressure is compared
# with Eq 3.36 at c t/a² = 0.01, 0.1, 0.5, 1 (the times of Fig 3.3) at every vertex (it does not depend on z).
#
#     julia -t 4 --project=test/validation test/validation/hydro/mandel.jl [nx = 20]
mkpath(joinpath(@__DIR__, "out"))
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "common", "results.jl"))
include(joinpath(@__DIR__, "verruijt.jl"))
a, h, q, E, ν, n, k = 1.0, 0.5, 1.0e4, 1.0e7, 0.1, 0.3, 1.0e-5
nx = parse(Int, get(ARGS, 1, "20"))
nz = nx ÷ 2
K, G = get_elastic_moduli(E, ν)
c  = k * (K + 4G / 3) / (1000 * 9.81)                          # Eq 3.13
ta = a^2 / c
εu = -q / (4G)                                                 # the plate's strain at t = 0⁺ (undrained)
εz(t) = mandel_strain(t; a, c, ν, G, q)
println("Mandel: ε_zz(0⁺)/εu = $(round(εz(1.0e-7ta) / εu, digits=5)), drained/(−q(1 − ν²)/E) = ",
        "$(round(εz(50ta) / (-q * (1 - ν^2) / E), digits=5))")
# the series against Talbot's inversion of its transform (Eq 3.32), which also checks the coefficient (see `mandel`)
tal = maximum(abs(mandel(x, T * ta; a, c, ν) - talbot(s -> mandel_laplace(x, s; a, c, ν), T * ta))
              for x ∈ 0:0.1:1, T ∈ (0.01, 0.1, 0.5, 1.0))
println("Mandel: max |series − Talbot| = $(round(tal, sigdigits=3)) p0")

mesh  = TriMesh(rectangle_triangles((a, h), (nx, nz))...; element=T7Element())
plate = Block([-1e3, h], [1e3, h])
conds = Conditions(; G=0.0, sides=["left" => Roller(), "bottom" => Roller(), "right" => Drained()],
                  groups=[GroupCondition("plate", Displacement(; uz=h * εu)), GroupCondition("axis", Displacement(; ux=0.0))])
space = Space(; L=[a, h], groups=[Group("plate", plate), Group("axis", Spot([0.0, h]))])
# the history: undrained, then 50 steps a decade; each period's load the plate's settlement over its own time
schedule = ((1.0e-6, 1.0e-6), (1.0e-2, 2.0e-4), (0.1, 2.0e-3), (1.0, 2.0e-2))   # (end, step) in c t/a²
starts   = [0.0; [Tend for (Tend, _) ∈ schedule[1:end-1]]]
periods  = Period[]
for ((Tend, dT), T0) ∈ zip(schedule, starts)
    span = (Tend - T0) * ta
    ts   = range(0, span, round(Int, (Tend - T0) / dT) * 4 + 1)
    load = History(ts, [T0 == 0 && s == 0 ? 0.0 : εz(T0 * ta + s) / εu for s ∈ ts])   # the plate's settlement
    push!(periods, Period(; duration=span, loading=load, conditions=isempty(periods) ? conds : nothing))
end
C     = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs=2000.0, n, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw=Inf)),
                  fields=Fields(; u=0, pw=x -> 0.0))
B     = discretize(C, mesh)
S     = sequence(Evolution(periods); steps=[TimeSteps(dT * ta) for (_, dT) ∈ schedule])
x     = getindex.(B.mesh.x[1:B.mesh.nv], 1)
z0    = getindex.(B.mesh.x[1:B.mesh.nv], 2)
itop  = findall(abs.(z0 .- h) .< 1e-9)
Tsnap = [0.01, 0.1, 0.5, 1.0]
snaps = Dict{Float64,Tuple{Float64,Vector{Float64}}}()
plate_err = 0.0
j, tj = 0, 0.0                                                   # the period being solved, and its start's time
solve!(B, S; after=(B, s) -> begin
           s.step == 0 && (global j += 1; global tj = B.progress.t; return)
           T0 = starts[j]
           dT = schedule[j][2]
           T  = T0 + (B.progress.t - tj) / ta
           global plate_err = max(plate_err, maximum(abs(B.unknowns.u.u[i][2] - h * εz(T * ta)) for i ∈ itop) / abs(h * εu))
           for Ts ∈ Tsnap
               (!haskey(snaps, Ts) && abs(T - Ts) < 1e-9 + 0.5dT) && (snaps[Ts] = (T * ta, copy(B.unknowns.pw.pw)))
           end
       end)
println("the plate's settlement against h ε_zz(t): max error $(round(plate_err, sigdigits=3)) of its undrained value")

p0  = q / 2
fig = Figure(; size=(760, 560))
ax  = Axis(fig[1, 1]; xlabel="x / a", ylabel="pw / p0", title="Mandel, ν = $ν, $nx × $nz T7 (lines: Eq 3.36)")
xx  = range(0, a, 200)
for Ts ∈ Tsnap
    t, p = snaps[Ts]
    lines!(ax, xx ./ a, mandel.(xx, t; a, c, ν); color=:black)
    scatter!(ax, x ./ a, p ./ p0; markersize=5, label="c t/a² = $Ts")
    e = maximum(abs.(p ./ p0 .- mandel.(x, t; a, c, ν)))
    println("c t/a² = $Ts: max |pw − series|/p0 = $(round(e, sigdigits=3)); at the centre $(round(maximum(p[x .< 1e-9]) / p0, digits=4)) ",
            "(series $(round(mandel(0.0, t; a, c, ν), digits=4)))")
    record_result(@__DIR__, "mandel"; Symbol("T", round(Int, 100Ts)) => e)
end
hlines!(ax, [1.0]; color=:gray, linestyle=:dash)
axislegend(ax; position=:lb)
record_result(@__DIR__, "mandel"; talbot=tal, plate=plate_err)
save(joinpath(@__DIR__, "out", "mandel_nx$nx.png"), fig)
