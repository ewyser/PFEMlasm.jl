# Moved from dump/hydro/terzaghi_fig.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Terzaghi's consolidation (step 2): column 1 × 10 m, T7 (u P2+, total pressure P1disc, pore pressure P1), E = 10 MPa,
# ν = 0 (M = E), n = 0.3, k = 1e-5 m/s, incompressible fluid; q = 10 kPa on the drained top at t = 0⁺ (an undrained
# step), base fixed and impermeable, sides rollers. Isochrones and settlement against the series solution; the time
# step grows (0.0005, 0.002, 0.01 in T).
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "common", "results.jl"))
H, q, E, ν, n, k, Kw = 10.0, 1.0e4, 1.0e7, 0.0, 0.3, 1.0e-5, Inf
nz = parse(Int, get(ARGS, 1, "20"))
K, G = get_elastic_moduli(E, ν); M = K + 4G / 3
cv = k / (1000 * 9.81) / (1 / M)
Ms = [π * (2j + 1) / 2 for j ∈ 0:600]
series(ζ, T) = sum(2q / m * sin(m * ζ / H) * exp(-m^2 * T) for m ∈ Ms)
degree(T) = 1 - sum(2 / m^2 * exp(-m^2 * T) for m ∈ Ms)
mesh = TriMesh(rectangle_triangles((1.0, H), (1, nz))...; element=T7Element())
top  = Block([-1e3, H], [1e3, H])
conds = Conditions(; G=0.0, sides=["left" => Roller(), "right" => Roller(), "bottom" => Roller()],
                   groups=[GroupCondition("load", Traction(; tz=-q)), GroupCondition("drain", Drained())])   # q on the top edge, consistent nodal forces
space = Space(; L=[1.0, Inf], groups=[Group("load", top), Group("drain", top)])
schedule = ((1.0e-4, 1.0e-4), (0.02, 5.0e-4), (0.2, 2.0e-3), (1.0, 1.0e-2))   # (end, step) in T: the step grows
starts   = [0.0; [Tend for (Tend, _) ∈ schedule[1:end-1]]]
history = Evolution([Period(; duration=(Tend - T0) * H^2 / cv, conditions=j == 1 ? conds : nothing)
                     for (j, ((Tend, _), T0)) ∈ enumerate(zip(schedule, starts))])
C = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs=2000.0, n, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw)),
              fields=Fields(; u=0, pw=x -> 0.0))
B = discretize(C, mesh)
S = sequence(history; steps=[TimeSteps(dT * H^2 / cv) for (_, dT) ∈ schedule])
# the pore pressure is the body's, B.unknowns.pw.pw (zero at first)
z  = getindex.(B.mesh.x[1:B.mesh.nv], 2)
itop = argmax(z)
Tsnap = [0.01, 0.05, 0.2, 0.5, 1.0]
snaps = Dict{Float64,Tuple{Float64,Vector{Float64}}}()
Tser, sser, its_all = Float64[], Float64[], Int[]
j, tj = 0, 0.0                                                  # the period being solved, and its start's time
results = solve!(B, S; after=(B, s) -> begin
                             s.step == 0 && (global j += 1; global tj = B.progress.t; return)
                             dT = schedule[j][2]
                             T  = starts[j] + (B.progress.t - tj) * cv / H^2
                             push!(Tser, T); push!(sser, -B.unknowns.u.u[itop][2])
                             for Ts ∈ Tsnap
                                 (!haskey(snaps, Ts) && abs(T - Ts) < 1e-9 + 0.5dT) && (snaps[Ts] = (T, copy(B.unknowns.pw.pw)))
                             end
                         end)
for r ∈ results
    append!(its_all, r.iterations)
end
fig = Figure(; size=(1400, 560))
ax = Axis(fig[1, 1]; xlabel="pw / q", ylabel="z [m]", title="Terzaghi, $nz T7 elements: isochrones (lines: series)")
zz = range(0, H, 200)
for Ts ∈ Tsnap
    T, p = snaps[Ts]
    lines!(ax, series.(H .- zz, T) ./ q, zz; color=:black)
    scatter!(ax, p ./ q, z; label="T = $(round(T, sigdigits=3))", markersize=7)
    println("T = $(round(T, sigdigits=4)): max |pw − series|/q = $(round(maximum(abs.(p .- series.(H .- z, T))) / q, sigdigits=3))")
    record_result(@__DIR__, "terzaghi"; Symbol("isochrone_T", round(Int, 100Ts)) => maximum(abs.(p .- series.(H .- z, T))) / q)
end
axislegend(ax; position=:lb)
ax2 = Axis(fig[1, 2]; xlabel="T = cv t / H²", ylabel="settlement / (qH/M)", xscale=log10, title="settlement (line: degree of consolidation U)")
Tl = 10 .^ range(-4, 0, 200)
lines!(ax2, Tl, degree.(Tl); color=:black)
scatter!(ax2, Tser, sser ./ (q * H / M); markersize=5, color=:darkorange)
save(joinpath(@__DIR__, "out", "terzaghi_nz$nz.png"), fig)
e = maximum(abs.(sser ./ (q * H / M) .- degree.(Tser))[Tser .> 0.01])
println("settlement: max |s/(qH/M) − U| for T > 0.01 = $(round(e, sigdigits=3)); final $(round(sser[end], sigdigits=5)) m (U(1)·qH/M = $(round(degree(1.0) * q * H / M, sigdigits=5)))")
record_result(@__DIR__, "terzaghi"; settlement=e)
println("steps $(length(its_all)), DR iterations mean $(round(Int, sum(its_all) / length(its_all))), max $(maximum(its_all))")
