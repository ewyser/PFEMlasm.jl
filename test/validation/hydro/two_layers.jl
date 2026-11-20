# Consolidation of two layers of different conductivity (Verruijt 2015, §2.6.1): a column 1 m wide, the upper layer
# h1 = 1 m, the lower h2 = 2 m, the same stiffness (E = 10 MPa, ν = 0: M = E), n = 0.3, incompressible fluid; a step
# load q = 10 kPa on the drained top at t = 0⁺ (an undrained first step), base fixed and impermeable, sides rollers. Two
# contrasts, k1/k2 = 100 and 1/100 (k = 1e-5 and 1e-7 m/s), as Verruijt's Figs 2.16–2.17 (1000:1 there); T7 elements,
# the interface on an element edge. Isochrones against the series (Eqs 2.240–2.241, `verruijt.jl`).
#
#     julia -t 4 --project=test/validation test/validation/hydro/two_layers.jl [nz = 30]
mkpath(joinpath(@__DIR__, "out"))
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "common", "results.jl"))
include(joinpath(@__DIR__, "verruijt.jl"))
h1, h2, q, E, ν, n = 1.0, 2.0, 1.0e4, 1.0e7, 0.0, 0.3
H  = h1 + h2
nz = parse(Int, get(ARGS, 1, "30"))
K, G = get_elastic_moduli(E, ν)
M  = K + 4G / 3
γw = 1000 * 9.81
fractions = [0.003, 0.03, 0.3]                                 # the snapshots, as fractions of the slower layer's time

# the run with conductivities k1 (upper), k2 (lower): the pore pressures at the snapshots, the vertices' heights
function run_layers(k1, k2)
    c1, c2 = k1 * M / γw, k2 * M / γw                          # Eq 2.207, S = 0, α = 1: c = k/(γw m_v), m_v = 1/M
    tslow  = max(h1^2 / c1, h2^2 / c2)
    mesh   = TriMesh(rectangle_triangles((1.0, H), (1, nz))...; element=T7Element())
    top    = Block([-1e3, H], [1e3, H])
    zones  = [Zone("lower", Block([-1e3, -1e3], [1e3, h2])), Zone("upper", Block([-1e3, h2], [1e3, 1e3]))]
    conds  = Conditions(; G=0.0, sides=["left" => Roller(), "right" => Roller(), "bottom" => Roller()],
                        groups=[GroupCondition("load", Traction(; tz=-q)), GroupCondition("drain", Drained())])
    space  = Space(; L=[1.0, Inf], zones, groups=[Group("load", top), Group("drain", top)])
    # the steps: one undrained step of 1e-6 tslow, then 50 steps per decade from 1e-3 tslow to the last snapshot
    periods = [(1.0e-6, 1.0e-6), (1.0e-3, 2.0e-5), (1.0e-2, 2.0e-4), (0.1, 2.0e-3), (0.3, 4.0e-3)]
    starts = [0.0; [Tend for (Tend, _) ∈ periods[1:end-1]]]
    history = Evolution([Period(; duration=(Tend - T0) * tslow, conditions=j == 1 ? conds : nothing)
                         for (j, ((Tend, _), T0)) ∈ enumerate(zip(periods, starts))])
    C      = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs=2000.0, n, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k=Dict("upper" => k1, "lower" => k2))), water=Water(; Kw=Inf)),
                       fields=Fields(; u=0, pw=x -> 0.0))
    B      = discretize(C, mesh)
    S      = sequence(history; steps=[TimeSteps(dT * tslow) for (_, dT) ∈ periods])
    snaps  = Dict{Float64,Tuple{Float64,Vector{Float64}}}()
    j, tj  = 0, 0.0                                                     # the period being solved, and its start's time
    solve!(B, S; after=(B, s) -> begin
               s.step == 0 && (j += 1; tj = B.progress.t; return)
               dT = periods[j][2]
               T  = starts[j] + (B.progress.t - tj) / tslow
               for f ∈ fractions
                   (!haskey(snaps, f) && abs(T - f) < 1e-9 + 0.5dT) && (snaps[f] = (T * tslow, copy(B.unknowns.pw.pw)))
               end
           end)
    z = getindex.(B.mesh.x[1:B.mesh.nv], 2)
    return (; snaps, z, c1, c2, tslow)
end

fig = Figure(; size=(1100, 560))
for (col, (k1, k2, name)) ∈ enumerate(((1.0e-5, 1.0e-7, "k1/k2 = 100"), (1.0e-7, 1.0e-5, "k1/k2 = 1/100")))
    r  = run_layers(k1, k2)
    ax = Axis(fig[1, col]; xlabel="pw / q", ylabel="z [m]", title="two layers, $name, $nz T7 (lines: series)")
    series = two_layers(; h1, h2, c1=r.c1, c2=r.c2, k1, k2)
    exact(z, t) = series(z - h2, t)
    zz = range(0, H, 301)
    worst = 0.0
    for f ∈ fractions
        t, p = r.snaps[f]
        lines!(ax, exact.(zz, t), zz; color=:black)
        scatter!(ax, p ./ q, r.z; markersize=6, label="t = $(round(f, sigdigits=2)) t_slow")
        e = maximum(abs.(p ./ q .- exact.(r.z, t)))
        worst = max(worst, e)
        println("$name, t = $f t_slow: max |pw − series|/q = $(round(e, sigdigits=3))")
    end
    hlines!(ax, [h2]; color=:gray, linestyle=:dash)
    axislegend(ax; position=:lb)
    record_result(@__DIR__, "two_layers"; Symbol(col == 1 ? "upper_faster" : "upper_slower") => worst)
end
save(joinpath(@__DIR__, "out", "two_layers_nz$nz.png"), fig)
