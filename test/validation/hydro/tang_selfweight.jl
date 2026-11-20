# Moved from dump/tang/selfweight.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Tang et al. (2025) §4.4: self-weight consolidation of a soft block, the right half 2 × 2 m of a symmetric 4 × 2 m one
# (cells 0.125 m: 16 × 16 T7). Left (symmetry) and base: rollers, impermeable; top and right: free and drained. Gravity
# ramped 0 → 9.81 over 0.1 s, then held; to 0.5 s (their Δt 1e-6 s, explicit). Table 4: ρs = 2650, E = 100 kPa,
# ν = 0.3, ρw = 1000, n = 0.4, Kw = 2.2 GPa, k = 1e-4 m/s. Monitored (Fig 19): P1 (1, 0) the base, P2 (1, 1) mid-height
# (Fig 15 swaps the labels). Dynamic, no remeshing (the mesh follows the material, as their particles).
# Usage: julia selfweight.jl [Δt] [dynamic|static]
include(joinpath(@__DIR__, "common.jl"))
Δt   = parse(Float64, get(ARGS, 1, "0.005"))
mode = get(ARGS, 2, "dynamic")
E, ν, n0, ρs, ρw, k = 1.0e5, 0.3, 0.4, 2650.0, 1000.0, 1.0e-4
K, G = get_elastic_moduli(E, ν)
mesh = TriMesh(rectangle_triangles((2.0, 2.0), (16, 16))...; element=T7Element())
conds = Conditions(; G=9.81, sides=["left" => Roller(), "bottom" => Roller()],
                   groups=[GroupCondition("top", Drained()), GroupCondition("right", Drained())])   # drained: the top and the right
space = Space(; groups=[Group("top", Block([-1e3, 2.0], [1e3, 2.0])), Group("right", Block([2.0, -1e3], [2.0, 1e3]))])
C    = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs, n=n0, deforming=true, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw=2.2e9, ρw)),
                 fields=Fields(; u=0, pw=x -> 0.0))
B    = discretize(C, mesh)
S    = sequence(Evolution([Period(; duration=0.5, inertia=mode == "dynamic", loading=Ramp(0.1), conditions=conds)]); steps=[TimeSteps(Δt)])
X    = copy(B.mesh.x)
i1, i2 = nearest_vertex(B.mesh, (1.0, 0.0)), nearest_vertex(B.mesh, (1.0, 1.0))
out  = [0.0 0.0 0.0]
snaps = Dict{Float64,Any}()
# √(3J₂) of the Cauchy stress per element (their "deviatoric stress"; the paper does not define it)
function qdev(B)
    q = zeros(size(B.state.τ, 2))
    for e ∈ axes(B.state.τ, 2)
        for k ∈ axes(B.state.τ, 1)
            d = B.state.τ[k, e].dev ./ B.state.J[k, e]
            q[e] += sqrt(1.5 * (d[1]^2 + d[2]^2 + d[3]^2 + 2 * (d[4]^2 + d[5]^2 + d[6]^2))) / size(B.state.τ, 1)
        end
    end
    return q
end
t0 = time()
after = (B, s) -> s.step > 0 && begin
    global out = vcat(out, [B.progress.t B.unknowns.pw.pw[i1] B.unknowns.pw.pw[i2]])
    for ts ∈ (0.05, 0.1, 0.3, 0.5)
        abs(B.progress.t - ts) < Δt / 2 && (snaps[ts] = (x=copy(B.mesh.x), pw=copy(B.unknowns.pw.pw), u=copy(B.unknowns.u.u), q=qdev(B)))
    end
    s.step % 10 == 0 && (println("t $(round(B.progress.t, digits=3)) P1 $(round(B.unknowns.pw.pw[i1] / 1e3, sigdigits=4)) kPa P2 $(round(B.unknowns.pw.pw[i2] / 1e3, sigdigits=4)) kPa, max|u| $(round(maximum(norm.(B.unknowns.u.u)), sigdigits=3)) m, $(round(time() - t0)) s"); flush(stdout))
    writedlm(joinpath(@__DIR__, "out", "selfweight_$(mode)_dt$(Δt).csv"), out, ',')
end
its = only(solve!(B, S; after)).iterations
println("selfweight $mode Δt = $Δt: $(length(its)) steps, $(round(time() - t0)) s, mean DR its $(round(Int, sum(its) / length(its))); ",
        "max |u| $(round(maximum(norm.(B.unknowns.u.u)), sigdigits=3)) m")
# fields: pore pressure (Fig 17) and deviatoric stress (Fig 18) at 0.1, 0.3, 0.5 s, displacement at 0.5 s (Fig 20)
nv = B.mesh.nv
cg = cgrad(:RdYlBu, rev=true)
ps = []
for (ts, cl) ∈ ((0.1, 30), (0.3, 30), (0.5, 30))
    s = snaps[ts]
    push!(ps, scatter(first.(s.x[1:nv]), last.(s.x[1:nv]); zcolor=s.pw ./ 1e3, clims=(0, cl), c=cg, ms=3, msw=0,
                      aspect_ratio=1, label="", title="p_f [kPa], t = $ts s (Fig 17)", xlims=(0, 2.8), ylims=(0, 2.1)))
end
for (ts, cl) ∈ ((0.1, 5), (0.3, 25), (0.5, 40))
    s = snaps[ts]
    xc = [sum(s.x[B.mesh.e2n[a, e]] for a ∈ 1:3) / 3 for e ∈ axes(B.mesh.e2n, 2)]
    push!(ps, scatter(first.(xc), last.(xc); zcolor=s.q ./ 1e3, clims=(0, cl), c=cg, ms=3, msw=0, aspect_ratio=1,
                      label="", title="√(3J₂) [kPa], t = $ts s (Fig 18)", xlims=(0, 2.8), ylims=(0, 2.1)))
end
savefig(plot(ps...; layout=(2, 3), size=(1500, 900)), joinpath(@__DIR__, "out", "selfweight_fields_$(mode)_dt$(Δt).png"))
s = snaps[0.5]
savefig(scatter(first.(s.x[1:nv]), last.(s.x[1:nv]); zcolor=norm.(s.u[1:nv]), clims=(0, 0.6), c=cg, ms=4, msw=0,
                aspect_ratio=1, label="", title="|u| [m], t = 0.5 s (Fig 20)", size=(600, 500)), joinpath(@__DIR__, "out", "selfweight_u_$(mode)_dt$(Δt).png"))
