# Moved from dump/tang/strip.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Tang et al. (2025) §4.2: two-dimensional consolidation under a strip load. Half domain 10 × 10 m (Fig 9; the text's
# "0.05 m" cells are 0.5 m: 1600 particles at 4 per cell), 20 × 20 T7; rollers on the sides and the base, impermeable;
# the top drained and free, 20 kPa on x ≤ 3 m from t = 0; no gravity, no initial stress or pore pressure. Table 2:
# ρs = 2700, E = 10 MPa, ν = 0.3, ρw = 1000, n = 0.3, Kw = 2.2 GPa, k = 1e-4 m/s; to 0.1 s (their Δt 2e-4 s, explicit).
# Theirs: max displacement 6.737 mm at the top-left corner (Fig 11), as Yuan et al. (2023). Usage: julia strip.jl
# <dynamic|static> [Δt]
include(joinpath(@__DIR__, "common.jl"))
mode = get(ARGS, 1, "dynamic")
Δt   = parse(Float64, get(ARGS, 2, "0.001"))
E, ν, n0, ρs, ρw, k, q, L = 1.0e7, 0.3, 0.3, 2700.0, 1000.0, 1.0e-4, 2.0e4, 10.0
K, G = get_elastic_moduli(E, ν)
mesh = TriMesh(rectangle_triangles((L, L), (20, 20))...; element=T7Element())
conds = Conditions(; G=0.0, sides=["left" => Roller(), "right" => Roller(), "bottom" => Roller()],
                   groups=[GroupCondition("strip", Traction(; tz=-q)),   # the strip, x ≤ 3 m, consistent forces
                           GroupCondition("top", Drained())])
space = Space(; L=[L, Inf], groups=[Group("strip", Block([-1e3, L], [3.0, L])), Group("top", Block([-1e3, L], [1e3, L]))])
C    = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs, n=n0, deforming=true, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw=2.2e9, ρw)),
                 fields=Fields(; u=0, pw=x -> 0.0))
B    = discretize(C, mesh)
S    = sequence(Evolution([Period(; duration=0.1, inertia=mode == "dynamic", conditions=conds)]); steps=[TimeSteps(Δt)])
X    = copy(B.mesh.x)
t = @elapsed its = only(solve!(B, S)).iterations
um   = norm.(B.unknowns.u.u)
i    = argmax(um)
println("$mode Δt = $Δt: $(length(its)) steps, $(round(t, digits=1)) s, mean DR its $(round(Int, sum(its) / length(its))); ",
        "max |u| $(round(1e3 * um[i], sigdigits=4)) mm at $(round.(X[i], digits=2)) (Tang: 6.737 mm, top-left corner); ",
        "max pw $(round(maximum(B.unknowns.pw.pw) / 1e3, sigdigits=3)) kPa")
nv = B.mesh.nv
x  = B.mesh.x[1:nv]
pa = scatter(first.(x), last.(x); zcolor=B.unknowns.pw.pw ./ 1e3, ms=4, msw=0, c=cgrad(:RdYlBu, rev=true), clims=(0, 20), aspect_ratio=1,
             label="", title="pore pressure [kPa], t = 0.1 s (Tang Fig 10a)", colorbar=true)
pb = scatter(first.(x), last.(x); zcolor=1e3 .* um[1:nv], ms=4, msw=0, c=cgrad(:RdYlBu, rev=true), clims=(0, 7), aspect_ratio=1,
             label="", title="|u| [mm] (Tang Fig 11: max 6.737)", colorbar=true)
savefig(plot(pa, pb; layout=(1, 2), size=(1150, 500)), joinpath(@__DIR__, "out", "strip_$(mode)_dt$(Δt).png"))
writedlm(joinpath(@__DIR__, "out", "strip_$(mode)_dt$(Δt).csv"), hcat(first.(x), last.(x), B.unknowns.pw.pw, um[1:nv]), ',')
