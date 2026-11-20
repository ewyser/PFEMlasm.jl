# Moved from dump/hydro/liu_dynamic.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Liu et al. (2024) §4.1, 1D dynamic consolidation with loading f₁: column 2 × 10 m, rollers on the sides, base fixed
# and impermeable, top drained and loaded by q·f₁(t), q = 1 kPa, f₁ = t/0.02 (t ≤ 0.02 s), then 1 + 0.25 sin(20π(t −
# 0.02)) (their Fig 3's plotted curve; the printed 1 − cos(20πt) would swing 0–2 kPa). E = 10 MPa, ν = 0.2, ρs = 2540,
# ρw = 1000, n = 0.35, k = 1e-2 m/s, no gravity; Kw = 2.2 GPa (the printed "2.2 MPa" gives B = 0.36, against their base
# pressure following the load). Point A (1, 10) displacement, point B (1, 0) pore pressure. Usage: julia liu_dynamic.jl
# <dynamic|static> [Kw] [Δt]
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
mode = get(ARGS, 1, "dynamic")
Kw   = parse(Float64, get(ARGS, 2, "2.2e9"))
Δt   = parse(Float64, get(ARGS, 3, "0.002"))
θ    = parse(Float64, get(ARGS, 4, "0.5"))
E, ν, ρs, ρw, n, k, q = 1.0e7, 0.2, 2540.0, 1000.0, 0.35, 1.0e-2, 1.0e3
K, G = get_elastic_moduli(E, ν)
ts   = 0:1.0e-4:1.0                                            # ramped, then cyclic: the load as data, sampled
f1   = History(ts, [t ≤ 0.02 ? t / 0.02 : 1 + 0.25 * sin(20π * (t - 0.02)) for t ∈ ts])
mesh = TriMesh(rectangle_triangles((2.0, 10.0), (2, 10))...; element=T7Element())
top  = Block([-1e3, 10.0], [1e3, 10.0])
conds = Conditions(; G=0.0, sides=["left" => Roller(), "right" => Roller(), "bottom" => Fixed()],
                   groups=[GroupCondition("load", Traction(; tz=-q)), GroupCondition("drain", Drained())])   # q on the top edge, consistent nodal forces
space = Space(; L=[2.0, Inf], groups=[Group("load", top), Group("drain", top)])
C  = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs, n, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw, ρw)),
               fields=Fields(; u=0, pw=x -> 0.0))
B  = discretize(C, mesh)
S  = sequence(Evolution([Period(; duration=1.0, inertia=mode == "dynamic", loading=f1, conditions=conds)]); steps=[TimeSteps(Δt; θ₁=θ, θ₂=θ)])
nv = B.mesh.nv
iA = argmin([norm(x - SVector(1.0, 10.0)) for x ∈ B.mesh.x[1:nv]])
iB = argmin([norm(x - SVector(1.0, 0.0)) for x ∈ B.mesh.x[1:nv]])
out = [0.0 0.0 0.0]
t0 = time()
t = @elapsed its = only(solve!(B, S; after=(B, s) -> s.step > 0 && (global out = vcat(out, [B.progress.t B.unknowns.u.u[iA][2] B.unknowns.pw.pw[iB]]);
                                    println(s.step, " t ", round(B.progress.t, digits=3), " uA ", round(1e3 * B.unknowns.u.u[iA][2], sigdigits=4), " mm pB ", round(B.unknowns.pw.pw[iB], sigdigits=4), " Pa ", round(time() - t0, digits=1), " s"); flush(stdout);
                                    writedlm(joinpath(@__DIR__, "out", "liu_$(mode)_Kw$(Kw)_dt$(Δt)_th$(θ).csv"), out, ',')))).iterations
writedlm(joinpath(@__DIR__, "out", "liu_$(mode)_Kw$(Kw)_dt$(Δt)_th$(θ).csv"), out, ',')
println("$mode Kw = $Kw Δt = $Δt: $(length(its)) steps, $(round(t)) s, mean DR its $(round(Int, sum(its)/length(its))); ",
        "uA(1 s) = $(round(1e3 * out[end, 2], sigdigits=4)) mm, pB(1 s) = $(round(out[end, 3] / 1e3, sigdigits=4)) kPa, ",
        "max pB $(round(maximum(out[:, 3]) / 1e3, sigdigits=4)) kPa")
