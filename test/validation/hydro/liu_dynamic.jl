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
f1   = LoadHistory(ts, [t ≤ 0.02 ? t / 0.02 : 1 + 0.25 * sin(20π * (t - 0.02)) for t ∈ ts])
mesh = TriMesh(rectangle_triangles((2.0, 10.0), (2, 10))...; element=T7Element())
top  = Block([-1e3, 10.0], [1e3, 10.0])
mech = Mechanics(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), ρ=(1 - n) * ρs + n * ρw,
                 sides=Dict("left" => "roller", "right" => "roller", "bottom" => "fixed"),
                 groups=[GroupCondition("load", "traction"; tz=-q)])         # q on the top edge, consistent nodal forces
space = Space(; L=[2.0, Inf], groups=[Group("load", top), Group("drain", top)])
C  = Continuum(space, Time(; periods=[Period(; duration=1.0, inertia=mode == "dynamic", load=f1)]),
               Physics(; G=0.0, mechanics=mech, hydraulic=Hydraulic(; n, k, Kw, ρw, groups=[GroupCondition("drain", "drained")])))
B  = Body(Discretization(C, mesh; steps=[TimeSteps(Δt; θ₁=θ, θ₂=θ)]))
nv = B.mesh.nv
iA = argmin([norm(x - SVector(1.0, 10.0)) for x ∈ B.mesh.x[1:nv]])
iB = argmin([norm(x - SVector(1.0, 0.0)) for x ∈ B.mesh.x[1:nv]])
out = [0.0 0.0 0.0]
t0 = time()
stage = Stage((:u, :pw))
t = @elapsed its = only(solve!(Problem(B, [stage]; after=(B, s) -> s.step > 0 && (global out = vcat(out, [s.t B.u[iA][2] B.pw[iB]]);
                                    println(s.step, " t ", round(s.t, digits=3), " uA ", round(1e3 * B.u[iA][2], sigdigits=4), " mm pB ", round(B.pw[iB], sigdigits=4), " Pa ", round(time() - t0, digits=1), " s"); flush(stdout);
                                    writedlm(joinpath(@__DIR__, "out", "liu_$(mode)_Kw$(Kw)_dt$(Δt)_th$(θ).csv"), out, ','))))).iterations
writedlm(joinpath(@__DIR__, "out", "liu_$(mode)_Kw$(Kw)_dt$(Δt)_th$(θ).csv"), out, ',')
println("$mode Kw = $Kw Δt = $Δt: $(length(its)) steps, $(round(t)) s, mean DR its $(round(Int, sum(its)/length(its))); ",
        "uA(1 s) = $(round(1e3 * out[end, 2], sigdigits=4)) mm, pB(1 s) = $(round(out[end, 3] / 1e3, sigdigits=4)) kPa, ",
        "max pB $(round(maximum(out[:, 3]) / 1e3, sigdigits=4)) kPa")
