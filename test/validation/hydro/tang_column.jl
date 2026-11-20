# Moved from dump/tang/column.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Tang et al. (2025) §4.1: one-dimensional consolidation, a column 0.1 × 1 m (cells 0.05 m: 2 × 20 T7), rollers on the
# sides, the base fixed and impermeable, the top drained and loaded by the traction q; initial pore pressure q (the load
# on the water), no gravity. Table 1: ρs = 2650, ρw = 1000, n = 0.3, ν = 0, Kf = 2.2 GPa.
#  small: E = 10 MPa, q = 10 kPa, k = 1e-3 m/s, to 2 s, against Terzaghi (their Figs 5-6);
#  large: E = 1 MPa, q = 0.2 MPa, k = 1e-4 m/s, to 300 s, against Xie & Leo (2004) as Tang's Eqs 35-37 (Figs 7-8),
#         whose final settlement H(1 − e^{−q/E}) is Cauchy σ' = E ln λ: the hypoelastic law in uniaxial strain.
# Quasi-static, as the theories. Usage: julia column.jl <small|large> [hypo|hencky] [ΔTv] [const|lambda2]
include(joinpath(@__DIR__, "common.jl"))
case = get(ARGS, 1, "small")
lawn = get(ARGS, 2, case == "large" ? "hypo" : "hencky")
ΔTv  = parse(Float64, get(ARGS, 3, "0.01"))
kλ2  = get(ARGS, 4, "const") == "lambda2"          # Xie & Leo's permeability k = k0 λ² (their solution's, derived)
E, q, k, Tend = case == "small" ? (1.0e7, 1.0e4, 1.0e-3, 2.0) : (1.0e6, 2.0e5, 1.0e-4, 3.0)
n0, ρs, ρw, H = 0.3, 2650.0, 1000.0, 1.0
K, G = get_elastic_moduli(E, 0.0)
cv   = k / (ρw * 9.81) * E                                    # ν = 0: the oedometric modulus is E
mesh = TriMesh(rectangle_triangles((0.1, H), (2, 20))...; element=T7Element())
conds = Conditions(; G=0.0, sides=["left" => Roller(), "right" => Roller(), "bottom" => Fixed()],
                   groups=[GroupCondition("load", Traction(; tz=-q)),   # q on the top, consistent forces
                           GroupCondition("drain", Drained())])         # drained: the initial top
space = Space(; L=[0.1, Inf], groups=[Group("load", Block([-1e3, H], [1e3, H])), Group("drain", Block([-1e3, H], [1e3, H]))])
Δt   = ΔTv * H^2 / cv
C    = Continuum(; space,
                 material=Material(; skeleton=Skeleton(; ρs, n=n0, deforming=true,   # the porosity from the volume change
                                                       mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12),
                                                                                     law=lawn == "hypo" ? HypoelasticSolid() : HenckySolid()),
                                                       hydraulic=HydraulicSkeleton(; k, kJ=kλ2 ? 2 : 0)),
                                     water=Water(; Kw=2.2e9, ρw)),
                 fields=Fields(; u=0, pw=q))                  # the load on the water
B    = discretize(C, mesh)
S    = sequence(Evolution([Period(; duration=Tend * H^2 / cv, conditions=conds)]); steps=[TimeSteps(Δt)])
X    = copy(B.mesh.x[1:B.mesh.nv])
col  = sort(filter(i -> X[i][1] < 1e-9, 1:B.mesh.nv), by=i -> X[i][2])
top  = nearest_vertex(B.mesh, (0.05, H))
Us_T(T) = 1 - sum(2 / M^2 * exp(-M^2 * T) for M ∈ (π * (2m + 1) / 2 for m ∈ 0:400))
function T_of_U(U)                                            # bisection on Eq 37
    a, b = 1e-8, 10.0
    for _ ∈ 1:100
        c = (a + b) / 2
        Us_T(c) < U ? (a = c) : (b = c)
    end
    return (a + b) / 2
end
Tvs  = case == "small" ? [0.1, 0.3, 0.5, 0.7, 2.0] : T_of_U.([0.1, 0.3, 0.5, 0.7, 0.9])
hist = [0.0 0.0]
prof = Dict{Int,Vector{Float64}}()
after = (B, s) -> begin
    T = B.progress.t * cv / H^2
    global hist = vcat(hist, [T -B.unknowns.u.u[top][2]])
    for (j, Tj) ∈ enumerate(Tvs)
        abs(T - Tj) < ΔTv / 2 + 1e-12 && !haskey(prof, j) && (prof[j] = B.unknowns.pw.pw[col] ./ q)
    end
end
t = @elapsed its = only(solve!(B, S; after)).iterations
for (j, Tj) ∈ enumerate(Tvs)                                  # a profile time between two steps: take the nearest
    haskey(prof, j) || @warn "no profile at Tv = $Tj"
end
z = [X[i][2] for i ∈ col]
writedlm(joinpath(@__DIR__, "out", "column_$(case)_$(lawn)$(kλ2 ? "_klambda2" : "")_dT$(ΔTv)_hist.csv"), hist, ',')
writedlm(joinpath(@__DIR__, "out", "column_$(case)_$(lawn)$(kλ2 ? "_klambda2" : "")_dT$(ΔTv)_prof.csv"), hcat(z, [prof[j] for j ∈ eachindex(Tvs)]...), ',')
# the exact solutions: Terzaghi, or Xie & Leo (Eqs 35-37; z the distance to the top, Lagrangian)
mv = 1 / E
Σ(T, f) = sum(f(M) * exp(-M^2 * T) for M ∈ (π * (2m + 1) / 2 for m ∈ 0:400))
p_ex(ζ, T) = case == "small" ? Σ(T, M -> 2 / M * sin(M * ζ / H)) : log(1 + (exp(mv * q) - 1) * Σ(T, M -> 2 / M * sin(M * ζ / H))) / mv / q
S_ex(T) = case == "small" ? q * H / E * Us_T(T) : H * (1 - exp(-mv * q)) * Us_T(T)
S∞   = case == "small" ? q * H / E : H * (1 - exp(-mv * q))
eprof = maximum(maximum(abs.(prof[j] .- p_ex.(H .- z, Tvs[j]))) for j ∈ eachindex(Tvs))
eS   = maximum(abs.(hist[2:end, 2] .- S_ex.(hist[2:end, 1]))) / S∞
println("$case ($lawn): $(length(its)) steps, $(round(t, digits=1)) s, mean DR its $(round(Int, sum(its) / length(its))); ",
        "max |p − exact|/q $(round(eprof, sigdigits=3)), max |S − exact|/S∞ $(round(eS, sigdigits=3)), ",
        "final S $(round(hist[end, 2], sigdigits=5)) m (exact $(round(S_ex(hist[end, 1]), sigdigits=5)), ∞ $(round(S∞, sigdigits=5)))")
# figures: profiles (their Fig 5 / 7) and settlement (Fig 6 / 8)
ζs = range(0, H, length=201)
p1 = plot(xlabel="p_f / p_0", ylabel="z / H", legend=:bottomleft, xlims=(0, 1.05), title=case == "small" ?
          "Terzaghi (Tang Fig 5)" : "Xie & Leo (Tang Fig 7)")
for (j, Tj) ∈ enumerate(Tvs)
    lab = case == "small" ? "T_v = $(Tj)" : "U_s = $(round(Us_T(Tj), digits=1))"
    plot!(p1, p_ex.(H .- ζs, Tj), ζs ./ H; color=j, ls=:dash, label=j == 1 ? "exact" : "")
    scatter!(p1, prof[j], z ./ H; color=j, ms=3, label="PFEMlasm, " * lab)
end
p2 = plot(hist[:, 1], hist[:, 2] ./ (case == "small" ? S∞ : 1.0); label="PFEMlasm", lw=2, xlabel="T_v",
          ylabel=case == "small" ? "U_s" : "top settlement [m]", title=case == "small" ? "Tang Fig 6" : "Tang Fig 8",
          legend=:bottomright)
Ts = range(1e-4, Tend, length=400)
plot!(p2, Ts, S_ex.(Ts) ./ (case == "small" ? S∞ : 1.0); ls=:dash, color=:black, label="exact")
savefig(plot(p1, p2; layout=(1, 2), size=(1100, 450), margin=5Plots.mm), joinpath(@__DIR__, "out", "column_$(case)_$(lawn)$(kλ2 ? "_klambda2" : "")_dT$(ΔTv).png"))
