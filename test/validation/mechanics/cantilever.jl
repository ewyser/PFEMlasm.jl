# Moved from dump/cantilever/run.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# The AMPLE cantilever (Coombs & Augarde 2020 §5.2) from its case file: the tip's (the end face's mid-depth node's)
# displacement per load step against the elastica, Euler–Bernoulli's large-deflection solution for a dead tip load
# (EI θ'' = −P cos θ, θ(0) = 0, θ'(l) = 0; Bisshopp & Drucker 1945, the solution AMPLE's Fig 12 plots after Molstad),
# solved here by shooting, with EI = E d³/12 (their normalisation) and with the plane-strain E/(1 − ν²).
# Usage: julia -t 8 --project=.. run.jl [h]
using PFEMlasm, CairoMakie, LinearAlgebra, StaticArrays
using PFEMlasm: case_evolution, case_periods   # not exported
const P = PFEMlasm
h = parse(Float64, get(ARGS, 1, "0.25"))
case = load_case(joinpath(@__DIR__, "..", "..", "case", "cantilever", "cantilever_case.toml"))
case.settings.zones["beam"]["discretization.elements"] = round(Int, 2 * 10 / h^2)
B = case_discretum(case)
tip = argmin([norm(x - SVector(10.0, 10.5)) for x ∈ B.mesh.x[1:B.mesh.nv]])
println("h = $h: $(size(B.mesh.e2n, 2)) elements, tip vertex at $(B.mesh.x[tip]), load on $(count(!iszero, PFEMlasm.node_force(B))) nodes")
F, U = Float64[], SVector{2,Float64}[]
S = sequence(case_evolution(case); steps=[P.case_time_steps(case, p) for p ∈ case_periods(case)])   # the case's steps, the default solver
t = @elapsed its = only(solve!(B, S; after=(B, s) -> (push!(F, B.progress.load.factor); push!(U, B.unknowns.u.u[tip]))))
println("$(length(its)) steps, $(sum(its)) DR iterations, $(round(t, digits=1)) s; tip at full load: u/l = $(round(-U[end][1] / 10, digits=4)), v/l = $(round(-U[end][2] / 10, digits=4))")

# the elastica, dimensionless (s ∈ [0, 1], α = P l²/EI): θ'' = −α cos θ, θ(0) = 0, θ'(1) = 0; shooting on θ'(0)
function elastica(α; n=4000)
    function shoot(k)
        θ, ω, ds = 0.0, k, 1.0 / n
        X, Z = 0.0, 0.0
        for _ ∈ 1:n                                          # RK4 on (θ, ω, X, Z)
            f(θ, ω) = (ω, -α * cos(θ), cos(θ), sin(θ))
            k1 = f(θ, ω); k2 = f(θ + ds / 2 * k1[1], ω + ds / 2 * k1[2])
            k3 = f(θ + ds / 2 * k2[1], ω + ds / 2 * k2[2]); k4 = f(θ + ds * k3[1], ω + ds * k3[2])
            X += ds / 6 * (k1[3] + 2k2[3] + 2k3[3] + k4[3]); Z += ds / 6 * (k1[4] + 2k2[4] + 2k3[4] + k4[4])
            θ += ds / 6 * (k1[1] + 2k2[1] + 2k3[1] + k4[1]); ω += ds / 6 * (k1[2] + 2k2[2] + 2k3[2] + k4[2])
        end
        return ω, X, Z
    end
    a, b = 0.0, α                                            # θ'(1) falls from α·… to below 0 over k ∈ [0, α]
    for _ ∈ 1:100
        m = (a + b) / 2
        first(shoot(m)) > 0 ? (b = m) : (a = m)
    end
    _, X, Z = shoot((a + b) / 2)
    return 1 - X, Z                                          # u/l (shortening), v/l (deflection)
end
E, ν, d, l, f0 = 12.0e6, 0.2, 1.0, 10.0, 100.0e3
αs = range(0, 10, 41)[2:end]
ref  = [elastica(α) for α ∈ αs]                              # EI = E d³/12: the paper's normalisation
refp = [elastica(α * (1 - ν^2)) for α ∈ αs]                  # the plane-strain bending stiffness E/(1−ν²)
println("elastica at α = 10: u/l = $(round(ref[end][1], digits=4)), v/l = $(round(ref[end][2], digits=4)); plane strain: ",
        "u/l = $(round(refp[end][1], digits=4)), v/l = $(round(refp[end][2], digits=4))")
α = F .* f0 * l^2 / (E * d^3 / 12)
fig = Figure(; size=(1300, 560))
ax = Axis(fig[1, 1]; xlabel="normalised displacement u/l, v/l", ylabel="normalised force f l²/EI  (EI = E d³/12)",
          title="AMPLE cantilever (Coombs & Augarde 2020, Fig 12): h = $h m, T6, $(length(its)) steps", limits=((0, 1), (0, 10.5)))
lines!(ax, -getindex.(U, 1) ./ l, α; color=:darkorange, label="PFEMlasm, horizontal")
lines!(ax, -getindex.(U, 2) ./ l, α; color=:purple, label="PFEMlasm, vertical")
scatter!(ax, first.(ref), collect(αs); marker=:rect, color=:white, strokecolor=:black, strokewidth=1, label="elastica, E")
scatter!(ax, last.(ref), collect(αs); marker=:circle, color=:white, strokecolor=:black, strokewidth=1)
lines!(ax, first.(refp), collect(αs); color=:gray, linestyle=:dash, label="elastica, E/(1−ν²)")
lines!(ax, last.(refp), collect(αs); color=:gray, linestyle=:dash)
axislegend(ax; position=:rb)
ax2 = Axis(fig[1, 2]; aspect=DataAspect(), title="deformed beam at full load: σxx [kPa]", xlabel="x [m]", ylabel="z [m]")
geo = P.FiniteElements(B.mesh)
s = [P.get_tensor(B.state.τ[i], Val(2))[1, 1] / B.state.J[i] for i ∈ eachindex(B.state.τ)]
sc = scatter!(ax2, first.(vec(geo.xq)), last.(vec(geo.xq)); color=vec(s) ./ 1e3, colormap=:jet, colorrange=(-500, 500), markersize=4)
Colorbar(fig[1, 3], sc)
save(joinpath(@__DIR__, "out", "cantilever_h$(h).png"), fig)
using DelimitedFiles
writedlm(joinpath(@__DIR__, "out", "tip_h$(h).csv"), hcat(α, -getindex.(U, 1) ./ l, -getindex.(U, 2) ./ l), ',')
for a ∈ (1.0, 2.0, 5.0, 9.0, 10.0)
    k = argmin(abs.(α .- a))
    println("α = $(round(α[k], digits=2)): u/l = $(round(-U[k][1] / l, digits=4)), v/l = $(round(-U[k][2] / l, digits=4))")
end
