# Moved from dump/popov/fig5.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Popov, Berlie & Kaus (2025) §4.1, the 0D stress integration test (Fig 5), with Table 1's 0D column, through
# PFEMlasm's capped_return. Stepped as their §3.6: linear creep A_D = B_D (no activation enthalpy given for it), the
# effective deviatoric rate ε̇* = ε̇ + τₙ/(2GΔt) (Eq 38, no spin), the visco-elastic trial τII = ε̇II*/A_L (Eqs 37, 39
# with A_N = 0), the trial pressure p* = pₙ − KΔt θ̇, then the plastic corrector with the creep folded into an
# effective shear modulus 1/(2 A_L Δt). Plus a map of the corrector's Newton iterations over trial states.
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "common", "results.jl"))
yr = 365.25 * 24 * 3600
G, K, AD = 1.0e10, 2.0e11, 5.0e-21
ϕ, ψ, c, pT = 30π / 180, 10π / 180, 1.0e6, -5.0e5
Δt = 2yr
g = cap_geometry(ϕ, ψ, c, pT)
println("geometry: ", map(x -> round(x; sigdigits=5), g))

# one test: a constant strain rate (xx, yy, zz, xy), n steps; returns time, τII, p, iterations
function run0d(ε̇, n)
    τ  = zeros(SVector{4,Float64})                           # deviator (xx, yy, zz, xy)
    p  = 0.0
    θ̇  = ε̇[1] + ε̇[2] + ε̇[3]
    e  = SVector(ε̇[1] - θ̇ / 3, ε̇[2] - θ̇ / 3, ε̇[3] - θ̇ / 3, ε̇[4])
    AL = 1 / (2G * Δt) + AD
    Ĝ  = 1 / (2AL * Δt)
    T, Τ, P, I = [0.0], [0.0], [0.0], [0]
    for s ∈ 1:n
        es  = e + τ / (2G * Δt)                                  # Eq 38
        eII = sqrt(0.5 * (es[1]^2 + es[2]^2 + es[3]^2) + es[4]^2) # Eq 60
        r   = capped_return(eII / AL, p - K * Δt * θ̇, Ĝ, K, g)
        τ   = eII > 0 ? r.τII * es / eII : zero(τ)               # Eqs 48, 49
        p   = r.p
        push!(T, s * Δt / yr); push!(Τ, r.τII); push!(P, p); push!(I, r.it)
    end
    return T, Τ, P, I
end
θ = 7.0e-15
tests = (; extension=run0d((θ / 3, θ / 3, θ / 3, 0.0), 10), shear=run0d((0.0, 0.0, 0.0, 7.0e-14), 13),
           mixed=run0d((θ / 3, θ / 3, θ / 3, 7.0e-14), 8))
for (name, (T, Τ, P, I)) ∈ pairs(tests)
    println(name, ": t [yr] ", T, "\n  τII [MPa] ", round.(Τ ./ 1e6; digits=4), "\n  p [MPa] ", round.(P ./ 1e6; digits=4),
            "\n  Newton iterations ", I, "\n  F after return [Pa] ", [round(first(cap_yield(g, Τ[i], P[i])); sigdigits=2) for i ∈ eachindex(T) if I[i] > 0])
end

let (ex, sh, mx) = (tests.extension, tests.shear, tests.mixed)
    record_result(@__DIR__, "popov_fig5"; extension_p_12yr=ex[3][7], shear_tII_20yr=sh[2][11], mixed_p_min=minimum(mx[3]),
                  max_F=maximum(abs(first(cap_yield(g, t[2][i], t[3][i]))) for t ∈ tests for i ∈ eachindex(t[1]) if t[4][i] > 0))
end
# the surface, the cone continued, the potential's boundary line
pc = range(pT, 2.0e6; length=400)
surf = [p ≤ g.pd ? sqrt(max(g.Ry^2 - (p - g.py)^2, 0)) : g.k * p + g.cd for p ∈ pc]

fig = Figure(; size=(1400, 900))
labels = ("(a) volumetric extension, θ̇ = 7e-15 /s", "(b) deviatoric shear, ε̇II = 7e-14 /s", "(c) mixed")
for (j, (name, (T, Τ, P, I))) ∈ enumerate(pairs(tests))
    ax = Axis(fig[(j - 1) ÷ 2 + 1, (j - 1) % 2 + 1]; xlabel="time [yr]", ylabel="stress [MPa]", title=labels[j])
    scatterlines!(ax, T, Τ ./ 1e6; label="τII", color=:dodgerblue)
    scatterlines!(ax, T, P ./ 1e6; label="p", color=:firebrick)
    axislegend(ax; position=:lb)
end
ax = Axis(fig[2, 2]; xlabel="p [MPa]", ylabel="τII [MPa]", title="(d) stress paths, meridional plane", aspect=DataAspect())
lines!(ax, pc ./ 1e6, surf ./ 1e6; color=:black, label="yield surface")
lines!(ax, [g.py, g.pd] ./ 1e6, [0, g.τd] ./ 1e6; color=:gray, linestyle=:dot, label="yield: cap | cone")
lines!(ax, [g.pq, g.pd] ./ 1e6, [0, g.τd] ./ 1e6; color=:black, linestyle=:dash, label="flow: cap | cone")
for ((name, (T, Τ, P, I)), col) ∈ zip(pairs(tests), (:gold, :blue, :darkred))
    scatterlines!(ax, P ./ 1e6, Τ ./ 1e6; color=col, label=string(name), markersize=8)
end
xlims!(ax, -0.6, 2.05); ylims!(ax, -0.05, 1.95); axislegend(ax; position=:rb)

# Newton iterations of the corrector over trial states (no creep), on the paper's surface: (e)
ps = range(-3.0e6, 4.0e6; length=281)
ts = range(0.0, 5.0e6; length=201)
its = [capped_return(t, p, G, K, g).it for p ∈ ps, t ∈ ts]
ax = Axis(fig[1:2, 3]; xlabel="trial p [MPa]", ylabel="trial τII [MPa]", title="(e) Newton iterations of the return (0: elastic)")
hm = heatmap!(ax, ps ./ 1e6, ts ./ 1e6, its; colormap=:viridis)
lines!(ax, pc ./ 1e6, surf ./ 1e6; color=:white)
Colorbar(fig[1:2, 4], hm)
save(joinpath(@__DIR__, "out", "fig5_repro.png"), fig)
pl = its[its .> 0]
println("corrector over $(length(pl)) plastic trial states: iterations max ", maximum(pl), ", mean ", round(sum(pl) / length(pl); digits=2),
        ", not converged ", count(>(50), pl))
