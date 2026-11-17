# The report's worked example of dynamic relaxation (§ "Dynamic relaxation", Fig. "dr_convergence"): the package's own
# `dyrel!` on a 1D elastic bar under its own weight, fixed at the base, free at the top (linear elements, n of them),
# against the linear analysis of the report. The iterations it takes are measured against the damping factor `c_damp`
# and against `n`; the prediction is the number of iterations at which the slowest-decaying mode of the central-
# difference scheme, `ρⁿ`, falls below the tolerance, with the exact spectrum of the Jacobi-preconditioned stiffness.
#
#     julia --project=test/validation test/validation/solver/dr_convergence.jl
#
# Writes docs/report/pfem/fig/dr_convergence.png and prints the numbers the report quotes. About a minute.

using PFEMlasm, LinearAlgebra, Printf, CairoMakie

const FIG = joinpath(@__DIR__, "..", "..", "..", "docs", "report", "pfem", "fig")

# the bar: nodes 1..n (node 0, the base, held), E A = 1, ρ g A = 1, length 1; K = (1/h) tridiag(-1, 2, -1) with the free
# top's diagonal 1/h, f = h at the interior nodes, h/2 at the top
function bar(n::Int)
    h = 1.0 / n
    d = fill(2 / h, n)
    d[end] = 1 / h
    K = SymTridiagonal(d, fill(-1 / h, n - 1))
    f = fill(h, n)
    f[end] = h / 2
    return K, f
end

# the Jacobi-preconditioned spectrum and the Gershgorin bound the code would take
function spectrum(K)
    d = diag(K)
    λ = eigvals(Symmetric(Matrix(Diagonal(1 ./ sqrt.(d)) * K * Diagonal(1 ./ sqrt.(d)))))
    rs = [sum(abs, K[i, :]) for i ∈ 1:size(K, 1)]
    return λ, maximum(rs ./ d)
end

# one relaxation by the package's dyrel!; returns the iterations, the damping it ended with (as c/(2√λmin)) and the history
function relax(n; c_damp=0.9, c_cfl=0.98, tol=1.0e-9, itmax=10_000_000)
    K, f = bar(n)
    λ, λg = spectrum(K)
    x  = zeros(n)
    r  = similar(x)
    dg = collect(diag(K))
    w  = PFEMlasm.Relaxing(x, r, dg, λg, norm(f); c_cfl)
    hist = Float64[]
    res! = function (F)
        mul!(r, K, x)
        r .= f .- r
        push!(hist, norm(r) / norm(f))
        return r
    end
    it = PFEMlasm.dyrel!((w,), res!; tol, itmax, c_cfl, c_damp, ncheck=10)
    c  = 2 * (1 - w.b) / (w.Δτ * (1 + w.b))                 # b = (2 − cΔτ)/(2 + cΔτ)
    xe = [let z = i / n; z - z^2 / 2 end for i ∈ 1:n]     # the exact solution, nodally exact for linear elements
    return (; it, s=c / (2sqrt(λ[1])), err=maximum(abs, x .- xe) / maximum(xe), hist, λ, λg)
end

# the linear analysis: per mode λ, μ² (1 + g) − μ (2 − λΔτ²) + (1 − g) = 0, g = cΔτ/2; the slowest |μ| over the spectrum
function factor(λ, Δτ, c)
    g = c * Δτ / 2
    ρ = 0.0
    for l ∈ λ
        a, b, cc = 1 + g, -(2 - l * Δτ^2), 1 - g
        D = complex(b^2 - 4a * cc)
        ρ = max(ρ, abs((-b + sqrt(D)) / 2a), abs((-b - sqrt(D)) / 2a))
    end
    return ρ
end
function predicted(n; c_damp=0.9, c_cfl=0.98, tol=1.0e-9)
    K, _ = bar(n)
    λ, λg = spectrum(K)
    Δτ = c_cfl * 2 / sqrt(λg)
    ρ  = factor(λ, Δτ, c_damp * 2sqrt(λ[1]))
    return log(tol) / log(ρ), ρ, λ[end] / λ[1]
end
# the asymptotic count of the report: ln(1/tol) √κ / (2 c_cfl q(s)), q = s for s ≤ 1, s − √(s² − 1) above
function asymptotic(κ, s; c_cfl=0.98, tol=1.0e-9)
    q = s ≤ 1 ? s : s - sqrt(s^2 - 1)
    return log(1 / tol) * sqrt(κ) / (2c_cfl * q)
end

# 1. iterations against c_damp, n = 200
n0 = 200
ss = collect(0.3:0.05:1.5)
meas_s = [relax(n0; c_damp=s) for s ∈ ss]
pred_s = [predicted(n0; c_damp=s)[1] for s ∈ ss]
κ0 = predicted(n0)[3]
asym_s = [asymptotic(κ0, s) for s ∈ ss]

# 2. iterations against n, c_damp = 0.9 (the default), to a tolerance of 1e-7: the residual f − Kx stagnates at a
# round-off floor ≈ C eps κ relative to ‖f‖ (f ~ h against terms of Kx ~ 1/h), C ≈ 1.2–2.7 measured below for n = 200 to
# 1,600 (5.5e-10 at n = 800), so a tolerance of 1e-9 is met slowly or not at all there (16,458 iterations at n = 800,
# 99,502 at 1,600, accepted at the floor)
tol_n  = 1.0e-7
ns = [25, 50, 100, 200, 400, 800, 1600, 3200]
meas_n = [relax(n; tol=tol_n) for n ∈ ns]
pred_n = [predicted(n; tol=tol_n)[1] for n ∈ ns]
asym_n = [asymptotic(predicted(n)[3], 0.9; tol=tol_n) for n ∈ ns]

println("n = $n0, κ = $(round(κ0, sigdigits=4)), √κ = $(round(sqrt(κ0), sigdigits=4))")
println("c_damp  measured  predicted  asymptotic  c/(2√λmin) at the end  max error")
for (s, m, p, a) ∈ zip(ss, meas_s, pred_s, asym_s)
    @printf("%5.2f  %8d  %9.0f  %10.0f  %8.3f  %.1e\n", s, m.it, p, a, m.s, m.err)
end
println("n  κ  measured  predicted  asymptotic  measured/n")
for (n, m, p, a) ∈ zip(ns, meas_n, pred_n, asym_n)
    @printf("%5d  %9.4g  %8d  %9.0f  %10.0f  %6.2f\n", n, predicted(n)[3], m.it, p, a, m.it / n)
end

# the envelope's prefactor, max (‖r‖/‖f‖)/ρᵏ over the last 70 % of the run (the prediction takes 1), and the envelope over
# the tolerance where the iteration stopped (> 1: it stopped in a trough of the oscillating residual)
for s ∈ (0.3, 0.9, 1.5)
    m = relax(n0; c_damp=s)
    ρ = predicted(n0; c_damp=s)[2]
    k = length(m.hist)
    A = maximum(m.hist[i] / ρ^(i - 1) for i ∈ round(Int, 0.3k):k)
    @printf("c_damp = %.1f: envelope prefactor %.2f, envelope/tol at the stop %.1f\n", s, A, A * ρ^m.it / 1.0e-9)
end

# 3. the round-off floor against n: the median of the last quarter of a run twice the predicted length at tol = 1e-16
using Logging
println("n  κ  floor  eps κ  C")
for n ∈ (100, 200, 400, 800, 1600)
    p  = predicted(n; tol=1.0e-16)
    m  = with_logger(NullLogger()) do
        relax(n; tol=1.0e-16, itmax=round(Int, 2p[1]))
    end
    h  = sort(m.hist[end-length(m.hist)÷4:end])
    fl = h[length(h)÷2]
    @printf("%5d  %9.3g  %9.3g  %9.3g  %5.2f\n", n, p[3], fl, eps() * p[3], fl / (eps() * p[3]))
end

# the figure
set_theme!(fontsize=13)
fig = Figure(size=(1050, 340))
ax1 = Axis(fig[1, 1]; xlabel=L"c_{damp}", ylabel="DR iterations", title="n = $n0 elements",
           xgridvisible=false, ygridcolor=(:black, 0.08))
lines!(ax1, ss, asym_s; color=:gray55, linestyle=:dash, linewidth=2, label="asymptotic")
lines!(ax1, ss, pred_s; color=Makie.wong_colors()[1], linewidth=2, label="linear analysis")
scatter!(ax1, ss, [m.it for m ∈ meas_s]; color=Makie.wong_colors()[2], markersize=9, label="dyrel!")
axislegend(ax1; position=:ct, framevisible=false)
ax2 = Axis(fig[1, 2]; xlabel="elements n", ylabel="DR iterations", xscale=log10, yscale=log10, xticks=(ns, string.(ns)),
           yticks=([300, 1000, 3000, 10000, 30000], ["300", "1000", "3000", "10000", "30000"]),
           title=L"c_{damp} = 0.9,\; \mathrm{tol} = 10^{-7}", xgridvisible=false, ygridcolor=(:black, 0.08))
lines!(ax2, ns, asym_n; color=:gray55, linestyle=:dash, linewidth=2, label="asymptotic")
lines!(ax2, ns, pred_n; color=Makie.wong_colors()[1], linewidth=2, label="linear analysis")
scatter!(ax2, ns, [m.it for m ∈ meas_n]; color=Makie.wong_colors()[2], markersize=9, label="dyrel!")
axislegend(ax2; position=:lt, framevisible=false)
ax3 = Axis(fig[1, 3]; xlabel="iteration", ylabel=L"\Vert r\Vert/\Vert f\Vert", yscale=log10, title="n = $n0",
           xgridvisible=false, ygridcolor=(:black, 0.08))
for (k, s) ∈ enumerate([0.5, 0.9, 1.5])
    m = relax(n0; c_damp=s)
    lines!(ax3, 0:length(m.hist)-1, m.hist; color=Makie.wong_colors()[k+2], linewidth=1.5, label=L"c_{damp} = %$s")
    ρ = predicted(n0; c_damp=s)[2]
    lines!(ax3, [0, m.it], [1.0, ρ^m.it]; color=Makie.wong_colors()[k+2], linestyle=:dash, linewidth=1)
end
axislegend(ax3; position=:rt, framevisible=false)
save(joinpath(FIG, "dr_convergence.png"), fig; px_per_unit=2)
println("saved ", joinpath(FIG, "dr_convergence.png"))
