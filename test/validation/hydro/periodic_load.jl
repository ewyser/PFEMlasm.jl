# A layer under a periodic load (Verruijt 2015, §2.4): a column 1 × 1 m, E = 10 MPa, ν = 0 (M = E), n = 0.3,
# incompressible fluid; the load q sin²(πt/t0), q = 10 kPa, on the drained top (a `History`, sampled finely), base
# fixed and impermeable, sides rollers; t_c = h²/c = t0 (Verruijt's Fig 2.11), three periods. The pore pressure against
# the complete solution (Eq 2.166: the steady oscillation and the consolidation terms, `verruijt.jl`), at every step
# from t = 0.01 t0;
# twice, Δt = t0/100 and t0/200, for the error's order in Δt (backward Euler: first).
#
# On top of it, a constant load qc = q/2 applied at t = 0 (an undrained first step of 1e-4 t0, the periodic load
# starting after it), its pore pressure Terzaghi's series: the solutions add up (linear poroelasticity). It was added
# because the step where the load vanishes (t = t0, 2t0, …) did not converge, fixed since (`CLAUDE.md`); kept, as the
# recorded numbers are this run's.
#
#     julia -t 4 --project=test/validation test/validation/hydro/periodic_load.jl [nz = 20]
mkpath(joinpath(@__DIR__, "out"))
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "common", "results.jl"))
include(joinpath(@__DIR__, "verruijt.jl"))
h, q, E, ν, n, k = 1.0, 1.0e4, 1.0e7, 0.0, 0.3, 1.0e-5
nz = parse(Int, get(ARGS, 1, "20"))
K, G = get_elastic_moduli(E, ν)
M  = K + 4G / 3
c  = k * M / (1000 * 9.81)                                     # Eq 2.87, S = 0, α = 1
t0 = h^2 / c                                                   # t_c/t0 = 1
periods = 3
qc = q / 2
t1 = 1.0e-4 * t0                                               # the constant load's undrained step
Ms = [π * (2j + 1) / 2 for j ∈ 0:600]
terzaghi(z, t) = sum(2 / m * sin(m * (h - z) / h) * exp(-m^2 * c * t / h^2) for m ∈ Ms)   # pw/qc, z from the base
exact(z, t) = qc / q * terzaghi(z, t) + (t > t1 ? periodic_load(z, t - t1; h, c, t0) : 0.0)  # pw/q

# the run with `steps` steps per period: the time series of the pore pressure at the vertices, and their heights
function run_periodic(steps)
    mesh  = TriMesh(rectangle_triangles((1.0, h), (1, nz))...; element=T7Element())
    top   = Block([-1e3, h], [1e3, h])
    conds = Conditions(; G=0.0, sides=["left" => Roller(), "right" => Roller(), "bottom" => Roller()],
                       groups=[GroupCondition("load", Traction(; tz=-q)), GroupCondition("drain", Drained())])
    space = Space(; L=[1.0, Inf], groups=[Group("load", top), Group("drain", top)])
    ts    = range(0, periods * t0, 40periods * steps + 1)
    load  = History(ts, qc / q .+ sin.(π .* ts ./ t0) .^ 2)   # Eq 2.88, on qc
    first = Period(; duration=t1, loading=History([0.0], [qc / q]), conditions=conds)
    later = Period(; duration=periods * t0, loading=load)
    C     = Continuum(; space, material=Material(; skeleton=Skeleton(; ρs=2000.0, n, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)), hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw=Inf)),
                      fields=Fields(; u=0, pw=x -> 0.0))
    B     = discretize(C, mesh)
    S     = sequence(Evolution([first, later]); steps=[TimeSteps(t1), TimeSteps(t0 / steps)])
    t, pw = Float64[], Vector{Float64}[]
    solve!(B, S; after=(B, s) -> (push!(t, B.progress.t); push!(pw, copy(B.unknowns.pw.pw))))
    return (; t, pw, z=getindex.(B.mesh.x[1:B.mesh.nv], 2))
end

errors = Dict{Int,Float64}()
fig = Figure(; size=(1300, 520))
ax1 = Axis(fig[1, 1]; xlabel="pw / q", ylabel="z [m]", title="periodic load on q/2, t_c = t0, $nz T7: 3rd period (lines: Eq 2.166 + Terzaghi)")
ax2 = Axis(fig[1, 2]; xlabel="t / t0", ylabel="pw / q", title="at the base (z = 0) and at z = h/2")
for steps ∈ (100, 200)
    r  = run_periodic(steps)
    ex = [exact.(r.z, t) for t ∈ r.t]
    e  = maximum(maximum(abs.(p ./ q .- x)) for (t, p, x) ∈ zip(r.t, r.pw, ex) if t ≥ 0.01t0)   # from T = 0.01, as terzaghi.jl:
                                                    # the constant load's first steps are its boundary layer at the top
    errors[steps] = e
    println("Δt = t0/$steps: max |pw − exact|/q over the run = $(round(e, sigdigits=3))")
    if steps == 200
        zz = range(0, h, 200)
        for f ∈ (2.0, 2.25, 2.5, 2.75)
            i = argmin(abs.(r.t ./ t0 .- f))
            lines!(ax1, exact.(zz, r.t[i]), zz; color=:black)
            scatter!(ax1, r.pw[i] ./ q, r.z; markersize=6, label="t = $f t0")
        end
        axislegend(ax1; position=:lb)
        tt = range(0, periods * t0, 600)
        for (zp, col) ∈ ((0.0, :darkorange), (h / 2, :steelblue))
            j = argmin(abs.(r.z .- zp))
            lines!(ax2, tt ./ t0, exact.(r.z[j], tt); color=:black)
            scatter!(ax2, r.t ./ t0, [p[j] / q for p ∈ r.pw]; markersize=3, color=col, label="z = $(r.z[j]) m")
        end
        lines!(ax2, tt ./ t0, qc / q .+ sin.(π .* tt ./ t0) .^ 2; color=:gray, linestyle=:dash, label="load / q")
        axislegend(ax2; position=:rt)
    end
end
order = log2(errors[100] / errors[200])
println("order in Δt: $(round(order, digits=2))")
record_result(@__DIR__, "periodic_load"; max_error=errors[200], dt_order=order)
save(joinpath(@__DIR__, "out", "periodic_load_nz$nz.png"), fig)
