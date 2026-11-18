# Conduction under a periodic surface temperature, on a rigid body: a column 1 m high, κ = 2 W/(m K), C = 2e6 J/(m³ K)
# (D = 1e-6 m²/s), from T0 = 283.15 K, the top held at T0 + ΔT sin²(πt/t0), ΔT = 10 K, the base insulated; t_c = h²/D
# = t0, three periods. The exact solution is Verruijt's for a layer under a periodic load (2015, §2.4, Eq 2.166),
# through the analogy Verruijt draws (Terzaghi's equation is the heat equation): with p the pore pressure of that
# problem (q′ = ΔT) and p₁ = q′ sin²(πt/t0) its load-only part (Eq 2.138), u = p₁ − p satisfies u_t = D u_zz, u = p₁
# at z = h, u_z = 0 at the base and u = 0 at t = 0, so T − T0 = ΔT [sin²(πt/t0) − p/q′].
#
# A held temperature is constant within a period, so the run is one period per step, each holding the top at its end's
# value (backward Euler); twice, Δt = t0/100 and t0/200, for the error's order in Δt.
#
#     julia -t 4 --project=test/validation test/validation/thermal/no_flow/periodic_heat.jl [nz = 20]
mkpath(joinpath(@__DIR__, "out"))
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "..", "common", "results.jl"))
include(joinpath(@__DIR__, "..", "..", "hydro", "verruijt.jl"))
h, κ, C, T0, ΔT = 1.0, 2.0, 2.0e6, 283.15, 10.0
D  = κ / C
t0 = h^2 / D
periods = 3
nz = parse(Int, get(ARGS, 1, "20"))
surface(t) = T0 + ΔT * sin(π * t / t0)^2
exact(z, t) = T0 + ΔT * (sin(π * t / t0)^2 - periodic_load(z, t; h, c=D, t0))

# the thermal physics with the top held at `Ts`
function heat_physics(Ts)
    return Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ), fields=(:T,), conditions=Conditions(; groups=[GroupCondition("top", HeldTemperature(; T=Ts))]))
end

# the run with `steps` steps per period: the temperature at the vertices after each step, the times, their heights
function run_heat(steps)
    mesh   = TriMesh(rectangle_triangles((0.1, h), (1, nz))...; element=T6Element())
    space  = Space(; groups=[Group("top", Block([-1e3, h], [1e3, h]))])
    dt     = t0 / steps
    n      = periods * steps                                # one period per step, the top held at its end's value
    hist   = Time(; initial=Initial(; T=T0),
                  periods=[Period(; duration=dt, conditions=heat_physics(surface(j * dt)).conditions) for j ∈ 1:n])
    B      = discretize(Continuum(space, hist, heat_physics(T0)), mesh; steps=fill(TimeSteps(dt), n))
    t, T   = Float64[], Vector{Float64}[]
    solve!(Problem(B; after=(B, s) -> s.step == 0 || (push!(t, s.t); push!(T, copy(B.thermal.T)))))
    return (; t, T, z=getindex.(mesh.x[1:mesh.nv], 2))
end

errors = Dict{Int,Float64}()
fig = Figure(; size=(1300, 520))
ax1 = Axis(fig[1, 1]; xlabel="T − T0 [K]", ylabel="z [m]", title="periodic surface temperature, t_c = t0, $nz T6: 3rd period (lines: exact)")
ax2 = Axis(fig[1, 2]; xlabel="t / t0", ylabel="T − T0 [K]", title="at the base and at z = h/2")
for steps ∈ (100, 200)
    r = run_heat(steps)
    e = maximum(maximum(abs.(Tk .- exact.(r.z, t))) for (t, Tk) ∈ zip(r.t, r.T))
    errors[steps] = e
    println("Δt = t0/$steps: max |T − exact| over the run = $(round(e, sigdigits=3)) K ($(length(r.t)) steps)")
    if steps == 200
        zz = range(0, h, 200)
        for f ∈ (2.0, 2.25, 2.5, 2.75)
            i = argmin(abs.(r.t ./ t0 .- f))
            lines!(ax1, exact.(zz, r.t[i]) .- T0, zz; color=:black)
            scatter!(ax1, r.T[i] .- T0, r.z; markersize=6, label="t = $f t0")
        end
        axislegend(ax1; position=:rb)
        tt = range(0, periods * t0, 600)
        for (zp, col) ∈ ((0.0, :darkorange), (h / 2, :steelblue))
            j = argmin(abs.(r.z .- zp))
            lines!(ax2, tt ./ t0, exact.(r.z[j], tt) .- T0; color=:black)
            scatter!(ax2, r.t ./ t0, [Tk[j] - T0 for Tk ∈ r.T]; markersize=3, color=col, label="z = $(r.z[j]) m")
        end
        lines!(ax2, tt ./ t0, surface.(tt) .- T0; color=:gray, linestyle=:dash, label="surface")
        axislegend(ax2; position=:rt)
    end
end
order = log2(errors[100] / errors[200])
println("order in Δt: $(round(order, digits=2))")
record_result(@__DIR__, "periodic_heat"; max_error=errors[200], dt_order=order)
save(joinpath(@__DIR__, "out", "periodic_heat_nz$nz.png"), fig)
