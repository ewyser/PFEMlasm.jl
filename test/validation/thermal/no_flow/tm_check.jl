# Moved from dump/thermal/tm_check.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Thermal step 2 checks, thermo-mechanics on one load step or a few time steps (one step, `relax!(…; thermal)`: the temperature relaxed with the displacement), against exact
# solutions (Hencky, plane strain, no gravity):
# (1) free heating, rollers on the left and the base: τxx = τzz = 0, the in-plane stretch exp((1+ν)βΔT), τyy = −E βΔT
#     (the plane's thermal stress; Hencky's log strains: in-plane νb elastic + b thermal, out of plane −b elastic);
# (2) all sides rollers: no displacement, p = 3KβΔT;
# (3) a column heated at its free top, rollers on the sides and the base (uniaxial strain): the top's displacement
#     ∫(exp(c) − 1)dZ, c = (1+ν)/(1−ν) β ΔT(Z, t), ΔT the conduction series; displacement (T6) and mixed (T7) forms;
# (4) shear heating, adiabatic (κ = 0): plane-strain compression of a von Mises block past yield, χ = 1: each step's
#     C ΔT equals the plastic work, |τzz| Δln λz/Jₙ once the flow is steady (τ constant).
using PFEMlasm, StaticArrays, LinearAlgebra, CairoMakie
include(joinpath(@__DIR__, "..", "..", "common", "results.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "period.jl"))
withT = (; unknowns=(:u, :T), skeleton=(; cs=2.0e6, κs=2.0))   # a body with a temperature among its fields (`body`, `test/period.jl`)
say(xs...) = (println(xs...); flush(stdout))
const P = PFEMlasm
E, ν, β = 1.0e7, 0.3, 1.0e-4
K, G = get_elastic_moduli(E, ν)
model = VonMises{Float64,2}(G, K, 0.0, 1.0e12, 1.0e12)
g0 = SVector(0.0, 0.0)
roll = domain(; left=Roller(), bottom=Roller())                     # left: x held, base: z held
# (1)
m  = TriMesh(rectangle_triangles((1.0, 1.0), (4, 4))...; element=T6Element())
B  = discretum(m, model, 1000.0; withT..., roll...)
ΔT = 50.0
th = Continuum(Space(; groups=[Group("all", Block([-1e3, -1e3], [1e3, 1e3]); boundary=false)]), Time(),
               Physics(; skeleton=Skeleton(; ρs=1.0, cs=2.0e6, κs=2.0, β), unknowns=(:T,),
                       conditions=Conditions(; groups=[GroupCondition("all", HeldTemperature(; T=ΔT))])))
it, ok, _ = P.relax!(B, g0; thermal=th, Δt=1.0)
b  = β * ΔT
ux = maximum(getindex.(B.mechanical.u, 1))
τ1 = maximum(t -> maximum(abs, get_tensor(t)[[1, 2], [1, 2]]), B.state.τ)
τy = sum(t -> get_tensor(t)[3, 3], B.state.τ) / length(B.state.τ)
say("(1) free heating: accepted $ok in $it iterations; u_right ", ux, " exact ", exp((1 + ν) * b) - 1,
        " (rel. ", abs(ux / (exp((1 + ν) * b) - 1) - 1), "); max |τ in plane| ", τ1, " Pa; τyy ", τy, " exact ", -E * b,
        " (rel. ", abs(τy / (-E * b) - 1), "); T ", extrema(B.thermal.T))
record_result(@__DIR__, "tm_check"; free_heating=abs(ux / (exp((1 + ν) * b) - 1) - 1), plane_strain_tyy=abs(τy / (-E * b) - 1))
# (2)
B2 = discretum(m, model, 1000.0; withT..., domain((1, 1); left=Roller(), right=Roller(), bottom=Roller(), top=Roller())...)
it, ok, _ = P.relax!(B2, g0; thermal=th, Δt=1.0)
p2 = extrema(t -> t.p, B2.state.τ)
say("(2) all rollers: max |u| ", maximum(norm, B2.mechanical.u), " m; p in ", p2, " exact 3KβΔT = ", 3K * b, " (rel. ", maximum(abs.(p2 ./ (3K * b) .- 1)), ")")
record_result(@__DIR__, "tm_check"; rollers=maximum(abs.(p2 ./ (3K * b) .- 1)))
# (3)
H, κ, C = 1.0, 2.0, 2.0e6
D  = κ / C
series(ζ, τ) = sum(2 / M * sin(M * ζ / H) * exp(-M^2 * τ) for M ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
c(Z, τ) = (1 + ν) / (1 - ν) * β * 100 * (1 - series(H - Z, τ))               # ΔT = 100 K at the top
Zs = range(0, H, 2001)
utop(τ) = sum((exp(c(Z, τ)) - 1) for Z ∈ Zs) * step(Zs) - (exp(c(0, τ)) - 1 + exp(c(H, τ)) - 1) / 2 * step(Zs)
fig = Figure(; size=(1500, 480))
ax3 = Axis(fig[1, 1]; xlabel="Dt/H²", ylabel="top displacement [mm]", title="(3) column heated at its top: exact (line)")
τs  = range(0, 0.3, 61)
lines!(ax3, τs, 1e3 .* utop.(τs); color=:black)
for (el, mixed, mk) ∈ ((T6Element(), false, :circle), (T7Element(), true, :utriangle))
    mc = TriMesh(rectangle_triangles((0.1, H), (1, 20))...; element=el)
    Bc = discretum(mc, VonMises{Float64,2}(G, K, 0.0, 1.0e12, 1.0e12), 1000.0; withT..., domain((0.1, Inf); left=Roller(), right=Roller(), bottom=Roller())...)
    thc = Continuum(Space(; groups=[Group("top", Block([-1e3, H], [1e3, H]))]), Time(),
                    Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ, β), unknowns=(:T,),
                            conditions=Conditions(; groups=[GroupCondition("top", HeldTemperature(; T=100.0))])))
    top = findfirst(i -> mc.x[i][2] > H - 1e-9, 1:mc.nv)
    ts, us, its = [0.0], [0.0], Int[]
    Δt = 0.005H^2 / D
    for k ∈ 1:60
        it, ok, _ = P.relax!(Bc, g0; thermal=thc, Δt, mixed)
        ok === :converged || error("(3) step $k not accepted ($ok)")
        push!(ts, k * Δt * D / H^2); push!(us, Bc.mechanical.u[top][2]); push!(its, it)
    end
    err = maximum(abs.(us .- utop.(ts))) / utop(0.3)
    say("(3) $(typeof(el)) mixed=$mixed: max |u_top − exact| / u_top(0.3) = ", round(err, sigdigits=3),
            ", DR iterations per step ", round(Int, sum(its) / length(its)))
    scatter!(ax3, ts, 1e3 .* us; marker=mk, label="$(typeof(el))$(mixed ? " mixed" : "")")
end
axislegend(ax3; position=:rb)
# (4)
c0 = 2.0e4
mv = VonMises{Float64,2}(G, K, 0.0, c0, c0)
m4 = TriMesh(rectangle_triangles((1.0, 1.0), (2, 2))...; element=T6Element())
B4 = discretum(m4, mv, 1000.0; withT..., domain((Inf, 1); left=Roller(), bottom=Roller())...,   # pressed by its top's particles (a group:
          groups=[target("top", Block([-1.0e3, 1.0], [1.0e3, 1.0]), Roller())])   # a side is a wall where the nodes are)
th4 = Continuum(Space(), Time(), Physics(; skeleton=Skeleton(; ρs=1.0, cs=2.0e6, κs=0.0, χ=1.0), unknowns=(:T,)))
H4, rows = 1.0, []
for k ∈ 1:30
    Hn = 1 - (k - 1) * 0.002
    guess = [SVector(0.0, x[2] > Hn - 1e-9 ? -0.002 : 0.0) for x ∈ B4.mesh.x]
    Tn, Jn = copy(B4.thermal.T), sum(B4.state.J) / length(B4.state.J)
    it, ok, _ = P.relax!(B4, g0; thermal=th4, Δt=1.0, plastic=true, guess)
    ok === :converged || error("(4) step $k not accepted ($ok)")
    ΔT = sum(B4.thermal.T .- Tn) / length(Tn)
    τz = sum(t -> get_tensor(t)[2, 2], B4.state.τ) / length(B4.state.τ)
    push!(rows, (; k, ΔT, ΔTex=abs(τz) * log(Hn / (Hn - 0.002)) / Jn / 2.0e6, spread=maximum(B4.thermal.T) - minimum(B4.thermal.T), it))
end
r = rows[end]
say("(4) adiabatic compression, last step: ΔT = ", r.ΔT, " K, |τzz| Δln λ/(Jₙ C) = ", r.ΔTex, " (rel. ", abs(r.ΔT / r.ΔTex - 1),
        "); temperature spread ", r.spread, " K; ", r.it, " iterations; T now ", round(maximum(B4.thermal.T), sigdigits=4), " K")
record_result(@__DIR__, "tm_check"; shear_heating=abs(r.ΔT / r.ΔTex - 1))
ax4 = Axis(fig[1, 2]; xlabel="step", ylabel="ΔT per step [mK]", title="(4) adiabatic shear heating: steady-flow value (line)")
scatter!(ax4, [x.k for x ∈ rows], 1e3 .* [x.ΔT for x ∈ rows]); lines!(ax4, [x.k for x ∈ rows], 1e3 .* [x.ΔTex for x ∈ rows]; color=:black)
save(joinpath(@__DIR__, "out", "tm_check.png"), fig)
