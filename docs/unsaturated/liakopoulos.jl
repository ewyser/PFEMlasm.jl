# Liakopoulos's (1964) drainage test as Liu et al. (2024, CMAME 427:117013, §4.3) and Lewis & Schrefler model it: a 1 m
# column of Del Monte sand, saturated, water flowing down through it at zero pressure; at t = 0 the supply at the top
# stops (top impermeable) and the column drains through its base (pw = 0, fixed). Rollers on the sides. Liu's material:
# E = 1.3 MPa, ν = 0.4, ρs = 2000, ρw = 1000, n = 0.2975, the retention and conductivity of Eq 60 (`Liakopoulos()`).
# Two choices differ from Liu's, which they scaled for their explicit step: the conductivity 4.5e-6 m/s (Lewis &
# Schrefler's 4.5e-13 m², Yamaguchi et al.'s Table 2; Liu write 1e-6 then scale it by 1000) and real water, Kw = 2 GPa
# (Liu 20 MPa); g = 9.81.
# Reference: the same equations in 1D, small strain, on a fine finite-volume grid with the same time steps (backward
# Euler, the density one step late as in a consolidation): the 1D momentum integrates exactly, σ(z) = −g ∫_z^H ρ,
# ε = (σ + Sw pw − σ'₀)/M with M the oedometric modulus, and the fluid balance is solved by Newton.
# Usage: julia --project=../env liakopoulos.jl [nz=20] [scale=1]   (scale multiplies the time steps)
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles, CairoMakie

nz    = parse(Int, get(ARGS, 1, "20"))
scale = parse(Float64, get(ARGS, 2, "1"))
E, ν, ρs, ρw, n0, k, Kw, g, H = 1.3e6, 0.4, 2000.0, 1000.0, 0.2975, 4.5e-6, 2.0e9, 9.81, 1.0
ret   = Liakopoulos()
K, G  = get_elastic_moduli(E, ν)
M     = K + 4G / 3
ρ0    = (1 - n0) * ρs + n0 * ρw
# the time steps: fine while the top desaturates, then coarser; to 120 min
segs  = [(60.0, 2.0), (600.0, 10.0), (7200.0, 60.0)]          # (end time, Δt) [s]
tprof = [300.0, 600.0, 1200.0, 1800.0, 3600.0, 7200.0]          # 5, 10, 20, 30, 60, 120 min

# ---- PFEMlasm
mesh = TriMesh(rectangle_triangles((0.1, H), (2, nz))...; element=T7Element())
mech_sides = ["left" => Roller(), "right" => Roller(), "bottom" => PFEMlasm.Fixed()]   # (Makie exports Fixed too)
space = Space(; L=[0.1, Inf], groups=[Group("all", Block([-1e3, -1e3], [1e3, 1e3]); boundary=false), Group("base", Block([-1e3, 0.0], [1e3, 0.0]))])
material = Material(; skeleton=Skeleton(; ρs, n=n0, deforming=true,   # the porosity from the volume change; its density
                                          mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12)),
                                          hydraulic=HydraulicSkeleton(; k, retention=ret)),
                      water=Water(; Kw, ρw))                    # (1 − n0)ρs + n0ρw: ρ0, saturated
function column(drained)                                     # the conditions; drained: a group's name
    return Conditions(; G=g, sides=mech_sides, groups=[GroupCondition(drained, Drained())])
end
# the initial state: gravity on the saturated column over 1 s (one step), every vertex drained (pw = 0: the steady
# downward flow)
C    = Continuum(; space, material, fields=Fields(; u=0, pw=x -> 0.0))
B    = discretize(C, mesh)
nv   = B.mesh.nv
solve!(B, sequence(Evolution([Period(; duration=1.0, conditions=column("all"))]); steps=[TimeSteps(1.0)]))
t1   = B.progress.t                                                     # the drainage's start: its time from there
B.unknowns.u.u .= Ref(zero(SVector{2,Float64}))
X    = copy(B.mesh.x[1:nv])
col  = sort(filter(i -> X[i][1] < 1e-9, 1:nv), by=i -> X[i][2])
top  = col[end]
hist = [0.0 0.0]
prof = Dict{Float64,Vector{Float64}}()
after = (B, s) -> begin
    s.step == 0 && return                                      # each segment's start: already recorded
    t = B.progress.t - t1
    global hist = vcat(hist, [t B.unknowns.u.u[top][2]])
    for tp ∈ tprof
        abs(t - tp) < 1e-6 && (prof[tp] = B.unknowns.pw.pw[col])
    end
end
starts = [0.0; first.(segs)[1:end-1]]                          # the segments as periods, time running on
base   = column("base")                                         # then drained through its base only
drain  = Evolution([Period(; duration=tend - t0, conditions=k == 1 ? base : nothing) for (k, ((tend, _), t0)) ∈ enumerate(zip(segs, starts))])
wall = @elapsed r = solve!(B, sequence(drain; steps=[TimeSteps(Δt * scale) for (_, Δt) ∈ segs]); after)
its  = reduce(vcat, [x.iterations for x ∈ r])
zp = [X[i][2] for i ∈ col]
writedlm("liakopoulos_nz$(nz)_s$(scale)_prof.csv", hcat(zp, [prof[tp] for tp ∈ tprof]...), ',')
println("PFEMlasm: nz = $nz, $(length(its)) steps, $(round(wall, digits=1)) s, mean DR its ",
        "$(round(Int, sum(its) / length(its))), max $(maximum(its)); top settlement $(round(1e3 * hist[end, 2], sigdigits=4)) mm")

# ---- the 1D reference: N cells, nodes z_i = (i − 1)h, the base node drained
function reference(N, steps)
    h  = H / N
    z  = collect(range(0, H, length=N + 1))
    V  = fill(h, N + 1); V[1] = V[end] = h / 2
    p  = zeros(N + 1)                                          # pw at the nodes
    ρ  = fill(ρ0, N + 1)                                       # the mixture's density (lagged)
    # σ at node i: −g ∫_{z_i}^H ρ, the trapezoid of the nodal densities
    σtot(ρ) = [-g * sum((ρ[j] + ρ[j+1]) / 2 * h for j ∈ i:N; init=0.0) for i ∈ 1:N+1]
    σ0  = σtot(ρ)                                              # σ'₀ = σ₀ (pw = 0)
    ε   = zeros(N + 1)
    Sw(p)  = saturation(ret, p)
    kr(p)  = relative_conductivity(ret, Sw(p))
    hist = [0.0 0.0]
    prof = Dict{Float64,Vector{Float64}}()
    t  = 0.0
    for Δt ∈ steps
        pn, εn = copy(p), copy(ε)
        σ  = σtot(ρ)
        function R(p)
            r = zeros(N + 1)
            for i ∈ 2:N+1
                εi  = (σ[i] + Sw(p[i]) * p[i] - σ0[i]) / M
                r[i] = V[i] * (n0 * (Sw(p[i]) - Sw(pn[i])) + n0 * Sw(p[i]) / Kw * (p[i] - pn[i]) + Sw(p[i]) * (εi - εn[i]))
            end
            for i ∈ 1:N                                        # the flux up through the face between i and i+1
                q = -(k * kr((p[i] + p[i+1]) / 2) / (ρw * 9.81)) * ((p[i+1] - p[i]) / h + ρw * g)
                r[i+1] -= Δt * q                               # enters node i+1 from below
                r[i]   += Δt * q
            end
            r[1] = p[1]                                        # drained base
            return r
        end
        for it ∈ 1:50                                          # Newton, the tridiagonal Jacobian by coloured differences
            r  = R(p)
            maximum(abs, r[2:end]) < 1e-14 && break
            Jd, Jl, Ju = zeros(N + 1), zeros(N), zeros(N)
            for c ∈ 0:2
                δ  = [mod(i - 1, 3) == c ? 1e-3 * max(1.0, abs(p[i]) * 1e-4) : 0.0 for i ∈ 1:N+1]
                dr = (R(p .+ δ) .- r)
                for i ∈ 1:N+1
                    mod(i - 1, 3) == c || continue
                    Jd[i] = dr[i] / δ[i]
                    i > 1 && (Ju[i-1] = dr[i-1] / δ[i])
                    i ≤ N && (Jl[i] = dr[i+1] / δ[i])
                end
            end
            p .-= Tridiagonal(Jl, Jd, Ju) \ r
        end
        ε  = [(σ[i] + Sw(p[i]) * p[i] - σ0[i]) / M for i ∈ 1:N+1]
        ρ  = ρ .+ ρw * n0 .* (Sw.(p) .- Sw.(pn))               # the water gained, for the next step
        t += Δt
        hist = vcat(hist, [t sum((ε[i] + ε[i+1]) / 2 * h for i ∈ 1:N)])
        for tp ∈ tprof
            abs(t - tp) < 1e-6 && (prof[tp] = copy(p))
        end
    end
    return z, hist, prof
end
steps = Float64[]
let t = 0.0
    for (tend, Δt) ∈ segs
        while tend - t > 1e-6
            push!(steps, min(Δt * scale, tend - t)); t += steps[end]
        end
    end
end
zr, hr, pr = reference(400, steps)
e_p = maximum(maximum(abs.(prof[tp] .- [pr[tp][round(Int, z / (H / 400)) + 1] for z ∈ zp])) for tp ∈ tprof)
e_u = maximum(abs.(hist[:, 2] .- hr[:, 2])) / maximum(abs.(hr[:, 2]))
println("against the 1D reference (400 cells): max |Δpw| $(round(e_p, sigdigits=3)) Pa (of $(round(maximum(abs, pr[7200.0]), sigdigits=3))), ",
        "max |Δu_top|/max|u_top| $(round(e_u, sigdigits=3))")
writedlm("liakopoulos_nz$(nz)_s$(scale)_hist.csv", hist, ',')

# ---- figure: pore pressure, saturation, settlement
fig = Figure(size=(1300, 420))
a1 = Axis(fig[1, 1]; xlabel="pore pressure pw [kPa]", ylabel="z [m]", title="pore pressure")
a2 = Axis(fig[1, 2]; xlabel="degree of saturation Sw", ylabel="z [m]", title="saturation")
a3 = Axis(fig[1, 3]; xlabel="t [min]", ylabel="top settlement [mm]", title="settlement")
for (j, tp) ∈ enumerate(tprof)
    c = Makie.wong_colors()[mod1(j, 7)]
    lines!(a1, pr[tp] ./ 1e3, zr; color=c, linestyle=:dash)
    scatter!(a1, prof[tp] ./ 1e3, zp; color=c, markersize=7, label="$(round(Int, tp / 60)) min")
    lines!(a2, saturation.(Ref(ret), pr[tp]), zr; color=c, linestyle=:dash)
    scatter!(a2, saturation.(Ref(ret), prof[tp]), zp; color=c, markersize=7)
end
lines!(a3, hr[:, 1] ./ 60, -1e3 .* hr[:, 2]; color=:black, linestyle=:dash, label="1D reference")
lines!(a3, hist[:, 1] ./ 60, -1e3 .* hist[:, 2]; color=:red, label="PFEMlasm")
axislegend(a1; position=:lb); axislegend(a3; position=:rb)
Label(fig[0, :], "Liakopoulos drainage: PFEMlasm (dots, $(2)×$(nz) T7) against the 1D reference (dashed)")
save("liakopoulos_nz$(nz)_s$(scale).png", fig)
