# Moved from dump/duretz/run.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Test 1 of Duretz et al. (2018): 35 increments Δε = 5e-5 of pure shear, each one step solved by DR (`relax!`, plastic), started from
# the homogeneous field Δu = (−Δε (x − L/2), Δε (y − H/2)), its normal components held on the sides (free slip).
# Usage: julia -t 8 --project=.. run.jl <h> <h_inc> [element]
include(joinpath(@__DIR__, "duretz_setup.jl"))
using JLD2, StaticArrays, LinearAlgebra
h, hi = parse(Float64, get(ARGS, 1, "40")), parse(Float64, get(ARGS, 2, "10"))
element = get(ARGS, 3, "T6straight")
B   = case_discretum(duretz_case(; h, hinc=hi, element))
Δε  = 5.0e-5
tag = "h$(Int(h))_$(element)"
println("$tag: $(size(B.mesh.e2n, 2)) elements, $(length(B.mesh.x)) nodes")
series = (; ε=[0.0], σ=[0.0], ϵp=[0.0], P=[0.0], it=[0], wall=[0.0])
snaps  = Dict{Int,Any}()
for k ∈ 1:35
    guess = [SVector(-Δε * (x[1] - L / 2), Δε * (x[2] - H / 2)) for x ∈ B.mesh.x]
    wall  = @elapsed it, ok = P.relax!(B, SVector(0.0, 0.0); plastic=true, guess, solver=Solver(; itmax=2_000_000))
    ok === :converged || error("increment $k not accepted after $it iterations ($ok)")
    geo = P.FiniteElements(B.mesh)
    V   = sum(geo.dΩ)
    σ̄   = sum(get_τII(B.state.τ[i]) / B.state.J[i] * geo.dΩ[i] for i ∈ eachindex(B.state.τ)) / V
    ϵ̄p  = sum(B.state.ϵp[i] * geo.dΩ[i] for i ∈ eachindex(B.state.ϵp)) / V
    push!(series.ε, k * Δε); push!(series.σ, σ̄); push!(series.ϵp, ϵ̄p); push!(series.it, it); push!(series.wall, wall)
    println("ε = $(round(k * Δε, sigdigits=3)): σ̄ = $(round(σ̄ / 1e6, digits=3)) MPa, ϵ̄p = $(round(ϵ̄p, sigdigits=3)), ",
            "max ϵp = $(round(maximum(B.state.ϵp), sigdigits=3)), $it DR iterations, $(round(wall, digits=1)) s")
    if k ∈ (25, 27, 35)
        snaps[k] = (; xq=vec(copy(geo.xq)), ϵp=vec(copy(B.state.ϵp)), p=vec([B.state.τ[i].p / B.state.J[i] for i ∈ eachindex(B.state.τ)]),
                      u=copy(B.mechanical.u[1:B.mesh.nv]), x=copy(B.mesh.x[1:B.mesh.nv]), e2n=copy(B.mesh.e2n[1:3, :]))
    end
    jldsave(joinpath(@__DIR__, "out", "duretz_$tag.jld2"); series, snaps)
end
