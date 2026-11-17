# Moved from dump/duretz/from_case.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Test 1 from its case file through run_case: must match run.jl's h = 40 m run (σ̄ = 27.25 MPa, ϵ̄p = 3.76e-4 at the end).
using PFEMlasm
const P = PFEMlasm
case = load_case(joinpath(@__DIR__, "..", "..", "case", "duretz", "duretz_case.toml"))
get!(case.settings.options, "plot", Dict{String,Any}())["status"] = "off"   # the file sets no plot options
t = @elapsed B, its = run_case(case; verbose=false)
geo = P.FiniteElements(B.mesh)
V = sum(geo.dΩ)
σ̄ = sum(get_τII(B.state.τ[i]) / B.state.J[i] * geo.dΩ[i] for i ∈ eachindex(B.state.τ)) / V
ϵ̄p = sum(B.state.ϵp[i] * geo.dΩ[i] for i ∈ eachindex(B.state.ϵp)) / V
println("from the case: σ̄ = $(round(σ̄ / 1e6, digits=3)) MPa, ϵ̄p = $(round(ϵ̄p, sigdigits=3)), $(length(its)) steps, $(sum(its)) DR iterations, $(round(t)) s")
