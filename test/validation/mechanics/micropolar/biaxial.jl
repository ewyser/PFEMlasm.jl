# O'Hare et al. (2026) §4.2, the plane strain biaxial test, from its case file (test/case/micropolar/biaxial_h<h>_psi<ψ>_case.toml):
# the macroscopic stress (the top force over the initial width) against the axial strain after each load step, and the
# final state. The top force from the average-stress theorem: ∫σ_zz dV = F_top · H (σᵢⱼ,ⱼ = 0 suffices, so it holds for the
# non-symmetric Cosserat stress; the base, the left roller and the free right side carry no vertical load times height).
# julia -t 2 --project=test/validation test/validation/mechanics/micropolar/biaxial.jl h2.5_psi10
mkpath(joinpath(@__DIR__, "out"))
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
tag  = isempty(ARGS) ? "h2.5_psi10" : ARGS[1]
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "micropolar", "biaxial_$(tag)_case.toml"))
B    = case_body(case)
W, H = case.layout.L
function force(B)
    geo = Geometry(B.mesh)
    Hc  = maximum(x -> x[2], B.mesh.x)
    return sum(B.mp.τ[i][2, 2] / B.J[i] * geo.dΩ[i] for i ∈ CartesianIndices(B.J)) / Hc
end
hist = Tuple{Float64,Float64,Float64}[(0.0, 0.0, 0.0)]
after(B, s) = s.step > 0 && push!(hist, (-minimum(u -> u[2], B.u) / H, -force(B) / W, maximum(B.ϵp)))
st   = only(case_stages(case))
t    = @elapsed try
    load!(B; G=0.0, lstps=Int(stage_option(case, st, "lstps")), plastic=true, after, verbose=true,
          remesh_angle=Float64(case_option(case, "mesh.remesh")))
catch err
    println("stopped: ", sprint(showerror, err))
end
writedlm(joinpath(@__DIR__, "out", "biaxial_$(tag)_curve.csv"), [first.(hist) getindex.(hist, 2) last.(hist)], ',')
geo = Geometry(B.mesh)
writedlm(joinpath(@__DIR__, "out", "biaxial_$(tag)_points.csv"),
         hcat(getindex.(vec(geo.xq), 1), getindex.(vec(geo.xq), 2), vec(B.ϵp)), ',')
using Serialization
serialize(joinpath(@__DIR__, "out", "biaxial_$(tag)_body.jls"), B)
println("$tag: $(length(hist) - 1) steps, strain $(round(100hist[end][1], digits=1)) %, σ = $(round(hist[end][2] / 1e3, digits=1)) kPa, χmax = $(round(hist[end][3], sigdigits=3)), $(round(t)) s")
