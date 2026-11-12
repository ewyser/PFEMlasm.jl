# O'Hare et al. (2026) §4.1, the shear layer, from its case file (test/case/micropolar/shear_layer_<kind>_<mesh>_case.toml):
# the shear stress against the top displacement after each load step, and the final state (χ, θ per point, and the
# body, serialised, for the field plots).
# julia -t 2 --project=test/validation test/validation/mechanics/micropolar/shear_layer.jl micropolar coarse
mkpath(joinpath(@__DIR__, "out"))
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles, Serialization
kind, mesh = length(ARGS) ≥ 2 ? (ARGS[1], ARGS[2]) : ("micropolar", "coarse")
case = load_case(joinpath(@__DIR__, "..", "..", "..", "case", "micropolar", "shear_layer_$(kind)_$(mesh)_case.toml"))
B    = case_body(case)
top  = argmax(i -> B.mesh.x[i][2], 1:B.mesh.nv)
hist = Tuple{Float64,Float64,Float64}[(0.0, 0.0, 0.0)]
# the top's shear traction from the average-stress theorem: ∫σ_xz dv = F_x,top · H (the base is at z = 0, the free sides
# carry no x traction, the held uz only z reactions), so F/A = ∫τ_xz dV / V with V the initial volume (H and the top's width
# do not change).
function traction(B)
    geo = Geometry(B.mesh)
    return sum(B.mp.τ[i][1, 2] / B.J[i] * geo.dΩ[i] for i ∈ CartesianIndices(B.J)) / sum(geo.dΩ)
end
function after(B, s)
    s.step > 0 || return
    push!(hist, (B.u[top][1], traction(B), maximum(B.ϵp)))
    println("step $(s.step): load $(round(100s.load, digits=2)) %, top u $(round(1e3hist[end][1], digits=3)) mm, ",
            "τ $(round(hist[end][2] / 1e6, digits=2)) MPa, χmax $(round(hist[end][3], sigdigits=3)), $(round(time() - t₀)) s")
    flush(stdout)
end
t₀ = time()
st   = only(case_stages(case))
t    = @elapsed try
    load!(B; G=0.0, lstps=Int(stage_option(case, st, "lstps")), plastic=true, after, verbose=true)
catch err
    println("stopped: ", sprint(showerror, err))
end
writedlm(joinpath(@__DIR__, "out", "shear_layer_$(kind)_$(mesh)_curve.csv"), [first.(hist) getindex.(hist, 2) last.(hist)], ',')
geo  = Geometry(B.mesh)
xq   = vec(geo.xq)
writedlm(joinpath(@__DIR__, "out", "shear_layer_$(kind)_$(mesh)_points.csv"),
         hcat(getindex.(xq, 1), getindex.(xq, 2), vec(B.ϵp), vec([dot(geo.N[q], B.mp.θ[B.mesh.e2n[:, e]]) for q ∈ axes(B.J, 1), e ∈ axes(B.J, 2)])), ',')
serialize(joinpath(@__DIR__, "out", "shear_layer_$(kind)_$(mesh)_body.jls"), B)
println("$kind $mesh: $(length(hist) - 1) steps, top u = $(round(1e3 * hist[end][1], digits=2)) mm, τ = $(round(hist[end][2] / 1e6, digits=2)) MPa, χmax = $(round(hist[end][3], sigdigits=3)), $(round(t)) s")
