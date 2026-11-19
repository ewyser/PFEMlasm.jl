# Moved from dump/cases/tang.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Tang et al.'s two cases from their files through run_case: the strip load's largest displacement (theirs 6.737 mm,
# Fig 11) and the self-weight block's pore pressure at P1 (1, 0) and P2 (1, 1) at 0.1 and 0.5 s (theirs, Fig 19: P1 21
# and 17.2 kPa, P2 7.0 kPa at 0.5 s). julia -t 2 --project=.. tang.jl
using PFEMlasm, LinearAlgebra
root = joinpath(@__DIR__, "..", "..", "case", "tang")
t = @elapsed B, r = run_case(load_case(joinpath(root, "tang_strip_case.toml")))
um = norm.(B.unknowns.u.u); i = argmax(um)
println("strip: max |u| = $(round(1e3 * um[i], sigdigits=4)) mm at $(round.(B.mesh.x[i] - B.unknowns.u.u[i], digits=2)) (Tang 6.737 mm, top-left corner), $(round(t)) s")
c  = load_case(joinpath(root, "tang_selfweight_case.toml"))
P  = Dict{Float64,Tuple{Float64,Float64}}()
nearest(B, x) = argmin([norm(B.mesh.x[k] - B.unknowns.u.u[k] - x) for k ∈ 1:B.mesh.nv])
B0 = case_discretum(c); i1, i2 = nearest(B0, [1.0, 0.0]), nearest(B0, [1.0, 1.0])
for te ∈ (0.1, 0.5)
    c.settings.sequence[1]["duration"] = te
    t = @elapsed B, r = run_case(c)
    println("self-weight, t = $te s: P1 $(round(B.unknowns.pw.pw[i1] / 1e3, digits=1)) kPa, P2 $(round(B.unknowns.pw.pw[i2] / 1e3, digits=1)) kPa, $(round(t)) s")
end
