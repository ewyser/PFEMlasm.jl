# Moved from dump/cases/exact.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# The exact case files through run_case: the hydrostatic column (pw = ρw g (H − z)) and the dry oedometer (settlement
# qH/M, M = E for ν = 0). julia --project=.. exact.jl
using PFEMlasm
include(joinpath(@__DIR__, "..", "common", "results.jl"))
root = joinpath(@__DIR__, "..", "..", "case")
B, r = run_case(load_case(joinpath(root, "darcy", "darcy_hydrostatic_case.toml")))
z = getindex.(B.mesh.x[1:B.mesh.nv], 2)
println("hydrostatic: max |pw − ρw g (10 − z)| = ", maximum(abs.(B.unknowns.pw.pw .- 1000 * 9.81 .* (10 .- z))), " Pa (of ", 1000 * 9.81 * 10, "), DR its ", r)
record_result(@__DIR__, "exact"; hydrostatic=maximum(abs.(B.unknowns.pw.pw .- 1000 * 9.81 .* (10 .- z))) / (1000 * 9.81 * 10))
B, r = run_case(load_case(joinpath(root, "oedometer", "oedometer_case.toml")))
s = -minimum(u[2] for u ∈ B.unknowns.u.u)
println("oedometer: settlement / (qH/M) = ", s / (1.0e4 * 10 / 1.0e7), ", DR its ", r)
record_result(@__DIR__, "exact"; oedometer=s / (1.0e4 * 10 / 1.0e7))
