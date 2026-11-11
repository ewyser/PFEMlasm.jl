# Moved from dump/tang/common.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Shared pieces for the reproduction of Tang et al. (2025, GMD 18:4743), refs/benchmarks/gmd-18-4743-2025.pdf
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles, Plots

# consistent nodal forces of a uniform traction t (a vector, Pa) on the top edges (z = ztop) within x ∈ [a, b]
function top_traction(mesh, t::SVector{2,Float64}, ztop; a=-Inf, b=Inf)
    F = zeros(SVector{2,Float64}, length(mesh.x))
    on(i) = abs(mesh.x[i][2] - ztop) < 1e-9 && a - 1e-9 ≤ mesh.x[i][1] ≤ b + 1e-9
    for e ∈ axes(mesh.e2n, 2), (k, (i, j)) ∈ enumerate(((1, 2), (2, 3), (3, 1)))
        p, q = mesh.e2n[i, e], mesh.e2n[j, e]
        (on(p) && on(q)) || continue
        L = norm(mesh.x[p] - mesh.x[q])
        F[p] += t * L / 6
        F[q] += t * L / 6
        F[mesh.e2n[3 + k, e]] += t * 4L / 6
    end
    return F
end
# the vertex nearest to x
function nearest_vertex(mesh, x)
    return argmin([norm(y - SVector{2}(x)) for y ∈ mesh.x[1:mesh.nv]])
end
