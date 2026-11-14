# Moved from dump/tang/common.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Shared pieces for the reproduction of Tang et al. (2025, GMD 18:4743), reference/library/articles/mpm/hydromechanical/tang-etal-2025-stabilized-two-phase-material.pdf
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles, Plots

# the vertex nearest to x
function nearest_vertex(mesh, x)
    return argmin([norm(y - SVector{2}(x)) for y ∈ mesh.x[1:mesh.nv]])
end
