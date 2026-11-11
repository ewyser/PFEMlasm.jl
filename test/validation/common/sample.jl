# the P1 temperature at points: each point's element (barycentric, brute force) and its corners' values
using StaticArrays
function locate(m, pts)
    out = Tuple{Int,SVector{3,Float64}}[]
    for p ∈ pts
        found = false
        for e ∈ axes(m.e2n, 2)
            a, b, c = m.x[m.e2n[1, e]], m.x[m.e2n[2, e]], m.x[m.e2n[3, e]]
            M = [b - a c - a]
            ξ = M \ (p - a)
            λ = SVector(1 - ξ[1] - ξ[2], ξ[1], ξ[2])
            if all(λ .≥ -1e-10)
                push!(out, (e, λ)); found = true; break
            end
        end
        found || error("point $p outside the mesh")
    end
    return out
end
function sample(m, T, loc)
    return [sum(λ[k] * T[m.e2n[k, e]] for k ∈ 1:3) for (e, λ) ∈ loc]
end
