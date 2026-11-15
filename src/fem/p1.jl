# P1 fields on the elements: a field given at the vertices, linear in each element whatever its nodes (the pore
# pressure, the temperature), its corners and its values at the quadrature points.

export p1_weights

"""
    p1_weights(Val(NN), T2) -> SMatrix{3,NN,T2}

The values of the three corner linear functions `Lᵢ` at an element's `NN` nodes (corners 1–3, then the edge nodes
4 = (1,2), 5 = (2,3), 6 = (3,1), then the bubble 7): `N̂ = W * N` interpolates `Lᵢ` by the element's own nodal basis,
which reproduces it exactly (it lies in the element's space), on straight and curved elements alike, and `∇N̂ = W * ∇N`.
"""
function p1_weights(::Val{3}, ::Type{T2}) where {T2}
    return SMatrix{3,3,T2}(I)
end
function p1_weights(::Val{6}, ::Type{T2}) where {T2}
    h, z, o = T2(0.5), zero(T2), one(T2)
    return SMatrix{3,6,T2}(o, z, z, z, o, z, z, z, o, h, h, z, z, h, h, h, z, h)
end
function p1_weights(::Val{7}, ::Type{T2}) where {T2}
    t = T2(1 / 3)
    return hcat(p1_weights(Val(6), T2), SVector{3,T2}(t, t, t))
end

# the field `x`'s values at element `e`'s three corners
@inline function corners(x, e2n, e)
    return SVector(x[e2n[1, e]], x[e2n[2, e]], x[e2n[3, e]])
end

# the field `x` (`xₙ` given: its change over the step) at quadrature point `q` of element `e`, linear from its corners
@inline function point_value(x, xₙ, e2n, geo::FiniteElements{T2,NN}, e, q) where {T2,NN}
    return dot(p1_weights(Val(NN), T2) * geo.N[q], corners(x, e2n, e) - corners(xₙ, e2n, e))
end
@inline function point_value(x, e2n, geo::FiniteElements{T2,NN}, e, q) where {T2,NN}
    return dot(p1_weights(Val(NN), T2) * geo.N[q], corners(x, e2n, e))
end

# a vertex field's held values (its Dirichlet condition): `x[i] = value[i]` where `held[i]`
function hold!(x, held, value)
    for i ∈ eachindex(x)
        held[i] && (x[i] = value[i])
    end
    return x
end

# a vertex field's residual with nothing at the held vertices
function release!(r, held)
    for i ∈ eachindex(r)
        held[i] && (r[i] = zero(eltype(r)))
    end
    return r
end
