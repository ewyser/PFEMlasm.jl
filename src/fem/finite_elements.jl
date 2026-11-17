export FiniteElements

"""
    FiniteElements{T2,NN,NQ,L}

What the element integrals need on a configuration (in the updated Lagrangian solve, the load step's start), per element
and quadrature point `q` of the element's rule (`quadrature_rule`).

# Fields
- `N ::NTuple{NQ,SVector{NN,T2}}`: the shape functions at each quadrature point (the same in every element).
- `∇N ::Matrix{SMatrix{NN,2,T2,L}}`: their spatial gradients, `∂Nₐ/∂xⱼ` in row `a`, `NQ × elements`.
- `dΩ ::Matrix{T2}`: the quadrature weight times `det J` [m²], `NQ × elements`.
- `xq ::Matrix{SVector{2,T2}}`: the quadrature points' coordinates [m], `NQ × elements`.

`NN` is the number of nodes per element (3, 6, 7), `NQ` the number of quadrature points (3, 6, 7), `L = 2NN`.

# Constructors
- `FiniteElements(mesh)`: on `mesh.x`, for `mesh.element`. An isoparametric element maps its geometry from all its nodes, a
  straight one (`is_straight`) from its corners (the linear map).

# Throws
- `ArgumentError` for an element of non-positive area (inverted or degenerate).
"""
struct FiniteElements{T2,NN,NQ,L}
    N  ::NTuple{NQ,SVector{NN,T2}}
    ∇N ::Matrix{SMatrix{NN,2,T2,L}}
    dΩ ::Matrix{T2}
    xq ::Matrix{SVector{2,T2}}
end

function FiniteElements(mesh::TriMesh{T2}) where {T2}
    sf = ReferenceElement(shape_element(mesh.element, T2))
    ip = quadrature_rule(mesh.element, T2)
    return geometry(mesh, sf, ip, Val(nodes_per_element(mesh.element)), Val(length(ip.ω)))
end

function geometry(mesh::TriMesh{T2}, sf, ip, ::Val{NN}, ::Val{NQ}) where {T2,NN,NQ}
    ne = size(mesh.e2n, 2)
    N  = shape_function_values(sf, ip)
    Gr = ntuple(q -> _gradient_matrix(eval_shape_function_gradient(sf, (ip.ξ[q], ip.η[q]))), Val(NQ))
    ∇N = Matrix{SMatrix{NN,2,T2,2NN}}(undef, NQ, ne)
    dΩ = Matrix{T2}(undef, NQ, ne)
    xq = Matrix{SVector{2,T2}}(undef, NQ, ne)
    st = is_straight(mesh.element)
    G3 = SMatrix{3,2,T2,6}(-1, 1, 0, -1, 0, 1)                      # the linear map's reference gradients
    Threads.@threads for e ∈ 1:ne
        X = element_coordinates(mesh, e, Val(NN))
        for q ∈ 1:NQ
            if st                                                  # straight: the corners' linear map
                X3 = X[SVector(1, 2, 3), :]
                Jq = X3' * G3
                xq[q, e] = X3' * SVector(1 - ip.ξ[q] - ip.η[q], ip.ξ[q], ip.η[q])
            else                                                   # isoparametric: every node
                Jq = X' * Gr[q]
                xq[q, e] = X' * N[q]
            end
            dJ = det(Jq)
            dJ > 0 || throw(ArgumentError("element $e has non-positive area at quadrature point $q (det J = $dJ)"))
            ∇N[q, e] = Gr[q] * inv(Jq)
            dΩ[q, e] = dJ * ip.ω[q]
        end
    end
    return FiniteElements{T2,NN,NQ,2NN}(N, ∇N, dΩ, xq)
end

# the shape functions at the quadrature points of `element` (`FiniteElements`' `N`, the same in every element), without
# a mesh's geometry: what interpolating nodal values at the points needs
function quadrature_shapes(element::AbstractTriangleElement, ::Type{T2}) where {T2}
    return shape_function_values(ReferenceElement(shape_element(element, T2)), quadrature_rule(element, T2))
end

# the NN × 2 matrix of an element's node coordinates
@inline function element_coordinates(mesh::TriMesh{T2}, e::Int, ::Val{NN}) where {T2,NN}
    return element_values(mesh.x, mesh.e2n, e, Val(NN))
end
# the NN × 2 matrix of a nodal vector field `v` (positions, an increment, a velocity) on element `e`'s nodes (`e2n`):
# the one gather (until 2026-11-17 written out at each use)
@inline function element_values(v::AbstractVector{SVector{2,T2}}, e2n, e::Int, ::Val{NN}) where {T2,NN}
    return SMatrix{NN,2,T2,2NN}(ntuple(k -> v[e2n[(k - 1) % NN + 1, e]][(k - 1) ÷ NN + 1], Val(2NN)))
end
