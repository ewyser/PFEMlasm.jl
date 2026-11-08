export Geometry

"""
    Geometry{T2,NQ}

What the element integrals need on a configuration (in the updated Lagrangian solve, the load step's start), per element
and quadrature point `q` of the T7 rule (FEMTools' 7-point Dunavant rule, `integration_points.jl`).

# Fields
- `N ::NTuple{NQ,SVector{7,T2}}`: the shape functions at each quadrature point (the same in every element).
- `∇N ::Matrix{SMatrix{7,2,T2,14}}`: their spatial gradients, `∂Nₐ/∂xⱼ` in row `a`, `NQ × elements`.
- `dΩ ::Matrix{T2}`: the quadrature weight times `det J` [m²], `NQ × elements`.
- `xq ::Matrix{SVector{2,T2}}`: the quadrature points' coordinates [m], `NQ × elements`.

`NQ` is the number of quadrature points per element (7).

# Constructors
- `Geometry(mesh, ref)`: on `mesh.x`, `ref = ReferenceElement(QuadraticElement{2,7})`.

# Throws
- `ArgumentError` for an element of non-positive area (inverted or degenerate).
"""
struct Geometry{T2,NQ}
    N  ::NTuple{NQ,SVector{7,T2}}
    ∇N ::Matrix{SMatrix{7,2,T2,14}}
    dΩ ::Matrix{T2}
    xq ::Matrix{SVector{2,T2}}
end

function Geometry(mesh::TriMesh{T2}, ref::ReferenceElement) where {T2}
    ip = ref.integration_points
    NQ = length(ip.ω)
    ne = size(mesh.e2n, 2)
    N  = shape_function_values(ref)
    Gr = ntuple(q -> reference_gradients(ref, ip.ξ[q], ip.η[q]), NQ)
    ∇N = Matrix{SMatrix{7,2,T2,14}}(undef, NQ, ne)
    dΩ = Matrix{T2}(undef, NQ, ne)
    xq = Matrix{SVector{2,T2}}(undef, NQ, ne)
    Threads.@threads for e ∈ 1:ne
        X = element_coordinates(mesh, e)
        for q ∈ 1:NQ
            Jq = X' * Gr[q]                                  # ∂x/∂ξ, 2 × 2
            dJ = det(Jq)
            dJ > 0 || throw(ArgumentError("element $e has non-positive area at quadrature point $q (det J = $dJ)"))
            ∇N[q, e] = Gr[q] * inv(Jq)
            dΩ[q, e] = dJ * ip.ω[q]
            xq[q, e] = X' * N[q]
        end
    end
    return Geometry{T2,NQ}(N, ∇N, dΩ, xq)
end

# the 7 × 2 matrix of reference gradients `∂Nₐ/∂ξⱼ` at (ξ, η)
@inline function reference_gradients(ref::ReferenceElement, ξ, η)
    return _gradient_matrix(eval_shape_function_gradient(ref, (ξ, η)))
end

# the 7 × 2 matrix of an element's node coordinates
@inline function element_coordinates(mesh::TriMesh{T2}, e::Int) where {T2}
    x = mesh.x
    n = mesh.e2n
    return SMatrix{7,2,T2,14}(x[n[1, e]][1], x[n[2, e]][1], x[n[3, e]][1], x[n[4, e]][1], x[n[5, e]][1], x[n[6, e]][1], x[n[7, e]][1],
                              x[n[1, e]][2], x[n[2, e]][2], x[n[3, e]][2], x[n[4, e]][2], x[n[5, e]][2], x[n[6, e]][2], x[n[7, e]][2])
end
