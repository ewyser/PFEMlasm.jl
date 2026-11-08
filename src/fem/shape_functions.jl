# Copied from FEMTools.jl (MIT, Albert de Montserrat) @ 13837c7 : src/elements/shape_functions.jl lines 1-29, 61-159,
# 213-227, 417-457, 497-563: the container, T6, T7 and T3 shape functions, their evaluation; verbatim. Left out:
# lines, quads, 3D, and the ForwardDiff Jacobian (geometry.jl uses the stored gradients through _gradient_matrix)

"""
    ShapeFunctions(N, ∇N)
    ShapeFunctions(ElementType)

Container for shape functions `N` and their reference-coordinate gradients
`∇N`.

For an element constructor such as `ShapeFunctions(LinearElement{2, 3})`, `N`
and `∇N` are tuples of callable functions ordered by local node number.
"""
struct ShapeFunctions{SF, G} <: AbstractShapeFunction
    N::SF
    ∇N::G

    # Keep the tuple types concrete so callers can specialize on element order
    # and dimension without dynamic dispatch inside quadrature loops.
    ShapeFunctions(N, ∇N) = new{typeof(N), typeof(∇N)}(N, ∇N)
end

"""
    ShapeFunctions(::Type{T}) where {T<:AbstractElement{nDim, nVert}}

Construct shape functions for element type `T`.
"""
ShapeFunctions(::Type{T}) where {nDim, nVert, T<:AbstractElement{nDim, nVert}} = ShapeFunctions(T())
ShapeFunctions(::Type{LinearElement{nDim, nVert}}) where {nDim, nVert} =
    ShapeFunctions(LinearElement{nDim, nVert, Float64})
ShapeFunctions(::Type{QuadraticElement{nDim, nVert}}) where {nDim, nVert} =
    ShapeFunctions(QuadraticElement{nDim, nVert, Float64})

"""
    ShapeFunctions(::QuadraticElement{2, 6})

Return the six quadratic shape functions and gradients on the reference
triangle `ξ >= 0`, `η >= 0`, and `ξ + η <= 1`.
"""
function ShapeFunctions(::QuadraticElement{2, 6, T}) where T
    N1 = (ξ, η) -> begin
        L1 = 1 - ξ - η
        L1 * (2L1 - 1)
    end
    N2 = (ξ, η) -> ξ * (2ξ - 1)
    N3 = (ξ, η) -> η * (2η - 1)
    N4 = (ξ, η) -> 4 * (1 - ξ - η) * ξ
    N5 = (ξ, η) -> 4 * ξ * η
    N6 = (ξ, η) -> 4 * η * (1 - ξ - η)

    ∇N1 = (ξ, η) -> begin
        L1 = 1 - ξ - η
        (1 - 4L1, 1 - 4L1)
    end
    ∇N2 = (ξ, η) -> (4ξ - 1, zero(T))
    ∇N3 = (ξ, η) -> (zero(T), 4η - 1)
    ∇N4 = (ξ, η) -> (4 * (1 - 2ξ - η), -4ξ)
    ∇N5 = (ξ, η) -> (4η, 4ξ)
    ∇N6 = (ξ, η) -> (-4η, 4 * (1 - ξ - 2η))

    return ShapeFunctions((N1, N2, N3, N4, N5, N6), (∇N1, ∇N2, ∇N3, ∇N4, ∇N5, ∇N6))
end

"""
    ShapeFunctions(::QuadraticElement{2, 7})

Return the seven shape functions and gradients for the T7 element: the
standard T6 quadratic triangle enriched with a cubic bubble at the centroid.

Node layout (same as T6 for nodes 1–6; node 7 at the centroid):

```
    3
    |\\
    6  5
    |   \\
    1--4--2
       7 (centroid, at ξ=η=1/3)
```

The bubble function is `N7 = 27·L1·L2·L3` (value 1 at centroid, 0 on all
edges). Nodes 1–6 are corrected to preserve the Kronecker-delta and
partition-of-unity properties:

    Nᵢ = Nᵢ_T6 + N7/9    (corner nodes 1–3)
    Nᵢ = Nᵢ_T6 − 4·N7/9  (edge-midpoint nodes 4–6)
"""
function ShapeFunctions(::QuadraticElement{2, 7, T}) where T
    # Bubble and its partial derivatives
    bubble(ξ, η)   = T(27) * (1 - ξ - η) * ξ * η
    ∂b∂ξ(ξ, η)    = T(27) * η * (1 - 2ξ - η)
    ∂b∂η(ξ, η)    = T(27) * ξ * (1 - ξ - 2η)

    # Corner nodes: T6 function + bubble/9
    N1 = (ξ, η) -> begin
        L1 = 1 - ξ - η
        L1 * (2L1 - 1) + bubble(ξ, η) / 9
    end
    N2 = (ξ, η) -> ξ * (2ξ - 1) + bubble(ξ, η) / 9
    N3 = (ξ, η) -> η * (2η - 1) + bubble(ξ, η) / 9

    # Edge-midpoint nodes: T6 function − 4·bubble/9
    N4 = (ξ, η) -> 4 * (1 - ξ - η) * ξ - 4 * bubble(ξ, η) / 9
    N5 = (ξ, η) -> 4 * ξ * η            - 4 * bubble(ξ, η) / 9
    N6 = (ξ, η) -> 4 * η * (1 - ξ - η) - 4 * bubble(ξ, η) / 9

    # Bubble node
    N7 = (ξ, η) -> bubble(ξ, η)

    # Gradients — (∂N/∂ξ, ∂N/∂η)
    ∇N1 = (ξ, η) -> begin
        L1 = 1 - ξ - η
        (1 - 4L1 + ∂b∂ξ(ξ, η) / 9,
         1 - 4L1 + ∂b∂η(ξ, η) / 9)
    end
    ∇N2 = (ξ, η) -> (4ξ - 1 + ∂b∂ξ(ξ, η) / 9,
                           ∂b∂η(ξ, η) / 9)
    ∇N3 = (ξ, η) -> (      ∂b∂ξ(ξ, η) / 9,
                      4η - 1 + ∂b∂η(ξ, η) / 9)
    ∇N4 = (ξ, η) -> (4 * (1 - 2ξ - η) - 4 * ∂b∂ξ(ξ, η) / 9,
                      -4ξ               - 4 * ∂b∂η(ξ, η) / 9)
    ∇N5 = (ξ, η) -> (4η - 4 * ∂b∂ξ(ξ, η) / 9,
                      4ξ - 4 * ∂b∂η(ξ, η) / 9)
    ∇N6 = (ξ, η) -> (-4η               - 4 * ∂b∂ξ(ξ, η) / 9,
                      4 * (1 - ξ - 2η) - 4 * ∂b∂η(ξ, η) / 9)
    ∇N7 = (ξ, η) -> (∂b∂ξ(ξ, η), ∂b∂η(ξ, η))

    return ShapeFunctions(
        (N1, N2, N3, N4, N5, N6, N7),
        (∇N1, ∇N2, ∇N3, ∇N4, ∇N5, ∇N6, ∇N7),
    )
end

"""
    ShapeFunctions(::LinearElement{2, 3})

Return the three linear shape functions and constant gradients on the reference
triangle `ξ >= 0`, `η >= 0`, and `ξ + η <= 1`.
"""
function ShapeFunctions(::LinearElement{2, 3, T}) where T
    N1 = (ξ, η) -> 1 - ξ - η
    N2 = (ξ, η) -> ξ
    N3 = (ξ, η) -> η
    ∇N1 = (ξ, η) -> (-one(T), -one(T))
    ∇N2 = (ξ, η) -> (+one(T), zero(T))
    ∇N3 = (ξ, η) -> (zero(T), +one(T))
    return ShapeFunctions((N1, N2, N3), (∇N1, ∇N2, ∇N3))
end


"""
    eval_shape_function(element, coords)

Evaluate all shape functions of a `ReferenceElement` at reference coordinates
`coords`.

`coords` is an `NTuple`, for example `(ξ,)` on a line or `(ξ, η)` on a
two-dimensional reference element. The return value is an `SVector` ordered by
local node number.

# Examples
```jldoctest
julia> using StaticArrays

julia> el = ReferenceElement(LinearElement{1, 2});

julia> eval_shape_function(el, (0.0,))
2-element SVector{2, Float64} with indices SOneTo(2):
 0.5
 0.5
```
"""
@inline function eval_shape_function(element, coords::Tuple{T, Vararg{T}}) where {T}
    return _eval_shape_function(element.shape_functions.N, coords)
end

@inline eval_shape_function(element, coords::SVector) = eval_shape_function(element, tuple(coords...))

"""
    eval_shape_function_gradient(element, coords)

Evaluate the stored reference-coordinate gradients of all shape functions of a
`ReferenceElement` at `coords`.
"""
@inline function eval_shape_function_gradient(element, coords::Tuple{T, Vararg{T}}) where {T}
    return _eval_shape_function(element.shape_functions.∇N, coords)
end

@inline eval_shape_function_gradient(element, coords::SVector) =
    eval_shape_function_gradient(element, tuple(coords...))

@generated function _gradient_matrix(gradients::SVector{N, G}) where {N, G<:Tuple}
    M = fieldcount(G)
    entries = [:(gradients[$i][$j]) for j in 1:M for i in 1:N]
    return :(SMatrix{$N, $M}($(entries...)))
end


"""
    shape_function_values(element)
    shape_function_values(element, ip)

Return shape-function values of `element` evaluated at every quadrature point.

With one argument, the points are `element.integration_points`. Pass an
`IntegrationPoints` object `ip` to evaluate at a different quadrature rule
(e.g. a pressure element's shape functions at the velocity element's points).

The result is an `NTuple` of length `Nq` (number of quadrature points). Each
entry is an `SVector` of length `N` (number of local nodes) holding `Nᵢ(ξ_q)`
for node `i` at quadrature point `q`.  Used inside assembly kernels to form the
consistent mass matrix and source-term integrals.
"""
@inline function shape_function_values(element::ReferenceElement{T}, ip) where T<:AbstractElement{1}
    NQ = length(ip.ω)
    coords = ntuple(NQ) do q
        SVector(ip.ξ[q])
    end
    return ntuple(q -> eval_shape_function(element, coords[q]), NQ)
end


@inline function shape_function_values(element::ReferenceElement{T}, ip) where T<:AbstractElement{2}
    NQ = length(ip.ω)
    coords = ntuple(NQ) do q
        SVector(ip.ξ[q], ip.η[q])
    end
    return ntuple(q -> eval_shape_function(element, coords[q]), NQ)
end

@inline function shape_function_values(element::ReferenceElement{T}, ip) where T<:AbstractElement{3}
    NQ = length(ip.ω)
    coords = ntuple(NQ) do q
        SVector(ip.ξ[q], ip.η[q], ip.ζ[q])
    end
    return ntuple(q -> eval_shape_function(element, coords[q]), NQ)
end

@inline shape_function_values(element::ReferenceElement) = shape_function_values(element, element.integration_points)

"""
    _eval_shape_function(N, coords)

Evaluate every callable in the `NTuple` `N` at `coords` and return an
`SVector` of length `M`.

Uses `@generated` to unroll the evaluation loop at compile time, so the return
type is concretely known and the result can be used inside element assembly
kernels without dynamic dispatch.
"""
@generated function _eval_shape_function(N::T, coords) where {T<:Tuple}
    M = fieldcount(T)
    quote
        @inline
        Base.@nexprs $M i -> x_i = N[i](coords...)
        Base.@ncall $M SVector x
    end
end
