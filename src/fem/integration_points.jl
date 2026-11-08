# Copied from FEMTools.jl (MIT, Albert de Montserrat) @ 13837c7 : src/elements/integration_points.jl lines 1-29 and 145-202,
# the container and the T3, T6 and T7 rules; verbatim

"""
    IntegrationPoints{Dim, Nip, T}

Reference-coordinate integration points for an element.

Fields:
- `ξ`: first reference coordinate for each integration point.
- `η`: second reference coordinate, or `nothing` for 1D rules.
- `ζ`: third reference coordinate, or `nothing` for lower-dimensional rules.
- `ω`: integration weight for each integration point.
"""
struct IntegrationPoints{Dim, Nip, T} <: AbstractIntegrationPoints
    ξ::SVector{Nip, T}
    η::Union{SVector{Nip, T}, Nothing}
    ζ::Union{SVector{Nip, T}, Nothing}
    ω::SVector{Nip, T}
end

"""
    IntegrationPoints(::Type{T}) where {T<:AbstractElement{nDim, nVert}}

Construct integration points for element type `T`.
"""
IntegrationPoints(::Type{T}) where {nDim, nVert, T<:AbstractElement{nDim, nVert}} = IntegrationPoints(T())
IntegrationPoints(::Type{LinearElement{nDim, nVert}}) where {nDim, nVert} =
    IntegrationPoints(LinearElement{nDim, nVert, Float64})
IntegrationPoints(::Type{QuadraticElement{nDim, nVert}}) where {nDim, nVert} =
    IntegrationPoints(QuadraticElement{nDim, nVert, Float64})


"""
    IntegrationPoints(::LinearElement{2, 3})

Return a three-point degree-two rule on the reference triangle.
"""
function IntegrationPoints(::LinearElement{2, 3, T}) where T
    ξ = SVector(T.((1 / 6, 2 / 3, 1 / 6))...)
    η = SVector(T.((1 / 6, 1 / 6, 2 / 3))...)
    ζ = nothing
    ω = SVector(T.((1 / 6, 1 / 6, 1 / 6))...)
    return IntegrationPoints{2, 3, T}(ξ, η, ζ, ω)
end

"""
    IntegrationPoints(::QuadraticElement{2, 6})

Return a six-point degree-four rule on the reference triangle.
"""
function IntegrationPoints(::QuadraticElement{2, 6, T}) where T
    a = T(0.816847572980459)
    b = T(0.091576213509771)
    c = T(0.108103018168070)
    d = T(0.445948490915965)
    w1 = T(0.054975871827661)
    w2 = T(0.111690794839005)

    ξ = SVector(b, a, b, d, c, d)
    η = SVector(b, b, a, d, d, c)
    ζ = nothing
    ω = SVector(w1, w1, w1, w2, w2, w2)
    return IntegrationPoints{2, 6, T}(ξ, η, ζ, ω)
end

"""
    IntegrationPoints(::QuadraticElement{2, 7})

Return the 7-point degree-5 Dunavant rule on the reference triangle.

The rule integrates polynomials of degree ≤ 5 exactly — sufficient for the
cubic bubble of the T7 element. Points come from two symmetric orbits around
the centroid plus the centroid itself; weights sum to 1/2 (area of the
reference triangle).
"""
function IntegrationPoints(::QuadraticElement{2, 7, T}) where T
    a1 = T(0.101286507323456)
    a2 = T(0.470142064105115)
    b1 = 1 - 2a1              # 0.797426985353088
    b2 = 1 - 2a2              # 0.059715871789770
    w1 = T(0.062969590272414)
    w2 = T(0.066197076394253)
    wc = T(0.112500000000000)  # 9/80

    ξ = SVector(a1, b1, a1, a2, b2, a2, T(1/3))
    η = SVector(a1, a1, b1, a2, a2, b2, T(1/3))
    ζ = nothing
    ω = SVector(w1, w1, w1, w2, w2, w2, wc)
    return IntegrationPoints{2, 7, T}(ξ, η, ζ, ω)
end
