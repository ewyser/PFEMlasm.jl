export AbstractTriangleElement, T3Element, T6Element, T6StraightElement, T7Element, T7StraightElement, get_elements
export nodes_per_element, is_straight, has_pressure

"""
    AbstractTriangleElement

The triangle a `TriMesh` is made of: its nodes, its shape functions, its quadrature rule and how its geometry is mapped.
`FiniteElements`, the solver and the plots dispatch on it. Every element's nodes are FEMTools' (`shape_functions.jl`): corners
1–3 anticlockwise, edge nodes 4 (on 1–2), 5 (on 2–3), 6 (on 3–1), the bubble node 7 at the centroid.

See also `get_elements`, `nodes_per_element`, `is_straight`, `has_pressure`.
"""
abstract type AbstractTriangleElement end

"""
    T3Element()

The linear triangle: 3 corner nodes, FEMTools' 3-point rule (degree 2). Displacement only: it locks as `ν → 0.5`.
"""
struct T3Element <: AbstractTriangleElement end

"""
    T6Element()

The quadratic triangle: corners and edge nodes, FEMTools' 6-point Dunavant rule (degree 4), isoparametric (the edge
nodes move with the displacement, so edges curve). Displacement only: P2 with a discontinuous linear pressure is not a
stable pair, which the bubble of `T7Element` makes one.
"""
struct T6Element <: AbstractTriangleElement end

"""
    T6StraightElement()

The quadratic triangle on straight edges (subparametric: the geometry from the corners; the edge nodes put back at the
midpoints after each step, `straighten!`), with the 3-point rule (degree 2), exact for a straight element's stiffness
and gravity load (their integrands are of degree 2) and enough for a full-rank element stiffness (3 points × 3 strain
components = the 12 − 3 non-rigid modes). Half the quadrature points of `T7StraightElement` and no bubble node: the
displacement formulation's cheaper element. The mass, whose integrand is of degree 4, is integrated exactly instead
(`element_mass`). Displacement only.
"""
struct T6StraightElement <: AbstractTriangleElement end

"""
    T7Element()

The quadratic triangle enriched with a cubic bubble (P2+, FEMTools' `QuadraticElement{2,7}`), the 7-point Dunavant rule
(degree 5), isoparametric: the edge and bubble nodes move with the displacement, so edges curve. Displacement only, or
mixed with a discontinuous linear pressure (Crouzeix & Raviart's stable pair, the discretization's `mixed`,
`Discretization(…; mixed=true)`).
"""
struct T7Element <: AbstractTriangleElement end

"""
    T7StraightElement()

The Crouzeix–Raviart element as Popov, Berlie & Kaus (2025, GMD 18:7035, §3.7 and Fig 4) use it: P2+ displacement on
straight edges (subparametric: the geometry is mapped from the corners only; the edge and bubble nodes are put back at
the edges' midpoints and the centroid after each load step), the 6-point Dunavant rule (degree 4, exact for the
stiffness of a straight element), mixed with a discontinuous linear pressure or displacement only. They keep edges
straight because isoparametric elements with curved edges lose accuracy (Lee & Bathe 1993).
"""
struct T7StraightElement <: AbstractTriangleElement end

"""
    get_elements() -> NamedTuple

The elements by name, in the order offered: `T3`, `T6`, `T6straight`, `T7` (curved edges) and `T7straight` (Popov et
al.).
"""
function get_elements()
    return (; T3=T3Element(), T6=T6Element(), T6straight=T6StraightElement(), T7=T7Element(), T7straight=T7StraightElement())
end

"""
    nodes_per_element(element) -> Int

3, 6 or 7.
"""
function nodes_per_element(::T3Element)
    return 3
end
function nodes_per_element(::Union{T6Element,T6StraightElement})
    return 6
end
function nodes_per_element(::Union{T7Element,T7StraightElement})
    return 7
end

"""
    is_straight(element) -> Bool

Whether the element's geometry is mapped from its corners only (its edges straight): `T3Element`, `T6StraightElement`,
`T7StraightElement`.
"""
function is_straight(::Union{T3Element,T6StraightElement,T7StraightElement})
    return true
end
function is_straight(::Union{T6Element,T7Element})
    return false
end

"""
    has_pressure(element) -> Bool

Whether the element takes the mixed formulation's discontinuous linear pressure (a stable pair): the P2+ elements.
"""
function has_pressure(::Union{T7Element,T7StraightElement})
    return true
end
function has_pressure(::Union{T3Element,T6Element,T6StraightElement})
    return false
end

# FEMTools' element tag of the shape functions, and of the quadrature rule
function shape_element(::T3Element, ::Type{T2}) where {T2}
    return LinearElement{2,3,T2}()
end
function shape_element(::Union{T6Element,T6StraightElement}, ::Type{T2}) where {T2}
    return QuadraticElement{2,6,T2}()
end
function shape_element(::Union{T7Element,T7StraightElement}, ::Type{T2}) where {T2}
    return QuadraticElement{2,7,T2}()
end
function rule_element(::Union{T3Element,T6StraightElement}, ::Type{T2}) where {T2}
    return LinearElement{2,3,T2}()
end
function rule_element(::Union{T6Element,T7StraightElement}, ::Type{T2}) where {T2}
    return QuadraticElement{2,6,T2}()
end
function rule_element(::T7Element, ::Type{T2}) where {T2}
    return QuadraticElement{2,7,T2}()
end

"""
    quadrature_rule(element, T2) -> IntegrationPoints

The element's quadrature rule (FEMTools' `IntegrationPoints`): 3, 6 or 7 points.
"""
function quadrature_rule(element::AbstractTriangleElement, ::Type{T2}) where {T2}
    return IntegrationPoints(rule_element(element, T2))
end

"""
    reference_nodes(element) -> Vector{SVector{2,Float64}}

The element's nodes on the reference triangle `(0,0)`, `(1,0)`, `(0,1)`, in local order.
"""
function reference_nodes(element::AbstractTriangleElement)
    x = SVector{2,Float64}[(0, 0), (1, 0), (0, 1), (0.5, 0), (0.5, 0.5), (0, 0.5), (1 / 3, 1 / 3)]
    return x[1:nodes_per_element(element)]
end

"""
    element_label(element) -> String

The element's name as the drawing window lists it.
"""
function element_label(::T3Element)
    return "T3: linear"
end
function element_label(::T6Element)
    return "T6: quadratic"
end
function element_label(::T6StraightElement)
    return "T6: quadratic, straight edges, 3 points"
end
function element_label(::T7Element)
    return "T7: quadratic + bubble, curved edges"
end
function element_label(::T7StraightElement)
    return "T7: Crouzeix–Raviart, straight edges (Popov et al. 2025)"
end

"""
    element_text(element) -> Vector{String}

What the element is, in a few lines (the drawing window's Mesh page).
"""
function element_text(::T3Element)
    return ["3 nodes, linear displacement; 3 quadrature points (degree 2).",
            "Displacement only; locks as ν → 0.5."]
end
function element_text(::T6Element)
    return ["6 nodes (corners, edge midpoints), quadratic displacement; 6 quadrature points (Dunavant, degree 4).",
            "Isoparametric: the edges follow the displacement and curve.",
            "Displacement only (with a discontinuous linear pressure it is not a stable pair)."]
end
function element_text(::T6StraightElement)
    return ["6 nodes, quadratic displacement on straight edges (geometry from the corners); 3 quadrature points (degree 2).",
            "Exact for a straight element's stiffness; the cheapest quadratic element. Displacement only."]
end
function element_text(::T7Element)
    return ["7 nodes: quadratic plus a cubic bubble (P2+); 7 quadrature points (Dunavant, degree 5).",
            "Isoparametric: the edge and bubble nodes follow the displacement, the edges curve.",
            "Displacement, or mixed with a discontinuous linear pressure (Crouzeix & Raviart's stable pair)."]
end
function element_text(::T7StraightElement)
    return ["7 nodes: P2+ on straight edges, its geometry from the corners (subparametric); 6 quadrature points (Dunavant, degree 4).",
            "Popov, Berlie & Kaus (2025, GMD 18:7035): the Crouzeix–Raviart element, displacement or mixed (trial-pressure scheme)."]
end
