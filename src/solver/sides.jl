# The fixity of a mesh's nodes from the domain's sides: the numerics' reading of the space's sides and the mechanics'
# side conditions (`Continuum`), tested at the nodes' current positions at every step (`side_fixity(D)`).

export Sides

"""
    Sides(L=(Inf, Inf); left=Free(), right=Free(), bottom=Free(), top=Free(), tol=1e-9)

The mechanical conditions of a domain's sides, as data: a node within `tol` of a side takes its condition, a
`SideCondition`: `Roller()` (its normal component held), `Fixed()` (both) or `Free()` (none); the domain
`[0, L₁] × [0, L₂]` (a side at `Inf` is never reached). Called on a position, it returns the node's held components
(`SVector{2,Bool}`): a discretum's sides under the physics in force (`side_fixity`).

# Fields
- `L ::SVector{2,Float64}`: the domain's size [m].
- `kinds ::NTuple{4,SideCondition}`: the left, right, bottom and top sides' conditions.
- `tol ::Float64`: the distance [m] within which a node lies on a side.

# Examples
```julia
Sides((2.0, Inf); left=Roller(), right=Roller(), bottom=Fixed())   # a box: rollers on the walls, a fixed base
```
"""
struct Sides
    L     ::SVector{2,Float64}
    kinds ::NTuple{4,SideCondition}
    tol   ::Float64
end
function Sides(L=(Inf, Inf); left::SideCondition=Free(), right::SideCondition=Free(), bottom::SideCondition=Free(),
               top::SideCondition=Free(), tol::Real=1.0e-9)
    return Sides(SVector{2,Float64}(L[1], L[2]), (left, right, bottom, top), Float64(tol))
end

function (s::Sides)(x)
    held = SVector(false, false)
    for (sd, k, normal) ∈ zip(get_side_names(), s.kinds, (1, 1, 2, 2))   # left, right (normal x), bottom, top (z)
        k isa Free && continue
        on_sides(x, (sd,), s.L, s.tol) || continue                 # the space's side test
        held = held .| side_held(k, normal)
    end
    return held
end
