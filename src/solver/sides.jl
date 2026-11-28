# The walls: the components a node on a side of the domain holds, tested at the nodes' current positions at every step
# (`side_fixity(D)`).


"""
    Sides(L=(Inf, Inf); left=Free(), right=Free(), bottom=Free(), top=Free(), tol=1e-9)

The walls of the domain `[0, L₁] × [0, L₂]`, as data. A node within `tol` of a side takes that side's
`SideCondition`: `Roller()` holds its normal component, `Fixed()` both, `Free()` none. A side at `Inf` is never
reached. Called on a position, a `Sides` returns the components held there (`SVector{2,Bool}`); `side_fixity` builds
one from the conditions in force.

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
