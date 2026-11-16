# The fixity of a mesh's nodes from the domain's sides: the numerics' reading of the space's sides and the mechanics'
# side conditions (`Continuum`), applied at the nodes' current positions, again after each remesh.

export Sides

"""
    Sides(L=(Inf, Inf); left="free", right="free", bottom="free", top="free", tol=1e-9)

The mechanical conditions of a domain's sides, as data: a node within `tol` of a side takes its kind, `"roller"` (its
normal component held), `"fixed"` (both) or `"free"` (none); the domain `[0, L₁] × [0, L₂]` (a side at `Inf` is
never reached). Called on a position, it returns the node's held components (`SVector{2,Bool}`), as a body's `fixity`.

# Fields
- `L ::SVector{2,Float64}`: the domain's size [m].
- `kinds ::NTuple{4,String}`: the left, right, bottom and top sides' kinds.
- `tol ::Float64`: the distance [m] within which a node lies on a side.

# Examples
```julia
Sides((2.0, Inf); left="roller", right="roller", bottom="fixed")   # a box: rollers on the walls, a fixed base
```
"""
struct Sides
    L     ::SVector{2,Float64}
    kinds ::NTuple{4,String}
    tol   ::Float64
end
function Sides(L=(Inf, Inf); left="free", right="free", bottom="free", top="free", tol::Real=1.0e-9)
    for k ∈ (left, right, bottom, top)
        k ∈ get_side_kinds() || throw(ArgumentError("Sides: a side is $(join(get_side_kinds(), ", ", " or ")), not \"$k\""))
    end
    return Sides(SVector{2,Float64}(L[1], L[2]), (String(left), String(right), String(bottom), String(top)), Float64(tol))
end

function (s::Sides)(x)
    fx, fz = false, false
    for (sd, k, normal) ∈ zip(get_side_names(), s.kinds, (1, 1, 2, 2))   # left, right (normal x), bottom, top (z)
        k == "free" && continue
        on_sides(x, (sd,), s.L, s.tol) || continue                 # the space's side test
        if k == "fixed" || (k == "roller" && normal == 1)
            fx = true
        end
        if k == "fixed" || (k == "roller" && normal == 2)
            fz = true
        end
    end
    return SVector(fx, fz)
end
