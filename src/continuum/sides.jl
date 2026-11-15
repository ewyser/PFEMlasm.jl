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
        k ∈ ("free", "roller", "fixed") || throw(ArgumentError("Sides: a side is free, roller or fixed, not \"$k\""))
    end
    return Sides(SVector{2,Float64}(L[1], L[2]), (String(left), String(right), String(bottom), String(top)), Float64(tol))
end

function (s::Sides)(x)
    L, tol = s.L, s.tol
    fx, fz = false, false
    for (k, on, normal) ∈ ((s.kinds[1], x[1] < tol, 1), (s.kinds[2], x[1] > L[1] - tol, 1),
                           (s.kinds[3], x[2] < tol, 2), (s.kinds[4], x[2] > L[2] - tol, 2))
        on || continue
        if k == "fixed" || (k == "roller" && normal == 1)
            fx = true
        end
        if k == "fixed" || (k == "roller" && normal == 2)
            fz = true
        end
    end
    return SVector(fx, fz)
end

# whether the point `x` lies on one of the domain's `sides` (names, "left", "right", "bottom", "top"), within `tol`
function on_sides(x, sides, L, tol)
    return ("left" ∈ sides && x[1] < tol) || ("right" ∈ sides && x[1] > L[1] - tol) ||
           ("bottom" ∈ sides && x[2] < tol) || ("top" ∈ sides && x[2] > L[2] - tol)
end
