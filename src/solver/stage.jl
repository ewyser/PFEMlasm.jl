export Stage

"""
    Stage(unknowns, solver; plastic=false, ramp=0.0, load=nothing, physics=nothing)

One stage of a `Problem`: the fields it solves (`unknowns`, a subset of what the body's physics can solve; the others
read as they are), how (`solver`, its `analysis` and options; `t_end` the stage's duration), and what of the physics
changes when it starts (`plastic`: the return map on or off; `ramp`: the gravity and the groups' forces ramped over it
[s]; `load`: the groups' forces scaled by a `LoadHistory` instead, the gravity still ramped; `physics`: the physics in
force from this stage on, a `Physics` set on the body's continuum (its space kept) when it starts, e.g. a drained boundary opened, a zone's values
changed; its mechanics as the body's, since the body is built from it: the conditions a stage changes are the other
parts' and the groups' values).

# Fields
- `unknowns ::Unknowns`: the fields solved.
- `solver ::Solver`: how, its `analysis` set.
- `plastic ::Bool`: whether the material yields in this stage.
- `ramp ::Float64`: the time over which a stage in time applies the gravity and the groups' forces [s] (0: at once).
- `load ::Union{LoadHistory,Nothing}`: the groups' forces' factor over the stage's time (`nothing`: as the gravity).
- `physics`: the `Physics` set on the body when the stage starts, or `nothing` (the body's, unchanged).

# Throws
- `ArgumentError`: an analysis that is not static, quasi-static or dynamic.

# Examples
```julia
Stage((:u,), Solver(; analysis="static", lstps=10))
Stage((:u, :pw), Solver(; analysis="quasi-static", t_end=1.0, Δt=0.01); ramp=0.1)
```
"""
struct Stage
    unknowns ::Unknowns
    solver   ::Solver
    plastic  ::Bool
    ramp     ::Float64
    load     ::Union{LoadHistory,Nothing}
    physics  ::Any
end
function Stage(unknowns, solver::Solver; plastic::Bool=false, ramp::Real=0.0, load=nothing, physics=nothing)
    solver.analysis ∈ ("static", "quasi-static", "dynamic") ||
        throw(ArgumentError("Stage: the solver's analysis is static, quasi-static or dynamic, not $(repr(solver.analysis))"))
    return Stage(convert(Unknowns, Tuple(unknowns)), solver, plastic, Float64(ramp), load, physics)
end
