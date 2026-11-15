# a body of one material, as a continuum (`Continuum(space, physics)`) so that a `Problem` takes it: the model and
# density, the sides' conditions by name on a domain of size `L`, the groups (`target`s: their shapes join the space,
# the mechanical conditions the mechanics; the other parts given with theirs), the gravity `G`, and the other parts
function body(mesh, model, ρ; G=10.0, sides=Dict{String,String}(), L=[Inf, Inf], groups=[], law=HenckySolid(), spacing=nothing,
              thermal=nothing, hydraulic=nothing, thermomechanics=nothing, thermohydraulic=nothing)
    mech      = [t.condition for t ∈ groups if t.condition.kind ∈ PFEMlasm.mechanical_group_kinds()]
    mechanics = Mechanics(; model, ρ, law, sides, groups=mech)
    physics   = Physics(; G, mechanics, thermal, hydraulic, thermomechanics, thermohydraulic)
    return Body(mesh, Continuum(Space(; L, groups=[t.group for t ∈ groups]), physics); spacing)
end

# a group with one condition on it: its target (`Group`, the space's) and the condition (`GroupCondition`, the physics')
function target(name, shape, kind; boundary::Bool=true, values...)
    return (; group=Group(name, shape; boundary), condition=GroupCondition(name, kind; values...))
end

# a continuum of one zone on a domain of size `L` (unbounded by default), its groups the `target`s' shapes
function continuum(physics; L=[Inf, Inf], groups=[])
    return Continuum(Space(; L, groups=[t.group for t ∈ groups]), physics)
end

# one stage solved on `B` (`solve!(Problem(B, [Stage(…)]))`): the fields `U`, the analysis and the solver's options;
# its result
function solve_stage!(B, U, analysis; plastic=false, ramp=0.0, load=nothing, physics=nothing, after=nothing, options...)
    stage = Stage(U, Solver(; analysis, options...); plastic, ramp, load, physics)
    return only(solve!(Problem(B, [stage]; after)))
end
