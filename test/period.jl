# a body of one material, as a discretized continuum (`Body(Discretization(C, mesh))`) so that a `Problem` takes it: the
# model and density, the sides' conditions by name on a domain of size `L`, the groups (`target`s: their shapes join the
# space, the mechanical conditions the mechanics; the other parts given with theirs), the gravity `G`, and the other
# parts; no history yet (`solve_period!` extends it)
function body(mesh, model, ρ; G=10.0, sides=Dict{String,String}(), L=[Inf, Inf], groups=[], law=HenckySolid(), spacing=nothing,
              thermal=nothing, hydraulic=nothing, thermomechanics=nothing, thermohydraulic=nothing, mixed=false)
    mech      = [t.condition for t ∈ groups if t.condition.kind ∈ PFEMlasm.mechanical_group_kinds()]
    mechanics = Mechanics(; model, ρ, law, sides, groups=mech)
    physics   = Physics(; G, mechanics, thermal, hydraulic, thermomechanics, thermohydraulic)
    C = Continuum(Space(; L, groups=[t.group for t ∈ groups]), Time(), physics)
    return Body(Discretization(C, mesh; spacing, mixed))
end

# a group with one condition on it: its target (`Group`, the space's) and the condition (`GroupCondition`, the physics')
function target(name, shape, kind; boundary::Bool=true, values...)
    return (; group=Group(name, shape; boundary), condition=GroupCondition(name, kind; values...))
end

# a continuum of one zone on a domain of size `L` (unbounded by default), its groups the `target`s' shapes, no history
function continuum(physics; L=[Inf, Inf], groups=[], time=Time())
    return Continuum(Space(; L, groups=[t.group for t ∈ groups]), time, physics)
end

# a body on `mesh` of the continuum `C` (`Body(Discretization(C, mesh))`)
function mesh_body(mesh, C; spacing=nothing, mixed=false)
    return Body(Discretization(C, mesh; spacing, mixed))
end

# one period solved on `B`: its history extended by one period (`extend!`), an equilibrium (`analysis = "static"`,
# `load_steps`) or one in time (`duration`, the steps `Δt` and their bounds `Δt_min`, `Δt_max`, θ-scheme `θ₁`, `θ₂`;
# with inertia when `"dynamic"`), the fields `U` evolving over it (`unknowns`), `plastic`, its `ramp`, `load` and
# `physics`; then solved with the other options the solver's (`solve!(Problem(B, Solver(; options…)))`); its result
function solve_period!(B, U, analysis; plastic=false, ramp=0.0, load=nothing, physics=nothing, after=nothing, load_steps=10,
                      duration=nothing, Δt=nothing, Δt_min=nothing, Δt_max=nothing, θ₁=nothing, θ₂=nothing, options...)
    if analysis == "static"
        period, steps = Period(; plastic, physics, unknowns=U), LoadSteps(load_steps)
    else
        period = Period(; duration, inertia=analysis == "dynamic", plastic, ramp, load, physics, unknowns=U)
        steps  = TimeSteps(Δt; Δt_min, Δt_max, θ₁, θ₂)
    end
    extend!(B, [period]; steps=[steps])
    return only(solve!(Problem(B, Solver(; options...); after)))
end
