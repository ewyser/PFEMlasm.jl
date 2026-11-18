# a body of one material, as a discretized continuum (`discretize(C, mesh)`) so that a `Problem` takes it: the
# skeleton's model and grains' density `ρs` (the body's density `(1 − n)ρs + nρw`: `ρs` itself without porosity) and its
# other values (`skeleton`, a NamedTuple: `n`, `k`, `cs`, …), the water and ice; the problem's fields (`fields`, the
# displacement by default); the conditions: the gravity `G`, the sides' (by name), the drained sides, the groups
# (`target`s: their shapes join the space, the conditions of those `active`, all by default, of any field, the
# `Conditions`); no history yet (`solve_period!` extends it)
function discretum(mesh, model, ρs; G=10.0, sides=Dict{String,SideCondition}(), drained=String[], L=[Inf, Inf], groups=[],
              active=groups, law=HenckySolid(), spacing=nothing, skeleton=(;), water=Water(), ice=Ice(), fields=(:u,),
              mixed=false)
    conditions = Conditions(; G, sides=Pair{String,AbstractCondition}[collect(sides); [d => Drained() for d ∈ drained]],
                            groups=[t.condition for t ∈ active])
    physics = Physics(; skeleton=Skeleton(; model, ρs, law, skeleton...), water, ice, conditions, fields)
    C = Continuum(Space(; L, groups=[t.group for t ∈ groups]), Time(), physics)
    return discretize(C, mesh; spacing, mixed)
end

# a domain of size `L` and its sides' conditions, as `body` takes them (`discretum(…; domain((1, 1); left=Roller())...)`)
function domain(L=(Inf, Inf); kinds...)
    return (; L=collect(Float64, L), sides=Dict{String,SideCondition}(string(k) => v for (k, v) ∈ kinds))
end
# a group with one condition on it: its target (`Group`, the space's) and the condition (`GroupCondition`, the physics')
function target(name, shape, c::AbstractCondition; boundary::Bool=true)
    return (; group=Group(name, shape; boundary), condition=GroupCondition(name, c))
end

# a continuum of one zone on a domain of size `L` (unbounded by default), its groups the `target`s' shapes, no history
function continuum(physics; L=[Inf, Inf], groups=[], time=Time())
    return Continuum(Space(; L, groups=[t.group for t ∈ groups]), time, physics)
end

# a body on `mesh` of the continuum `C` (`discretize(C, mesh)`)
function mesh_discretum(mesh, C; spacing=nothing, mixed=false)
    return discretize(C, mesh; spacing, mixed)
end

# one period solved on `B`: its history extended by one period (`extend!`), an equilibrium (`analysis = "static"`,
# `load_steps`) or one in time (`duration`, the steps `Δt` and their bounds `Δt_min`, `Δt_max`, θ-scheme `θ₁`, `θ₂`;
# with inertia when `"dynamic"`), the fields `U` evolving over it (`unknowns`), `plastic`, its `ramp`, `load` and
# `conditions` (the conditions in force from it on); then solved with the other options the solver's (`solve!(Problem(B, Solver(; options…)))`); its result
function solve_period!(B, U, analysis; plastic=false, ramp=0.0, load=nothing, conditions=nothing, after=nothing, load_steps=10,
                      duration=nothing, Δt=nothing, Δt_min=nothing, Δt_max=nothing, θ₁=nothing, θ₂=nothing, options...)
    if analysis == "static"
        period, steps = Period(; plastic, conditions, unknowns=U), LoadSteps(load_steps)
    else
        period = Period(; duration, inertia=analysis == "dynamic", plastic, ramp, load, conditions, unknowns=U)
        steps  = TimeSteps(Δt; Δt_min, Δt_max, θ₁, θ₂)
    end
    extend!(B, [period]; steps=[steps])
    return only(solve!(Problem(B, Solver(; options...); after)))
end
