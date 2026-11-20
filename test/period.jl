# a body of one material, discretized (`discretize(C, mesh)`) and standing under its conditions (`stand_under!`) so that
# a sequence or the low-level functions take it: the skeleton's model and grains' density `ρs` (the body's density
# `(1 − n)ρs + nρw`: `ρs` itself without porosity) and its other values (`skeleton`, a NamedTuple: `n`, `k`, `cs`, …,
# flat, put in their parts by `skeleton_of`), the water and ice; its fields (`fields`, names, the displacement by default, each at rest: `rest`); the conditions: the
# gravity `G`, the sides' (by name), the drained sides, the groups (`target`s: their shapes join the space, the
# conditions of those `active`, all by default, of any field, the `Conditions`)
function discretum(mesh, model, ρs; G=10.0, sides=Dict{String,SideCondition}(), drained=String[], L=[Inf, Inf], groups=[],
              active=groups, law=HenckySolid(), spacing=nothing, skeleton=(;), water=Water(), ice=Ice(), fields=(:u,),
              mixed=false)
    conditions = Conditions(; G, sides=Pair{String,AbstractCondition}[collect(sides); [d => Drained() for d ∈ drained]],
                            groups=[t.condition for t ∈ active])
    material = Material(; skeleton=skeleton_of(model, ρs, law, skeleton), water, ice)
    return mesh_discretum(mesh, continuum(material, fields; L, groups), conditions; spacing, mixed)
end

# a skeleton from the model, `ρs`, the law and the other values flat (`kw`: `n`, `deforming`, `cs`, `κs`, `β`, `χ`, `k`,
# `kJ`, `retention`, `freezing`, `dc`, `dφ`, `ηc`, `impedance`), each in its part; a part none of whose values is given
# left out
function skeleton_of(model, ρs, law, kw::NamedTuple)
    parts = (; thermal=(ThermalSkeleton, (:cs, :κs, :β, :χ)), hydraulic=(HydraulicSkeleton, (:k, :kJ, :retention)),
               freezing=(Freezing, (:freezing, :dc, :dφ, :ηc, :impedance)))
    known = (:n, :deforming, (f for (_, fs) ∈ parts for f ∈ fs)...)
    for k ∈ keys(kw)
        k ∈ known || throw(ArgumentError("skeleton_of: no value $k"))
    end
    rename(k) = k === :freezing ? :curve : k                 # the freezing curve, `Freezing`'s `curve`
    part((P, fs)) = any(f -> haskey(kw, f), fs) ? P(; (rename(f) => kw[f] for f ∈ fs if haskey(kw, f))...) : nothing
    own = (; (k => kw[k] for k ∈ (:n, :deforming) if haskey(kw, k))...)
    return Skeleton(; ρs, own..., mechanical=MechanicalSkeleton(; model, law), map(part, parts)...)
end

# the fields named (`(:u, :T)`) at rest: the displacement at rest, the temperature and the pore pressure at 0 (as
# functions of the point: `Fields` takes no temperature of 0 K as a number), what these tests start from
function rest(names)
    zero_at(x) = 0.0
    return Fields(; u=:u ∈ names ? 0 : nothing, T=:T ∈ names ? zero_at : nothing, pw=:pw ∈ names ? zero_at : nothing)
end

# a domain of size `L` and its sides' conditions, as `discretum` takes them (`discretum(…; domain((1, 1); left=Roller())...)`)
function domain(L=(Inf, Inf); kinds...)
    return (; L=collect(Float64, L), sides=Dict{String,SideCondition}(string(k) => v for (k, v) ∈ kinds))
end
# a group with one condition on it: its target (`Group`, the space's) and the condition (`GroupCondition`, the periods')
function target(name, shape, c::AbstractCondition; boundary::Bool=true)
    return (; group=Group(name, shape; boundary), condition=GroupCondition(name, c))
end

# a continuum of one zone on a domain of size `L` (unbounded by default), its groups the `target`s' shapes: its material
# and its fields (`Fields`, or names, at rest)
function continuum(material::Material, fields; L=[Inf, Inf], groups=[])
    F = fields isa Fields ? fields : rest(fields)
    return Continuum(; space=Space(; L, groups=[t.group for t ∈ groups]), material, fields=F)
end

# a body on `mesh` of the continuum `C` (`discretize(C, mesh)`), standing under the conditions `c` (`stand_under!`)
function mesh_discretum(mesh, C, c::Conditions; spacing=nothing, mixed=false)
    return stand_under!(discretize(C, mesh; spacing, mixed), c)
end

# one period solved on `B`: a sequence of one period, an equilibrium (`analysis = "static"`, `load_steps`) or one in
# time (`duration`, the steps `Δt` and their bounds `Δt_min`, `Δt_max`, θ-scheme `θ₁`, `θ₂`; with inertia when
# `"dynamic"`), the fields `U` evolving over it (`evolves`), `plastic`, its `loading` (a `Ramp`, a `History`) and
# `conditions` (those in force from it on; by default those the body stands under); then solved with
# the other options the solver's, flat (`solve!(B, sequence(…; options…))`); its result
function solve_period!(B, U, analysis; plastic=false, loading=nothing, conditions=nothing, after=nothing, load_steps=10,
                      duration=nothing, Δt=nothing, Δt_min=nothing, Δt_max=nothing, θ₁=nothing, θ₂=nothing, options...)
    if analysis == "static"
        period, steps = Period(; plastic, conditions, evolves=U), LoadSteps(load_steps)
    else
        period = Period(; duration, inertia=analysis == "dynamic", plastic, loading, conditions, evolves=U)
        steps  = TimeSteps(Δt; Δt_min, Δt_max, θ₁, θ₂)
    end
    S = sequence(Evolution([period]); steps=[steps], options...)
    return only(solve!(B, S; after))
end

# a case's evolution made numerical with a plain solver (the defaults and the flat `options`, not the case's own,
# `case_sequence`), its steps the case's
function plain_sequence(case; options...)
    return sequence(case_evolution(case); steps=[P.case_time_steps(case, p) for p ∈ case_periods(case)], options...)
end
