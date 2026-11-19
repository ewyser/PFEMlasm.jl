# The continuum: a body, what is modelled whatever the method solving it: where it is, what it is made of, the fields
# it has and their initial values. How it evolves is the `Evolution`'s.

export Continuum

"""
    Continuum(; space, material=Material(), fields=Fields())

A body, as a description (plain data): where it is (`Space`: the domain, its zones and groups, in the reference
configuration), what it is made of (`Material`: the skeleton by zone, the water and the ice) and the fields it has with
their initial values (`Fields`). Nothing in it changes: what happens to it is the `Evolution`'s (the periods, their
conditions), and it knows no numerical method: `discretize` makes it numerical in space, a `Discretum`. The three
parts are checked against each other when it is made, the one place that sees them all. Until 2026-11-19
`Continuum(space, time, physics)`, its time now the fields' initial values and the evolution, its physics the material
and the fields (the conditions the periods').

# Fields
- `space ::Space`: where it is.
- `material ::Material`: what it is made of.
- `fields ::Fields`: the fields it has, each with its initial value.

# Throws
- `ArgumentError`: a value by zone naming no zone of the space, or not one per zone; a field present without the
  skeleton, or whose skeleton leaves out what it reads (`get_skeleton_needs`).

# Examples
```julia
space = Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))])
C = Continuum(; space, material=Material(; skeleton=Skeleton(; model=vm, ρs=2000.0, cs=1000.0, κs=2.0)),
                fields=Fields(; u=0, T=263.15))
```
"""
struct Continuum
    space    ::Space
    material ::Material
    fields   ::Fields
    function Continuum(space::Space, material::Material, fields::Fields)
        check_continuum(space, material, fields)
        return new(space, material, fields)
    end
end
function Continuum(; space::Space, material::Material=Material(), fields::Fields=Fields())
    return Continuum(space, material, fields)
end

"""
    get_skeleton_needs() -> NamedTuple

What each field reads of the skeleton (`Skeleton`) and so needs given: the displacement `u` its constitutive `model`
and the grains' density `ρs` (the body's density), the temperature `T` the grains' `cs`, `κs` (and `ρs`, the capacity
`ρs·cs`), the pore pressure `pw` the conductivity `k`. `Continuum` refuses a field present whose skeleton leaves one
out; the porosity, the expansion, the cementation and the curves have defaults.
"""
function get_skeleton_needs()
    return (; u=(:model, :ρs), T=(:ρs, :cs, :κs), pw=(:k,))
end

# the values by zone checked against the space's zones, what the fields present read of the skeleton given, the
# initial values by zone against the zones
function check_continuum(space::Space, M::Material, F::Fields)
    zones = space.zones
    byzone(v, what) = zone_values(v, zones, what)
    present = field_names(F)
    sk = M.skeleton
    if !isempty(present)
        sk === nothing && throw(ArgumentError("Continuum: the body has $(physics_name(present)), but no skeleton " *
                                              "(Skeleton: the material its fields read)"))
        for n ∈ present, f ∈ getfield(get_skeleton_needs(), n)
            getfield(sk, f) === nothing &&
                throw(ArgumentError("Continuum: the field $n reads the skeleton's $f, which is not given"))
        end
    end
    if sk !== nothing                                        # every value by zone given, against the zones
        for f ∈ (:ρs, :n, :cs, :κs, :β, :k, :dc, :dφ, :ηc)
            v = getfield(sk, f)
            v === nothing || byzone(v, "Skeleton $f")
        end
        sk.model === nothing || zone_models(sk.model, zones)
    end
    F.T isa ByZone && byzone(F.T, "Fields T")
    F.pw isa ByZone && byzone(F.pw, "Fields pw")
    return nothing
end

# conditions checked against a body: each for a field it has (else nothing reads it), on a group or side its space
# has; what `solve!` checks of each period's conditions in force (until 2026-11-19 `Continuum`'s, of the physics')
function check_conditions(space::Space, present::Tuple, C::Conditions; who::AbstractString="solve!")
    fields = get_unknown_fields()
    for c ∈ [[g.condition for g ∈ C.groups]; [c for (_, c) ∈ C.sides if !(c isa Free)]]
        n = keys(fields)[findfirst(f -> c isa getfield(fields, f).condition, keys(fields))]
        n ∈ present || throw(ArgumentError("$who: a $(nameof(typeof(c))) condition, but the body has no " *
                                           "$(getfield(fields, n).word) field"))
    end
    for g ∈ C.groups
        space_group(space, g.group)
    end
    for sd ∈ [name for (name, c) ∈ C.sides if !(c isa Free)]
        far = (sd == "right" && !isfinite(space.L[1])) || (sd == "top" && !isfinite(space.L[2]))
        far && throw(ArgumentError("$who: a condition on the $sd side, but the domain has none there (L = $(space.L))"))
    end
    return nothing
end
