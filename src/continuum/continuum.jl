# The continuum: a space and its time governed by physics, what is modelled, whatever the method solving it.

export Continuum

"""
    Continuum(space, time, physics)

What is modelled: the `Space` (the domain, its zones and groups, in the reference configuration) and its `Time` (the
initial state, the periods it goes through) governed by the `Physics` (the laws by part and coupling, the gravity, the
conditions; a period may change it). Agnostic of the numerics: a `Discretization` discretizes it in space and time, a
body is built from that (`Body(D)`), a `Problem` solves it. The three are checked against each other when the continuum is
made. `Time()` is no initial state and no history yet (`extend!` adds to it once a body is built).

# Fields
- `space ::Space`: where.
- `time ::Time`: when.
- `physics ::Physics`: what laws (those at the start).

# Throws
- `ArgumentError`: a value by zone naming no zone of the space, or not one per zone; a condition on a group the space
  does not have; a held or loaded side the domain does not have (its size infinite there); an initial temperature or
  pore pressure without the thermal or hydraulic physics; a field present without the skeleton, or whose skeleton
  leaves out what it reads (`get_skeleton_needs`); a ramp on a period after the first; a period's physics with another
  material (skeleton, water, ice: fixed for a run) or other mechanical conditions; a period evolving a field its
  physics has no part for.

# Examples
```julia
space   = Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))], groups=[Group("top", Block([0, 6], [20, 6]))])
physics = Physics(; skeleton=Skeleton(; model=vm, ρs=2000.0, cs=1000.0, κs=2.0), unknowns=(:u, :T),
                  conditions=Conditions(; sides=["bottom" => Fixed()], groups=[GroupCondition("top", HeldTemperature(263.15))]))
C = Continuum(space, Time(; periods=[Period(; duration=3600.0)]), physics)
```
"""
struct Continuum
    space   ::Space
    time    ::Time
    physics ::Physics
    function Continuum(space::Space, time::Time, physics::Physics)
        check_continuum(space, physics)
        check_time(space, time, physics)
        return new(space, time, physics)
    end
end

# the initial state and the periods checked against the space and the physics
function check_time(space::Space, time::Time, P::Physics)
    ini = time.initial
    ini.T === nothing || has_field(P, :T) ||
        throw(ArgumentError("Continuum: an initial temperature, but the problem has no temperature"))
    ini.pw === nothing || has_field(P, :pw) ||
        throw(ArgumentError("Continuum: an initial pore pressure, but the problem has no pore pressure"))
    ini.T isa Function || ini.T === nothing || zone_values(ini.T, space.zones, "Initial T")
    ini.pw isa Function || ini.pw === nothing || zone_values(ini.pw, space.zones, "Initial pw")
    for (k, p) ∈ enumerate(time.periods)
        k > 1 && p.ramp > 0 &&
            throw(ArgumentError("Continuum: period $k ramps the load from zero, but it is in full after period $(k - 1) " *
                                "(a ramp only on the first period)"))
        p.physics === nothing && continue
        for (part, what) ∈ ((:skeleton, "skeleton"), (:water, "water"), (:ice, "ice"))   # the material fixed for a run
            same_data(getfield(p.physics, part), getfield(P, part)) ||            # (a soil that wets or thaws changes
                throw(ArgumentError("Continuum: period $k's physics changes the $what: the material is fixed for a " *   # through its state)
                                    "run, only the conditions may change"))
        end
        has_field(p.physics, :u) == has_field(P, :u) ||
            throw(ArgumentError("Continuum: period $k's physics adds or removes the displacement (the body is built " *
                                "with or without it)"))
        Cp, C0 = p.physics.conditions, P.conditions
        same_data(mechanical_groups(Cp), mechanical_groups(C0)) && same_data(mechanical_sides(Cp), mechanical_sides(C0)) ||
            throw(ArgumentError("Continuum: period $k's physics changes the mechanical conditions (the body's sides " *
                                "and groups are built once, until the body reads them from the physics in force)"))
        check_continuum(space, p.physics)
    end
    for (k, (p, Pk)) ∈ enumerate(zip(time.periods, physics_in_force(time.periods, P)))
        p.unknowns === nothing && continue
        for n ∈ p.unknowns.names
            has_field(Pk, n) ||
                throw(ArgumentError("Continuum: period $k evolves $n, but its physics does not have that field"))
        end
    end
    return nothing
end

# whether two descriptions hold the same values: the same object, or of one type with equal fields, entries and
# elements, compared through containers (a `Skeleton` made again from the same values is the same)
function same_data(a, b)
    a === b && return true
    typeof(a) == typeof(b) || return false
    if a isa AbstractDict
        return keys(a) == keys(b) && all(k -> same_data(a[k], b[k]), keys(a))
    elseif a isa AbstractArray
        return size(a) == size(b) && all(same_data(x, y) for (x, y) ∈ zip(a, b))
    elseif isstructtype(typeof(a)) && !(a isa Number || a isa AbstractString || a isa Symbol)
        return all(n -> same_data(getfield(a, n), getfield(b, n)), fieldnames(typeof(a)))
    end
    return isequal(a, b)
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
# conditions against the space's groups and sides
function check_continuum(space::Space, P::Physics)
    zones = space.zones
    byzone(v, what) = zone_values(v, zones, what)
    present = physics_fields(P)
    sk = P.skeleton
    if !isempty(present)
        sk === nothing && throw(ArgumentError("Continuum: the problem has $(physics_name(present)), but no skeleton " *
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
    C = P.conditions                                         # each condition for a field the problem has (else nothing
    fields = get_unknown_fields()                            # reads it), on a group or side the space has
    for c ∈ [[g.condition for g ∈ C.groups]; [c for (_, c) ∈ C.sides if !(c isa Free)]]
        n = keys(fields)[findfirst(f -> c isa getfield(fields, f).condition, keys(fields))]
        n ∈ present || throw(ArgumentError("Continuum: a $(nameof(typeof(c))) condition, but the problem has no " *
                                           "$(getfield(fields, n).word) field"))
    end
    for g ∈ C.groups
        space_group(space, g.group)
    end
    for sd ∈ [name for (name, c) ∈ C.sides if !(c isa Free)]
        far = (sd == "right" && !isfinite(space.L[1])) || (sd == "top" && !isfinite(space.L[2]))
        far && throw(ArgumentError("Continuum: a condition on the $sd side, but the domain has none there (L = $(space.L))"))
    end
    return nothing
end
