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
  pore pressure without the thermal or hydraulic physics; a coupling without the field parts it couples
  (`ThermoMechanics` without `Thermal`, `ThermoHydraulic` without both `Thermal` and `Hydraulic`); a ramp on a period
  after the first; a period's physics with another mechanics; a period evolving a field its physics has no part for.

# Examples
```julia
space   = Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))], groups=[Group("top", Block([0, 6], [20, 6]))])
physics = Physics(; mechanics=Mechanics(; model=vm, ρ=2000.0, sides=Dict("bottom" => Fixed())),
                  thermal=Thermal(; Cs=2.0e6, κs=2.0, groups=[GroupCondition("top", HeldTemperature(263.15))]))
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
    ini.T === nothing || P.thermal !== nothing ||
        throw(ArgumentError("Continuum: an initial temperature, but the physics has no thermal part"))
    ini.pw === nothing || P.hydraulic !== nothing ||
        throw(ArgumentError("Continuum: an initial pore pressure, but the physics has no hydraulic part"))
    ini.T isa Function || ini.T === nothing || zone_values(ini.T, space.zones, "Initial T")
    ini.pw isa Function || ini.pw === nothing || zone_values(ini.pw, space.zones, "Initial pw")
    for (k, p) ∈ enumerate(time.periods)
        k > 1 && p.ramp > 0 &&
            throw(ArgumentError("Continuum: period $k ramps the load from zero, but it is in full after period $(k - 1) " *
                                "(a ramp only on the first period)"))
        p.physics === nothing && continue
        same_data(p.physics.mechanics, P.mechanics) ||
            throw(ArgumentError("Continuum: period $k's physics changes the mechanics (the body's model, density, sides " *
                                "and groups are built once): give a Mechanics of the same values"))
        check_continuum(space, p.physics)
    end
    for (k, (p, Pk)) ∈ enumerate(zip(time.periods, physics_in_force(time.periods, P)))
        p.unknowns === nothing && continue
        for n ∈ p.unknowns.names
            field_part(Pk, n) === nothing &&
                throw(ArgumentError("Continuum: period $k evolves $n, but its physics has no part for it"))
        end
    end
    return nothing
end

# whether two descriptions hold the same values: the same object, or of one type with equal fields, entries and
# elements, compared through containers (a `Mechanics` made again from the same values is the same)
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

# the values by zone checked against the space's zones, the conditions against its groups and sides
function check_continuum(space::Space, P::Physics)
    zones = space.zones
    byzone(v, what) = zone_values(v, zones, what)
    groups = GroupCondition[]
    sides  = String[]
    if (m = P.mechanics) !== nothing
        zone_models(m.model, zones)
        byzone(m.ρ, "Mechanics ρ")
        append!(groups, m.groups)
        append!(sides, [sd for (sd, k) ∈ m.sides if !(k isa Free)])
    end
    if (th = P.thermal) !== nothing
        byzone(th.n, "Thermal n"); byzone(th.Cs, "Thermal Cs"); byzone(th.κs, "Thermal κs")
        append!(groups, th.groups)
    end
    if (tm = P.thermomechanics) !== nothing                  # a coupling needs the parts it couples, else nothing reads
        P.thermal === nothing &&                             # it (accepted and ignored until 2026-11-16); the mechanics
            throw(ArgumentError("Continuum: a ThermoMechanics coupling, but the physics has no thermal part"))   # may be a body's own
        byzone(tm.β, "ThermoMechanics β"); byzone(tm.dc, "ThermoMechanics dc")
        byzone(tm.dφ, "ThermoMechanics dφ"); byzone(tm.ηc, "ThermoMechanics ηc")
    end
    if (hy = P.hydraulic) !== nothing
        byzone(hy.n, "Hydraulic n"); byzone(hy.k, "Hydraulic k")
        append!(groups, hy.groups)
        append!(sides, hy.sides)
    end
    P.thermohydraulic === nothing || (P.thermal !== nothing && P.hydraulic !== nothing) ||
        throw(ArgumentError("Continuum: a ThermoHydraulic coupling needs both the thermal and the hydraulic part"))
    for g ∈ groups
        space_group(space, g.group)
    end
    for sd ∈ sides
        far = (sd == "right" && !isfinite(space.L[1])) || (sd == "top" && !isfinite(space.L[2]))
        far && throw(ArgumentError("Continuum: a condition on the $sd side, but the domain has none there (L = $(space.L))"))
    end
    return nothing
end
