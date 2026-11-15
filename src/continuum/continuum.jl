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
  pore pressure without the thermal or hydraulic physics; a period's physics adding or removing the mechanics; a
  period evolving a field its physics has no part for.

# Examples
```julia
space   = Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))], groups=[Group("top", Block([0, 6], [20, 6]))])
physics = Physics(; mechanics=Mechanics(; model=vm, ρ=2000.0, sides=Dict("bottom" => "fixed")),
                  thermal=Thermal(; Cs=2.0e6, κs=2.0, groups=[GroupCondition("top", "temperature"; T=263.15)]))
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
    Pk = P                                                   # the physics in force over each period
    for (k, p) ∈ enumerate(time.periods)
        if p.physics !== nothing
            (p.physics.mechanics === nothing) == (P.mechanics === nothing) ||
                throw(ArgumentError("Continuum: period $k's physics adds or removes the mechanics"))
            check_continuum(space, p.physics)
            Pk = p.physics
        end
        p.evolves === nothing && continue
        parts = Dict(:u => Pk.mechanics, :T => Pk.thermal, :pw => Pk.hydraulic)
        for n ∈ p.evolves.names
            parts[n] === nothing && throw(ArgumentError("Continuum: period $k evolves $n, but its physics has no part for it"))
        end
    end
    return nothing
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
        append!(sides, [sd for (sd, k) ∈ m.sides if k != "free"])
    end
    if (th = P.thermal) !== nothing
        byzone(th.n, "Thermal n"); byzone(th.Cs, "Thermal Cs"); byzone(th.κs, "Thermal κs")
        append!(groups, th.groups)
    end
    if (tm = P.thermomechanics) !== nothing
        byzone(tm.β, "ThermoMechanics β"); byzone(tm.dc, "ThermoMechanics dc")
        byzone(tm.dφ, "ThermoMechanics dφ"); byzone(tm.ηc, "ThermoMechanics ηc")
    end
    if (hy = P.hydraulic) !== nothing
        byzone(hy.n, "Hydraulic n"); byzone(hy.k, "Hydraulic k")
        append!(groups, hy.groups)
        append!(sides, hy.sides)
    end
    for g ∈ groups
        space_group(space, g.group)
    end
    for sd ∈ sides
        far = (sd == "right" && !isfinite(space.L[1])) || (sd == "top" && !isfinite(space.L[2]))
        far && throw(ArgumentError("Continuum: a condition on the $sd side, but the domain has none there (L = $(space.L))"))
    end
    return nothing
end
