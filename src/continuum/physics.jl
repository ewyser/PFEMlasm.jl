export Physics, Mechanics, Thermal, ThermoMechanics, ThermoHydraulic, Hydraulic

# a physics part's groups (`Mechanics`, `Thermal`, `Hydraulic`): each condition of that part's type
function part_groups(groups, ::Type{C}, part::String) where {C<:AbstractCondition}
    for g ∈ groups
        g isa GroupCondition || throw(ArgumentError("$part: a group is a GroupCondition, not $(typeof(g))"))
        g.condition isa C ||
            throw(ArgumentError("$part: group \"$(g.group)\" has a $(nameof(typeof(g.condition))) condition, not a $(nameof(C))"))
    end
    return nothing
end

# a value given per zone (a number: every zone; a `Dict`: by zone name; a vector: in the zones' order) as a vector in
# the zones' order (one value when there are no zones: the whole body is one zone)
function zone_values(v, zones::AbstractVector{Zone}, what::AbstractString)
    nz = max(length(zones), 1)
    v isa Real && return fill(Float64(v), nz)
    if v isa AbstractDict
        isempty(zones) && throw(ArgumentError("$what: values by zone name, but there are no zones"))
        for k ∈ keys(v)
            any(z -> z.name == k, zones) || throw(ArgumentError("$what: no zone named \"$k\""))
        end
        missing = [z.name for z ∈ zones if !haskey(v, z.name)]
        isempty(missing) || throw(ArgumentError("$what: no value for the zone(s) $(join(missing, ", "))"))
        return Float64[v[z.name] for z ∈ zones]
    end
    length(v) == nz || throw(ArgumentError("$what: $(length(v)) values for $nz zone(s)"))
    return Float64.(collect(v))
end

# a value given by zone, checked when a part is made (its zones are matched later, `zone_values`): a number, a `Dict`
# of numbers by zone name, or a vector of numbers in the zones' order
function by_zone(v, what::AbstractString)
    v isa Real && return v
    v isa AbstractDict && all(k -> k isa AbstractString, keys(v)) && all(x -> x isa Real, values(v)) && return v
    v isa AbstractVector && all(x -> x isa Real, v) && return v
    throw(ArgumentError("$what: a number, a Dict of numbers by zone name or a vector of numbers in the zones' order, not $(repr(v))"))
end
# a constitutive model given by zone, likewise
function models_by_zone(v)
    v isa AbstractConstitutiveModel && return v
    v isa AbstractDict && all(k -> k isa AbstractString, keys(v)) && all(x -> x isa AbstractConstitutiveModel, values(v)) && return v
    v isa AbstractVector && all(x -> x isa AbstractConstitutiveModel, v) && return v
    throw(ArgumentError("Mechanics model: a model, a Dict of models by zone name or a vector of models, not $(repr(v))"))
end

"""
    Thermal(; Cs, κs, n=0.0, deforming=false, ρl=1000.0, cl=4200.0, κl=0.6, ρc=917.0, cc=2060.0, κc=2.2, Lf=3.34e5,
            sfcc=NoFreezing(), groups=GroupCondition[])

The temperature's physics, as a description (plain data): the constants of the grains by zone, those of the water and
the ice, the freezing curve and the thermal boundary conditions. Evaluated on a body's mesh by `thermal_points`.

# Fields
- `n ::Any`: the porosity by zone (a number, a `Dict` by zone name, or a vector in the zones' order); with
  `deforming`, the initial porosity `n₀`, the porosity then `n = 1 − (1 − n₀)/J` (incompressible grains, clamped to
  [0, 1)).
- `deforming ::Bool`: whether the porosity follows the volume change.
- `Cs ::Any`: the grains' heat capacity per unit volume of grains, `ρ_s c_s` [J/(m³ K)], by zone.
- `κs ::Any`: the grains' conductivity [W/(m K)], by zone.
- `ρl`, `cl`, `κl`: the liquid water's density [kg/m³], specific heat [J/(kg K)] and conductivity [W/(m K)].
- `ρc`, `cc`, `κc`: the ice's.
- `Lf ::Float64`: the latent heat of fusion [J/kg].
- `sfcc ::S`: the freezing curve (`AbstractSFCC`).
- `groups ::Vector{GroupCondition}`: their conditions `ThermalCondition`s: held temperatures (`HeldTemperature`) and
  convective boundaries (`Convection`), a later group setting a vertex's whole condition; the other boundaries
  insulated.

The water and ice defaults are Yu et al.'s (2024) Table 1 (examples 3–6).

See also `ThermalPoints`, `ThermoMechanics`, `Physics`.
"""
struct Thermal{S<:AbstractSFCC}
    n         ::Any
    deforming ::Bool
    Cs        ::Any
    κs        ::Any
    ρl        ::Float64
    cl        ::Float64
    κl        ::Float64
    ρc        ::Float64
    cc        ::Float64
    κc        ::Float64
    Lf        ::Float64
    sfcc      ::S
    groups    ::Vector{GroupCondition}
end
function Thermal(; Cs, κs, n=0.0, deforming::Bool=false, ρl::Real=1000.0, cl::Real=4200.0, κl::Real=0.6,
                 ρc::Real=917.0, cc::Real=2060.0, κc::Real=2.2, Lf::Real=3.34e5, sfcc::AbstractSFCC=NoFreezing(),
                 groups=GroupCondition[])
    part_groups(groups, ThermalCondition, "Thermal")
    return Thermal(by_zone(n, "Thermal n"), deforming, by_zone(Cs, "Thermal Cs"), by_zone(κs, "Thermal κs"), Float64(ρl), Float64(cl), Float64(κl), Float64(ρc), Float64(cc), Float64(κc),
                   Float64(Lf), sfcc, collect(GroupCondition, groups))
end

"""
    ThermoMechanics(; β=0.0, dc=0.0, dφ=0.0, ηc=0.0, χ=0.0)

The coupling of the temperature and the mechanics, by zone: the skeleton's linear thermal expansivity `β` [1/K] (Yu et
al. 2024, Eq 29), the ice cementation's largest added cohesion `dc` [Pa] and friction angle `dφ` [rad] and its shape
factor `ηc` (Eqs 34, 36), and the share `χ` of the plastic work turned into heat (Taylor–Quinney; Yu et al. 2025).
Each a number, a `Dict` by zone name or a vector in the zones' order; `χ` one number.
"""
struct ThermoMechanics
    β  ::Any
    dc ::Any
    dφ ::Any
    ηc ::Any
    χ  ::Float64
end
function ThermoMechanics(; β=0.0, dc=0.0, dφ=0.0, ηc=0.0, χ::Real=0.0)
    return ThermoMechanics(by_zone(β, "ThermoMechanics β"), by_zone(dc, "ThermoMechanics dc"), by_zone(dφ, "ThermoMechanics dφ"),
                           by_zone(ηc, "ThermoMechanics ηc"), Float64(χ))
end

"""
    Hydraulic(; n, k, deforming=false, kJ=0, Kw=2.2e9, ρw=1000.0, retention=Saturated(), sides=String[], groups=GroupCondition[])

The pore water's physics, as a description (plain data): the porosity and the conductivity by zone, the water's
compressibility and density, the retention, and the drained boundaries. Evaluated on a body's mesh by
`hydraulic_points`.

# Fields
- `n ::Any`: the porosity by zone (a number, a `Dict` by zone name, or a vector in the zones' order); with
  `deforming`, the initial porosity `n₀`, the porosity then `n = 1 − (1 − n₀)/J` (incompressible grains, clamped).
- `deforming ::Bool`: whether the porosity follows the volume change.
- `k ::Any`: the hydraulic conductivity [m/s] by zone; times `J^kJ` (`kJ = 2`: Tang et al.'s `k ∝ λ²` in one
  dimension, large strain).
- `kJ ::Int`: the conductivity's exponent of `J` (0: constant).
- `Kw ::Float64`: the water's bulk modulus [Pa] (`Inf`: incompressible).
- `ρw ::Float64`: the water's density [kg/m³].
- `retention ::R`: the soil–water retention (`retention.jl`), `Saturated()` by default.
- `sides ::Vector{String}`: the domain's drained sides (`"left"`, `"right"`, `"bottom"`, `"top"`), the pore pressure
  held at zero there: spatial targets, every point on them (`Space`'s `L`).
- `groups ::Vector{GroupCondition}`: their conditions `HydraulicCondition`s: drained boundaries (`Drained`, held at
  zero), held pressures (`HeldPressure`), free water against the group (`HydrostaticPressure`, its surface) and seepage
  faces (`Seepage`), a later group setting a vertex's whole condition, over the drained `sides` too: a hydrostatic
  group above its surface or a seepage face where unsaturated frees its vertex. The physics are independent: a node
  fixed mechanically still drains.

See also `HydraulicPoints`, `Physics`.
"""
struct Hydraulic{R<:Retention}
    n         ::Any
    deforming ::Bool
    k         ::Any
    kJ        ::Int
    Kw        ::Float64
    ρw        ::Float64
    retention ::R
    sides     ::Vector{String}
    groups    ::Vector{GroupCondition}
end
function Hydraulic(; n, k, deforming::Bool=false, kJ::Integer=0, Kw::Real=2.2e9, ρw::Real=1000.0,
                   retention::Retention=Saturated(), sides=String[], groups=GroupCondition[])
    part_groups(groups, HydraulicCondition, "Hydraulic")
    for sd ∈ sides
        sd ∈ get_side_names() || throw(ArgumentError("Hydraulic: no side \"$sd\" ($(join(get_side_names(), ", ")))"))
    end
    return Hydraulic(by_zone(n, "Hydraulic n"), deforming, by_zone(k, "Hydraulic k"), Int(kJ), Float64(Kw), Float64(ρw), retention, collect(String, sides), collect(GroupCondition, groups))
end

"""
    ThermoHydraulic(; impedance=0.0)

The coupling of the temperature and the pore water: the ice's impedance `Ω` on the conductivity
(`ice_conductivity`, Yu et al. 2024), 0 by default (none).
"""
struct ThermoHydraulic
    impedance ::Float64
end
function ThermoHydraulic(; impedance::Real=0.0)
    return ThermoHydraulic(Float64(impedance))
end

"""
    Mechanics(; model, ρ, law=HenckySolid(), sides=Dict{String,SideCondition}(), groups=GroupCondition[])

The skeleton's physics, as a description (plain data): the constitutive model and the density by zone, the elastic
law, the conditions on the domain's sides and on the groups holding or loading it.

# Fields
- `model ::Any`: the constitutive model (`VonMises`, `DruckerPrager`, `CappedDruckerPrager`), one for every zone, or
  by zone (a `Dict` by zone name, or a vector in the zones' order).
- `ρ ::Any`: the density [kg/m³] by zone (the mixture's when saturated).
- `law ::AbstractElasticLaw`: `HenckySolid()` (finite strain) or `HypoelasticSolid()`.
- `sides ::Dict{String,SideCondition}`: each side's condition by name (`get_side_names`): `Roller()` (its normal
  component held), `Fixed()` (both) or `Free()`, the default.
- `groups ::Vector{GroupCondition}`: the groups holding or loading the skeleton, their conditions `MechanicalCondition`s
  (`Free`, `Roller`, `Fixed`, `Displacement`, `Force`, `Traction`). A group replaces what the sides give its nodes
  (`node_fixed`), so a `Free` group releases nodes on a held side; groups on one node add up their held components.
"""
struct Mechanics
    model  ::Any
    ρ      ::Any
    law    ::AbstractElasticLaw
    sides  ::Dict{String,SideCondition}
    groups ::Vector{GroupCondition}
end
function Mechanics(; model, ρ, law::AbstractElasticLaw=HenckySolid(), sides=Dict{String,SideCondition}(), groups=GroupCondition[])
    for (sd, k) ∈ sides
        sd ∈ get_side_names() || throw(ArgumentError("Mechanics: no side \"$sd\" ($(join(get_side_names(), ", ")))"))
        k isa SideCondition || throw(ArgumentError("Mechanics: a side is Free(), Roller() or Fixed(), not $k"))
    end
    part_groups(groups, MechanicalCondition, "Mechanics")
    return Mechanics(models_by_zone(model), by_zone(ρ, "Mechanics ρ"), law,
                     Dict{String,SideCondition}(String(k) => v for (k, v) ∈ sides), collect(GroupCondition, groups))
end

# the models by zone, in the zones' order (`zone_values`' checks: until 2026-11-16 a `Dict` naming no zone passed, and
# with no zones gave no model, a `BoundsError` when the body was built)
function zone_models(v, zones::AbstractVector{Zone})
    nz = max(length(zones), 1)
    v isa AbstractConstitutiveModel && return fill(v, nz)
    if v isa AbstractDict
        isempty(zones) && throw(ArgumentError("Mechanics model: models by zone name, but there are no zones"))
        for k ∈ keys(v)
            any(z -> z.name == k, zones) || throw(ArgumentError("Mechanics model: no zone named \"$k\""))
        end
        missing = [z.name for z ∈ zones if !haskey(v, z.name)]
        isempty(missing) || throw(ArgumentError("Mechanics model: no model for the zone(s) $(join(missing, ", "))"))
        return [v[z.name] for z ∈ zones]
    end
    length(v) == nz || throw(ArgumentError("Mechanics model: $(length(v)) models for $nz zone(s)"))
    return collect(v)
end


"""
    Physics(; G=9.81, mechanics=nothing, thermal=nothing, hydraulic=nothing, thermomechanics=nothing,
              thermohydraulic=nothing)

The laws a continuum obeys, by part (one per field: `mechanics` for the displacement, `thermal` for the temperature,
`hydraulic` for the pore pressure) and by coupling (`thermomechanics`, `thermohydraulic`), as descriptions (plain data),
under the gravity `G`. Values by zone and conditions by group or side refer to a `Space` by name; the two make a
`Continuum`, which checks that they agree.

# Fields
- `G ::Float64`: the gravity [m/s²], downwards along z.
- `mechanics ::Union{Mechanics,Nothing}`: the displacement's part.
- `thermal ::Union{Thermal,Nothing}`: the temperature's part.
- `hydraulic ::Union{Hydraulic,Nothing}`: the pore pressure's part.
- `thermomechanics ::Union{ThermoMechanics,Nothing}`: the coupling of the temperature and the mechanics.
- `thermohydraulic ::Union{ThermoHydraulic,Nothing}`: the coupling of the temperature and the pore water.
"""
struct Physics
    G               ::Float64
    mechanics       ::Union{Mechanics,Nothing}
    thermal         ::Union{Thermal,Nothing}
    hydraulic       ::Union{Hydraulic,Nothing}
    thermomechanics ::Union{ThermoMechanics,Nothing}
    thermohydraulic ::Union{ThermoHydraulic,Nothing}
end
function Physics(; G::Real=9.81, mechanics=nothing, thermal=nothing, hydraulic=nothing, thermomechanics=nothing,
                 thermohydraulic=nothing)
    return Physics(Float64(G), mechanics, thermal, hydraulic, thermomechanics, thermohydraulic)
end
