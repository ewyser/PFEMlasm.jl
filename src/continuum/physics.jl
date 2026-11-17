export Physics, Skeleton, Water, Ice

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
    throw(ArgumentError("Skeleton model: a model, a Dict of models by zone name or a vector of models, not $(repr(v))"))
end

# a by-zone value that may be absent (`nothing`: not given; required only by the fields that read it, `Continuum`)
function maybe_by_zone(v, what::AbstractString)
    return v === nothing ? nothing : by_zone(v, what)
end

"""
    Skeleton(; ρs=nothing, n=0.0, deforming=false, cs=nothing, κs=nothing, β=0.0, model=nothing, law=HenckySolid(),
             k=nothing, kJ=0, retention=Saturated(), freezing=NoFreezing(), dc=0.0, dφ=0.0, ηc=0.0, impedance=0.0,
             χ=0.0)

The solid skeleton: the solid matrix together with its pore space (Coussy 2004, Poromechanics: the skeleton), what
varies from zone to zone. Every property of it is given here once, whichever field's equation reads it (the
`Physics`' parts hold only their conditions); what fills the pores is the physics' `Water` and `Ice`, the same
everywhere. A value by zone is a number, a `Dict` by zone name or a vector in the zones' order. A property the fields
solved do not read may be left out (`nothing`); one they read is required (`Continuum`: the mechanics `model` and `ρs`,
the temperature `cs` and `κs`, the pore pressure `k`). A material describes itself whatever is solved, so a property
given and not read is not refused.

# Fields
- `ρs`: the grains' density [kg/m³] by zone; the body's density is `(1 − n)ρs + nρw`, the pores filled with water
  (air not modelled: a dry body gives `n = 0` and its bulk density as `ρs`).
- `n`: the porosity by zone (with `deforming`, the initial porosity `n₀`, then `n = 1 − (1 − n₀)/J`).
- `deforming ::Bool`: whether the porosity follows the volume change (incompressible grains).
- `cs`, `κs`: the grains' specific heat [J/(kg K)] and conductivity [W/(m K)] by zone (the heat capacity per unit volume
  of grains is `ρs·cs`).
- `β`: the skeleton's linear thermal expansivity [1/K] by zone (Yu et al. 2024, Eq 29).
- `model`: the constitutive model (`VonMises`, `DruckerPrager`, `CappedDruckerPrager`), one or by zone.
- `law ::AbstractElasticLaw`: `HenckySolid()` (finite strain) or `HypoelasticSolid()`.
- `k`: the hydraulic conductivity [m/s] by zone, times `J^kJ` (`kJ = 2`: Tang et al.'s `k ∝ λ²`).
- `retention ::Retention`: the soil–water retention (`Saturated()` by default).
- `freezing ::AbstractSFCC`: the freezing curve (`NoFreezing()` by default), bound to the physics' ice and water
  (`with_ice`, by `Physics`).
- `dc`, `dφ`, `ηc`: the ice cementation's largest added cohesion [Pa] and friction angle [rad] and its shape factor,
  by zone (Yu et al. 2024, Eqs 34, 36).
- `impedance`: the ice's impedance on the conductivity (`ice_conductivity`, Yu et al. 2024, Eq B16; 0: none).
- `χ`: the share of the plastic work turned into heat (Taylor–Quinney; Yu et al. 2025).

Until 2026-11-16 these were spread over `Mechanics` (`model`, `ρ`, `law`), `Thermal` (`Cs`, `κs`, the curve),
`Hydraulic` (`k`, `kJ`, `retention`), `ThermoMechanics`, `ThermoHydraulic` and `Pores`: a property two equations read
was given in each (the porosity, the grains' density).
"""
struct Skeleton{EL<:AbstractElasticLaw,R<:Retention,S<:AbstractSFCC}
    ρs        ::Any
    n         ::Any
    deforming ::Bool
    cs        ::Any
    κs        ::Any
    β         ::Any
    model     ::Any
    law       ::EL
    k         ::Any
    kJ        ::Int
    retention ::R
    freezing  ::S
    dc        ::Any
    dφ        ::Any
    ηc        ::Any
    impedance ::Float64
    χ         ::Float64
end
function Skeleton(; ρs=nothing, n=0.0, deforming::Bool=false, cs=nothing, κs=nothing, β=0.0, model=nothing,
                  law::AbstractElasticLaw=HenckySolid(), k=nothing, kJ::Integer=0, retention::Retention=Saturated(),
                  freezing::AbstractSFCC=NoFreezing(), dc=0.0, dφ=0.0, ηc=0.0, impedance::Real=0.0, χ::Real=0.0)
    return Skeleton(maybe_by_zone(ρs, "Skeleton ρs"), by_zone(n, "Skeleton n"), deforming, maybe_by_zone(cs, "Skeleton cs"),
                    maybe_by_zone(κs, "Skeleton κs"), by_zone(β, "Skeleton β"),
                    model === nothing ? nothing : models_by_zone(model), law, maybe_by_zone(k, "Skeleton k"), Int(kJ),
                    retention, freezing, by_zone(dc, "Skeleton dc"), by_zone(dφ, "Skeleton dφ"), by_zone(ηc, "Skeleton ηc"),
                    Float64(impedance), Float64(χ))
end

"""
    Water(; ρw=1000.0, Kw=2.2e9, cw=4200.0, κw=0.6, Tm=273.15)

The pore water, the same everywhere: its density [kg/m³], bulk modulus [Pa] (`Inf`: incompressible), specific heat
[J/(kg K)], conductivity [W/(m K)] and melting temperature [K]. Real water by default (Yu et al. 2024, Table 1); how it
behaves in the pores (flow, retention, freezing) is the skeleton's.
"""
struct Water
    ρw ::Float64
    Kw ::Float64
    cw ::Float64
    κw ::Float64
    Tm ::Float64
end
function Water(; ρw::Real=1000.0, Kw::Real=2.2e9, cw::Real=4200.0, κw::Real=0.6, Tm::Real=273.15)
    return Water(Float64(ρw), Float64(Kw), Float64(cw), Float64(κw), Float64(Tm))
end

"""
    Ice(; ρc=917.0, cc=2060.0, κc=2.2, Lf=3.34e5)

The pore ice, the same everywhere: its density [kg/m³], specific heat [J/(kg K)], conductivity [W/(m K)] and the
latent heat of fusion [J/kg]. Real ice by default (Yu et al. 2024, Table 1); read where water freezes (the skeleton's
`freezing` curve).
"""
struct Ice
    ρc ::Float64
    cc ::Float64
    κc ::Float64
    Lf ::Float64
end
function Ice(; ρc::Real=917.0, cc::Real=2060.0, κc::Real=2.2, Lf::Real=3.34e5)
    return Ice(Float64(ρc), Float64(cc), Float64(κc), Float64(Lf))
end

# the models by zone, in the zones' order (`zone_values`' checks: until 2026-11-16 a `Dict` naming no zone passed, and
# with no zones gave no model, a `BoundsError` when the discretum was built)
function zone_models(v, zones::AbstractVector{Zone})
    nz = max(length(zones), 1)
    v isa AbstractConstitutiveModel && return fill(v, nz)
    if v isa AbstractDict
        isempty(zones) && throw(ArgumentError("Skeleton model: models by zone name, but there are no zones"))
        for k ∈ keys(v)
            any(z -> z.name == k, zones) || throw(ArgumentError("Skeleton model: no zone named \"$k\""))
        end
        missing = [z.name for z ∈ zones if !haskey(v, z.name)]
        isempty(missing) || throw(ArgumentError("Skeleton model: no model for the zone(s) $(join(missing, ", "))"))
        return [v[z.name] for z ∈ zones]
    end
    length(v) == nz || throw(ArgumentError("Skeleton model: $(length(v)) models for $nz zone(s)"))
    return collect(v)
end


"""
    Physics(; skeleton=nothing, water=Water(), ice=Ice(), conditions=Conditions(), unknowns=nothing)

What a continuum is made of, what holds and loads it, and which fields it has, as descriptions (plain data): the
material, the `skeleton` (by zone) and the `water` and `ice` filling its pores (the same everywhere), each property
given once whichever equation reads it; the `conditions` (`Conditions`: the gravity, the groups' and sides'
conditions, typed by field); and the problem's fields, `unknowns` (`Unknowns`, or their names: `(:u, :T)`; without
`:u` the body is rigid), each period evolving them all by default (the displacement alone in an equilibrium,
`period_unknowns`). The couplings follow from the fields present (a thermal strain when the displacement and the
temperature both are, `β` its size). Values by zone and conditions by group or side refer to a `Space` by name; the two
make a `Continuum`, which checks that they agree, that the skeleton gives what the fields read, and that each condition
is for a field the problem has. The skeleton's freezing curve is bound here to the ice and the water (`with_ice`).

# Fields
- `skeleton ::Union{Skeleton,Nothing}`: the solid matrix and its pore space, by zone (needed by any field).
- `water ::Water`, `ice ::Ice`: what fills the pores (real water and ice by default).
- `conditions ::Conditions`: the gravity and the conditions.
- `unknowns ::Union{Unknowns,Nothing}`: the problem's fields (`nothing`: none).

The user's design (2026-11-16): material, conditions, unknowns and state, each value in one place. Until then the
fields were the parts present (`Mechanics`, `Thermal`, `Hydraulic`), which held the conditions and, before that, the
material (with `ThermoMechanics`, `ThermoHydraulic`, then `Pores`); the gravity `Physics.G`.
"""
struct Physics
    skeleton   ::Union{Skeleton,Nothing}
    water      ::Water
    ice        ::Ice
    conditions ::Conditions
    unknowns   ::Union{Unknowns,Nothing}
end
function Physics(; skeleton=nothing, water::Water=Water(), ice::Ice=Ice(), conditions::Conditions=Conditions(),
                 unknowns=nothing)
    skeleton = skeleton === nothing ? nothing : with_ice(skeleton, ice, water)
    unknowns isa Tuple && (unknowns = Unknowns(unknowns...))
    return Physics(skeleton, water, ice, conditions, unknowns)
end

# the skeleton with its freezing curve bound to the ice and the water (`with_ice`)
function with_ice(s::Skeleton, ice::Ice, water::Water)
    f = with_ice(s.freezing, ice, water)
    return Skeleton(s.ρs, s.n, s.deforming, s.cs, s.κs, s.β, s.model, s.law, s.k, s.kJ, s.retention, f, s.dc, s.dφ,
                    s.ηc, s.impedance, s.χ)
end
