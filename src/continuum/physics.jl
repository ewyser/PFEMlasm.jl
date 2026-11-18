export Physics, Skeleton, Water, Ice, ByZone

"""
    ByZone{V}

A property given by zone, as written: one value of type `V` for every zone, a `Dict` of them by zone name, or a vector
of them in the zones' order (`by_zone` builds it, checking the form; `zone_values` resolves it against a space's zones,
checking the names and the count). `V` is `Float64` for a number, a model's concrete type for a constitutive model.
Until 2026-11-18 such fields were `::Any`.
"""
struct ByZone{V}
    value ::Union{V,Dict{String,V},Vector{V}}
end

# a value given per zone (a number: every zone; a `Dict`: by zone name; a vector: in the zones' order) as a vector in
# the zones' order (one value when there are no zones: the whole body is one zone); `V` the value's type, a number
# (`Real`, as `Float64`) or a constitutive model (`zone_models`): one rule for both (until 2026-11-17 two copies, which
# had already diverged once)
function zone_values(v::ByZone, zones::AbstractVector{Zone}, what::AbstractString, ::Type{V}=Real) where {V}
    return zone_values(v.value, zones, what, V)
end
function zone_values(v, zones::AbstractVector{Zone}, what::AbstractString, ::Type{V}=Real) where {V}
    nz = max(length(zones), 1)
    one(x) = V === Real ? Float64(x) : x
    v isa V && return fill(one(v), nz)
    if v isa AbstractDict
        isempty(zones) && throw(ArgumentError("$what: values by zone name, but there are no zones"))
        for k ∈ keys(v)
            any(z -> z.name == k, zones) || throw(ArgumentError("$what: no zone named \"$k\""))
        end
        missing = [z.name for z ∈ zones if !haskey(v, z.name)]
        isempty(missing) || throw(ArgumentError("$what: no value for the zone(s) $(join(missing, ", "))"))
        return V === Real ? Float64[v[z.name] for z ∈ zones] : [v[z.name] for z ∈ zones]
    end
    length(v) == nz || throw(ArgumentError("$what: $(length(v)) values for $nz zone(s)"))
    return V === Real ? Float64.(collect(v)) : collect(v)
end
# the constitutive model of each zone, likewise
function zone_models(v, zones::AbstractVector{Zone})
    return zone_values(v, zones, "Skeleton model", AbstractConstitutiveModel)
end

# a value given by zone, checked when a part is made (its zones are matched later, `zone_values`): a number (a model,
# `V`), a `Dict` of them by zone name, or a vector of them in the zones' order
function by_zone(v, what::AbstractString, ::Type{V}=Real) where {V}
    v isa ByZone && return v
    as(x) = V === Real ? Float64(x) : x                       # a number as a Float64, a model as it is
    if v isa V
        return ByZone{V === Real ? Float64 : typeof(v)}(as(v))
    elseif v isa AbstractDict && all(k -> k isa AbstractString, keys(v)) && all(x -> x isa V, values(v))
        E = V === Real ? Float64 : mapreduce(typeof, typejoin, values(v))
        return ByZone{E}(Dict{String,E}(String(k) => as(x) for (k, x) ∈ v))
    elseif v isa AbstractVector && all(x -> x isa V, v)
        E = V === Real ? Float64 : mapreduce(typeof, typejoin, v)
        return ByZone{E}(E[as(x) for x ∈ v])
    end
    noun = V === Real ? "number" : "model"
    throw(ArgumentError("$what: a $noun, a Dict of $(noun)s by zone name or a vector of $(noun)s in the zones' order, not $(repr(v))"))
end
# a constitutive model given by zone, likewise
function models_by_zone(v)
    return by_zone(v, "Skeleton model", AbstractConstitutiveModel)
end

# a by-zone value that may be absent (`nothing`: not given; required only by the fields that read it, `Continuum`)
function maybe_by_zone(v, what::AbstractString)
    return v === nothing ? nothing : by_zone(v, what)
end

const MaybeByZone = Union{ByZone{Float64},Nothing}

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
- `ρs`: the grains' density [kg/m³] by zone; the mixture's is derived, `(1 − n₀)ρs + n J S_w ρw` (`reference_density`,
  Sanavia et al. 2002, Eq 67), the water counted only when the problem has water in its pores.
- `n`: the porosity by zone (with `deforming`, the initial porosity `n₀`, then `n = 1 − (1 − n₀)/J`).
- `deforming ::Bool`: whether the porosity follows the volume change (incompressible grains).
- `cs`, `κs`: the grains' specific heat [J/(kg K)] and conductivity [W/(m K)] by zone (the heat capacity per unit volume
  of grains is `ρs·cs`).
- `β`: the skeleton's linear thermal expansivity [1/K] by zone (Yu et al. 2024, Eq 29).
- `model`: the constitutive model (`VonMises`, `DruckerPrager`, `CappedDruckerPrager`), one or by zone.
- `law ::AbstractElasticLaw`: `HenckySolid()` (finite strain) or `HypoelasticSolid()`.
- `k`: the hydraulic conductivity [m/s] by zone, times `J^kJ`.
- `kJ ::Int`: the exponent of `J` on the conductivity (0: constant; 2: Tang et al.'s `k ∝ λ²`).
- `retention ::Retention`: the soil–water retention (`Saturated()` by default).
- `freezing ::AbstractSFCC`: the freezing curve (`NoFreezing()` by default), bound to the physics' ice and water
  (`with_ice`, by `Physics`).
- `dc`, `dφ`, `ηc`: the ice cementation's largest added cohesion [Pa] and friction angle [rad] and its shape factor,
  by zone (Yu et al. 2024, Eqs 34, 36).
- `impedance`: the ice's impedance on the conductivity (`ice_conductivity`, Yu et al. 2024, Eq B16; 0: none).
- `χ`: the share of the plastic work turned into heat (Taylor–Quinney; Yu et al. 2025).
"""
struct Skeleton{EL<:AbstractElasticLaw,R<:Retention,S<:AbstractSFCC,MD<:Union{ByZone,Nothing}}
    ρs        ::MaybeByZone
    n         ::ByZone{Float64}
    deforming ::Bool
    cs        ::MaybeByZone
    κs        ::MaybeByZone
    β         ::ByZone{Float64}
    model     ::MD
    law       ::EL
    k         ::MaybeByZone
    kJ        ::Int
    retention ::R
    freezing  ::S
    dc        ::ByZone{Float64}
    dφ        ::ByZone{Float64}
    ηc        ::ByZone{Float64}
    impedance ::Float64
    χ         ::Float64
    function Skeleton(ρs, n, deforming::Bool, cs, κs, β, model, law::AbstractElasticLaw, k, kJ::Integer,
                      retention::Retention, freezing::AbstractSFCC, dc, dφ, ηc, impedance::Real, χ::Real)
        in_range(ρs, "Skeleton ρs", >(0), "positive")      # the physical ranges, however made (until 2026-11-17 none:
        in_range(n, "Skeleton n", x -> 0 ≤ x < 1, "in [0, 1)")   # ν = 0.6 or n₀ = 1.5 ran, then stopped on a "limit
        in_range(cs, "Skeleton cs", >(0), "positive")      # load"; until 2026-11-18 in the keyword form only)
        in_range(κs, "Skeleton κs", >=(0), "not negative")  # 0: adiabatic (the shear-heating check)
        in_range(k, "Skeleton k", >(0), "positive")
        0 ≤ χ ≤ 1 || throw(ArgumentError("Skeleton χ: the plastic work's fraction turned to heat is in [0, 1], got $χ"))
        m = model isa ByZone ? model.value : model
        m === nothing || foreach(check_model, m isa AbstractDict ? values(m) : m isa AbstractVector ? m : (m,))
        md = model === nothing ? nothing : models_by_zone(model)
        return new{typeof(law),typeof(retention),typeof(freezing),typeof(md)}(maybe_by_zone(ρs, "Skeleton ρs"),
            by_zone(n, "Skeleton n"), deforming, maybe_by_zone(cs, "Skeleton cs"), maybe_by_zone(κs, "Skeleton κs"),
            by_zone(β, "Skeleton β"), md, law, maybe_by_zone(k, "Skeleton k"), Int(kJ), retention, freezing,
            by_zone(dc, "Skeleton dc"), by_zone(dφ, "Skeleton dφ"), by_zone(ηc, "Skeleton ηc"), Float64(impedance), Float64(χ))
    end
end
function Skeleton(; ρs=nothing, n=0.0, deforming::Bool=false, cs=nothing, κs=nothing, β=0.0, model=nothing,
                  law::AbstractElasticLaw=HenckySolid(), k=nothing, kJ::Integer=0, retention::Retention=Saturated(),
                  freezing::AbstractSFCC=NoFreezing(), dc=0.0, dφ=0.0, ηc=0.0, impedance::Real=0.0, χ::Real=0.0)
    return Skeleton(ρs, n, deforming, cs, κs, β, model, law, k, kJ, retention, freezing, dc, dφ, ηc, impedance, χ)
end

# every value of a property given by zone (a number, a `Dict` by zone name or a vector) `ok`, else an `ArgumentError`
# saying it must be `what`; `nothing` (not given) passes
function in_range(v, name, ok, what)
    v === nothing && return nothing
    v isa ByZone && (v = v.value)
    vals = v isa AbstractDict ? values(v) : v isa AbstractVector ? v : (v,)
    for x ∈ vals
        x isa Real && !ok(x) && throw(ArgumentError("$name must be $what, got $x"))
    end
    return nothing
end

# a constitutive model's elastic and strength parameters in their physical ranges: `G`, `K` positive and finite (E > 0,
# −1 < ν < ½), the cohesion not negative, the friction and dilatancy angles in [0°, 90°)
function check_model(m)
    m isa AbstractConstitutiveModel || return nothing
    0 < m.Gc < Inf || throw(ArgumentError("Skeleton model: G = $(m.Gc) must be positive and finite (E > 0, ν > −1)"))
    0 < m.Kc < Inf || throw(ArgumentError("Skeleton model: K = $(m.Kc) must be positive and finite (E > 0, ν < 0.5)"))
    for f ∈ (:c₀, :cᵣ)
        hasproperty(m, f) && getproperty(m, f) < 0 && throw(ArgumentError("Skeleton model: $f = $(getproperty(m, f)) is negative"))
    end
    for f ∈ (:ϕ₀, :ψ₀)
        hasproperty(m, f) && !(0 ≤ getproperty(m, f) < π / 2) &&
            throw(ArgumentError("Skeleton model: $f = $(getproperty(m, f)) rad is not in [0°, 90°)"))
    end
    return nothing
end

"""
    Water(; ρw=1000.0, Kw=2.2e9, cw=4200.0, κw=0.6, Tm=273.15)

The pore water, the same everywhere. Real water by default (Yu et al. 2024, Table 1); how it behaves in the pores
(flow, retention, freezing) is the skeleton's.

# Fields
- `ρw ::Float64`: its density [kg/m³].
- `Kw ::Float64`: its bulk modulus [Pa] (`Inf`: incompressible).
- `cw ::Float64`: its specific heat [J/(kg K)].
- `κw ::Float64`: its thermal conductivity [W/(m K)].
- `Tm ::Float64`: its melting temperature [K], the one the freezing curves read.
"""
struct Water
    ρw ::Float64
    Kw ::Float64
    cw ::Float64
    κw ::Float64
    Tm ::Float64
end
function Water(; ρw::Real=1000.0, Kw::Real=2.2e9, cw::Real=4200.0, κw::Real=0.6, Tm::Real=273.15)
    for (x, s) ∈ ((ρw, "ρw"), (Kw, "Kw"), (cw, "cw"), (κw, "κw"), (Tm, "Tm"))
        x > 0 || throw(ArgumentError("Water $s must be positive, got $x"))
    end
    return Water(Float64(ρw), Float64(Kw), Float64(cw), Float64(κw), Float64(Tm))
end

"""
    Ice(; ρc=917.0, cc=2060.0, κc=2.2, Lf=3.34e5)

The pore ice, the same everywhere. Real ice by default (Yu et al. 2024, Table 1); read where water freezes (the
skeleton's `freezing` curve).

# Fields
- `ρc ::Float64`: its density [kg/m³].
- `cc ::Float64`: its specific heat [J/(kg K)].
- `κc ::Float64`: its thermal conductivity [W/(m K)].
- `Lf ::Float64`: the latent heat of fusion [J/kg].
"""
struct Ice
    ρc ::Float64
    cc ::Float64
    κc ::Float64
    Lf ::Float64
end
function Ice(; ρc::Real=917.0, cc::Real=2060.0, κc::Real=2.2, Lf::Real=3.34e5)
    for (x, s) ∈ ((ρc, "ρc"), (cc, "cc"), (κc, "κc"), (Lf, "Lf"))
        x > 0 || throw(ArgumentError("Ice $s must be positive, got $x"))
    end
    return Ice(Float64(ρc), Float64(cc), Float64(κc), Float64(Lf))
end



"""
    Physics(; skeleton=nothing, water=Water(), ice=Ice(), conditions=Conditions(), fields=nothing)

What a continuum is made of, what holds and loads it, and which fields it has, as descriptions (plain data): the
material, the `skeleton` (by zone) and the `water` and `ice` filling its pores (the same everywhere), each property
given once whichever equation reads it; the `conditions` (`Conditions`: the gravity, the groups' and sides'
conditions, typed by field: those at the start, a period may give others); and the problem's fields, `fields`
(`Unknowns`, or their names: `(:u, :T)`; without `:u` the body is rigid), each period evolving them all by default
(the displacement alone in an equilibrium, `period_unknowns`). The material and the fields are the problem's, given
once: a period changes only the conditions (`Period(; conditions)`). The couplings follow from the fields present (a thermal strain when the displacement and the
temperature both are, `β` its size). Values by zone and conditions by group or side refer to a `Space` by name; the two
make a `Continuum`, which checks that they agree, that the skeleton gives what the fields read, and that each condition
is for a field the problem has. The skeleton's freezing curve is bound here to the ice and the water (`with_ice`).

# Fields
- `skeleton ::Union{Skeleton,Nothing}`: the solid matrix and its pore space, by zone (needed by any field).
- `water ::Water`, `ice ::Ice`: what fills the pores (real water and ice by default).
- `conditions ::Conditions`: the gravity and the conditions.
- `fields ::Union{Unknowns,Nothing}`: the problem's fields (`nothing`: none; `unknowns` until 2026-11-18, a word
  `Period(; unknowns)` keeps for what evolves over a period).

The user's design (2026-11-16): material, conditions, unknowns and state, each value in one place. Until then the
fields were the parts present (`Mechanics`, `Thermal`, `Hydraulic`), which held the conditions and, before that, the
material (with `ThermoMechanics`, `ThermoHydraulic`, then `Pores`); the gravity `Physics.G`.
"""
struct Physics
    skeleton   ::Union{Skeleton,Nothing}
    water      ::Water
    ice        ::Ice
    conditions ::Conditions
    fields     ::Union{Unknowns,Nothing}
    function Physics(skeleton, water::Water, ice::Ice, conditions::Conditions, fields)   # the freezing curve bound
        skeleton === nothing || skeleton isa Skeleton ||                                   # however made (until
            throw(ArgumentError("Physics: the skeleton is a Skeleton, not $(typeof(skeleton))"))   # 2026-11-18 in the
        skeleton = skeleton === nothing ? nothing : with_ice(skeleton, ice, water)        # keyword form only)
        fields isa Tuple && (fields = Unknowns(fields...))
        return new(skeleton, water, ice, conditions, fields)
    end
end
function Physics(; skeleton=nothing, water::Water=Water(), ice::Ice=Ice(), conditions::Conditions=Conditions(),
                 fields=nothing)
    return Physics(skeleton, water, ice, conditions, fields)
end
# the physics with other conditions (a period's): the same material and fields, by construction
function with_conditions(P::Physics, c::Conditions)
    return Physics(P.skeleton, P.water, P.ice, c, P.fields)
end

# the skeleton with its freezing curve bound to the ice and the water (`with_ice`)
function with_ice(s::Skeleton, ice::Ice, water::Water)
    return with_fields(s; freezing=with_ice(s.freezing, ice, water))
end

# a copy of the struct `x` with the fields `changes` replaced, made again through its constructor (so checked), field by
# name (until 2026-11-18 `with_ice` listed the skeleton's 17 fields in order, broken silently by a field added)
function with_fields(x; changes...)
    T = typeof(x).name.wrapper
    return T((get(changes, f, getfield(x, f)) for f ∈ fieldnames(typeof(x)))...)
end
