export Material, Skeleton, MechanicalSkeleton, ThermalSkeleton, HydraulicSkeleton, Freezing, Water, Ice, ByZone

"""
    ByZone{V}

A property given by zone, as written: one value of type `V` for every zone, a `Dict` of them by zone name, or a vector
of them in the zones' order (`by_zone` builds it, checking the form; `zone_values` resolves it against a space's zones,
checking the names and the count). `V` is `Float64` for a number, a model's concrete type for a constitutive model.
"""
struct ByZone{V}
    value ::Union{V,Dict{String,V},Vector{V}}
end

# a value given per zone (a number: every zone; a `Dict`: by zone name; a vector: in the zones' order) as a vector in
# the zones' order (one value when there are no zones: the whole body is one zone); `V` the value's type, a number
# (`Real`, as `Float64`) or a constitutive model (`zone_models`): one rule for both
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
    MechanicalSkeleton(; model, law=HenckySolid())

What the displacement reads of the skeleton (`Skeleton`'s `mechanical`): its constitutive model and elastic law. The
grains' density, which the momentum reads too, is the skeleton's own (`ρs`).

# Fields
- `model`: the constitutive model (`VonMises`, `DruckerPrager`, `CappedDruckerPrager`), one or by zone.
- `law ::AbstractElasticLaw`: `HenckySolid()` (finite strain) or `HypoelasticSolid()`.
"""
struct MechanicalSkeleton{EL<:AbstractElasticLaw,MD<:ByZone}
    model ::MD
    law   ::EL
    function MechanicalSkeleton(model, law::AbstractElasticLaw)
        m = model isa ByZone ? model.value : model
        foreach(check_model, m isa AbstractDict ? values(m) : m isa AbstractVector ? m : (m,))
        md = models_by_zone(model)
        return new{typeof(law),typeof(md)}(md, law)
    end
end
function MechanicalSkeleton(; model, law::AbstractElasticLaw=HenckySolid())
    return MechanicalSkeleton(model, law)
end

"""
    ThermalSkeleton(; cs, κs, β=0.0, χ=0.0)

What the temperature reads of the skeleton (`Skeleton`'s `thermal`): the grains' heat capacity and conductivity, and
the couplings it gives the mechanics (the thermal expansion) and takes from it (the plastic work's heat). The
grains' density, in the heat capacity per unit volume `ρs·cs`, is the skeleton's own (`ρs`).

# Fields
- `cs`, `κs`: the grains' specific heat [J/(kg K)] and conductivity [W/(m K)] by zone.
- `β`: the skeleton's linear thermal expansivity [1/K] by zone (Yu et al. 2024, Eq 29).
- `χ ::Float64`: the share of the plastic work turned into heat (Taylor–Quinney; Yu et al. 2025).
"""
struct ThermalSkeleton
    cs ::ByZone{Float64}
    κs ::ByZone{Float64}
    β  ::ByZone{Float64}
    χ  ::Float64
    function ThermalSkeleton(cs, κs, β, χ::Real)
        in_range(cs, "ThermalSkeleton cs", >(0), "positive")
        in_range(κs, "ThermalSkeleton κs", >=(0), "not negative")   # 0: adiabatic (the shear-heating check)
        0 ≤ χ ≤ 1 || throw(ArgumentError("ThermalSkeleton χ: the plastic work's fraction turned to heat is in [0, 1], got $χ"))
        return new(by_zone(cs, "ThermalSkeleton cs"), by_zone(κs, "ThermalSkeleton κs"), by_zone(β, "ThermalSkeleton β"),
                   Float64(χ))
    end
end
function ThermalSkeleton(; cs, κs, β=0.0, χ::Real=0.0)
    return ThermalSkeleton(cs, κs, β, χ)
end

"""
    HydraulicSkeleton(; k, kJ=0, retention=Saturated())

What the pore pressure reads of the skeleton (`Skeleton`'s `hydraulic`): how the water flows through its pores and how
much of them it fills. The porosity, which the heat reads too, is the skeleton's own (`n`).

# Fields
- `k`: the hydraulic conductivity [m/s] by zone, times `J^kJ`.
- `kJ ::Int`: the exponent of `J` on the conductivity (0: constant; 2: Tang et al.'s `k ∝ λ²`).
- `retention ::Retention`: the soil–water retention (`Saturated()` by default).
"""
struct HydraulicSkeleton{R<:Retention}
    k         ::ByZone{Float64}
    kJ        ::Int
    retention ::R
    function HydraulicSkeleton(k, kJ::Integer, retention::Retention)
        in_range(k, "HydraulicSkeleton k", >(0), "positive")
        return new{typeof(retention)}(by_zone(k, "HydraulicSkeleton k"), Int(kJ), retention)
    end
end
function HydraulicSkeleton(; k, kJ::Integer=0, retention::Retention=Saturated())
    return HydraulicSkeleton(k, kJ, retention)
end

"""
    Freezing(; curve, dc=0.0, dφ=0.0, ηc=0.0, impedance=0.0)

How the pore water freezes in the skeleton (`Skeleton`'s `freezing`), read by the temperature: the freezing curve, and
what the ice does to the other fields (the cementation to the strength, the impedance to the flow). Without it the
water does not freeze (`NoFreezing`), and the ice neither cements nor impedes.

# Fields
- `curve ::AbstractSFCC`: the freezing curve, bound to the material's ice and water (`with_ice`, by `Material`).
- `dc`, `dφ`, `ηc`: the ice cementation's largest added cohesion [Pa] and friction angle [rad] and its shape factor,
  by zone (Yu et al. 2024, Eqs 34, 36).
- `impedance ::Float64`: the ice's impedance on the conductivity (`ice_conductivity`, Yu et al. 2024, Eq B16; 0: none).
"""
struct Freezing{S<:AbstractSFCC}
    curve     ::S
    dc        ::ByZone{Float64}
    dφ        ::ByZone{Float64}
    ηc        ::ByZone{Float64}
    impedance ::Float64
    function Freezing(curve::AbstractSFCC, dc, dφ, ηc, impedance::Real)
        return new{typeof(curve)}(curve, by_zone(dc, "Freezing dc"), by_zone(dφ, "Freezing dφ"), by_zone(ηc, "Freezing ηc"),
                                  Float64(impedance))
    end
end
function Freezing(; curve::AbstractSFCC, dc=0.0, dφ=0.0, ηc=0.0, impedance::Real=0.0)
    return Freezing(curve, dc, dφ, ηc, impedance)
end

"""
    Skeleton(; ρs=nothing, n=0.0, deforming=false, mechanical=nothing, thermal=nothing, hydraulic=nothing,
             freezing=nothing)

The solid skeleton: the solid matrix together with its pore space (Coussy 2004, Poromechanics: the skeleton), what
varies from zone to zone; what fills the pores is the material's `Water` and `Ice`, the same everywhere. Its grains and
pore space are its own, read by every field; the rest is split by the field that reads it, as the unknowns and the
conditions are: `mechanical` (`MechanicalSkeleton`), `thermal` (`ThermalSkeleton`), `hydraulic`
(`HydraulicSkeleton`), and `freezing` (`Freezing`), each `nothing` when not given. A field present needs its part
(`Continuum`, `get_skeleton_needs`: the displacement `mechanical` and `ρs`, the temperature `thermal` and `ρs`, the pore
pressure `hydraulic`); a part given that no field reads is not refused (a material describes itself). A value by zone
is a number, a `Dict` by zone name or a vector in the zones' order.

# Fields
- `ρs`: the grains' density [kg/m³] by zone; the mixture's is derived, `(1 − n₀)ρs + n J S_w ρw` (`reference_density`,
  Sanavia et al. 2002, Eq 67), the water counted only when the body has water in its pores.
- `n`: the porosity by zone (with `deforming`, the initial porosity `n₀`, then `n = 1 − (1 − n₀)/J`).
- `deforming ::Bool`: whether the porosity follows the volume change (incompressible grains).
- `mechanical`, `thermal`, `hydraulic`, `freezing`: the parts, each read by one field (above), or `nothing`.
"""
struct Skeleton{MS<:Union{MechanicalSkeleton,Nothing},TS<:Union{ThermalSkeleton,Nothing},
                HS<:Union{HydraulicSkeleton,Nothing},FS<:Union{Freezing,Nothing}}
    ρs         ::MaybeByZone
    n          ::ByZone{Float64}
    deforming  ::Bool
    mechanical ::MS
    thermal    ::TS
    hydraulic  ::HS
    freezing   ::FS
    function Skeleton(ρs, n, deforming::Bool, mechanical, thermal, hydraulic, freezing)
        in_range(ρs, "Skeleton ρs", >(0), "positive")      # the physical ranges, however made
        in_range(n, "Skeleton n", x -> 0 ≤ x < 1, "in [0, 1)")
        for (p, P, name) ∈ ((mechanical, MechanicalSkeleton, "mechanical"), (thermal, ThermalSkeleton, "thermal"),
                            (hydraulic, HydraulicSkeleton, "hydraulic"), (freezing, Freezing, "freezing"))
            p === nothing || p isa P || throw(ArgumentError("Skeleton $name: a $(nameof(P)) or nothing, not $(typeof(p))"))
        end
        return new{typeof(mechanical),typeof(thermal),typeof(hydraulic),typeof(freezing)}(maybe_by_zone(ρs, "Skeleton ρs"),
            by_zone(n, "Skeleton n"), deforming, mechanical, thermal, hydraulic, freezing)
    end
end
function Skeleton(; ρs=nothing, n=0.0, deforming::Bool=false, mechanical=nothing, thermal=nothing, hydraulic=nothing,
                  freezing=nothing)
    return Skeleton(ρs, n, deforming, mechanical, thermal, hydraulic, freezing)
end

# what the fields read of a skeleton's parts when it has not that part: the elastic law (Hencky: a rigid body's
# state, never read), the freezing curve (none) and the ice's impedance (none)
function elastic_law(sk::Union{Skeleton,Nothing})
    return sk === nothing || sk.mechanical === nothing ? HenckySolid() : sk.mechanical.law
end
function freezing_curve(sk::Skeleton)
    return sk.freezing === nothing ? NoFreezing() : sk.freezing.curve
end
function ice_impedance(sk::Skeleton)
    return sk.freezing === nothing ? 0.0 : sk.freezing.impedance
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
    Material(; skeleton=nothing, water=Water(), ice=Ice())

What a body is made of, as a description (plain data): the `skeleton` (the solid matrix and its pore space, by zone)
and the `water` and `ice` filling its pores (the same everywhere), each property given once whichever field's equation
reads it. A part of the `Continuum`, beside the `Space` (where it is) and the `Fields` (which it has); the conditions
are the evolution's periods' (`Period(; conditions)`). The couplings follow from the fields present (a thermal strain
when the displacement and the temperature both are, `β` its size). Values by zone refer to the `Space`'s zones by name;
the `Continuum` checks that they agree and that the skeleton gives what the fields read. The skeleton's freezing curve
is bound here to the ice and the water (`with_ice`).

# Fields
- `skeleton ::Union{Skeleton,Nothing}`: the solid matrix and its pore space, by zone (needed by any field).
- `water ::Water`, `ice ::Ice`: what fills the pores (real water and ice by default).
"""
struct Material
    skeleton ::Union{Skeleton,Nothing}
    water    ::Water
    ice      ::Ice
    function Material(skeleton, water::Water, ice::Ice)                  # the freezing curve bound however made
        skeleton === nothing || skeleton isa Skeleton ||
            throw(ArgumentError("Material: the skeleton is a Skeleton, not $(typeof(skeleton))"))
        return new(skeleton === nothing ? nothing : with_ice(skeleton, ice, water), water, ice)
    end
end
function Material(; skeleton=nothing, water::Water=Water(), ice::Ice=Ice())
    return Material(skeleton, water, ice)
end

# the skeleton with its freezing curve bound to the ice and the water (`with_ice`)
function with_ice(s::Skeleton, ice::Ice, water::Water)
    s.freezing === nothing && return s
    return with_fields(s; freezing=with_fields(s.freezing; curve=with_ice(s.freezing.curve, ice, water)))
end

# a copy of the struct `x` with the fields `changes` replaced, made again through its constructor (so checked), field by
# name
function with_fields(x; changes...)
    T = typeof(x).name.wrapper
    return T((get(changes, f, getfield(x, f)) for f ∈ fieldnames(typeof(x)))...)
end
