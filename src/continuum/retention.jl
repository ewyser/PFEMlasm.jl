# PFEM: new in PFEMlasm. Unsaturated hydro-mechanics: the soil–water retention (the degree of saturation as a function
# of the pore pressure) and the relative conductivity, after Liu et al. (2024, CMAME 427:117013, §2.5, Eqs 24–27 and
# 60). Pseudo-triphasic: the air at atmospheric pressure (zero), the suction s = −pw. Bishop's effective stress with
# χ = Sw (their Eq 20): σ = σ' − Sw pw I.

export Saturated, LinearRetention, VanGenuchten, Liakopoulos, saturation, relative_conductivity

"""
    Retention

A soil–water retention model. `saturation(m, pw)` gives the degree of saturation at the pore pressure `pw` [Pa],
positive in compression, so the suction is `−pw`. `relative_conductivity(m, Sw)` gives the factor on the conductivity
at that saturation. Models: `Saturated`, `LinearRetention`, `VanGenuchten`, `Liakopoulos`.
"""
abstract type Retention end

"""
    Saturated()

Always saturated: `Sw = 1` and a relative conductivity of 1. The default of `HydraulicSkeleton` and `HydraulicPoints`.
"""
struct Saturated <: Retention end

"""
    LinearRetention{T2}

Liu et al.'s linear model (Eqs 24 and 26): `Sw = Smax + av pw`, that is `Smax − av s`, kept between `Smin` and `Smax`.
The relative conductivity is `krs^(pw/pws)`: 1 at saturation (`pw ≥ 0`), and `krs` from the suction
`−pws = (Smax − Smin)/av` on, where the residual saturation is reached.

# Fields
- `Smax ::T2`, `Smin ::T2`: the largest and the residual degree of saturation.
- `av ::T2`: the slope [1/Pa].
- `krs ::T2`: the relative conductivity at the residual saturation.

# Constructors
    LinearRetention(; av, Smax=1.0, Smin=0.0, krs=1.0)
"""
struct LinearRetention{T2} <: Retention
    Smax ::T2
    Smin ::T2
    av   ::T2
    krs  ::T2
end
function LinearRetention(; av::Real, Smax::Real=1.0, Smin::Real=0.0, krs::Real=1.0)
    0 ≤ Smin < Smax ≤ 1 || throw(ArgumentError("LinearRetention: 0 ≤ Smin < Smax ≤ 1, got $Smin, $Smax"))
    return LinearRetention{Float64}(Smax, Smin, av, krs)
end

"""
    VanGenuchten{T2}

Van Genuchten's model as Liu et al. write it (Eq 25): `Sw = Smin + (Smax − Smin)[1 + (s/pref)^(1/(1−λ))]^(−λ)` for a
suction `s = −pw > 0`, else `Smax`. The relative conductivity is Mualem's (Eq 27), `kr = √Se [1 − (1 − Se^(1/λ))^λ]²`,
in the effective saturation `Se = (Sw − Smin)/(Smax − Smin)`. Liu et al. write it in `Sw`, the same for their
`Smin = 0`, `Smax = 1`; using `Se`, as van Genuchten does, is a stated choice.

# Fields
- `Smax ::T2`, `Smin ::T2`: the largest and the residual degree of saturation.
- `pref ::T2`: the reference suction [Pa].
- `λ ::T2`: the exponent (van Genuchten's `m = 1 − 1/n`), in (0, 1).

# Constructors
    VanGenuchten(; pref, λ, Smax=1.0, Smin=0.0)
"""
struct VanGenuchten{T2} <: Retention
    Smax ::T2
    Smin ::T2
    pref ::T2
    λ    ::T2
end
function VanGenuchten(; pref::Real, λ::Real, Smax::Real=1.0, Smin::Real=0.0)
    0 < λ < 1 || throw(ArgumentError("VanGenuchten: λ must lie in (0, 1), got $λ"))
    0 ≤ Smin < Smax ≤ 1 && pref > 0 || throw(ArgumentError("VanGenuchten: 0 ≤ Smin < Smax ≤ 1 and pref > 0, got $Smin, $Smax, $pref"))
    return VanGenuchten{Float64}(Smax, Smin, pref, λ)
end

"""
    Liakopoulos()

The empirical fit to Liakopoulos's (1964) Del Monte sand, as Lewis & Schrefler give it (Liu et al. Eq 60), valid for
`Sw > 0.91`: `Sw = 1 − 1.9722e-11 s^2.4279` (`s` in Pa) and `kr = 1 − 2.207 (1 − Sw)^1.0121`. `kr` is kept at `1e-4`
or more (a stated choice: the fit has no floor and goes negative below `Sw ≈ 0.54`).
"""
struct Liakopoulos <: Retention end

"""
    saturation(m, pw) -> Sw

The degree of saturation of the retention model `m` at the pore pressure `pw` [Pa].
"""
function saturation(::Saturated, pw::T2) where {T2}
    return one(T2)
end
function saturation(m::LinearRetention, pw::T2) where {T2}
    return clamp(T2(m.Smax) + T2(m.av) * pw, T2(m.Smin), T2(m.Smax))
end
function saturation(m::VanGenuchten, pw::T2) where {T2}
    pw ≥ 0 && return T2(m.Smax)
    a = (-pw / T2(m.pref))^(one(T2) / (one(T2) - T2(m.λ)))
    return T2(m.Smin) + (T2(m.Smax) - T2(m.Smin)) * (one(T2) + a)^(-T2(m.λ))
end
function saturation(::Liakopoulos, pw::T2) where {T2}
    pw ≥ 0 && return one(T2)
    return one(T2) - T2(1.9722e-11) * (-pw)^T2(2.4279)
end

"""
    relative_conductivity(m, Sw) -> kr

The relative conductivity, the conductivity over the saturated one, of the retention model `m` at the saturation `Sw`.
"""
function relative_conductivity(::Saturated, Sw::T2) where {T2}
    return one(T2)
end
function relative_conductivity(m::LinearRetention, Sw::T2) where {T2}
    Sw ≥ m.Smax && return one(T2)
    Sw ≤ m.Smin && return T2(m.krs)
    return T2(m.krs)^((T2(m.Smax) - Sw) / (T2(m.Smax) - T2(m.Smin)))   # pw/pws, written in the saturation
end
function relative_conductivity(m::VanGenuchten, Sw::T2) where {T2}
    Se = clamp((Sw - T2(m.Smin)) / (T2(m.Smax) - T2(m.Smin)), zero(T2), one(T2))
    λ  = T2(m.λ)
    return sqrt(Se) * (one(T2) - (one(T2) - Se^(one(T2) / λ))^λ)^2
end
function relative_conductivity(::Liakopoulos, Sw::T2) where {T2}
    Sw ≥ 1 && return one(T2)
    return max(one(T2) - T2(2.207) * (one(T2) - Sw)^T2(1.0121), T2(1.0e-4))
end

# the moisture capacity dSw/dpw, for the relaxation's diagonal: a central difference (relative step 1e-6, a stated
# choice), so no model needs a derivative kept in step with it
function moisture_capacity(m::Retention, pw::T2) where {T2}
    h = max(abs(pw), T2(1)) * T2(1.0e-6)
    return (saturation(m, pw + h) - saturation(m, pw - h)) / (2h)
end
function moisture_capacity(::Saturated, pw::T2) where {T2}
    return zero(T2)
end

# Bishop's pore pressure `Sw pw` (χ = Sw): the part of the pore pressure the skeleton feels
@inline function bishop(::Saturated, pw)
    return pw
end
@inline function bishop(m::Retention, pw)
    return saturation(m, pw) * pw
end
