# PFEM: new in PFEMlasm. The soil freezing characteristic curves of Yu, Zhao, Zhao & Liang (2024, NAG): the liquid
# water's share of the pores as a function of the temperature, a law of the material (the `Skeleton`'s `freezing`). The
# heat transfer that uses them is in `solver/thermal.jl`.

export NoFreezing, ExponentialSFCC, VanGenuchtenSFCC, liquid_saturation

"""
    AbstractSFCC

A soil freezing characteristic curve: the share of the pores filled with liquid water, `S_l`, as a function of the
temperature [K] (`liquid_saturation`), and its slope `∂S_l/∂T` (`saturation_slope`). Ice fills the rest,
`S_c = 1 − S_l`.

See also `NoFreezing`, `ExponentialSFCC`, `VanGenuchtenSFCC`.
"""
abstract type AbstractSFCC end

"""
    NoFreezing()

No ice at any temperature: `S_l = 1`.
"""
struct NoFreezing <: AbstractSFCC end

"""
    ExponentialSFCC{T2}

The exponential freezing curve of the Interfrost benchmarks, as Yu et al. (2024, Eq B15) give it:
`S_l = S_res + (1 − S_res) exp(−((T − T_f)/M)²)` below `T_f`, and 1 at and above it. The paper prints the exponential
alone, which also falls below 1 above `T_f`. Reading it piecewise, so that no water freezes above its freezing point,
is a stated choice.

# Fields
- `Sres ::T2`: the residual liquid saturation.
- `Tf ::T2`: the freezing point [K], the water's melting temperature `Water.Tm`, set by `with_ice` (the default
  water's until then).
- `M ::T2`: the curve's width [K].

# Constructors
    ExponentialSFCC(; Sres=0.05, M=0.5)

The defaults are the paper's (Appendix B.1): the water freezes between 273.15 K and about 272.15 K.
"""
struct ExponentialSFCC{T2} <: AbstractSFCC
    Sres ::T2
    Tf   ::T2
    M    ::T2
end
function ExponentialSFCC(; Sres::Real=0.05, M::Real=0.5)
    0 ≤ Sres < 1 || throw(ArgumentError("ExponentialSFCC: Sres must lie in [0, 1), got $Sres"))
    M > 0 || throw(ArgumentError("ExponentialSFCC: M must be positive, got $M"))
    return ExponentialSFCC{Float64}(Sres, Water().Tm, M)
end

"""
    VanGenuchtenSFCC{T2}

The van Genuchten-type freezing curve of Yu et al. (2024, Eq 25), with the liquid pressure `p_l` taken as zero (the
curve does not read the pore pressure): `S_l = [1 + X^{1/(1−λ)}]^{−λ}` with `X = −(ρ_c L_f/P₀) ln(T/T_m)` below the
water's melting temperature `T_m`, and 1 above. The ice's density `ρ_c` and latent heat `L_f` come from the material's
`Ice`, and `T_m` from its `Water`. `Material` binds the curve to them (`with_ice`), so each is given once.

# Fields
- `λ ::T2`: the curve's shape (larger: steeper).
- `P0 ::T2`: the reference pressure [Pa].
- `Tm ::T2`: the water's melting temperature [K] (`Water.Tm`); `NaN` until bound.
- `a ::T2`: `ρ_c L_f/P₀`; `NaN` until bound.
- `Tp ::T2`: the temperature where the curve is steepest [K] (`peak_slope`), found when bound.

# Constructors
    VanGenuchtenSFCC(; λ=0.5, P0=1.0e5)

Makes the curve without the ice and the water. It can be evaluated only once bound by `with_ice(c, ice, water)`, which
`Material` does.
"""
struct VanGenuchtenSFCC{T2} <: AbstractSFCC
    λ  ::T2
    P0 ::T2
    Tm ::T2
    a  ::T2
    Tp ::T2
end
function VanGenuchtenSFCC(; λ::Real=0.5, P0::Real=1.0e5)
    0 < λ < 1 || throw(ArgumentError("VanGenuchtenSFCC: λ must lie in (0, 1), got $λ"))
    P0 > 0 || throw(ArgumentError("VanGenuchtenSFCC: P0 must be positive, got $P0"))
    return VanGenuchtenSFCC{Float64}(λ, P0, NaN, NaN, NaN)
end

"""
    with_ice(sfcc, ice, water) -> AbstractSFCC

Binds the freezing curve to the ice (`Ice`: its density `ρc` [kg/m³] and latent heat `Lf` [J/kg]) and the water
(`Water`: its melting temperature `Tm` [K]). A `VanGenuchtenSFCC` gets `a = ρc Lf/P₀`, `Tm` and its steepest point
`Tp`, found by a golden-section search below `Tm`, where its slope is unimodal. An `ExponentialSFCC` gets its freezing
point `Tf = Tm`. Other curves are returned as they are.
"""
function with_ice(c::AbstractSFCC, ice, water)
    return c
end
function with_ice(c::ExponentialSFCC, ice, water)           # its freezing point is the water's melting temperature
    return ExponentialSFCC{Float64}(c.Sres, water.Tm, c.M)
end
function with_ice(c::VanGenuchtenSFCC, ice, water)
    Tm = water.Tm
    a  = ice.ρc * ice.Lf / c.P0
    b  = VanGenuchtenSFCC{Float64}(c.λ, c.P0, Tm, a, 0.0)
    lo, hi = Tm - 100.0, Tm                                  # the slope's peak (unimodal below T_m): golden section,
    for _ ∈ 1:200                                            # over 100 K, 200 times (a stated choice)
        m1, m2 = hi - 0.618 * (hi - lo), lo + 0.618 * (hi - lo)
        saturation_slope(b, m1) < saturation_slope(b, m2) ? (lo = m1) : (hi = m2)
    end
    return VanGenuchtenSFCC{Float64}(c.λ, c.P0, Tm, a, (lo + hi) / 2)
end

# a van Genuchten curve not yet bound to the ice (`with_ice`) cannot be evaluated
@inline function bound(c::VanGenuchtenSFCC)
    isnan(c.a) && throw(ArgumentError("VanGenuchtenSFCC: not bound to the ice and the water (with_ice; Material does it)"))
    return c
end

"""
    liquid_saturation(sfcc, T) -> S_l

The share of the pores filled with liquid water at the temperature `T` [K].
"""
function liquid_saturation(::NoFreezing, T::T2) where {T2}
    return one(T2)
end
function liquid_saturation(c::ExponentialSFCC, T::T2) where {T2}
    T ≥ c.Tf && return one(T2)
    return T2(c.Sres) + (one(T2) - T2(c.Sres)) * exp(-((T - T2(c.Tf)) / T2(c.M))^2)
end
function liquid_saturation(c::VanGenuchtenSFCC, T::T2) where {T2}
    bound(c)
    T ≥ T2(c.Tm) && return one(T2)
    X = -T2(c.a) * log(T / T2(c.Tm))
    return (one(T2) + X^(one(T2) / (one(T2) - T2(c.λ))))^(-T2(c.λ))
end

"""
    saturation_slope(sfcc, T) -> ∂S_l/∂T

The slope of the freezing curve at `T` [1/K], zero where there is no ice.
"""
function saturation_slope(::NoFreezing, T::T2) where {T2}
    return zero(T2)
end
function saturation_slope(c::ExponentialSFCC, T::T2) where {T2}
    T ≥ c.Tf && return zero(T2)
    u = (T - T2(c.Tf)) / T2(c.M)
    return -(one(T2) - T2(c.Sres)) * exp(-u^2) * T2(2) * u / T2(c.M)
end
function saturation_slope(c::VanGenuchtenSFCC, T::T2) where {T2}
    bound(c)
    T ≥ T2(c.Tm) && return zero(T2)
    λ  = T2(c.λ)
    m  = one(T2) / (one(T2) - λ)
    X  = -T2(c.a) * log(T / T2(c.Tm))
    dX = -T2(c.a) / T
    return -λ * (one(T2) + X^m)^(-λ - one(T2)) * m * X^(m - one(T2)) * dX
end

"""
    peak_slope(sfcc) -> s

The steepest slope `∂S_l/∂T` of the freezing curve [1/K]. Each curve's slope rises from zero to a single peak below
the freezing point and falls again: at `T_f − M/√2` for the exponential curve, at `Tp` for the van Genuchten one. The
peak bounds the latent heat's secant capacity between any two temperatures, which the DR diagonal needs
(`heat_operator`).
"""
function peak_slope(::NoFreezing)
    return 0.0
end
function peak_slope(c::ExponentialSFCC)
    return saturation_slope(c, c.Tf - c.M / sqrt(2.0))
end
function peak_slope(c::VanGenuchtenSFCC)
    return saturation_slope(c, c.Tp)
end
