# Copied from SPHlasm.jl @ 3b154d9 : src/constitutive/laws.jl, itself:
# Copied from ElastoPlasm.jl @ f877c7bd : src/boot/needs/types/problem/lagrangian.jl (the elastic-law markers)
# and src/home/init/setup_cmp.jl (get_elastic_moduli)

export AbstractElasticLaw,HypoelasticSolid,HenckySolid,ImprovedHenckySolid

"""
    AbstractElasticLaw

Elastic law of the solid phase, carried as `Point`'s `EL` type parameter and picked
from `material.elastic` by `build_solid_phase`. `elast.jl` and `get_dt`'s `_Ktan`
dispatch on it. `ST` can't be derived from `EL` in a field type, so both are separate
parameters, always built together: `HenckySolid`/`ImprovedHenckySolid` with
`LogarithmicStrain`, `HypoelasticSolid` with `InfinitesimalStrain`.
"""
abstract type AbstractElasticLaw end

"""
    HypoelasticSolid <: AbstractElasticLaw

Small-strain hypoelastic solid: Jaumann-rate Cauchy stress update (`elast.jl`'s
`ST<:InfinitesimalStrain` kernel). Always paired with `ST=InfinitesimalStrain`.
"""
struct HypoelasticSolid <: AbstractElasticLaw end

"""
    HenckySolid <: AbstractElasticLaw

Finite-strain solid with the original constant-`Kc` linear-Hencky volumetric law
(`p = -Kc·tr(ϵ)`). Default. Always paired with `ST=LogarithmicStrain`.
"""
struct HenckySolid <: AbstractElasticLaw end

"""
    ImprovedHenckySolid <: AbstractElasticLaw

Finite-strain solid with the porosity-weighted "improved Hencky" volumetric law
(Pretti, Coombs, Augarde, Marchena Puigvert, Reyna Gutiérrez, *Mechanics of
Materials* 192 (2024) 104958, Eqs. 33/34, elastic part only — see `elast.jl`). Always
paired with `ST=LogarithmicStrain`.
"""
struct ImprovedHenckySolid <: AbstractElasticLaw end

export get_elastic_moduli

"""
    get_elastic_moduli(E, ν) -> Kc, Gc

Bulk and shear moduli from Young's modulus and Poisson's ratio. The elastic laws use them directly;
the Voigt stiffness `Del` can be built from them by `get_Del` (`elasticity.jl`).
"""
function get_elastic_moduli(E::T2,ν::T2) where {T2}
    return T2(E/(3.0*(1.0-2.0*ν))), T2(E/(2.0*(1.0+ν)))
end


# Adapted from ElastoPlasm.jl @ f877c7bd : src/home/core/solver/explicit/update/fun/elast.jl, the body of the
# `ST<:InfinitesimalStrain` `elast` kernel, as a function of one particle's state (same operations, same order).
export hypoelastic_update

"""
    hypoelastic_update(ΔFᵢⱼ::SMatrix{D,D}, σᵢ::CauchyStress, cmp::AbstractConstitutiveModel) -> (ϵᵢ, σᵢ)

Small-strain hypoelastic update of one particle: Jaumann-rate Cauchy stress increment
`σ ← σ + Del·ϵ + (Δω·σ − σ·Δω)` (Borja 2013, Eq 5.46; Huang et al. 2015, Eq 32), with the strain increment
`ϵ = ½(ΔF + ΔFᵀ) − I` and the spin increment `Δω = ½(ΔF − ΔFᵀ)`, both on the in-plane D×D block (zero out of
plane: plane strain in 2D). Returns the strain increment (`InfinitesimalStrain`) and the new `CauchyStress`.
"""
@inline function hypoelastic_update(ΔFᵢⱼ::SMatrix{D,D,T2}, σᵢ::CauchyStress{T2}, cmp::AbstractConstitutiveModel{T2}) where {D,T2}
    ϵ  = InfinitesimalStrain(T2(0.5) .* (ΔFᵢⱼ + ΔFᵢⱼ') .- SMatrix{D,D,T2}(I), zero(InfinitesimalStrain{T2}))
    Δω = T2(0.5) .* (ΔFᵢⱼ - ΔFᵢⱼ')
    σJ = get_tensor(σᵢ, Val(D))
    σR = CauchyStress(σJ + Δω * σJ - σJ * Δω, σᵢ)
    return ϵ, CauchyStress(σR.p - cmp.Kc * ϵ.vol, σR.dev + T2(2.0) * cmp.Gc * ϵ.dev .* _shear_weights(T2))
end
