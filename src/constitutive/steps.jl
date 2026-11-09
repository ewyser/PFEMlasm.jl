# Copied from SPHlasm.jl @ 3b154d9 : src/solver/relaxation.jl lines 56-74 and 245-260 (elastic_step, plastic_step); verbatim

"""
    elastic_step(law, ΔF, ϵₙ, τₙ, cmp, Jₙ) -> (ϵ, τ)

One particle's elastic strain and Kirchhoff stress for the relative deformation gradient `ΔF` of the load step, from
the step's start (`ϵₙ`, `τₙ`, `Jₙ = det Fₙ`):
- `HenckySolid`: the stored logarithmic strain pushed forward (`_trial_elastic_strain`) and the linear Hencky law;
- `HypoelasticSolid`: the Jaumann-rate update of the Cauchy stress `σₙ = τₙ/Jₙ` (`hypoelastic_update`, ElastoPlasm's
  explicit kernel), returned as `τ = Jσ` with `J = Jₙ det ΔF`; the strain is left as it was. Not hyperelastic: the
  internal force is then no energy gradient, which DR does not need but its damping estimate assumes.
"""
@inline function elastic_step(::HenckySolid, ΔF::SMatrix{D,D,T2}, ϵₙ, τₙ, cmp, Jₙ::T2) where {D,T2}
    ϵ = _trial_elastic_strain(ΔF, ϵₙ)
    return ϵ, _trial_elastic_stress(ϵ, cmp)
end
@inline function elastic_step(::HypoelasticSolid, ΔF::SMatrix{D,D,T2}, ϵₙ, τₙ, cmp, Jₙ::T2) where {D,T2}
    _, σ = hypoelastic_update(ΔF, CauchyStress(τₙ, one(T2) / Jₙ), cmp)
    J    = Jₙ * det(ΔF)
    return ϵₙ, KirchhoffStress(J * σ.p, J * σ.dev)
end

"""
    plastic_step(law, ϵ, τ, ϵpₙ, cmp, J) -> (ϵ, τ, ϵp)

The return map of the particle's model (`drucker_prager`, `von_mises`, copied from ElastoPlasm) on its trial state, from
the load step's converged plastic strain `ϵpₙ` (so no plastic state carries between DR iterations, as ElastoPlasm's
`relax!` restores it): on the Kirchhoff stress and logarithmic strain for Hencky (multiplicative plasticity, as
ElastoPlasm's finite-strain kernels), on the Cauchy stress `τ/J` for the hypoelastic law.
"""
@inline function plastic_step(::HenckySolid, ϵ, τ::KirchhoffStress{T2}, ϵpₙ::T2, cmp, J::T2) where {T2}
    ϵ, τ, _, ϵpII = return_map(τ, ϵ, MVector{2,T2}(ϵpₙ, ϵpₙ), cmp)
    return ϵ, τ, ϵpII[1]
end
@inline function plastic_step(::HypoelasticSolid, ϵ, τ::KirchhoffStress{T2}, ϵpₙ::T2, cmp, J::T2) where {T2}
    _, σ, _, ϵpII = return_map(CauchyStress(τ, one(T2) / J), zero(InfinitesimalStrain{T2}), MVector{2,T2}(ϵpₙ, ϵpₙ), cmp)
    return ϵ, KirchhoffStress(J * σ.p, J * σ.dev), ϵpII[1]
end

# Copied from SPHlasm.jl @ 3b154d9 : src/solver/step.jl lines 100-101 (the model dispatch plastic_step calls); verbatim
@inline return_map(σ, ϵ, ϵpII, cmp::DruckerPrager) = drucker_prager(σ, ϵ, ϵpII, cmp)
@inline return_map(σ, ϵ, ϵpII, cmp::VonMises)      = von_mises(σ, ϵ, ϵpII, cmp)
# PFEM: Popov et al. (2025)'s capped cone, new in PFEMlasm
@inline return_map(σ, ϵ, ϵpII, cmp::CappedDruckerPrager) = capped_drucker_prager(σ, ϵ, ϵpII, cmp)
