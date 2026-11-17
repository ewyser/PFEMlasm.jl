# One load or time step's data (`Step`, `Mixed`) and its residual (`residual!`), with the element helpers it uses.

"""
    Mixed{T2}

The mixed formulation's pressure unknown and what one residual evaluation leaves of it, `NQ × elements` each, in the
law's pressure measure (`law_pressure`: Kirchhoff for Hencky, Cauchy for the hypoelastic law).

# Fields
- `π ::Matrix{T2}`: the element's pressure unknown, linear in each element (P1disc) [Pa].
- `γ ::T2`: the Powell–Hestenes penalty [Pa].
- `pt ::Matrix{T2}`: the elastic law's trial pressure [Pa].
- `ps ::Matrix{T2}`: the trial pressure the return map starts from, `p* = pₙ + Π[(π + (γ/K) pt)/(1 + γ/K) − pₙ]`
  (`mixed_pressure`) [Pa].
- `pn ::Matrix{T2}`: the true pressure at the step's start, kept point by point (Popov et al.'s `pₙ`, Eq 59) [Pa].
"""
struct Mixed{T2}
    π  ::Matrix{T2}
    γ  ::T2
    pt ::Matrix{T2}
    ps ::Matrix{T2}
    pn ::Matrix{T2}
end

"""
    Step(D; g=0, force=nothing, dynamic=nothing, mixed=nothing, plastic=false, geo=FiniteElements(D.mesh))

One load or time step of the discretum `D`: what its residual reads besides the iterate, and the trial state it writes.

# Fields
- `geo ::G`: the step's start configuration (`FiniteElements`), fixed during the iterations.
- `g ::SVector{2,T2}`: gravity [m/s²].
- `force ::F`: nodal forces [N/m] (`node_force`), or `nothing`.
- `dynamic ::DY`: a `Dynamic` (inertia), or `nothing`.
- `mixed ::MX`: a `Mixed` (the mixed formulation's pressure), or `nothing`.
- `plastic ::Bool`: whether the return map runs.
- `law ::EL`: the skeleton's elastic law (`elastic_law`), and `models ::CM` the constitutive model at each quadrature
  point (`point_models`): read from the physics in force once per step, so the element loops see concrete types.
- `fixed ::Vector{SVector{2,Bool}}`: per node, whether each displacement component is held over the step (`node_fixed`:
  the physics in force's groups and sides), at its value at the step's start or moved by a held displacement's
  increment (`held_increment`).
- `ϵ`, `τ`, `ϵp`, `J`: the trial state at the quadrature points, written by `residual!`, copied into `D` when the step
  is accepted (`accept_step!`).
- `inverted ::Base.RefValue{Bool}`: set by `residual!` when an iterate inverts a quadrature point.
- `work ::W`: `residual!`'s buffers (`residual_work`).
"""
struct Step{T2,G,F,DY,MX,EL,CM,ST,W}
    geo      ::G
    g        ::SVector{2,T2}
    force    ::F
    dynamic  ::DY
    mixed    ::MX
    plastic  ::Bool
    law      ::EL
    models   ::CM
    fixed    ::Vector{SVector{2,Bool}}
    ϵ        ::Matrix{ST}
    τ        ::Matrix{KirchhoffStress{T2}}
    ϵp       ::Matrix{T2}
    J        ::Matrix{T2}
    inverted ::Base.RefValue{Bool}
    work     ::W
end
function Step(D::Discretum{T2}; g=zero(SVector{2,T2}), force=nothing, dynamic=nothing, mixed=nothing, plastic::Bool=false,
              geo=FiniteElements(D.mesh)) where {T2}
    work = residual_work(geo, size(D.mesh.e2n, 2))
    return Step(geo, SVector{2,T2}(g), force, dynamic, mixed, plastic, elastic_law(D), point_models(D), node_fixed(D), copy(D.state.ϵ), copy(D.state.τ), copy(D.state.ϵp), copy(D.state.J),
                Ref(false), work)
end

"""
    residual!(r, D, S, Δu; pore=nothing, retention=Saturated(), heat=nothing) -> r

The out-of-balance force `r = fᵉˣᵗ − fⁱⁿᵗ` of each node for the displacement increment `Δu` over the step `S` (a
`Step`: its start configuration `geo`, gravity `g`, `force`, `plastic`, `mixed`, `dynamic`; the trial state `ϵ`, `τ`,
`ϵp`, `J` it writes), on the step's start configuration `geo`. At each quadrature point: `ΔF = I + Σₐ Δuₐ ⊗ ∇Nₐ`, the elastic step from the step's
start (`elastic_step`: the Hencky push-forward of the stored strain, or the hypoelastic Jaumann update) and, if
`plastic`, the return map from the step's plastic strain (`plastic_step`), written into `ϵ`, `τ`, `ϵp` and `J`
(`det F`); `fⁱⁿᵗₐ = ∫ σ ∇ₓNₐ dΩ` on the current configuration, with the Cauchy stress `σ = τ/J`, the current
gradient `∇ₓN = ∇N ΔF⁻¹` and volume `dΩ = det ΔF dΩₙ` from the step's start (`geo`, fixed during the iterations);
`fᵉˣᵗₐ = ∫ ρ g Nₐ dΩ` with `ρ = ρ₀/J`, plus `force[a]` if given (nodal forces [N/m], dead loads: a case's `force`
groups, `node_force`). With `pore`, a pore pressure per vertex [Pa] (linear in each element, `p1_weights`): the stress
`τ` is then the effective stress, and `fⁱⁿᵗ` uses the total `σ' − Sw pw I` (Biot coefficient 1, Bishop's `χ = Sw` with
the degree of saturation `Sw` of the `retention` model, `Saturated()` by default; `hydro.jl`, `retention.jl`). (Pulled back to the step's start, the same integral is `∫ P̂ ∇N dΩₙ` with
`P̂ = τ ΔF⁻ᵀ/Jₙ`, as ElastoPlasm's `dr_fint` writes it.) Components held fixed get `r = 0` (with `masked`; without, they keep theirs: the reactions). If `Δu`
inverts a quadrature point (`det ΔF ≤ 0`, where the Hencky strain has no logarithm), `inverted[]` is set and `r` is
NaN: the increment is too large for the step's start mesh.

With `heat` (`(; th, T, Tn, wp)`: the `ThermalPoints`, the temperature iterate and the step's start temperature per vertex,
and an `NQ × elements` array), the step's thermal strain after the elastic step (`thermal_step`), the model cemented by
the ice (`cemented`) for the return map, and the plastic work of the return map per unit volume of the step's start
(`plastic_work`) written into `wp` (`thermal.jl`).

With `mixed` (a `Mixed`), the mixed formulation in Popov, Berlie & Kaus's trial-pressure scheme (2025, §3.3, after
Duretz et al. 2021): the element's pressure `p*` (`mixed_pressure`) replaces the elastic law's trial pressure before the
return map, which then gives the stress's true pressure (different from `p*` only where the return changes the pressure,
the Drucker–Prager apex). Writes the trial pressures into `mixed.pt` and `mixed.ps`.

With `dynamic` (a `Dynamic`), one implicit time step of Zhang et al.'s θ-scheme (2013, Comput Geotech 54:133, Eqs 6–9):
`r = fᵉˣᵗ/θ₁ − fⁱⁿᵗ(Δu) − ((1 − θ₁)/θ₁) fⁱⁿᵗₙ + M̃ (vₙΔt − Δu)/Δt²`, `M̃ = M/(θ₁θ₂)` with the consistent mass `M`
(`element_mass`) and `fⁱⁿᵗₙ` the internal force at the step's start (`dynamic.fₙ`, used only if `θ₁ < 1`). `work`, if
given, holds the buffers (`residual_work`), so that repeated calls allocate nothing.
"""
function residual!(r::Vector{SVector{2,T2}}, D::Discretum{T2}, S::Step{T2,<:FiniteElements{T2,NN,NQ,L}}, Δu; pore=nothing,
                   retention::Retention=Saturated(), heat=nothing, masked::Bool=true) where {T2,NN,NQ,L}
    geo, g, force, dynamic, mixed, plastic = S.geo, S.g, S.force, S.dynamic, S.mixed, S.plastic
    law, cm = S.law, S.models
    ϵ, τ, ϵp, J = S.ϵ, S.τ, S.ϵp, S.J
    e2n = D.mesh.e2n
    ne  = size(e2n, 2)
    fe, bad = S.work
    fill!(bad, false)
    gθ  = dynamic === nothing ? g : g / dynamic.θ₁             # the dynamic step's body force, b/θ₁
    Threads.@threads for e ∈ 1:ne
        f   = zero(SMatrix{NN,2,T2,L})
        U   = SMatrix{NN,2,T2,L}(ntuple(k -> Δu[e2n[(k - 1) % NN + 1, e]][(k - 1) ÷ NN + 1], Val(L)))
        ΔFs = ntuple(q -> SMatrix{2,2,T2}(I) + U' * geo.∇N[q, e], Val(NQ))
        for q ∈ 1:NQ                                         # the elastic trial state at each point
            ΔF = ΔFs[q]
            if !(det(ΔF) > 0)
                bad[e] = true
                break
            end
            ϵ[q, e], τ[q, e] = elastic_step(law, ΔF, D.state.ϵ[q, e], D.state.τ[q, e], cm[q, e], D.state.J[q, e])
            J[q, e] = D.state.J[q, e] * det(ΔF)
            if heat !== nothing                              # the thermal strain of the step's temperature change
                ϵ[q, e], τ[q, e] = thermal_step(law, ϵ[q, e], τ[q, e], cm[q, e],
                                                T2(3) * heat.th.β[q, e] * point_value(heat.T, heat.Tn, e2n, geo, e, q), J[q, e])
            end
        end
        bad[e] && continue
        if mixed !== nothing                                 # the element's pressure replaces the trial pressure
            pf = pore === nothing ? ntuple(q -> zero(T2), Val(NQ)) :      # with a pore pressure, the element's pressure
                 ntuple(q -> pore_law(law, pore, e2n, geo, e, q, J[q, e], retention), Val(NQ))   # the total: effective + pore
            pt = ntuple(q -> law_pressure(law, τ[q, e], J[q, e]) + pf[q], Val(NQ))
            ps = mixed_pressure(geo, e, ntuple(q -> mixed.π[q, e], Val(NQ)), pt, ntuple(q -> mixed.pn[q, e], Val(NQ)),
                                ntuple(q -> cm[q, e].Kc, Val(NQ)), mixed.γ)
            for q ∈ 1:NQ
                mixed.pt[q, e], mixed.ps[q, e] = pt[q], ps[q]
                τ[q, e] = with_pressure(law, τ[q, e], ps[q] - pf[q], J[q, e])   # the effective part, for the return map
            end
        end
        for q ∈ 1:NQ                                         # the return map, then the element's forces
            ϵpq = D.state.ϵp[q, e]
            if plastic
                cmp = heat === nothing ? cm[q, e] : cemented(heat.th, cm[q, e], e2n, geo, e, q, heat.T)
                τtr = τ[q, e]
                ϵ[q, e], τ[q, e], ϵpq = plastic_step(law, ϵ[q, e], τ[q, e], ϵpq, cmp, J[q, e])
                heat === nothing || (heat.wp[q, e] = plastic_work(τtr, τ[q, e], cmp) / D.state.J[q, e])
            elseif heat !== nothing
                heat.wp[q, e] = zero(T2)
            end
            ϵp[q, e] = ϵpq
            σ   = get_tensor(τ[q, e], Val(2)) / J[q, e]      # the Cauchy stress (effective, with a pore pressure)
            if pore !== nothing                              # the total stress: σ' − Sw pw I (Bishop), pw linear on
                Pw = corners(pore, e2n, e)                   # written out, not point_value (muladd fusion)
                σ -= bishop(retention, dot(p1_weights(Val(NN), T2) * geo.N[q], Pw)) * I
            end
            ∇ₓN = geo.∇N[q, e] * inv(ΔFs[q])                 # ∂Nₐ/∂x on the current configuration
            dΩ  = det(ΔFs[q]) * geo.dΩ[q, e]                  # the current volume of the point
            ρ   = D.state.ρ₀[q, e] / J[q, e]
            f  += (geo.N[q] * (ρ * gθ)' - ∇ₓN * σ) * dΩ
        end
        if dynamic !== nothing                               # inertia: M̃ (vₙΔt − Δu)/Δt², M̃ = M/(θ₁θ₂)
            V  = SMatrix{NN,2,T2,L}(ntuple(k -> dynamic.v[e2n[(k - 1) % NN + 1, e]][(k - 1) ÷ NN + 1], Val(L)))
            f += element_mass(D, geo, e) * (V * dynamic.Δt - U) / (dynamic.θ₁ * dynamic.θ₂ * dynamic.Δt^2)
        end
        for a ∈ 1:NN
            fe[a, e] = SVector(f[a, 1], f[a, 2])
        end
    end
    S.inverted[] = any(bad)
    if S.inverted[]
        fill!(r, SVector{2,T2}(NaN, NaN))
        return r
    end
    fill!(r, zero(SVector{2,T2}))
    for e ∈ 1:ne, a ∈ 1:NN
        n     = e2n[a, e]
        r[n] += fe[a, e]
    end
    if dynamic !== nothing && dynamic.θ₁ < 1                 # the previous internal force, −((1 − θ₁)/θ₁) fⁱⁿᵗₙ
        c = (one(T2) - dynamic.θ₁) / dynamic.θ₁
        for n ∈ eachindex(r)
            r[n] -= c * dynamic.fₙ[n]
        end
    end
    if force !== nothing                                     # nodal forces, as the body force: /θ₁ in a dynamic step
        θ = dynamic === nothing ? one(T2) : dynamic.θ₁
        for n ∈ eachindex(r)
            r[n] += force[n] / θ
        end
    end
    if masked
        for n ∈ eachindex(r)
            r[n] = r[n] .* .!S.fixed[n]
        end
    end
    return r
end

# the velocity a step without inertia leaves: Δu/Δt for a step in time, else zero (held components zero)
function quasistatic_velocity!(D::Discretum{T2}, Δu, Δt, fixed) where {T2}
    for n ∈ eachindex(D.mechanical.v)
        v = Δt === nothing ? zero(SVector{2,T2}) : Δu[n] / T2(Δt)
        D.mechanical.v[n] = v .* .!fixed[n]
    end
    return D
end

# residual!'s buffers, `work`: the element forces and the inverted flags, reused across the calls of one solve
function residual_work(::FiniteElements{T2,NN}, ne::Int) where {T2,NN}
    return Matrix{SVector{2,T2}}(undef, NN, ne), zeros(Bool, ne)
end

"""
    element_mass(D, geo, e) -> SMatrix{NN,NN,T2}

Element `e`'s consistent mass `∫ ρ NᵀN dΩ` on `geo`, with `ρ = ρ₀/J`: the mass is the same on every configuration
(`ρ dΩ = ρ₀ dΩ₀`), so the step's start geometry gives it for the whole step. Not lumped: row sums give a quadratic
element zero or negative corner masses. For `T6StraightElement`, whose 3-point rule integrates the mass inexactly, the
element's mass times the exact matrix of a straight quadratic triangle (the density's variation within the element
dropped, a stated choice; the mass exact).
"""
function element_mass(D::Discretum{T2}, geo::FiniteElements{T2,NN,NQ}, e::Int) where {T2,NN,NQ}
    M = zero(SMatrix{NN,NN,T2,NN * NN})
    for q ∈ 1:NQ
        M += (D.state.ρ₀[q, e] / D.state.J[q, e] * geo.dΩ[q, e]) * (geo.N[q] * geo.N[q]')
    end
    return M
end
function element_mass(D::Discretum{T2,<:TriMesh{T2,T6StraightElement}}, geo::FiniteElements{T2,6,NQ}, e::Int) where {T2,NQ}
    m = zero(T2)                                             # the element's mass, exact with its 3-point rule
    for q ∈ 1:NQ
        m += D.state.ρ₀[q, e] / D.state.J[q, e] * geo.dΩ[q, e]
    end
    return m * p2_unit_mass(T2)
end

# ∫ NᵃNᵇ dΩ / area on a straight quadratic triangle, nodes as FEMTools' (corners 1–3, edge nodes 4 on 1–2, 5 on 2–3, 6
# on 3–1): corner 6, corner–corner −1, corner–opposite edge node −4, corner–adjacent edge node 0, edge node 32, edge–edge
# 16, all over 180 (the 3-point rule cannot: its 3 points give a rank-3 matrix)
function p2_unit_mass(::Type{T2}) where {T2}
    return SMatrix{6,6,T2}(6, -1, -1, 0, -4, 0,
                           -1, 6, -1, 0, 0, -4,
                           -1, -1, 6, -4, 0, 0,
                           0, 0, -4, 32, 16, 16,
                           -4, 0, 0, 16, 32, 16,
                           0, -4, 0, 16, 16, 32) / T2(180)
end

"""
    mixed_pressure(geo, e, π, pt, pn, K, γ) -> NTuple{NQ,T2}

The trial pressure `p*` (positive in compression) at element `e`'s quadrature points in the mixed formulation's inner
solve, as Popov, Berlie & Kaus (2025, GMD 18:7035) write it: the step's start pressure `pₙ`, kept point by point, plus an
increment linear in the element (their Eq 59, `p* = pₙ + N_p Δp*`): `p* = pₙ + Π(s − pₙ)`, `Π` the L2 projection onto
the element's linear functions (P1disc, `project_p1`) and `s = (π + (γ/K) pₜ)/(1 + γ/K)` the Powell–Hestenes pressure
of the inner solve (Duretz et al. 2026, Algorithm 1), written with the elastic law's trial pressure `pₜ` (`−K ln Jₑ`
for Hencky; `pₙ − K tr Δϵ` for the hypoelastic law) and `π` the pressure unknown. At the outer fixed point
`π = p* = pₙ + Π(pₜ − pₙ)` for any `γ`, which is Popov et al.'s continuity equation in weak form (Eq 62: `pₜ − pₙ = −KΔθ`;
their `1/K` weight changes nothing while `K` is constant in an element, as it is here, each element in one zone). The
P2+/P1disc element: Crouzeix & Raviart's stable pair (1973, RAIRO R-3:33). `γ = Inf` gives it in one solve.

Projecting the whole pressure instead (`Π(s)`, until the audit of 2026-11-08) replaced `pₙ` by its linear fit at every
step: the same while `pₙ` is linear in each element, not after a Drucker–Prager return that moves the pressure or after
a remesh.
"""
function mixed_pressure(geo::FiniteElements{T2,NN,NQ}, e::Int, π::NTuple{NQ,T2}, pt::NTuple{NQ,T2}, pn::NTuple{NQ,T2},
                        K::NTuple{NQ,T2}, γ::T2) where {T2,NN,NQ}
    s  = ntuple(q -> isinf(γ) ? pt[q] : (π[q] + γ / K[q] * pt[q]) / (one(T2) + γ / K[q]), Val(NQ))
    Δp = project_p1(geo, e, ntuple(q -> s[q] - pn[q], Val(NQ)))
    return ntuple(q -> pn[q] + Δp[q], Val(NQ))
end

"""
    p1_fit(geo, e, V) -> (C, xc)

The least-squares fit, weighted by `dΩ`, of the quadrature-point values `V` (`NQ × fields`, a matrix or one column as
an `SVector{NQ}`) of element `e` by linear functions `c₁ + c₂(x − x_c) + c₃(z − z_c)` about the element's centroid
`x_c`: the coefficients `C` (`3 × fields`) and `x_c`. The L2 projection onto P1 (each element's rule integrates the
products exactly where the field is a polynomial of its degree); used by the mixed pressure (`project_p1`) and the remesh's state mapping (`remesh!`).
"""
function p1_fit(geo::FiniteElements{T2,NN,NQ}, e::Int, V) where {T2,NN,NQ}
    w  = SVector{NQ,T2}(ntuple(q -> geo.dΩ[q, e], Val(NQ)))
    xc = sum(q -> w[q] * geo.xq[q, e], 1:NQ) / sum(w)
    A  = SMatrix{NQ,3,T2}(ntuple(k -> k ≤ NQ ? one(T2) : geo.xq[(k - 1) % NQ + 1, e][(k - 1) ÷ NQ] - xc[(k - 1) ÷ NQ], Val(3NQ)))
    W  = Diagonal(w)
    return (A' * W * A) \ (A' * W * V), xc
end

"""
    project_p1(geo, e, s) -> NTuple{NQ,T2}

The L2 projection of element `e`'s quadrature-point values `s` onto its linear functions (`p1_fit`), evaluated at the
quadrature points.
"""
function project_p1(geo::FiniteElements{T2,NN,NQ}, e::Int, s::NTuple{NQ,T2}) where {T2,NN,NQ}
    c, xc = p1_fit(geo, e, SVector{NQ,T2}(s))
    return ntuple(q -> c[1] + c[2] * (geo.xq[q, e][1] - xc[1]) + c[3] * (geo.xq[q, e][2] - xc[2]), Val(NQ))
end
