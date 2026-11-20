# PFEM: new in PFEMlasm. Thermo-hydraulic coupling on a rigid skeleton, after Yu, Zhao, Zhao & Liang (2024, NAG,
# `reference/library/articles/mpm/hydromechanical/yu-etal-2024-thermo-hydro-mechanical-coupled.pdf`): the pore water flows through freezing soil (its conductivity
# cut by the ice, their Eq B16), carries heat (their Eq 17's convective term) and expands as it freezes (their Eq 7's
# ζ term). The temperature and the pore pressure live on the vertices (P1, `p1_weights`); each step's two balances are
# relaxed in turn until both hold (`thermo_flow_step!`).

export ice_conductivity, liquid_volume, side_outflow

"""
    ice_conductivity(Ω, n, S_l) -> k_r

The relative hydraulic conductivity of a partly frozen soil, the impedance form Yu et al. (2024, Eq B16) use for the
Interfrost benchmarks: `k_r = max(10^(−n Ω (1 − S_l)), 10⁻⁶)`, `n` the porosity, `S_l` the liquid saturation, `Ω`
their shape parameter λ (50 there); `Ω = 0`: no impedance, `k_r = 1`.
"""
function ice_conductivity(Ω::T2, n::T2, Sl::T2) where {T2}
    iszero(Ω) && return one(T2)
    return max(exp10(-n * Ω * (one(T2) - Sl)), T2(1.0e-6))
end

# the Darcy flux at quadrature point q of element e [m/s]: −λ k_r (∇p − ρw g), λ = k/(ρw g₀), k_r from the ice at the
# point's temperature
@inline function th_flux(d::HydraulicPoints{T2}, th::ThermalPoints{T2}, Ω::T2, Nh, Gh, P, PT, q, e, g::SVector{2,T2}) where {T2}
    Sl = liquid_saturation(th.sfcc, dot(Nh, PT))
    λ  = d.k[q, e] / (d.ρw * T2(G0)) * ice_conductivity(Ω, d.n[q, e], Sl)
    return -λ * (Gh' * P - d.ρw * g), λ, Sl
end

"""
    th_residual!(rp, rT, mesh, geo, d, th, Ω, pw, T, pwn, Tn, Δt, g; src, work, keep_held=false) -> (rp, rT)

The thermo-hydraulic out-of-balances at each vertex, backward Euler from `(pwn, Tn)` to `(pw, T)` over `Δt`, rigid
skeleton (Yu et al. 2024, `v_s = 0`):
- the water's mass (their Eq 7 without the thermal expansion terms `β_m`, a stated choice: ~1e-4 of the latent term
  here): `rpᵢ = −∫ N̂ᵢ (n S_l/K_w)(pw − pwn) dΩ − ∫ N̂ᵢ ζ n (S_l(T) − S_l(Tn)) dΩ + Δt ∫ ∇N̂ᵢ · q dΩ`, `ζ = 1 − ρ_c/ρ_l`
  (thawing ice shrinks: the water it gives takes less room, so water flows in), `q` the Darcy flux with the ice's
  `k_r` (`ice_conductivity`, Eq B16); the ice term lumped, each vertex's at its own temperature, as the latent heat in
  `heat_residual!`; impermeable where not held (natural);
- the energy (their Eq 17, with its convective term): `heat_residual!`'s, with the heat carried by the water as its
  source, `s = −Δt ρ_l c_l q·∇T` at each point (plain Galerkin, as theirs: no upwinding; the grid Péclet number
  `ρ_l c_l |q| h/(2κ_m)` stays below 1 in the Interfrost cases, ≈ 0.45 at 9 % with h = 0.02 m).
Held vertices (`d.held`, `th.held`) get 0, unless `keep_held` (then `rp` there is the water leaving the discretum
through the vertex over the step, `side_outflow`). `src` (`NQ × elements`) and `work` are buffers.
"""
function th_residual!(rp::AbstractVector{T2}, rT::AbstractVector{T2}, mesh::TriMesh, geo::FiniteElements{T2,NN,NQ},
                      d::HydraulicPoints{T2}, th::ThermalPoints{T2}, Ω::T2, pw, T, pwn, Tn, Δt::T2, g::SVector{2,T2};
                      src=similar(geo.dΩ), work=nothing, keep_held::Bool=false) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    s = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    ζ = one(T2) - th.ρc / th.ρl
    fill!(rp, zero(T2))
    for e ∈ axes(mesh.e2n, 2)
        v   = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P   = corners(pw, mesh.e2n, e)
        Pn  = corners(pwn, mesh.e2n, e)
        PT  = corners(T, mesh.e2n, e)
        PTn = corners(Tn, mesh.e2n, e)
        ice = SVector{3,T2}(ntuple(a -> liquid_saturation(th.sfcc, PT[a]) - liquid_saturation(th.sfcc, PTn[a]), Val(3)))
        re  = zero(SVector{3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            flux, _, Sl = th_flux(d, th, Ω, Nh, Gh, P, PT, q, e, g)
            n  = d.n[q, e]
            re += (Nh * (n * Sl * s * dot(Nh, P - Pn)) + Nh .* (ζ * n * ice) - Δt * (Gh * flux)) * geo.dΩ[q, e]
            src[q, e] = -Δt * th.ρl * th.cl * dot(flux, Gh' * PT)
        end
        for a ∈ 1:3
            rp[v[a]] -= re[a]
        end
    end
    if !keep_held
        release!(rp, d.held)
    end
    heat_residual!(rT, mesh, geo, th, T, Tn, Δt; source=src, work)
    return rp, rT
end

# the water's Jacobi diagonal and Gershgorin bound (as `flow_operator`) with the storage n S_l/K_w and the ice's
# conductivity, the larger of its values at the temperature `T` and at the step's start `Tn` (a stated choice: a
# larger Jacobi diagonal is only slower, a smaller one diverges): the conductivity changes 10⁶-fold across the
# freezing range, so the operator is evaluated again at the current temperature in each Gauss–Seidel pass
# (`thermo_flow_step!`; fixed within the pass's relaxation, the temperature being fixed there)
function th_flow_operator(mesh::TriMesh, geo::FiniteElements{T2}, d::HydraulicPoints{T2}, th::ThermalPoints{T2}, Ω::T2,
                          Δt::T2, T; Tn=T) where {T2}
    s  = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    dg, rs = flow_rows(mesh, geo, d, Δt) do e, q, Nh
        Sl = max(liquid_saturation(th.sfcc, dot(Nh, corners(T, mesh.e2n, e))),
                 liquid_saturation(th.sfcc, dot(Nh, corners(Tn, mesh.e2n, e))))
        return d.n[q, e] * Sl * s, ice_conductivity(Ω, d.n[q, e], Sl)
    end
    return jacobi_bound!(dg, rs, d.held)
end

# the energy's operator (`heat_operator`) with the heat carried by the water: its matrix `Δt ρ_l c_l ∫ N̂ q·∇N̂ᵀ` is not
# symmetric, so only its rows' absolute sums are added to the Gershgorin bound, over the diagonal (a bound on the sum's
# spectrum: the conduction's plus the convection's)
function th_heat_operator(mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, d::HydraulicPoints{T2}, th::ThermalPoints{T2}, Ω::T2, Δt::T2, pw, T, Tn,
                          g::SVector{2,T2}) where {T2,NN,NQ}
    dg, λ = heat_operator(mesh, geo, th, T, Δt; Tn)
    W  = p1_weights(Val(NN), T2)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = corners(pw, mesh.e2n, e)
        PT = corners(T, mesh.e2n, e)
        A  = zero(SMatrix{3,3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            flux, _, _ = th_flux(d, th, Ω, Nh, Gh, P, PT, q, e, g)
            A += Δt * th.ρl * th.cl * Nh * (Gh * flux)' * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            rs[v[a]] += sum(abs, A[a, :])
        end
    end
    add = maximum(i -> th.held[i] ? zero(T2) : rs[i] / dg[i], eachindex(dg); init=zero(T2))
    return dg, λ + add
end

# the water balance's scale for a step: the residual at its start, at least the size of the flux terms before they are
# assembled (`Δt ∫ ∇N̂ q dΩ` per element; a stated choice, as `thermal_force`: in steady flow the assembled residual at
# the start is round-off, against which the tolerance may not be reachable)
function th_flow_scale(r, mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, d::HydraulicPoints{T2}, th::ThermalPoints{T2}, Ω::T2, pw, T, Δt::T2,
                       g::SVector{2,T2}) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    f = zero(T2)
    for e ∈ axes(mesh.e2n, 2)
        P  = corners(pw, mesh.e2n, e)
        PT = corners(T, mesh.e2n, e)
        fe = zero(SVector{3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            flux, _, _ = th_flux(d, th, Ω, Nh, Gh, P, PT, q, e, g)
            fe += Δt * (Gh * flux) * geo.dΩ[q, e]
        end
        f += sum(abs2, fe)
    end
    return scalar_scale(r, sqrt(f))
end

"""
    thermo_flow_step!(T, pw, mesh, geo, th, d, Ω, dt, g; tol, itmax, ncheck, c_cfl, c_damp, outer_max, src, work)
        -> (iterations, converged)

One step of heat and water through the rigid porous body `mesh` (Yu et al. 2024, the thermo-hydraulic part of their
Eqs 7 and 17): the temperature `T` [K] and the pore pressure `pw` [Pa] at its vertices advanced by `dt` by backward
Euler (`th_residual!`), its two balances relaxed in turn until both
hold (block Gauss–Seidel, at most `outer_max` passes): the water with the temperature fixed (`dyrel!`, its operator
then fixed, `th_flow_operator`), then the energy with the pore pressure fixed (`dyrel!` on `operator_field`, its preconditioner
evaluated again every `ncheck` iterations, `th_heat_operator`). Converged, this is the monolithic backward-Euler
solution; relaxing both together (`dyrel!` on both, as the thermo-mechanical `solve!`) diverged within the first Interfrost step, a stated
choice: in frozen soil the conductivity is 10⁶ times smaller, so the water's Jacobi diagonal is tiny there, while the
ice's volume change (Eq 7's ζ term) moves its balance by orders of magnitude more per kelvin; each temperature update
then threw the pressure by megapascals. Yu et al. stagger too (the temperature, then the pressure). `th`'s held
temperatures and convective edges, `d`'s held pore pressures (`held`, at `value`) at every step; `Ω` the ice's
impedance (`ice_conductivity`, the skeleton's `impedance`); `g` the body force [m/s²] (the conditions' gravity; none
on a horizontal plane, as the Interfrost benchmarks). Scales: the energy's as `heat_step!` (`heat_scale`), the
water's its start residual at least its unassembled flux (`th_flow_scale`). Returns the DR iterations (summed over its
passes, at most `itmax` in all) and whether both balances hold within `outer_max` passes and `itmax` iterations (a
step that does not is refused, `run!`). A period evolving the temperature and the pore pressure takes these (`run!`, `unknowns = (:T, :pw)`, its
`thermo_flow` defaults).
"""
function thermo_flow_step!(T::Vector{T2}, pw::Vector{T2}, mesh::TriMesh{T2}, geo, th::ThermalPoints{T2},
                           d::HydraulicPoints{T2}, Ω::T2, dt::T2, g::SVector{2,T2}; tol, itmax, ncheck, c_cfl, c_damp,
                           outer_max, src, work) where {T2}
    rp, rT = similar(pw), similar(T)
    Tn, pwn = copy(T), copy(pw)
    hold!(T, th.held, th.value)
    hold!(pw, d.held, d.value)
    res! = (rp, rT, p, x) -> th_residual!(rp, rT, mesh, geo, d, th, Ω, p, x, pwn, Tn, dt, g; src, work)
    res!(rp, rT, pw, T)
    np = th_flow_scale(rp, mesh, geo, d, th, Ω, pw, T, dt, g)
    nT = heat_scale(rT, mesh, geo, th, Tn)
    it, done = 0, false
    for outer ∈ 1:outer_max                                  # the water, then the energy, until both balance; `itmax`
        dgp, λp = th_flow_operator(mesh, geo, d, th, Ω, dt, T)   # the step's, over its passes (until 2026-11-17 each
        it += dyrel!((Relaxing(pw, rp, dgp, λp, np; c_cfl=T2(c_cfl)),), F -> res!(rp, rT, pw, T); tol, itmax=itmax - it,
                     ncheck, c_cfl, c_damp, name="thermo_flow_step! (water)")   # pass's: up to 2·outer_max·itmax)
        it ≥ itmax && break
        res!(rp, rT, pw, T)
        fT  = operator_field(T, rT, x -> th_heat_operator(mesh, geo, d, th, Ω, dt, pw, x, Tn, g), nT; ncheck, c_cfl)
        it += dyrel!((fT,), F -> res!(rp, rT, pw, T); tol, itmax=itmax - it, ncheck, c_cfl, c_damp,
                     name="thermo_flow_step! (energy)")
        it ≥ itmax && break
        res!(rp, rT, pw, T)
        done = field_norm(rp) / np < tol && field_norm(rT) / nT < tol
        done && break
    end
    return it, done
end
"""
    ThermoFlowStep

A time step of a period solving the temperature and the pore pressure, through the rigid body (`thermo_flow_step!`):
the material and conditions evaluated once, the pore pressure's again at each step when its held values change in time
(`water_varies`).

# Fields
- `discretum ::DT`, `run ::R`: the discretum and its period run (a `PeriodRun`).
- `th ::TH`, `d ::HP`: the temperature's and the pore pressure's physics evaluated on the discretum (`d` replaced when it varies).
- `geo ::G`: the rigid mesh's geometry.
- `Ω ::T2`: the ice's impedance (the skeleton's `impedance`, 0: none).
- `src`, `work`: `th_residual!`'s buffers.
- `o ::O`: the period's options, resolved (`run_options`, its `thermo_flow` defaults): the relaxation's and
  `outer_max`, the passes' cap.

The body force is the conditions' gravity, ramped as the period says (`ramp_factor`).
"""
mutable struct ThermoFlowStep{DT,R,TH,HP,G,T2,SR,W,O}
    discretum ::DT
    run       ::R
    th        ::TH
    d         ::HP
    geo       ::G
    Ω         ::T2
    src       ::SR
    work      ::W
    o         ::O
end
function time_step(::Val{:thermo_flow}, D::Discretum{T2}, r::PeriodRun, o) where {T2}
    geo = FiniteElements(D.mesh)
    Ω   = T2(ice_impedance(D.continuum.material.skeleton))
    return ThermoFlowStep(D, r, thermal_points(D, r.conditions), hydraulic_points(D, r.conditions), geo, Ω, similar(geo.dΩ), Vector{SVector{3,T2}}(undef, size(D.mesh.e2n, 2)), o)
end
function advance!(k::ThermoFlowStep{<:Discretum{T2}}, t, dt, cap, admissible, λv) where {T2}
    D, r = k.discretum, k.run
    water_varies(D, r.conditions, r.period) && (k.d = hydraulic_points(D, r.conditions, r.period, t + dt))   # at its end
    g  = SVector(zero(T2), -T2(r.conditions.G * ramp_factor(r.period, t + dt)))
    T, pw  = copy(D.unknowns.T.T), copy(D.unknowns.pw.pw)                           # the discretum's only once accepted (a refused step leaves them)
    it, ok = thermo_flow_step!(T, pw, D.mesh, k.geo, k.th, k.d, k.Ω, dt, g; k.o.tol, itmax=cap, k.o.ncheck, k.o.c_cfl,
                               k.o.c_damp, k.o.outer_max, k.src, k.work)
    status = step_status(false, false, !ok)
    status === :converged && (copyto!(D.unknowns.T.T, T); copyto!(D.unknowns.pw.pw, pw))
    return it, status, "relax $it"
end

"""
    liquid_volume(mesh, th, T) -> V

The liquid water in the discretum [m³ per m thickness], `∫ n S_l dΩ`, each vertex's `S_l` at its own temperature (lumped,
as the energy balance counts the latent heat): Yu et al.'s Fig 10b.
"""
function liquid_volume(mesh::TriMesh, th::ThermalPoints{T2}, T; geo=FiniteElements(mesh)) where {T2}
    W = p1_weights(Val(size(mesh.e2n, 1)), T2)
    return sum((W * geo.N[q])[a] * th.n[q, e] * liquid_saturation(th.sfcc, T[mesh.e2n[a, e]]) * geo.dΩ[q, e]
               for q ∈ axes(geo.dΩ, 1), e ∈ axes(geo.dΩ, 2), a ∈ 1:3)
end

"""
    side_outflow(mesh, th, d, pw, T, pwn, Tn, Δt, vertices; impedance=0, g=(0, 0)) -> Q

The water leaving the discretum through the held `vertices` over the last step, per unit time [m² /s per m thickness]: the
mass balance's residual at those vertices (`th_residual!` with `keep_held`), the discrete flux, conservative (what
the free vertices' balance does not hold leaves through the held ones). Yu et al.'s TH3 outlet (Fig 11b).
"""
function side_outflow(mesh::TriMesh, th::ThermalPoints{T2}, d::HydraulicPoints{T2}, pw, T, pwn, Tn, Δt::Real, vertices;
                      impedance::Real=0, g=SVector{2,T2}(0, 0)) where {T2}
    geo = FiniteElements(mesh)
    rp, rT = similar(pw), similar(T)
    th_residual!(rp, rT, mesh, geo, d, th, T2(impedance), pw, T, pwn, Tn, T2(Δt), SVector{2,T2}(g); keep_held=true)
    return sum(rp[i] for i ∈ vertices) / T2(Δt)
end
