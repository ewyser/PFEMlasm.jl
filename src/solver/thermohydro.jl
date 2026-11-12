# PFEM: new in PFEMlasm. Thermo-hydraulic coupling on a rigid skeleton, after Yu, Zhao, Zhao & Liang (2024, NAG,
# `refs/ElastoPlasm/hydromechanical/2024-NAG-Jidu.pdf`): the pore water flows through freezing soil (its conductivity
# cut by the ice, their Eq B16), carries heat (their Eq 17's convective term) and expands as it freezes (their Eq 7's
# ζ term). The temperature and the pore pressure live on the vertices (P1, `p1_weights`); each step's two balances are
# relaxed in turn until both hold (`thermo_flow!`).

export thermo_flow!, th_residual!, ice_conductivity, liquid_volume, side_outflow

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
@inline function th_flux(d::Darcy{T2}, th::Thermal{T2}, Ω::T2, Nh, Gh, P, PT, q, e, g::SVector{2,T2}) where {T2}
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
Held vertices (`d.drained`, `th.held`) get 0, unless `keep_held` (then `rp` there is the water leaving the body
through the vertex over the step, `side_outflow`). `src` (`NQ × elements`) and `work` are buffers.
"""
function th_residual!(rp::AbstractVector{T2}, rT::AbstractVector{T2}, mesh::TriMesh, geo::Geometry{T2,NN,NQ},
                      d::Darcy{T2}, th::Thermal{T2}, Ω::T2, pw, T, pwn, Tn, Δt::T2, g::SVector{2,T2};
                      src=similar(geo.dΩ), work=nothing, keep_held::Bool=false) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    s = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    ζ = one(T2) - th.ρc / th.ρl
    fill!(rp, zero(T2))
    for e ∈ axes(mesh.e2n, 2)
        v   = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P   = SVector{3,T2}(pw[v[1]], pw[v[2]], pw[v[3]])
        Pn  = SVector{3,T2}(pwn[v[1]], pwn[v[2]], pwn[v[3]])
        PT  = SVector{3,T2}(T[v[1]], T[v[2]], T[v[3]])
        PTn = SVector{3,T2}(Tn[v[1]], Tn[v[2]], Tn[v[3]])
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
        for i ∈ eachindex(rp)
            d.drained[i] && (rp[i] = zero(T2))
        end
    end
    heat_residual!(rT, mesh, geo, th, T, Tn, Δt; source=src, work)
    return rp, rT
end

# the water's Jacobi diagonal and Gershgorin bound (as `darcy_operator`) with the storage n S_l/K_w and the ice's
# conductivity, the larger of its values at the temperature `T` and at the step's start `Tn` (a stated choice: a
# larger Jacobi diagonal is only slower, a smaller one diverges): the conductivity changes 10⁶-fold across the
# freezing range, so the operator is evaluated again at every iterate (`thermo_flow!`)
function th_flow_operator(mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, th::Thermal{T2}, Ω::T2, Δt::T2,
                          T; Tn=T) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    s  = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        PT = SVector{3,T2}(T[mesh.e2n[1, e]], T[mesh.e2n[2, e]], T[mesh.e2n[3, e]])
        QT = SVector{3,T2}(Tn[mesh.e2n[1, e]], Tn[mesh.e2n[2, e]], Tn[mesh.e2n[3, e]])
        A  = zero(SMatrix{3,3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            Sl = max(liquid_saturation(th.sfcc, dot(Nh, PT)), liquid_saturation(th.sfcc, dot(Nh, QT)))
            λ  = d.k[q, e] / (d.ρw * T2(G0)) * ice_conductivity(Ω, d.n[q, e], Sl)
            A += (d.n[q, e] * Sl * s * Nh * Nh' + Δt * λ * Gh * Gh') * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            i = mesh.e2n[a, e]
            dg[i] += A[a, a]
            rs[i] += sum(abs, A[a, :])
        end
    end
    λmax = zero(T2)
    for i ∈ eachindex(dg)
        if d.drained[i] || !(dg[i] > 0)
            dg[i] = one(T2)
        else
            λmax = max(λmax, rs[i] / dg[i])
        end
    end
    return dg, max(λmax, eps(T2))
end

# the energy's operator (`heat_operator`) with the heat carried by the water: its matrix `Δt ρ_l c_l ∫ N̂ q·∇N̂ᵀ` is not
# symmetric, so only its rows' absolute sums are added to the Gershgorin bound, over the diagonal (a bound on the sum's
# spectrum: the conduction's plus the convection's)
function th_heat_operator(mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, th::Thermal{T2}, Ω::T2, Δt::T2, pw, T, Tn,
                          g::SVector{2,T2}) where {T2,NN,NQ}
    dg, λ = heat_operator(mesh, geo, th, T, Δt; Tn)
    W  = p1_weights(Val(NN), T2)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = SVector{3,T2}(pw[v[1]], pw[v[2]], pw[v[3]])
        PT = SVector{3,T2}(T[v[1]], T[v[2]], T[v[3]])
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
function th_flow_scale(r, mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, th::Thermal{T2}, Ω::T2, pw, T, Δt::T2,
                       g::SVector{2,T2}) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    f = zero(T2)
    for e ∈ axes(mesh.e2n, 2)
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = SVector{3,T2}(pw[v[1]], pw[v[2]], pw[v[3]])
        PT = SVector{3,T2}(T[v[1]], T[v[2]], T[v[3]])
        fe = zero(SVector{3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            flux, _, _ = th_flux(d, th, Ω, Nh, Gh, P, PT, q, e, g)
            fe += Δt * (Gh * flux) * geo.dΩ[q, e]
        end
        f += sum(abs2, fe)
    end
    np = max(sqrt(sum(abs2, r)), sqrt(f))
    return iszero(np) ? one(T2) : np
end

"""
    thermo_flow!(T, pw, mesh, th, d; impedance=0, t_end, Δt, g=(0, 0), tol=1e-9, itmax=1_000_000, ncheck=10,
                 after=nothing, progress=show_progress()) -> Vector{Int}

Heat and water through the rigid porous body `mesh` (Yu et al. 2024, the thermo-hydraulic part of their Eqs 7 and 17):
the temperature `T` [K] and the pore pressure `pw` [Pa] at its vertices advanced to `t_end` in steps of `Δt` (the
last shortened to land on it), each by backward Euler (`th_residual!`), its two balances relaxed in turn until both
hold (block Gauss–Seidel, at most `outer_max` passes): the water with the temperature fixed (`dyrel!`, its operator
then fixed, `th_flow_operator`), then the energy with the pore pressure fixed (`relax_heat!`, its preconditioner
evaluated again every `ncheck` iterations, `th_heat_operator`). Converged, this is the monolithic backward-Euler
solution; relaxing both together (`dyrel2!`, as `solve_thermo!`) diverged within the first Interfrost step, a stated
choice: in frozen soil the conductivity is 10⁶ times smaller, so the water's Jacobi diagonal is tiny there, while the
ice's volume change (Eq 7's ζ term) moves its balance by orders of magnitude more per kelvin; each temperature update
then threw the pressure by megapascals. Yu et al. stagger too (the temperature, then the pressure). `th`'s held
temperatures and convective edges, `d`'s held pore pressures (`drained`, at `held`) at every step; `impedance` the
ice's `Ω` (`ice_conductivity`); `g` the body force [m/s²] (none by default: a horizontal plane, as the Interfrost
benchmarks). Scales: the energy's as `heat!` (`heat_scale`), the water's its start residual at least its unassembled
flux (`th_flow_scale`). `after(T, pw, (; step, t))` after each step. Returns the DR iterations of each step (summed over
its passes).
"""
function thermo_flow!(T::Vector{T2}, pw::Vector{T2}, mesh::TriMesh{T2}, th::Thermal{T2}, d::Darcy{T2}; impedance::Real=0,
                      t_end::Real, Δt::Real, g=SVector{2,T2}(0, 0), tol::Real=1.0e-9, itmax::Int=1_000_000,
                      ncheck::Int=10, outer_max::Int=200, after=nothing, progress::Bool=show_progress()) where {T2}
    nv = mesh.nv
    (length(T) == nv && length(pw) == nv) ||
        throw(ArgumentError("thermo_flow!: one temperature and one pore pressure per vertex ($nv)"))
    geo  = Geometry(mesh)
    g    = SVector{2,T2}(g)
    Ω    = T2(impedance)
    src  = similar(geo.dΩ)
    work = Vector{SVector{3,T2}}(undef, size(mesh.e2n, 2))
    rp, rT = similar(pw), similar(T)
    its  = Int[]
    t    = zero(T2)
    bar  = progress_bar("thermo_flow!", progress)
    while time_left(t, t_end, Δt)
        dt  = min(T2(Δt), T2(t_end) - t)
        Tn, pwn = copy(T), copy(pw)
        for i ∈ 1:nv
            th.held[i] && (T[i] = th.Tb[i])
            d.drained[i] && (pw[i] = d.held[i])
        end
        res! = (rp, rT, p, x) -> th_residual!(rp, rT, mesh, geo, d, th, Ω, p, x, pwn, Tn, dt, g; src, work)
        res!(rp, rT, pw, T)
        np = th_flow_scale(rp, mesh, geo, d, th, Ω, pw, T, dt, g)
        nT = heat_scale(rT, mesh, geo, th, Tn)
        it, done = 0, false
        for outer ∈ 1:outer_max                              # the water, then the energy, until both balance
            dgp, λp = th_flow_operator(mesh, geo, d, th, Ω, dt, T)   # T fixed: the water's operator is too
            it += dyrel!(pw, (r, p) -> res!(r, rT, p, T), rp, dgp, λp, np; tol=T2(tol), itmax, ncheck, c_cfl=T2(0.98),
                         c_damp=T2(0.9), name="thermo_flow! (water)")
            res!(rp, rT, pw, T)
            it += relax_heat!(T, (r, x) -> res!(rp, r, pw, x), rT, x -> th_heat_operator(mesh, geo, d, th, Ω, dt, pw, x, Tn, g);
                              tol=T2(tol), itmax, ncheck, nf=nT)
            res!(rp, rT, pw, T)
            done = sqrt(sum(abs2, rp)) / np < tol && sqrt(sum(abs2, rT)) / nT < tol
            done && break
        end
        done || @warn "thermo_flow!: step to t = $(t + dt) s not converged after $outer_max outer iterations"
        t += dt
        push!(its, it)
        progress!(bar, t / T2(t_end), ["iteration" => "relax $it", "step" => length(its), "t" => "$(round(t, sigdigits=4)) s"])
        isnothing(after) || after(T, pw, (; step=length(its), t))
    end
    progress_done!(bar)
    return its
end

"""
    liquid_volume(mesh, th, T) -> V

The liquid water in the body [m³ per m thickness], `∫ n S_l dΩ`, each vertex's `S_l` at its own temperature (lumped,
as the energy balance counts the latent heat): Yu et al.'s Fig 10b.
"""
function liquid_volume(mesh::TriMesh, th::Thermal{T2}, T; geo=Geometry(mesh)) where {T2}
    W = p1_weights(Val(size(mesh.e2n, 1)), T2)
    return sum((W * geo.N[q])[a] * th.n[q, e] * liquid_saturation(th.sfcc, T[mesh.e2n[a, e]]) * geo.dΩ[q, e]
               for q ∈ axes(geo.dΩ, 1), e ∈ axes(geo.dΩ, 2), a ∈ 1:3)
end

"""
    side_outflow(mesh, th, d, pw, T, pwn, Tn, Δt, vertices; impedance=0, g=(0, 0)) -> Q

The water leaving the body through the held `vertices` over the last step, per unit time [m² /s per m thickness]: the
mass balance's residual at those vertices (`th_residual!` with `keep_held`), the discrete flux, conservative (what
the free vertices' balance does not hold leaves through the held ones). Yu et al.'s TH3 outlet (Fig 11b).
"""
function side_outflow(mesh::TriMesh, th::Thermal{T2}, d::Darcy{T2}, pw, T, pwn, Tn, Δt::Real, vertices;
                      impedance::Real=0, g=SVector{2,T2}(0, 0)) where {T2}
    geo = Geometry(mesh)
    rp, rT = similar(pw), similar(T)
    th_residual!(rp, rT, mesh, geo, d, th, T2(impedance), pw, T, pwn, Tn, T2(Δt), SVector{2,T2}(g); keep_held=true)
    return sum(rp[i] for i ∈ vertices) / T2(Δt)
end
