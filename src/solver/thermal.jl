# PFEM: new in PFEMlasm. Heat transfer in a dry porous body whose pore water may freeze, after Yu, Zhao, Zhao & Liang
# (2024, NAG, "Thermo-hydro-mechanical coupled material point method for modeling freezing and thawing of porous media",
# `reference/library/articles/mpm/hydromechanical/yu-etal-2024-thermo-hydro-mechanical-coupled.pdf`) without the liquid's flow: the energy balance (their Eq 17
# without the convective term) with the ice saturation from the temperature (their Eqs 25 and B15), latent heat, and
# the mixture's heat capacity and conductivity (their §2.4). The temperature lives on the vertices (PFEM's particles),
# linear in each element, as the pore pressure (`p1_weights`).

export ThermalPoints, heat_residual!, boundary_edges, enthalpy, heat_content, mean_enthalpy_temperature

"""
    ThermalPoints{T2,S}

A dry porous body's thermal properties at the quadrature points, its pore water's and ice's, its freezing curve and its
thermal boundary conditions, what the energy balance needs (`heat_residual!`, `heat_step!`). The heat capacity and the
conductivity of the mixture are Yu et al.'s (2024, §2.4, an algebraic average):
`C_m = (1 − n)ρ_s c_s + n S_l ρ_l c_l + n S_c ρ_c c_c`, `κ_m = (1 − n)κ_s + n S_l κ_l + n S_c κ_c`.

# Fields
- `n ::Matrix{T2}`: the porosity at each quadrature point (`NQ × elements`).
- `Cs ::Matrix{T2}`: the grains' heat capacity per unit volume of grains, `ρ_s c_s` [J/(m³ K)].
- `κs ::Matrix{T2}`: the grains' conductivity [W/(m K)].
- `ρl ::T2`, `cl ::T2`, `κl ::T2`: the liquid water's density [kg/m³], specific heat [J/(kg K)] and conductivity [W/(m K)].
- `ρc ::T2`, `cc ::T2`, `κc ::T2`: the ice's.
- `Lf ::T2`: the latent heat of fusion [J/kg].
- `sfcc ::S`: the freezing curve (`AbstractSFCC`).
- `held ::Vector{Bool}`: per vertex, whether its temperature is held.
- `value ::Vector{T2}`: the temperature a held vertex is held at [K] (read only where `held`; `Tb` until 2026-11-16).
- `edges ::Vector{NTuple{2,Int}}`: the boundary edges (vertex pairs) exchanging heat with their surroundings by
  convection, `−q·n = h (T_a − T)` (Yu et al. 2024, Eq 24); the other boundaries are insulated (natural).
- `h ::Vector{T2}`: each convective edge's heat transfer coefficient [W/(m² K)].
- `Ta ::Vector{T2}`: each convective edge's ambient temperature [K].
- `β ::Matrix{T2}`: the skeleton's linear thermal expansivity [1/K] at each quadrature point (Yu et al. 2024, Eq 29,
  `β_s`); read by the thermo-mechanical solve (`thermal_step`).
- `dc ::Matrix{T2}`, `dφ ::Matrix{T2}`, `ηc ::Matrix{T2}`: the ice cementation's largest added cohesion [Pa] and
  friction angle [rad] and its shape factor (Yu et al. 2024, Eqs 34, 36), at each quadrature point (`cemented`).
- `χ ::T2`: the share of the plastic work turned into heat, the Taylor–Quinney coefficient (Yu et al. 2025, JMPS,
  Eq 27 and Remark 1, their θ; Yu et al. 2024 have none: 0).

`T2` is the float type, `S` the freezing curve's.

Built by `thermal_points` from a `Physics` (the thermal conditions; the skeleton's, the water's and the ice's properties), evaluated on a mesh.
"""
struct ThermalPoints{T2,S<:AbstractSFCC}
    n     ::Matrix{T2}
    Cs    ::Matrix{T2}
    κs    ::Matrix{T2}
    ρl    ::T2
    cl    ::T2
    κl    ::T2
    ρc    ::T2
    cc    ::T2
    κc    ::T2
    Lf    ::T2
    sfcc  ::S
    held  ::Vector{Bool}
    value ::Vector{T2}
    edges ::Vector{NTuple{2,Int}}
    h     ::Vector{T2}
    Ta    ::Vector{T2}
    β     ::Matrix{T2}
    dc    ::Matrix{T2}
    dφ    ::Matrix{T2}
    ηc    ::Matrix{T2}
    χ     ::T2
end
"""
    boundary_edges(mesh) -> Vector{NTuple{2,Int}}

The edges between corners that belong to one element only (the boundary), as vertex pairs in the element's
anticlockwise order.
"""
function boundary_edges(mesh::TriMesh)
    cnt = Dict{NTuple{2,Int},Int}()
    for e ∈ axes(mesh.e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        k = minmax(mesh.e2n[i, e], mesh.e2n[j, e])
        cnt[k] = get(cnt, k, 0) + 1
    end
    out = NTuple{2,Int}[]
    for e ∈ axes(mesh.e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        a, b = mesh.e2n[i, e], mesh.e2n[j, e]
        cnt[minmax(a, b)] == 1 && push!(out, (a, b))
    end
    return out
end

# the mixture's heat capacity [J/(m³ K)] and conductivity [W/(m K)] at a point of porosity n and liquid saturation Sl
@inline function mixture_capacity(th::ThermalPoints{T2}, n::T2, Cs::T2, Sl::T2) where {T2}
    return (one(T2) - n) * Cs + n * (Sl * th.ρl * th.cl + (one(T2) - Sl) * th.ρc * th.cc)
end
@inline function mixture_conductivity(th::ThermalPoints{T2}, n::T2, κs::T2, Sl::T2) where {T2}
    return (one(T2) - n) * κs + n * (Sl * th.κl + (one(T2) - Sl) * th.κc)
end

"""
    enthalpy(th, n, Cs, T, Tₙ) -> ΔH

The heat taken up per unit volume [J/m³] from `Tₙ` to `T` at one point: `C_m(Tₙ)(T − Tₙ) + ρ_c L_f n (S_l(T) − S_l(Tₙ))`,
the latent part from Yu et al.'s Eq 15 (`−ρ_c L_f Dn_c/Dt`, `n_c = n(1 − S_l)`: thawing absorbs heat, freezing releases
it), which their Eq 17 writes as the apparent capacity `ρ_c L_f n ∂S_l/∂T`; integrated over the step here, so that the
latent heat over a step is exact whatever the curve's steepness (an enthalpy form, a stated choice). The sensible part
uses the capacity at the step's start, `C_m(Tₙ)`, also stated (it changes with the ice content, which the paper's
explicit scheme also takes from the step's start, Eq 38).
"""
@inline function enthalpy(th::ThermalPoints{T2}, n::T2, Cs::T2, T::T2, Tₙ::T2) where {T2}
    Sn = liquid_saturation(th.sfcc, Tₙ)
    return mixture_capacity(th, n, Cs, Sn) * (T - Tₙ) + th.ρc * th.Lf * n * (liquid_saturation(th.sfcc, T) - Sn)
end

"""
    mean_enthalpy_temperature(th, n, Cs, Ts) -> T

The temperature [K] whose heat content is the mean of those of the temperatures `Ts` (a point of porosity `n` and
grains' capacity `Cs`, `enthalpy` from the lowest of them; by bisection, the heat content rising with the temperature):
the initial temperature of a vertex between zones (`case_temperature`), so that with the lumped heat content
(`heat_residual!`) it holds the mean of the zones' heat, latent heat included. Their mean temperature instead (273.15 K
for 268.15 and 278.15 K) left the vertices on a frozen inclusion's edge without ice, the inclusion 14% short of its ice at
h = 0.02 m, 25% at 0.04 m, and its thaw that much early (TH2, `dump/thermal/th2.jl`); at 268.15 K it was one element too
much ice. Without ice it is the mean temperature (for equal capacities).
"""
function mean_enthalpy_temperature(th::ThermalPoints{T2}, n::Real, Cs::Real, Ts) where {T2}
    lo, hi = T2(minimum(Ts)), T2(maximum(Ts))
    lo == hi && return lo
    h(T) = enthalpy(th, T2(n), T2(Cs), T, lo)
    target = sum(h, T2.(Ts)) / length(Ts)
    a, b = lo, hi
    for _ ∈ 1:100
        m = (a + b) / 2
        h(m) < target ? (a = m) : (b = m)
    end
    return (a + b) / 2
end

"""
    heat_residual!(r, mesh, geo, th, T, Tₙ, Δt; source=nothing, work=nothing) -> r

The energy balance's out-of-balance at each vertex for the temperature `T` [K] at the step's end, from `Tₙ` at its
start, over `Δt` (backward Euler), on `geo` (the step's start configuration):
`rᵢ = −∫ N̂ᵢ ΔH(Tᵢ) dΩ − Δt ∫ ∇N̂ᵢ · κ_m ∇T dΩ + ∫ N̂ᵢ s dΩ + Δt (Lᵢ/2) h (T_a − Tᵢ)`, the weak form of Yu et
al.'s (2024) Eq 17 without the liquid's convection (dry body) and with their Eq 24 on the convective edges: `ΔH` the
heat taken up (`enthalpy`), `κ_m` at the iterate's temperature, `s` the heat released per unit volume of `geo` over the
step (`source`, `NQ × elements`, if given: plastic dissipation). `N̂` the corner linear functions (`p1_weights`).
**Lumped:** the heat taken up and the convection are each vertex's own, at its own temperature (`ΔH(Tᵢ)` weighted by
`∫ N̂ᵢ dΩ` with the points' porosity and grains, `Lᵢ/2` the half lengths of its convective edges), a stated choice: with
the consistent capacity (`ΔH` at the points' interpolated temperature), a surface brought from 263.15 to 283.15 K at once
cooled the vertices below it to 255.35 K (a step `Δt` short against `h²C/κ` breaks the discrete maximum principle;
the thaw slump, `dump/thermal/slump.jl`), and the latent heat then coupled neighbouring vertices, stalling DR. The
energy stays exact (`Σᵢ N̂ᵢ = 1`). A held vertex gets `r = 0`. The sign is the pseudo-transient one (relaxing `T` along `r` converges). `work`, if given, holds
the elements' shares (one `SVector{3}` each), so that repeated calls allocate nothing.
"""
function heat_residual!(r::AbstractVector{T2}, mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, th::ThermalPoints{T2}, T, Tₙ, Δt::T2;
                        source=nothing, work=nothing) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    ne = size(mesh.e2n, 2)
    fe = work === nothing ? Vector{SVector{3,T2}}(undef, ne) : work      # each element's share, then gathered
    Threads.@threads for e ∈ 1:ne
        P  = corners(T, mesh.e2n, e)
        Pn = corners(Tₙ, mesh.e2n, e)
        re = zero(SVector{3,T2})
        for q ∈ 1:NQ
            Nh = W * geo.N[q]
            Gh = W * geo.∇N[q, e]
            n  = th.n[q, e]
            κ  = mixture_conductivity(th, n, th.κs[q, e], liquid_saturation(th.sfcc, dot(Nh, P)))
            s  = source === nothing ? zero(T2) : source[q, e]
            ΔH = SVector{3,T2}(ntuple(a -> enthalpy(th, n, th.Cs[q, e], P[a], Pn[a]), Val(3)))   # lumped: each corner's
            re += (Nh .* (ΔH .- s) + Δt * κ * (Gh * (Gh' * P))) * geo.dΩ[q, e]
        end
        fe[e] = re
    end
    fill!(r, zero(T2))
    for e ∈ 1:ne, a ∈ 1:3
        r[mesh.e2n[a, e]] -= fe[e][a]
    end
    for (k, (a, b)) ∈ enumerate(th.edges)                   # h (Ta − T), lumped: half the edge to each vertex
        L = norm(mesh.x[a] - mesh.x[b])
        r[a] += Δt * th.h[k] * L / 2 * (th.Ta[k] - T[a])
        r[b] += Δt * th.h[k] * L / 2 * (th.Ta[k] - T[b])
    end
    release!(r, th.held)
    return r
end

"""
    heat_content(mesh, geo, th, T, Tₙ) -> ΔH

The heat taken up by the discretum from `Tₙ` to `T` [J per unit thickness], as `heat_residual!` counts it (lumped: each
vertex's `enthalpy` at its own temperatures, weighted by `∫ N̂ᵢ dΩ`): over a step, the heat in through the convective
edges and held vertices plus the source.
"""
function heat_content(mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, th::ThermalPoints{T2}, T, Tₙ) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    E = zero(T2)
    for e ∈ axes(mesh.e2n, 2), q ∈ 1:NQ, a ∈ 1:3
        v  = mesh.e2n[a, e]
        E += (W * geo.N[q])[a] * enthalpy(th, th.n[q, e], th.Cs[q, e], T[v], Tₙ[v]) * geo.dΩ[q, e]
    end
    return E
end

# the Jacobi diagonal of the energy balance (the capacity, the conductivity, the convection) and a Gershgorin bound on
# its largest eigenvalue once preconditioned, free vertices; as `flow_operator`. The capacity is lumped, each vertex's
# C_m + ρ_c L_f n s, s the freezing curve's steepest slope anywhere (`peak_slope`), a stated choice: the latent heat's
# secant is at most that whatever path the iterate takes. The slope at the iterate, or the steepest between the
# step's start and the iterate (refreshed every 10 iterations), let DR overshoot and diverge when the iterate crossed
# the curve's steep part between refreshes (a frozen block thawed through its sides, `dump/thermal/heat_check.jl` (c):
# 177 … 304 K); with the peak, 120–160 iterations per step
function heat_operator(mesh::TriMesh, geo::FiniteElements{T2,NN,NQ}, th::ThermalPoints{T2}, T, Δt::T2; Tn=T) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    smax = T2(peak_slope(th.sfcc))
    for e ∈ axes(mesh.e2n, 2)
        v = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P = corners(T, mesh.e2n, e)
        Q = corners(Tn, mesh.e2n, e)
        A = zero(SMatrix{3,3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            n  = th.n[q, e]
            C  = SVector{3,T2}(ntuple(a -> max(mixture_capacity(th, n, th.Cs[q, e], liquid_saturation(th.sfcc, P[a])),
                                               mixture_capacity(th, n, th.Cs[q, e], liquid_saturation(th.sfcc, Q[a]))) +
                                           th.ρc * th.Lf * n * smax, Val(3)))
            κ  = mixture_conductivity(th, n, th.κs[q, e], liquid_saturation(th.sfcc, dot(Nh, P)))
            A += (diagm(C .* Nh) + Δt * κ * Gh * Gh') * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            dg[v[a]] += A[a, a]
            rs[v[a]] += sum(abs, A[a, :])
        end
    end
    for (k, (a, b)) ∈ enumerate(th.edges)
        c = Δt * th.h[k] * norm(mesh.x[a] - mesh.x[b]) / 2
        dg[a] += c; dg[b] += c
        rs[a] += c; rs[b] += c
    end
    return jacobi_bound!(dg, rs, th.held)
end

# the energy balance's scale for a step from `Tn` whose residual at its start is `r` (`scalar_scale`): at least the heat
# of 1 K over the free vertices, their lumped capacity as the operator's diagonal has it (with the freezing curve's
# peak slope, `heat_operator`: a stated choice, larger than the sensible capacity where water can freeze)
function heat_scale(r::Vector{T2}, mesh::TriMesh{T2}, geo, th::ThermalPoints{T2}, Tn::Vector{T2}) where {T2}
    cap, _ = heat_operator(mesh, geo, th, Tn, zero(T2))
    return scalar_scale(r, unit_floor(cap, th.held))
end

"""
    heat_step!(T, mesh, geo, th, dt; tol, itmax, ncheck) -> iterations

One step of heat transfer through the rigid body `mesh` with thermal properties `th` (`ThermalPoints`): the
temperature `T` [K] at its vertices advanced by `dt` by backward Euler (`heat_residual!`) solved by DR (`dyrel!`,
`operator_field`), the held vertices at their values. The energy balance is nonlinear where water freezes (the latent
heat, the ice-dependent conductivity): the Jacobi diagonal and Gershgorin bound (`heat_operator`: the capacity lumped,
its latent part from the curve's steepest slope) are evaluated again every `ncheck` iterations, with the damping (a
stated choice: with a steep freezing curve the apparent capacity changes by orders of magnitude across a front that
moves within the step). The convergence is measured against `heat_scale`: the step's residual at its start, at least
the heat of 1 K over the free vertices (a stated choice: a step that changes little has a start residual near
round-off, against which the tolerance may not be reachable: one daily step of the 60-month footing test stalled at
2e-9 and ran to the iteration cap). A period evolving the temperature alone takes these (`run!`, `unknowns = (:T,)`, its
`heat` defaults).
"""
function heat_step!(T::Vector{T2}, mesh::TriMesh{T2}, geo, th::ThermalPoints{T2}, dt::T2; tol, itmax, ncheck) where {T2}
    Tn   = copy(T)
    hold!(T, th.held, th.value)
    r    = similar(T)
    work = Vector{SVector{3,T2}}(undef, size(mesh.e2n, 2))
    res! = (r, x) -> heat_residual!(r, mesh, geo, th, x, Tn, dt; work)
    res!(r, T)
    fT   = operator_field(T, r, x -> heat_operator(mesh, geo, th, x, dt; Tn), heat_scale(r, mesh, geo, th, Tn); ncheck)
    return dyrel!((fT,), F -> res!(r, T); tol, itmax, ncheck, name="heat!")
end
"""
    HeatStep

A time step of a period solving the temperature alone, through the rigid body (`heat_step!`): its physics evaluated
once (`thermal_points`).

# Fields
- `discretum ::BD`: the discretum.
- `th ::TH`: the temperature's physics evaluated on it (`thermal_points`).
- `geo ::G`: the rigid mesh's geometry.
- `tol`, `ncheck`: the DR tolerance and the iterations between two refreshes of the operator.
"""
struct HeatStep{BD,TH,G,T2}
    discretum   ::BD
    th     ::TH
    geo    ::G
    tol    ::T2
    ncheck ::Int
end
function time_step(::Val{:heat}, D::Discretum{T2}, r::PeriodRun, o) where {T2}
    return HeatStep(D, thermal_points(D), FiniteElements(D.mesh), T2(o.tol), Int(o.ncheck))
end
function advance!(k::HeatStep, t, dt, cap, admissible, λv)
    D  = k.discretum
    T  = copy(D.thermal.T)                                           # the discretum's only once accepted (a refused step leaves it)
    it = heat_step!(T, D.mesh, k.geo, k.th, dt; tol=k.tol, itmax=cap, k.ncheck)
    status = step_status(false, false, it ≥ cap)
    status === :converged && copyto!(D.thermal.T, T)
    return it, status, "relax $it"
end

# a scalar field for `dyrel!` whose preconditioner `op(x) -> (dg, λmax)` is evaluated again at the iterate every `ncheck`
# iterations (the temperature: the latent heat makes its operator nonlinear, `heat_operator`)
function operator_field(x, r, op, nf; ncheck::Int=10)
    dg, λ = op(x)
    function again(y)
        d, λy = op(y)
        copyto!(dg, d)
        return λy
    end
    return Relaxing(x, r, dg, λ, nf; refresh=Rebound(again, ncheck))
end

# ---- thermo-mechanics: the temperature relaxed with the displacement in each step (monolithic DR, `solve!(Δu, D, S, T)`),
# the step's thermal strain in the elastic step, the ice cementing the strength, the plastic work heating the discretum.

export thermal_step, cemented, plastic_work, ice_measure, Temperature

"""
    thermal_step(law, ϵ, τ, cmp, θv, J) -> (ϵ, τ)

The elastic trial state `(ϵ, τ)` of a point with the thermal strain of the step taken out: `θv = 3 β ΔT`, the volume
change of a free thermal expansion over the step (Yu et al. 2024, Eq 29, `ε̇_T = −β_s Ṫ I`, `β_s` linear). For Hencky,
the thermal stretch is multiplicative and isotropic, `F = Fᵉ Fᶿ`, `Fᶿ = exp(β ΔT) I` (a stated reading of the rate law
at finite strain), so the elastic logarithmic strain loses `β ΔT` on each normal component, out of plane too (plane
strain holds the total `F_zz = 1`): its volumetric part `θv`, its deviator unchanged, the stress from the law again. For
the hypoelastic law, the strain increment loses `θv/3` on each normal: the Cauchy pressure gains `K θv`.
"""
@inline function thermal_step(::HenckySolid, ϵ::LogarithmicStrain{T2}, τ, cmp, θv::T2, J::T2) where {T2}
    ϵ = LogarithmicStrain{T2}(ϵ.vol - θv, ϵ.dev)
    return ϵ, _trial_elastic_stress(ϵ, cmp)
end
@inline function thermal_step(::HypoelasticSolid, ϵ, τ::KirchhoffStress{T2}, cmp, θv::T2, J::T2) where {T2}
    return ϵ, KirchhoffStress{T2}(τ.p + J * cmp.Kc * θv, τ.dev)
end

"""
    ice_measure(sfcc, T) -> s_c

Yu et al.'s (2024) Eq 37 ice-saturation variable, `s_c = [(1 − S_c)^{−1/λ} − 1]^{1−λ}`, which for their freezing curve
(Eq 25, `VanGenuchtenSFCC`) is `X = −(ρ_c L_f/P₀) ln(T/T_m)`, zero where there is no ice. Defined for that
curve only (Eq 37 takes its `λ`): zero for the others, which then get no cementation.
"""
function ice_measure(c::VanGenuchtenSFCC, T::T2) where {T2}
    T ≥ T2(c.Tm) && return zero(T2)
    return -T2(bound(c).a) * log(T / T2(c.Tm))
end
function ice_measure(::AbstractSFCC, T::T2) where {T2}
    return zero(T2)
end

"""
    cemented(th, cmp, e2n, geo, e, q, T) -> model

The constitutive model `cmp` of quadrature point `q` of element `e` with the strength the ice adds at the temperature
`T` (per vertex) there, Yu et al. (2024, Eqs 34 and 36): `c = c′ + Δc_max[1 − exp(−η_c s_c)]`, likewise `φ`, `s_c` from
`ice_measure`; `Δc_max`, `Δφ_max`, `η_c` the point's (`th.dc`, `th.dφ`, `th.ηc`). The paper's yield surface is a
Menetrey–Willam Mohr–Coulomb (their Eqs 30–33); here the cohesion and friction of PFEMlasm's models are raised alike
(`c₀` and `cᵣ` by `Δc`, `ϕ₀` by `Δφ`; von Mises only `c`), a stated difference. Elastic moduli unchanged (as theirs).
"""
@inline function cemented(th::ThermalPoints{T2}, cmp, e2n, geo, e, q, T) where {T2}
    (iszero(th.dc[q, e]) && iszero(th.dφ[q, e])) && return cmp
    f = one(T2) - exp(-th.ηc[q, e] * ice_measure(th.sfcc, point_value(T, e2n, geo, e, q)))
    return with_strength(cmp, th.dc[q, e] * f, th.dφ[q, e] * f)
end
@inline function with_strength(c::VonMises{T2,D}, Δc, Δφ) where {T2,D}
    return VonMises{T2,D}(c.Gc, c.Kc, c.Hp, c.c₀ + Δc, c.cᵣ + Δc)
end
@inline function with_strength(c::DruckerPrager{T2,D}, Δc, Δφ) where {T2,D}
    return DruckerPrager{T2,D}(c.Gc, c.Kc, c.Hp, c.c₀ + Δc, c.cᵣ + Δc, c.ϕ₀ + Δφ)
end
@inline function with_strength(c::CappedDruckerPrager{T2,D}, Δc, Δφ) where {T2,D}
    return CappedDruckerPrager{T2,D}(c.Gc, c.Kc, c.Hp, c.c₀ + Δc, c.cᵣ + Δc, c.ϕ₀ + Δφ, c.ψ₀, c.pT)
end

"""
    plastic_work(τtr, τ, cmp) -> w

The plastic work of a return map from the trial stress `τtr` to `τ` [J per unit initial volume]: `τ : Δεᵖ`, the plastic
strain increment `Δεᵖ = C⁻¹(τtr − τ)` (the elastic strain the return removes), `C` the isotropic elastic law: the
pressure part `p (pₜᵣ − p)/K`, the deviator's `s : (sₜᵣ − s)/2G`. Exact for the Hencky return maps (Kirchhoff stress
and logarithmic strain, both conjugate); for the hypoelastic law the Kirchhoff stresses stand for `J σ`.
"""
@inline function plastic_work(τtr::KirchhoffStress{T2}, τ::KirchhoffStress{T2}, cmp) where {T2}
    s, d = τ.dev, τtr.dev - τ.dev
    w = s[1] * d[1] + s[2] * d[2] + s[3] * d[3] + T2(2) * (s[4] * d[4] + s[5] * d[5] + s[6] * d[6])
    return τ.p * (τtr.p - τ.p) / cmp.Kc + w / (T2(2) * cmp.Gc)
end

"""
    Temperature(D, th, Δt)

The temperature as an unknown of a thermo-mechanical step of the discretum `D` (a period solving `(:u, :T)`, built by `relax!` from its `thermal`), relaxed with the
displacement increment (`solve!(Δu, D, S, T)`) and accepted into `D.thermal.T` with it.

# Fields
- `th ::TH`: the thermal properties (`ThermalPoints`).
- `T ::Vector{T2}`: the iterate per vertex [K], the held vertices at their values.
- `Tn ::Vector{T2}`: the temperature at the step's start [K], the discretum's (`D.thermal.T`, held at the period's start,
  `hold_period_start!`): a held vertex's change within the period counted as any other's (its thermal strain), the
  convention of every field (`PorePressure`, `heat_step!`).
- `Δt ::T2`: the step's duration [s].
- `wp ::Matrix{T2}`: the plastic work per unit volume at each quadrature point [J/m³], written by the momentum's
  residual (`residual!`'s `heat`), the energy balance's source.
- `predicted ::Base.RefValue{Bool}`: whether the step's heat-only predictor has run (`solve!`: once per step, not again
  in each Powell–Hestenes iteration, which starts from the coupled iterate).
"""
struct Temperature{T2,TH}
    th        ::TH
    T         ::Vector{T2}
    Tn        ::Vector{T2}
    Δt        ::T2
    wp        ::Matrix{T2}
    predicted ::Base.RefValue{Bool}
end
function Temperature(D, th::ThermalPoints{T2}, Δt::Real) where {T2}
    length(th.held) == D.mesh.nv || throw(ArgumentError("the ThermalPoints's mesh has $(length(th.held)) vertices, the discretum $(D.mesh.nv)"))
    T = hold!(copy(D.thermal.T), th.held, th.value)
    return Temperature(th, T, copy(D.thermal.T), T2(Δt), zeros(T2, size(D.state.J)), Ref(false))
end

# what the momentum's residual reads of the temperature (`residual!`'s `heat`), and the temperature accepted with the step
function coupling(t::Temperature)
    return (; heat=t)
end
function start_pressure!(π0, t::Temperature, D, geo)
    return π0
end
function accept!(t::Temperature, D, S)
    copyto!(D.thermal.T, t.T)
    return D
end

# the scale of a thermal load: the thermal stress's element forces, ∫ 3Kβ ΔT ∇N dΩ, unassembled (their norm over every
# element's nodes), for the temperature change T − Tₙ
function thermal_force(D, geo::FiniteElements{T2,NN,NQ}, th::ThermalPoints{T2}, T, Tₙ; models=point_models(D)) where {T2,NN,NQ}
    e2n = D.mesh.e2n
    s   = zero(T2)
    for e ∈ axes(e2n, 2)
        f = zero(SMatrix{NN,2,T2})
        for q ∈ 1:NQ
            f += geo.∇N[q, e] * (T2(3) * models[q, e].Kc * th.β[q, e] * point_value(T, Tₙ, e2n, geo, e, q) * geo.dΩ[q, e])
        end
        s += sum(abs2, f)
    end
    return sqrt(s)
end

"""
    solve!(Δu, D, S, T::Temperature; kwargs...) -> iterations

`solve!` with the temperature (`T.T`, a `Temperature`) relaxed together with the displacement increment by `dyrel!`
(monolithic: each field its own pseudo-time step and damping, as the pore pressure in a consolidation): the momentum
with the step's thermal strain, the ice's strength and the plastic work (`residual!`'s `heat`), the energy balance
(`heat_residual!`) with the plastic work `χ wᵖ` as its source, its preconditioner refreshed every `ncheck` iterations. The temperature starts from a heat-only solve (once per step) of the
step (`heat_step!`'s, the mechanics frozen, no source), which also gives the mechanical residual's scale: the largest of
`‖fᵉˣᵗ‖`, the out-of-balance at `Δu = 0` in a dynamic step (the inertia of `vₙ`) and the thermal stress's element forces before they are
assembled, `‖∫ 3Kβ ΔT ∇N dΩ‖` over each element's nodes (`thermal_force`) for the predicted `ΔT` (a stated choice: a
thermal load can be self-equilibrated, a discretum held on all sides, its assembled out-of-balance then round-off). The temperature's scale: its residual at the step's start, or the heat that warms every vertex by 1 K
(`Σ C N̂ dΩ`), whichever is larger (stated). The energy balance's preconditioner is evaluated again at the iterate every
`ncheck` iterations (the latent heat makes it nonlinear, `heat_operator`). `kwargs` as `solve!`'s.
"""
function solve!(Δu::Vector{SVector{2,T2}}, D::Discretum{T2}, S::Step, hs::Temperature{T2}; tol::Real=1.0e-9,
                itmax::Int=1_000_000, c_cfl::Real=0.98, c_damp::Real=0.9, ncheck::Int=10, nλ::Int=500,
                λmax_safety::Real=1.2, diverge::Real=Inf, diverged::Base.RefValue{Bool}=Ref(false),
                λstart=nothing) where {T2}
    th, T, Tn, Δt = hs.th, hs.T, hs.Tn, hs.Δt
    mesh  = D.mesh
    geo   = S.geo
    ne    = size(mesh.e2n, 2)
    hwork = Vector{SVector{3,T2}}(undef, ne)
    src   = th.χ > 0 ? similar(hs.wp) : nothing
    resu! = (r, x) -> residual!(r, D, S, x; heat=hs)        # at the temperature's iterate, hs.T
    function resT!(r, Tc)
        src === nothing || (src .= th.χ .* hs.wp)
        return heat_residual!(r, mesh, geo, th, Tc, Tn, Δt; source=src, work=hwork)
    end
    ru, rT = similar(Δu), similar(T)
    heat_residual!(rT, mesh, geo, th, T, Tn, Δt; work=hwork)                 # the temperature's scale
    nT = heat_scale(rT, mesh, geo, th, Tn)
    if !hs.predicted[]                                           # the predictor, to the step's scale, once per step: a
        fT₀ = operator_field(T, rT, x -> heat_operator(mesh, geo, th, x, Δt; Tn), nT; ncheck)   # later Powell–Hestenes
        dyrel!((fT₀,), F -> heat_residual!(rT, mesh, geo, th, T, Tn, Δt; work=hwork); tol, itmax, ncheck,   # iteration
               name="solve! (temperature predictor)")                            # starts from the coupled iterate (until
        hs.predicted[] = true                                    # 2026-11-16 the predictor ran again, from it, without
    end                                                          # the plastic work's source)
    momentum! = resu!                                            # the momentum at the predicted temperature
    nf = max(external_norm(D, S), thermal_force(D, geo, th, T, Tn; S.models))
    dg, nf, λu, stop = displacement_setup(D, S, Δu, momentum!, ru, nf; λstart, λmax_safety, diverge, diverged)
    fu = Relaxing(Δu, ru, dg, λu(Δu), nf; c_cfl=T2(c_cfl), refresh=Remeasure(λu, nλ))
    fT = operator_field(T, rT, x -> heat_operator(mesh, geo, th, x, Δt; Tn), nT; ncheck)
    res! = F -> (resu!(ru, Δu); resT!(rT, T))
    return dyrel!((fu, fT), res!; tol=T2(tol), itmax, c_cfl=T2(c_cfl), c_damp=T2(c_damp), ncheck,
                  stop=F -> stop(Δu), name="solve!")
end
