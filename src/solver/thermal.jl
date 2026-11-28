# PFEM: new in PFEMlasm. Heat transfer in a dry porous body whose pore water may freeze, after Yu, Zhao, Zhao & Liang
# (2024, NAG, "Thermo-hydro-mechanical coupled material point method for modeling freezing and thawing of porous media",
# `reference/library/articles/mpm/hydromechanical/yu-etal-2024-thermo-hydro-mechanical-coupled.pdf`), without the
# liquid's flow: the energy balance (their Eq 17 without the convective term) with the ice saturation from the
# temperature (their Eqs 25 and B15), latent heat, and the mixture's heat capacity and conductivity (their §2.4). The
# temperature lives on the vertices (PFEM's particles), linear in each element, as the pore pressure (`p1_weights`).


"""
    ThermalPoints{T2,S}

The thermal properties of a dry porous body at the quadrature points (its grains', pore water's and ice's), its
freezing curve and its thermal boundary conditions: what the energy balance needs (`heat_residual!`, `heat_step!`).
`T2` is the float type, `S` the freezing curve's. Built by `thermal_points` from the material and the thermal
conditions, on a mesh.

The mixture's heat capacity and conductivity are Yu et al.'s (2024, §2.4), algebraic averages:
`C_m = (1 − n)ρ_s c_s + n S_l ρ_l c_l + n S_c ρ_c c_c`, `κ_m = (1 − n)κ_s + n S_l κ_l + n S_c κ_c`.

# Fields
- `n ::Matrix{T2}`: the porosity at each quadrature point (`NQ × elements`).
- `Cs ::Matrix{T2}`: the grains' heat capacity per unit volume of grains, `ρ_s c_s` [J/(m³ K)].
- `κs ::Matrix{T2}`: the grains' conductivity [W/(m K)].
- `ρl ::T2`, `cl ::T2`, `κl ::T2`: the liquid water's density [kg/m³], specific heat [J/(kg K)] and conductivity
  [W/(m K)].
- `ρc ::T2`, `cc ::T2`, `κc ::T2`: the same for the ice.
- `Lf ::T2`: the latent heat of fusion [J/kg].
- `sfcc ::S`: the freezing curve (`AbstractSFCC`).
- `held ::Vector{Bool}`: per vertex, whether its temperature is held.
- `value ::Vector{T2}`: the temperature a held vertex is held at (read only where `held`) [K].
- `edges ::Vector{NTuple{2,Int}}`: the boundary edges (vertex pairs) that exchange heat with the surroundings by
  convection, `−q·n = h (T_a − T)` (Yu et al. 2024, Eq 24). The other boundaries are insulated.
- `h ::Vector{T2}`: each convective edge's heat transfer coefficient [W/(m² K)].
- `Ta ::Vector{T2}`: each convective edge's ambient temperature [K].
- `β ::Matrix{T2}`: the skeleton's linear thermal expansivity at each quadrature point (Yu et al. 2024, Eq 29, `β_s`),
  read by the thermo-mechanical step (`thermal_step`) [1/K].
- `dc ::Matrix{T2}`, `dφ ::Matrix{T2}`, `ηc ::Matrix{T2}`: the ice cementation's largest added cohesion [Pa], largest
  added friction angle [rad] and shape factor at each quadrature point (Yu et al. 2024, Eqs 34 and 36, in `cemented`).
- `χ ::T2`: the share of the plastic work turned into heat, the Taylor–Quinney coefficient (Yu et al. 2025, JMPS,
  Eq 27 and Remark 1, their θ; Yu et al. 2024 have none: 0).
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
# the mixture's heat capacity [J/(m³ K)] and conductivity [W/(m K)] at a point of porosity n and liquid saturation Sl
@inline function mixture_capacity(th::ThermalPoints{T2}, n::T2, Cs::T2, Sl::T2) where {T2}
    return (one(T2) - n) * Cs + n * (Sl * th.ρl * th.cl + (one(T2) - Sl) * th.ρc * th.cc)
end
@inline function mixture_conductivity(th::ThermalPoints{T2}, n::T2, κs::T2, Sl::T2) where {T2}
    return (one(T2) - n) * κs + n * (Sl * th.κl + (one(T2) - Sl) * th.κc)
end

"""
    enthalpy(th, n, Cs, T, Tₙ) -> ΔH

The heat taken up per unit volume at one point from `Tₙ` to `T` [J/m³]:
`C_m(Tₙ)(T − Tₙ) + ρ_c L_f n (S_l(T) − S_l(Tₙ))`. The latent part is Yu et al.'s Eq 15 (`−ρ_c L_f Dn_c/Dt`,
`n_c = n(1 − S_l)`: thawing absorbs heat, freezing releases it), which their Eq 17 writes as the apparent capacity
`ρ_c L_f n ∂S_l/∂T`. Integrated over the step, it makes the latent heat of a step exact however steep the curve (an
enthalpy form, a stated choice). The sensible part takes the capacity at the step's start, `C_m(Tₙ)`, also a stated
choice: it changes with the ice content, which the paper's explicit scheme also takes from the step's start (Eq 38).
"""
@inline function enthalpy(th::ThermalPoints{T2}, n::T2, Cs::T2, T::T2, Tₙ::T2) where {T2}
    Sn = liquid_saturation(th.sfcc, Tₙ)
    return mixture_capacity(th, n, Cs, Sn) * (T - Tₙ) + th.ρc * th.Lf * n * (liquid_saturation(th.sfcc, T) - Sn)
end

"""
    mean_enthalpy_temperature(th, n, Cs, Ts) -> T

The temperature [K] whose heat content is the mean of those of the temperatures `Ts`, at a point of porosity `n` and
grains' capacity `Cs` (`enthalpy` from the lowest of them, by bisection). It is the initial temperature of a vertex
between zones (`initial_values!`): with the lumped heat content (`heat_residual!`) the vertex then holds the mean of
the zones' heat, latent heat included. Without ice it is the mean temperature (for equal capacities).

The mean temperature instead (273.15 K for 268.15 and 278.15 K) left the vertices on a frozen inclusion's edge without
ice: the inclusion was 14% short of its ice at h = 0.02 m, 25% at 0.04 m, and thawed that much early (TH2,
`dump/thermal/th2.jl`). Taking 268.15 K gave one element too much ice.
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

The out-of-balance of the energy at each vertex for the temperature `T` [K] at the end of a step `Δt` from `Tₙ`
(backward Euler), on `geo` (the step's start configuration):
`rᵢ = −∫ N̂ᵢ ΔH(Tᵢ) dΩ − Δt ∫ ∇N̂ᵢ · κ_m ∇T dΩ + ∫ N̂ᵢ s dΩ + Δt (Lᵢ/2) h (T_a − Tᵢ)`.
It is the weak form of Yu et al.'s (2024) Eq 17 without the liquid's convection (a dry body), with their Eq 24 on the
convective edges. `ΔH` is the heat taken up (`enthalpy`), `κ_m` is at the iterate's temperature, `N̂` are the corner
linear functions (`p1_weights`), and `s` is the heat released per unit volume of `geo` over the step (`source`,
`NQ × elements`: the plastic dissipation). A held vertex gets `r = 0`. The sign makes relaxing `T` along `r` converge.
`work`, if given, holds the elements' shares (one `SVector{3}` each), so repeated calls allocate nothing.

The heat taken up and the convection are lumped, a stated choice: each vertex has its own, at its own temperature
(`ΔH(Tᵢ)` weighted by `∫ N̂ᵢ dΩ`, `Lᵢ/2` half its convective edges' lengths). The energy stays exact (`Σᵢ N̂ᵢ = 1`).
With the consistent capacity, a surface brought from 263.15 to 283.15 K at once cooled the vertices below it to
255.35 K (a step short against `h²C/κ` breaks the discrete maximum principle; the thaw slump, `dump/thermal/slump.jl`),
and the latent heat coupled neighbouring vertices, stalling DR.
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

The heat the discretum takes up from `Tₙ` to `T` [J per unit thickness], lumped as `heat_residual!` counts it. Over a
step it equals the heat in through the convective edges and the held vertices, plus the source.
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

# the Jacobi diagonal of the energy balance (capacity, conduction, convection) and a Gershgorin bound on its largest
# eigenvalue once preconditioned, over the free vertices, as `flow_operator`. A vertex's lumped capacity is
# C_m + ρ_c L_f n s, the larger C_m of `T` and `Tn`, with s the freezing curve's steepest slope anywhere (`peak_slope`):
# a stated choice, since the latent heat's secant is at most that whatever path the iterate takes. The slope at the
# iterate, or the steepest between the step's start and the iterate, let DR overshoot and diverge when the iterate
# crossed the curve's steep part between refreshes (a frozen block thawed through its sides,
# `dump/thermal/heat_check.jl` (c)). With the peak, a step takes 120–160 iterations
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
# of 1 K over the free vertices, through their lumped capacity as `heat_operator` has it (with the freezing curve's
# peak slope: a stated choice, larger than the sensible capacity where water can freeze)
function heat_scale(r::Vector{T2}, mesh::TriMesh{T2}, geo, th::ThermalPoints{T2}, Tn::Vector{T2}) where {T2}
    cap, _ = heat_operator(mesh, geo, th, Tn, zero(T2))
    return scalar_scale(r, unit_floor(cap, th.held))
end

"""
    heat_step!(T, mesh, geo, th, dt; tol, itmax, ncheck, c_cfl, c_damp) -> iterations

Advances the temperature `T` [K] at the vertices of the rigid body `mesh` by one step `dt` of heat transfer
(`heat_residual!`, backward Euler), with the thermal properties `th` (`ThermalPoints`). DR (`dyrel!`) relaxes it, the
held vertices at their values. Returns the DR iterations. A period of the temperature alone (`unknowns = (:T,)`) takes
these steps.

Where water freezes the balance is nonlinear (latent heat, an ice-dependent conductivity), so the Jacobi diagonal and
the Gershgorin bound (`heat_operator`) are evaluated again every `ncheck` iterations (`operator_field`). This is a
stated choice: with a steep freezing curve the apparent capacity changes by orders of magnitude across a front that
moves within the step. The convergence is measured against `heat_scale`, at least the heat of 1 K over the free
vertices (a stated choice, see `scalar_scale`).
"""
function heat_step!(T::Vector{T2}, mesh::TriMesh{T2}, geo, th::ThermalPoints{T2}, dt::T2; tol, itmax, ncheck, c_cfl,
                    c_damp) where {T2}
    Tn   = copy(T)
    hold!(T, th.held, th.value)
    r    = similar(T)
    work = Vector{SVector{3,T2}}(undef, size(mesh.e2n, 2))
    res! = (r, x) -> heat_residual!(r, mesh, geo, th, x, Tn, dt; work)
    res!(r, T)
    fT   = operator_field(T, r, x -> heat_operator(mesh, geo, th, x, dt; Tn), heat_scale(r, mesh, geo, th, Tn); ncheck,
                          c_cfl)
    return dyrel!((fT,), F -> res!(r, T); tol, itmax, ncheck, c_cfl, c_damp, name="heat_step!")
end
# a step of a period of the temperature alone, through the rigid body (`heat_step!`; see `time_step` in `dynamic.jl`).
# The thermal properties are evaluated once (`thermal_points`); the options are the period's (`run_options`, the
# `heat` defaults)
function time_step(::Val{:heat}, D::Discretum{T2}, r::PeriodRun) where {T2}
    o   = r.options
    th  = thermal_points(D, r.conditions)
    geo = FiniteElements(D.mesh)
    return function (t, dt, cap, admissible, λv)
        T  = copy(D.unknowns.T)                               # a copy: a refused step leaves D as it was
        it = heat_step!(T, D.mesh, geo, th, dt; o.tol, itmax=cap, o.ncheck, o.c_cfl, o.c_damp)
        status = step_status(false, false, it ≥ cap)
        status === :converged && copyto!(D.unknowns.T, T)
        return it, status, "relax $it"
    end
end

# a scalar field for `dyrel!` whose preconditioner `op(x) -> (dg, λmax)` is evaluated again at the iterate every
# `ncheck` iterations (`Rebound`): the temperature, whose operator the latent heat makes nonlinear (`heat_operator`)
function operator_field(x, r, op, nf; ncheck::Int, c_cfl::Real)
    dg, λ = op(x)
    function again(y)
        d, λy = op(y)
        copyto!(dg, d)
        return λy
    end
    return Relaxing(x, r, dg, λ, nf; c_cfl=oftype(λ, c_cfl), refresh=Rebound(again, ncheck))
end

# ---- thermo-mechanics: the temperature relaxed with the displacement in each step (monolithic DR,
# `iterate_step!(Δu, D, S, T)`). The step's thermal strain enters the elastic step, the ice raises the strength, and
# the plastic work heats the body.


"""
    thermal_step(law, ϵ, τ, cmp, θv, J) -> (ϵ, τ)

The elastic trial state `(ϵ, τ)` of a point with the step's thermal strain taken out. `θv = 3 β ΔT` is the volume
change of a free thermal expansion over the step (Yu et al. 2024, Eq 29, `ε̇_T = −β_s Ṫ I`, `β_s` linear).

For Hencky, the thermal stretch is multiplicative and isotropic, `F = Fᵉ Fᶿ` with `Fᶿ = exp(β ΔT) I` (a stated reading
of the rate law at finite strain): the elastic logarithmic strain loses `β ΔT` on each normal component, out of plane
too (plane strain holds the total `F_zz = 1`), and the stress follows from the law. For the hypoelastic law, the
Cauchy pressure gains `K θv`.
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

Yu et al.'s (2024) ice-saturation variable of Eq 37, `s_c = [(1 − S_c)^{−1/λ} − 1]^{1−λ}`. For their freezing curve
(Eq 25, `VanGenuchtenSFCC`) it is `−(ρ_c L_f/P₀) ln(T/T_m)`, zero where there is no ice. Eq 37 takes that curve's `λ`,
so it is defined for it only: it is zero for the other curves, which then get no cementation.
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

The constitutive model `cmp` of quadrature point `q` of element `e`, with the strength the ice adds at the temperature
`T` (per vertex): `c = c′ + Δc_max[1 − exp(−η_c s_c)]` and likewise `φ` (Yu et al. 2024, Eqs 34 and 36), with `s_c`
from `ice_measure` and `Δc_max`, `Δφ_max`, `η_c` the point's (`th.dc`, `th.dφ`, `th.ηc`). The elastic moduli are
unchanged, as in the paper. The paper's yield surface is a Menetrey–Willam Mohr–Coulomb (their Eqs 30–33); here the
cohesion and friction of PFEMlasm's models are raised alike, a stated difference: `c₀` and `cᵣ` by `Δc`, `ϕ₀` by `Δφ`,
von Mises only `c`.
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

The plastic work of a return map from the trial stress `τtr` to `τ` [J per unit initial volume]: `τ : Δεᵖ`, with the
plastic strain increment `Δεᵖ = C⁻¹(τtr − τ)` (the elastic strain the return removes) and `C` the isotropic elastic
law. That is `p (pₜᵣ − p)/K` for the pressure plus `s : (sₜᵣ − s)/2G` for the deviator. It is exact for the Hencky
return maps (Kirchhoff stress and logarithmic strain are conjugate); for the hypoelastic law the Kirchhoff stresses
stand for `J σ`.
"""
@inline function plastic_work(τtr::KirchhoffStress{T2}, τ::KirchhoffStress{T2}, cmp) where {T2}
    s, d = τ.dev, τtr.dev - τ.dev
    w = s[1] * d[1] + s[2] * d[2] + s[3] * d[3] + T2(2) * (s[4] * d[4] + s[5] * d[5] + s[6] * d[6])
    return τ.p * (τtr.p - τ.p) / cmp.Kc + w / (T2(2) * cmp.Gc)
end

"""
    Temperature(D, th, Δt)

The temperature as an unknown of a thermo-mechanical step of the discretum `D`, relaxed with the displacement increment
(`iterate_step!(Δu, D, S, T)`) and accepted into `D.unknowns.T` with it. `relax!` builds it when its `coupled` is a
`ThermalPoints` (a period solving `(:u, :T)`).

# Fields
- `th ::TH`: the thermal properties (`ThermalPoints`).
- `T ::Vector{T2}`: the iterate per vertex, the held vertices at their values [K].
- `Tn ::Vector{T2}`: the temperature at the step's start, the discretum's (`D.unknowns.T`) [K]. Only the period's start
  holds it (`hold_period_start!`), so a held vertex's change within the period counts as any other's, in its thermal
  strain too (as `PorePressure`).
- `Δt ::T2`: the step's duration [s].
- `wp ::Matrix{T2}`: the plastic work per unit volume at each quadrature point, written by the momentum's residual
  (`residual!`'s `heat`): the energy balance's source [J/m³].
- `predicted ::Base.RefValue{Bool}`: whether the step's heat-only predictor has run (`iterate_step!`). It runs once per
  step, not in each Powell–Hestenes iteration, which starts from the coupled iterate.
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
    T = hold!(copy(D.unknowns.T), th.held, th.value)
    return Temperature(th, T, copy(D.unknowns.T), T2(Δt), zeros(T2, size(D.state.J)), Ref(false))
end

# what the momentum's residual reads of the temperature (`residual!`'s `heat`); the temperature accepted with the step
function coupling(t::Temperature)
    return (; heat=t)
end
function start_pressure!(π0, t::Temperature, D, geo)
    return π0
end
function accept!(t::Temperature, D, S)
    copyto!(D.unknowns.T, t.T)
    return D
end

# the scale of a thermal load: the norm of the thermal stress's element forces ∫ 3Kβ ΔT ∇N dΩ before they are
# assembled, over every element's nodes, for the temperature change T − Tₙ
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
    iterate_step!(Δu, D, S, T::Temperature; kwargs...) -> iterations

`iterate_step!` with the temperature `T.T` relaxed together with the displacement increment by `dyrel!`, each field
with its own pseudo-time step and damping (monolithic, as the pore pressure in a consolidation). The momentum takes the
step's thermal strain, the ice's strength and the plastic work (`residual!`'s `heat`). The energy balance
(`heat_residual!`) takes the plastic work `χ wᵖ` as its source; its preconditioner is evaluated again every `ncheck`
iterations (`operator_field`). `kwargs` as `iterate_step!`'s.

Once per step, the temperature starts from a heat-only solve of the step (as `heat_step!`: the mechanics frozen, no
source). Its `ΔT` sets the displacement's scale: the largest of `‖fᵉˣᵗ‖`, the out-of-balance at `Δu = 0` of a dynamic
step and the thermal stress's element forces before they are assembled (`thermal_force`). This is a stated choice: a
thermal load can be self-equilibrated (a body held on all sides), its assembled out-of-balance then round-off. The
temperature's scale is `heat_scale`.
"""
function iterate_step!(Δu::Vector{SVector{2,T2}}, D::Discretum{T2}, S::Step, hs::Temperature{T2}; tol::Real,
                itmax::Int, c_cfl::Real, c_damp::Real, ncheck::Int, nλ::Int,
                λmax_safety::Real, diverge::Real, diverged::Base.RefValue{Bool}=Ref(false),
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
    # the heat-only predictor, once per step: a later Powell–Hestenes iteration starts from the coupled iterate. Its
    # iterations count in `itmax`
    itp = 0
    if !hs.predicted[]
        fT₀ = operator_field(T, rT, x -> heat_operator(mesh, geo, th, x, Δt; Tn), nT; ncheck, c_cfl)
        itp = dyrel!((fT₀,), F -> heat_residual!(rT, mesh, geo, th, T, Tn, Δt; work=hwork); tol, itmax, c_cfl=T2(c_cfl),
                     c_damp=T2(c_damp), ncheck, name="solve! (temperature predictor)")
        hs.predicted[] = true
        itp ≥ itmax && return itp
    end
    momentum! = resu!                                            # the momentum at the predicted temperature
    nf = max(external_norm(D, S), thermal_force(D, geo, th, T, Tn; S.models))
    dg, nf, λu, stop = displacement_setup(D, S, Δu, momentum!, ru, nf; λstart, λmax_safety, diverge, diverged)
    fu = Relaxing(Δu, ru, dg, λu(Δu), nf; c_cfl=T2(c_cfl), refresh=Remeasure(λu, nλ))
    fT = operator_field(T, rT, x -> heat_operator(mesh, geo, th, x, Δt; Tn), nT; ncheck, c_cfl)
    res! = F -> (resu!(ru, Δu); resT!(rT, T))
    return itp + dyrel!((fu, fT), res!; tol=T2(tol), itmax=itmax - itp, c_cfl=T2(c_cfl), c_damp=T2(c_damp), ncheck,
                        stop=F -> stop(Δu), name="solve!")
end
