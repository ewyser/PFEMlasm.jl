# PFEM: new in PFEMlasm. Heat transfer in a dry porous body whose pore water may freeze, after Yu, Zhao, Zhao & Liang
# (2024, NAG, "Thermo-hydro-mechanical coupled material point method for modeling freezing and thawing of porous media",
# `refs/ElastoPlasm/hydromechanical/2024-NAG-Jidu.pdf`) without the liquid's flow: the energy balance (their Eq 17
# without the convective term) with the ice saturation from the temperature (their Eqs 25 and B15), latent heat, and
# the mixture's heat capacity and conductivity (their §2.4). The temperature lives on the vertices (PFEM's particles),
# linear in each element, as the pore pressure (`p1_weights`).

export AbstractSFCC, NoFreezing, ExponentialSFCC, VanGenuchtenSFCC, liquid_saturation, saturation_slope
export Thermal, heat_residual!, heat!, boundary_edges, enthalpy, heat_content, mean_enthalpy_temperature

"""
    AbstractSFCC

A soil freezing characteristic curve: the liquid water's share of the pores, `S_l`, as a function of the temperature
[K] (`liquid_saturation`), and its slope `∂S_l/∂T` (`saturation_slope`). The ice's share is `S_c = 1 − S_l`.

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

The exponential freezing curve of the Interfrost benchmarks as Yu et al. (2024, Eq B15) give it:
`S_l = S_res + (1 − S_res) exp(−((T − T_f)/M)²)` below `T_f`, and 1 at and above it (the paper prints the
exponential alone, which falls below 1 above `T_f` too; frozen water above its freezing point is not meant, so
the piecewise reading is a stated one).

# Fields
- `Sres ::T2`: the residual liquid saturation.
- `Tf ::T2`: the freezing point [K].
- `M ::T2`: the curve's width [K].

# Constructors
    ExponentialSFCC(; Sres=0.05, Tf=273.15, M=0.5)

The defaults are the paper's (Appendix B.1): the water freezes between 273.15 and about 272.15 K.
"""
struct ExponentialSFCC{T2} <: AbstractSFCC
    Sres ::T2
    Tf   ::T2
    M    ::T2
end
function ExponentialSFCC(; Sres::Real=0.05, Tf::Real=273.15, M::Real=0.5)
    return ExponentialSFCC{Float64}(Sres, Tf, M)
end

"""
    VanGenuchtenSFCC{T2}

The van Genuchten-type freezing curve of Yu et al. (2024, Eq 25) with no liquid pressure (`p_l = 0`, no fluid here):
`S_l = [1 + X^{1/(1−λ)}]^{−λ}`, `X = −(ρ_c L_f/P₀) ln(T/273.15)`, below 273.15 K, and 1 above.

# Fields
- `λ ::T2`: the curve's shape (larger: steeper).
- `P0 ::T2`: the reference pressure [Pa].
- `a ::T2`: `ρ_c L_f/P₀`, the ice's density times the latent heat over `P₀`.
- `Tp ::T2`: where the curve is steepest [K] (`peak_slope`).

# Constructors
    VanGenuchtenSFCC(; λ=0.5, P0=1.0e5, ρc=917.0, Lf=3.34e5)
"""
struct VanGenuchtenSFCC{T2} <: AbstractSFCC
    λ  ::T2
    P0 ::T2
    a  ::T2
    Tp ::T2
end
function VanGenuchtenSFCC(; λ::Real=0.5, P0::Real=1.0e5, ρc::Real=917.0, Lf::Real=3.34e5)
    c = VanGenuchtenSFCC{Float64}(λ, P0, ρc * Lf / P0, 0.0)
    lo, hi = 173.15, 273.15                                  # the slope's peak (unimodal below 273.15 K): golden section
    for _ ∈ 1:200
        m1, m2 = hi - 0.618 * (hi - lo), lo + 0.618 * (hi - lo)
        saturation_slope(c, m1) < saturation_slope(c, m2) ? (lo = m1) : (hi = m2)
    end
    return VanGenuchtenSFCC{Float64}(λ, P0, ρc * Lf / P0, (lo + hi) / 2)
end

"""
    liquid_saturation(sfcc, T) -> S_l

The liquid water's share of the pores at temperature `T` [K].
"""
function liquid_saturation(::NoFreezing, T::T2) where {T2}
    return one(T2)
end
function liquid_saturation(c::ExponentialSFCC, T::T2) where {T2}
    T ≥ c.Tf && return one(T2)
    return T2(c.Sres) + (one(T2) - T2(c.Sres)) * exp(-((T - T2(c.Tf)) / T2(c.M))^2)
end
function liquid_saturation(c::VanGenuchtenSFCC, T::T2) where {T2}
    T ≥ T2(273.15) && return one(T2)
    X = -T2(c.a) * log(T / T2(273.15))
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
    T ≥ T2(273.15) && return zero(T2)
    λ  = T2(c.λ)
    m  = one(T2) / (one(T2) - λ)
    X  = -T2(c.a) * log(T / T2(273.15))
    dX = -T2(c.a) / T
    return -λ * (one(T2) + X^m)^(-λ - one(T2)) * m * X^(m - one(T2)) * dX
end

"""
    peak_slope(sfcc) -> s

The freezing curve's steepest slope `∂S_l/∂T` [1/K]: both curves' slopes rise from nothing to one peak below the
freezing point and fall again (unimodal), at `T_f − M/√2` for the exponential one, at `Tp` for the van Genuchten one. It
bounds the latent heat's secant capacity between any two temperatures (the DR diagonal, `heat_operator`).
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

"""
    Thermal{T2,S}

A dry porous body's thermal properties at the quadrature points, its pore water's and ice's, its freezing curve and its
thermal boundary conditions, what the energy balance needs (`heat_residual!`, `heat!`). The heat capacity and the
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
- `Tb ::Vector{T2}`: the temperature a held vertex is held at [K] (read only where `held`).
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

# Constructors
    Thermal(mesh; n=0.0, Cs, κs, ρl=1000.0, cl=4200.0, κl=0.6, ρc=917.0, cc=2060.0, κc=2.2, Lf=3.34e5,
            sfcc=NoFreezing(), held=x -> nothing, convection=x -> nothing, β=0.0, dc=0.0, dφ=0.0, ηc=0.0, χ=0.0)

`n`, `Cs`, `κs`, `β`, `dc`, `dφ` and `ηc` are values, or functions of a quadrature point's position; `held(x)` gives a vertex's held
temperature or `nothing`; `convection(x)` a boundary edge's `(h, Ta)` (at its midpoint) or `nothing`. The water and ice
defaults are Yu et al.'s Table 1 (examples 3–6).
"""
struct Thermal{T2,S<:AbstractSFCC}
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
    Tb    ::Vector{T2}
    edges ::Vector{NTuple{2,Int}}
    h     ::Vector{T2}
    Ta    ::Vector{T2}
    β     ::Matrix{T2}
    dc    ::Matrix{T2}
    dφ    ::Matrix{T2}
    ηc    ::Matrix{T2}
    χ     ::T2
end
function Thermal(mesh::TriMesh{T2}; n=0.0, Cs, κs, ρl::Real=1000.0, cl::Real=4200.0, κl::Real=0.6, ρc::Real=917.0,
                 cc::Real=2060.0, κc::Real=2.2, Lf::Real=3.34e5, sfcc::AbstractSFCC=NoFreezing(), held=x -> nothing,
                 convection=x -> nothing, β=0.0, dc=0.0, dφ=0.0, ηc=0.0, χ::Real=0.0) where {T2}
    geo = Geometry(mesh)
    function at(v, x)
        return v isa Function ? T2(v(x)) : T2(v)
    end
    hv    = [held(mesh.x[i]) for i ∈ 1:mesh.nv]
    edges = NTuple{2,Int}[]
    h, Ta = T2[], T2[]
    for (a, b) ∈ boundary_edges(mesh)
        c = convection((mesh.x[a] + mesh.x[b]) / 2)
        c === nothing && continue
        push!(edges, (a, b)); push!(h, T2(c[1])); push!(Ta, T2(c[2]))
    end
    return Thermal(T2[at(n, x) for x ∈ geo.xq], T2[at(Cs, x) for x ∈ geo.xq], T2[at(κs, x) for x ∈ geo.xq],
                   T2(ρl), T2(cl), T2(κl), T2(ρc), T2(cc), T2(κc), T2(Lf), sfcc,
                   Bool[v !== nothing for v ∈ hv], T2[v === nothing ? zero(T2) : T2(v) for v ∈ hv], edges, h, Ta,
                   T2[at(β, x) for x ∈ geo.xq], T2[at(dc, x) for x ∈ geo.xq], T2[at(dφ, x) for x ∈ geo.xq],
                   T2[at(ηc, x) for x ∈ geo.xq], T2(χ))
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
@inline function mixture_capacity(th::Thermal{T2}, n::T2, Cs::T2, Sl::T2) where {T2}
    return (one(T2) - n) * Cs + n * (Sl * th.ρl * th.cl + (one(T2) - Sl) * th.ρc * th.cc)
end
@inline function mixture_conductivity(th::Thermal{T2}, n::T2, κs::T2, Sl::T2) where {T2}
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
@inline function enthalpy(th::Thermal{T2}, n::T2, Cs::T2, T::T2, Tₙ::T2) where {T2}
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
function mean_enthalpy_temperature(th::Thermal{T2}, n::Real, Cs::Real, Ts) where {T2}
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
function heat_residual!(r::AbstractVector{T2}, mesh::TriMesh, geo::Geometry{T2,NN,NQ}, th::Thermal{T2}, T, Tₙ, Δt::T2;
                        source=nothing, work=nothing) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    ne = size(mesh.e2n, 2)
    fe = work === nothing ? Vector{SVector{3,T2}}(undef, ne) : work      # each element's share, then gathered
    Threads.@threads for e ∈ 1:ne
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = SVector{3,T2}(T[v[1]], T[v[2]], T[v[3]])
        Pn = SVector{3,T2}(Tₙ[v[1]], Tₙ[v[2]], Tₙ[v[3]])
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
    for i ∈ eachindex(r)
        th.held[i] && (r[i] = zero(T2))
    end
    return r
end

"""
    heat_content(mesh, geo, th, T, Tₙ) -> ΔH

The heat taken up by the body from `Tₙ` to `T` [J per unit thickness], as `heat_residual!` counts it (lumped: each
vertex's `enthalpy` at its own temperatures, weighted by `∫ N̂ᵢ dΩ`): over a step, the heat in through the convective
edges and held vertices plus the source.
"""
function heat_content(mesh::TriMesh, geo::Geometry{T2,NN,NQ}, th::Thermal{T2}, T, Tₙ) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    E = zero(T2)
    for e ∈ axes(mesh.e2n, 2), q ∈ 1:NQ, a ∈ 1:3
        v  = mesh.e2n[a, e]
        E += (W * geo.N[q])[a] * enthalpy(th, th.n[q, e], th.Cs[q, e], T[v], Tₙ[v]) * geo.dΩ[q, e]
    end
    return E
end

# the Jacobi diagonal of the energy balance (the capacity, the conductivity, the convection) and a Gershgorin bound on
# its largest eigenvalue once preconditioned, free vertices; as `darcy_operator`. The capacity is lumped, each vertex's
# C_m + ρ_c L_f n s, s the freezing curve's steepest slope anywhere (`peak_slope`), a stated choice: the latent heat's
# secant is at most that whatever path the iterate takes. The slope at the iterate, or the steepest between the
# step's start and the iterate (refreshed every 10 iterations), let DR overshoot and diverge when the iterate crossed
# the curve's steep part between refreshes (a frozen block thawed through its sides, `dump/thermal/heat_check.jl` (c):
# 177 … 304 K); with the peak, 120–160 iterations per step
function heat_operator(mesh::TriMesh, geo::Geometry{T2,NN,NQ}, th::Thermal{T2}, T, Δt::T2; Tn=T) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    smax = T2(peak_slope(th.sfcc))
    for e ∈ axes(mesh.e2n, 2)
        v = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P = SVector{3,T2}(T[v[1]], T[v[2]], T[v[3]])
        Q = SVector{3,T2}(Tn[v[1]], Tn[v[2]], Tn[v[3]])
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
    λmax = zero(T2)
    for i ∈ eachindex(dg)
        if th.held[i] || !(dg[i] > 0)
            dg[i] = one(T2)
        else
            λmax = max(λmax, rs[i] / dg[i])
        end
    end
    return dg, max(λmax, eps(T2))
end

# the energy balance's scale for a step from `Tn` whose residual at its start is `r`: that residual's norm, at least
# the heat of 1 K over the free vertices (their lumped capacity); 1 when every vertex is held (nothing to relax)
function heat_scale(r::Vector{T2}, mesh::TriMesh{T2}, geo, th::Thermal{T2}, Tn::Vector{T2}) where {T2}
    cap, _ = heat_operator(mesh, geo, th, Tn, zero(T2))
    nT = max(sqrt(sum(abs2, r)), sqrt(sum(abs2, cap[i] for i ∈ eachindex(cap) if !th.held[i]; init=zero(T2))))
    iszero(nT) && (nT = one(T2))
    return nT
end

"""
    heat!(T, mesh, th; t_end, Δt, tol=1e-9, itmax=1_000_000, ncheck=10, after=nothing, progress=show_progress()) -> Vector{Int}

Heat transfer through the rigid body `mesh` with thermal properties `th` (`Thermal`), the temperature `T` [K] at its
vertices advanced from its current values to `t_end` in steps of `Δt` (the last shortened to land on it), each by
backward Euler (`heat_residual!`) solved by DR (`relax_heat!`), the held vertices at their values. The energy balance
is nonlinear where water freezes (the latent heat, the ice-dependent conductivity): the Jacobi diagonal and Gershgorin
bound (`heat_operator`: the capacity lumped, its latent part from the curve's steepest slope) are evaluated again
every `ncheck` iterations, with the damping (a stated choice: with a steep freezing curve the apparent capacity changes
by orders of magnitude across a front that moves within the step). The convergence is measured against `heat_scale`:
the step's residual at its start, at least the heat of 1 K over the free vertices (a stated choice: a step that
changes little has a start residual near round-off, against which the tolerance may not be reachable: one daily step
of the 60-month footing test stalled at 2e-9 and ran to the iteration cap).
`after(T, (; step, t))`, if given, after each step. Returns the DR iterations of each step.
"""
function heat!(T::Vector{T2}, mesh::TriMesh{T2}, th::Thermal{T2}; t_end::Real, Δt::Real, tol::Real=1.0e-9,
               itmax::Int=1_000_000, ncheck::Int=10, after=nothing, progress::Bool=show_progress()) where {T2}
    length(T) == mesh.nv || throw(ArgumentError("heat!: one temperature per vertex ($(mesh.nv)), got $(length(T))"))
    geo = Geometry(mesh)
    its = Int[]
    t   = zero(T2)
    bar = progress_bar("heat!", progress)
    while time_left(t, t_end, Δt)
        dt   = min(T2(Δt), T2(t_end) - t)
        Tn   = copy(T)
        for i ∈ eachindex(T)
            th.held[i] && (T[i] = th.Tb[i])
        end
        r    = similar(T)
        work = Vector{SVector{3,T2}}(undef, size(mesh.e2n, 2))
        res! = (r, x) -> heat_residual!(r, mesh, geo, th, x, Tn, dt; work)
        res!(r, T)
        it   = relax_heat!(T, res!, r, x -> heat_operator(mesh, geo, th, x, dt; Tn); tol=T2(tol), itmax, ncheck,
                           nf=heat_scale(r, mesh, geo, th, Tn))
        t   += dt
        push!(its, it)
        progress!(bar, t / T2(t_end), ["iteration" => "relax $it", "step" => length(its), "t" => "$(round(t, sigdigits=4)) s"])
        isnothing(after) || after(T, (; step=length(its), t))
    end
    progress_done!(bar)
    return its
end

# DR on the temperature alone (Duretz et al.'s, as `dyrel!`), its preconditioner `op(T) -> (dg, λmax)` evaluated again
# with the damping every `ncheck` iterations, the iteration carried on (no restart); the residual's scale `nf`, by
# default the residual at the start (a step from its start's temperature)
function relax_heat!(T::Vector{T2}, res!, r, op; tol::T2, itmax::Int, ncheck::Int=10, nf=nothing, c_cfl::T2=T2(0.98),
                     c_damp::T2=T2(0.9)) where {T2}
    res!(r, T)
    nf = something(nf, sqrt(sum(abs2, r)))
    iszero(nf) && return 0
    dg, λ = op(T)
    Δτ = c_cfl * T2(2) / sqrt(λ)
    a, b = Δτ^2, one(T2)
    p, r₀ = zero(T), similar(r)
    it = 0
    while sqrt(sum(abs2, r)) / nf ≥ tol
        it ≥ itmax && (@warn "heat!: no convergence after $itmax iterations (‖r‖/nf $(sqrt(sum(abs2, r)) / nf))"; break)
        if it > 0 && it % ncheck == 0
            d, λ = op(T)
            copyto!(dg, d)
            Δτ   = c_cfl * T2(2) / sqrt(λ)
            a, b = field_damping(a, p, r, r₀, dg, Δτ, c_damp)
        end
        copyto!(r₀, r)
        for i ∈ eachindex(T)
            p[i] = b * p[i] + r[i] / dg[i]
            T[i] += a * p[i]
        end
        res!(r, T)
        it += 1
    end
    return it
end

# ---- thermo-mechanics: the temperature relaxed with the displacement in each step (monolithic DR, `solve_thermo!`),
# the step's thermal strain in the elastic step, the ice cementing the strength, the plastic work heating the body.

export thermal_step, cemented, plastic_work, ice_measure, solve_thermo!

# the temperature (`Tₙ` given: its change over the step) at quadrature point q of element e, linear from its corners
@inline function point_value(T, Tₙ, e2n, geo::Geometry{T2,NN}, e, q) where {T2,NN}
    v = (e2n[1, e], e2n[2, e], e2n[3, e])
    return dot(p1_weights(Val(NN), T2) * geo.N[q], SVector{3,T2}(T[v[1]] - Tₙ[v[1]], T[v[2]] - Tₙ[v[2]], T[v[3]] - Tₙ[v[3]]))
end
@inline function point_value(T, e2n, geo::Geometry{T2,NN}, e, q) where {T2,NN}
    v = (e2n[1, e], e2n[2, e], e2n[3, e])
    return dot(p1_weights(Val(NN), T2) * geo.N[q], SVector{3,T2}(T[v[1]], T[v[2]], T[v[3]]))
end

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
(Eq 25, `VanGenuchtenSFCC`) is `X = −(ρ_c L_f/P₀) ln(T/273.15)`, zero where there is no ice. Defined for that
curve only (Eq 37 takes its `λ`): zero for the others, which then get no cementation.
"""
function ice_measure(c::VanGenuchtenSFCC, T::T2) where {T2}
    T ≥ T2(273.15) && return zero(T2)
    return -T2(c.a) * log(T / T2(273.15))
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
@inline function cemented(th::Thermal{T2}, cmp, e2n, geo, e, q, T) where {T2}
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

# a thermo-mechanical step's temperature: the thermal properties, the iterate (held vertices at their values), the
# step's start, its duration, and the plastic work per point that the mechanics writes for the energy balance
struct ThermalState{T2,TH}
    th ::TH
    T  ::Vector{T2}
    Tn ::Vector{T2}
    Δt ::T2
    wp ::Matrix{T2}
end
function thermal_state(B, th::Thermal{T2}, Δt::Real) where {T2}
    length(th.held) == B.mesh.nv || throw(ArgumentError("the Thermal's mesh has $(length(th.held)) vertices, the body $(B.mesh.nv)"))
    T = [th.held[i] ? th.Tb[i] : B.T[i] for i ∈ eachindex(B.T)]
    return ThermalState(th, T, copy(B.T), T2(Δt), zeros(T2, size(B.J)))
end

# the scale of a thermal load: the thermal stress's element forces, ∫ 3Kβ ΔT ∇N dΩ, unassembled (their norm over every
# element's nodes), for the temperature change T − Tₙ
function thermal_force(B, geo::Geometry{T2,NN,NQ}, th::Thermal{T2}, T, Tₙ) where {T2,NN,NQ}
    e2n = B.mesh.e2n
    s   = zero(T2)
    for e ∈ axes(e2n, 2)
        f = zero(SMatrix{NN,2,T2})
        for q ∈ 1:NQ
            f += geo.∇N[q, e] * (T2(3) * B.cmp[q, e].Kc * th.β[q, e] * point_value(T, Tₙ, e2n, geo, e, q) * geo.dΩ[q, e])
        end
        s += sum(abs2, f)
    end
    return sqrt(s)
end

"""
    solve_thermo!(Δu, B, geo, g, ϵ, τ, ϵp, J, hs; kwargs...) -> iterations

`solve!` with the temperature (`hs.T`, a `ThermalState`) relaxed together with the displacement increment by `dyrel2!`
(monolithic: each field its own pseudo-time step and damping, as the pore pressure in `consolidate!`): the momentum
with the step's thermal strain, the ice's strength and the plastic work (`residual!`'s `heat`), the energy balance
(`heat_residual!`) with the plastic work `χ wᵖ` as its source, its preconditioner refreshed every `ncheck` iterations. The temperature starts from a heat-only solve of the
step (`heat!`'s, the mechanics frozen, no source), which also gives the mechanical residual's scale: the largest of
`‖fᵉˣᵗ‖`, the out-of-balance at `Δu = 0` in a dynamic step (the inertia of `vₙ`) and the thermal stress's element forces before they are
assembled, `‖∫ 3Kβ ΔT ∇N dΩ‖` over each element's nodes (`thermal_force`) for the predicted `ΔT` (a stated choice: a
thermal load can be self-equilibrated, a body held on all sides, its assembled out-of-balance then round-off). The temperature's scale: its residual at the step's start, or the heat that warms every vertex by 1 K
(`Σ C N̂ dΩ`), whichever is larger (stated). The energy balance's preconditioner is evaluated again at the iterate every
`ncheck` iterations (the latent heat makes it nonlinear, `heat_operator`). `kwargs` as `solve!`'s.
"""
function solve_thermo!(Δu::Vector{SVector{2,T2}}, B::Body{T2}, geo::Geometry{T2}, g::SVector{2,T2}, ϵ, τ, ϵp, J,
                       hs::ThermalState{T2}; tol::Real=1.0e-9, itmax::Int=1_000_000, c_cfl::Real=0.98, c_damp::Real=0.9,
                       ncheck::Int=10, nλ::Int=500, λmax_safety::Real=1.2, plastic::Bool=false,
                       inverted::Base.RefValue{Bool}=Ref(false), diverge::Real=Inf, diverged::Base.RefValue{Bool}=Ref(false),
                       mixed=nothing, dynamic=nothing, λstart=nothing, force=nothing) where {T2}
    th, T, Tn, Δt = hs.th, hs.T, hs.Tn, hs.Δt
    mesh  = B.mesh
    ne    = size(mesh.e2n, 2)
    hwork = Vector{SVector{3,T2}}(undef, ne)
    work  = residual_work(geo, ne)
    src   = th.χ > 0 ? similar(hs.wp) : nothing
    resu! = (r, x, Tc) -> residual!(r, B, geo, x, g, ϵ, τ, ϵp, J; plastic, inverted, mixed, dynamic, work, force,
                                    heat=(; th, T=Tc, Tn, hs.wp))
    function resT!(r, Tc)
        src === nothing || (src .= th.χ .* hs.wp)
        return heat_residual!(r, mesh, geo, th, Tc, Tn, Δt; source=src, work=hwork)
    end
    ru, rT = similar(Δu), similar(T)
    heat_residual!(rT, mesh, geo, th, T, Tn, Δt; work=hwork)                 # the temperature's scale
    nT = heat_scale(rT, mesh, geo, th, Tn)
    relax_heat!(T, (r, x) -> heat_residual!(r, mesh, geo, th, x, Tn, Δt; work=hwork), rT,     # the predictor, to the
                x -> heat_operator(mesh, geo, th, x, Δt; Tn); tol=T2(tol), itmax, ncheck, nf=nT)  # step's scale: a later
                                                                  # Powell–Hestenes iteration starts converged
    nn = length(Δu)
    nf = external_norm(B, geo, g; force)
    nf = max(nf, thermal_force(B, geo, th, T, Tn))
    if dynamic !== nothing                                    # the inertia of vₙ: at Δu = 0 (as solve!; in a static step
        resu!(ru, zero(Δu), T)                                # it is the last step's round-off, no scale)
        nf = max(nf, sqrt(sum(y -> sum(abs2, y), ru)))
    end
    if iszero(nf)                                             # loaded only by held displacements (as solve!)
        resu!(ru, [Δu[n] .* B.fixed[n] for n ∈ 1:nn], T)
        nf = sqrt(sum(y -> sum(abs2, y), ru))
    end
    iszero(nf) && (nf = one(T2))
    dg, rs = stiffness_estimate(B, geo; γ=mixed === nothing ? Inf : mixed.γ, dynamic)
    λg     = maximum(n -> maximum(rs[n] ./ dg[n]), 1:nn)
    h      = sqrt(sum(geo.dΩ) / size(geo.dΩ, 2))
    rmax   = T2(Inf)
    if isfinite(diverge)
        resu!(ru, Δu, T)
        rmax = T2(diverge) * sqrt(sum(y -> sum(abs2, y), ru))
    end
    stop   = x -> (diverged[] = sqrt(sum(y -> sum(abs2, y), ru)) > rmax; inverted[] || diverged[])
    v      = λstart !== nothing && length(λstart) == nn ? λstart : power_start(SVector{2,T2}, nn)
    λu     = x -> min(λg, T2(λmax_safety) * power_λmax(x, (r, y) -> resu!(r, y, T), dg, h; start=v))
    dgT, λT = heat_operator(mesh, geo, th, T, Δt; Tn)
    function λT_update(x)
        d, λ = heat_operator(mesh, geo, th, x, Δt; Tn)
        copyto!(dgT, d)
        return λ
    end
    res! = (ru, rT, u, Tc) -> (resu!(ru, u, Tc); resT!(rT, Tc))
    return dyrel2!(Δu, T, res!, ru, rT, dg, dgT, λu(Δu), λT, nf, nT; tol=T2(tol), itmax, c_cfl=T2(c_cfl),
                   c_damp=T2(c_damp), ncheck, λu_update=λu, λp_update=λT_update, nλ, nλp=ncheck, stop)
end
