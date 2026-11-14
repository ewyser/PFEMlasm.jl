export Group, Physics, Thermal, ThermoMechanics, Hydraulic, thermal_points, hydraulic_points

"""
    Group(shape, kind; values...)

A boundary condition on the boundary nodes a shape picks (`PFEMDraw.group_members`: a `Spot`'s nearest boundary vertex,
a `Block`'s within round-off, a `Polygon`'s inside), found at the nodes' initial positions, so that it follows the
material. Plain data, as a case's groups of nodes.

# Fields
- `shape ::PFEMDraw.AbstractShape`: what picks the nodes.
- `kind ::String`: the condition: `"temperature"` (`T` [K], held), `"convection"` (`h` [W/(m² K)], `Ta` [K]); the
  hydraulic and mechanical kinds as a case's (`get_group_kinds()`).
- `values ::Dict{String,Float64}`: the condition's values, by key.
- `boundary ::Bool`: the nodes picked among the boundary nodes only (a boundary condition, as a case's groups), or
  among all (a field prescribed inside the body, e.g. a temperature imposed everywhere).

# Examples
```julia
Group(Block([0, 10], [20, 10]), "temperature"; T=263.15)               # the top held at −10 °C
Group(Block([0, 0], [20, 10]), "temperature"; T=323.15, boundary=false)   # the whole block held at 50 °C
```
"""
struct Group
    shape    ::PFEMDraw.AbstractShape
    kind     ::String
    values   ::Dict{String,Float64}
    boundary ::Bool
end
function Group(shape::PFEMDraw.AbstractShape, kind::AbstractString; boundary::Bool=true, values...)
    return Group(shape, String(kind), Dict{String,Float64}(String(k) => Float64(v) for (k, v) ∈ values), boundary)
end

# the vertices a group picks (among the boundary ones `bnd`, unless the group is not a boundary condition) at their
# initial positions `X`
function group_vertices(g::Group, X, bnd, tol)
    g.boundary && return PFEMDraw.group_members(g.shape, X, bnd; tol)
    return PFEMDraw.group_members(g.shape, X; tol)
end

# a value given per zone (a number: every zone; a `Dict`: by zone name; a vector: in the zones' order) as a vector in
# the zones' order (one value when there are no zones: the whole body is one zone)
function zone_values(v, zones::AbstractVector{Zone}, what::AbstractString)
    nz = max(length(zones), 1)
    v isa Real && return fill(Float64(v), nz)
    if v isa AbstractDict
        isempty(zones) && throw(ArgumentError("$what: values by zone name, but there are no zones"))
        for k ∈ keys(v)
            any(z -> z.name == k, zones) || throw(ArgumentError("$what: no zone named \"$k\""))
        end
        missing = [z.name for z ∈ zones if !haskey(v, z.name)]
        isempty(missing) || throw(ArgumentError("$what: no value for the zone(s) $(join(missing, ", "))"))
        return Float64[v[z.name] for z ∈ zones]
    end
    length(v) == nz || throw(ArgumentError("$what: $(length(v)) values for $nz zone(s)"))
    return Float64.(collect(v))
end

# the zone of a point: the last containing it, else the first (as a case's points); 1 without zones
function zone_index(zones::AbstractVector{Zone}, x)
    isempty(zones) && return 1
    return max(PFEMDraw.zone_at(zones, (x[1], x[2])), 1)
end

"""
    Thermal(; Cs, κs, n=0.0, deforming=false, ρl=1000.0, cl=4200.0, κl=0.6, ρc=917.0, cc=2060.0, κc=2.2, Lf=3.34e5,
            sfcc=NoFreezing(), groups=Group[])

The temperature's physics, as a description (plain data): the constants of the grains by zone, those of the water and
the ice, the freezing curve and the thermal boundary conditions. Evaluated on a body's mesh by `thermal_points`.

# Fields
- `n ::Any`: the porosity by zone (a number, a `Dict` by zone name, or a vector in the zones' order); with
  `deforming`, the initial porosity `n₀`, the porosity then `n = 1 − (1 − n₀)/J` (incompressible grains, clamped to
  [0, 1)).
- `deforming ::Bool`: whether the porosity follows the volume change.
- `Cs ::Any`: the grains' heat capacity per unit volume of grains, `ρ_s c_s` [J/(m³ K)], by zone.
- `κs ::Any`: the grains' conductivity [W/(m K)], by zone.
- `ρl`, `cl`, `κl`: the liquid water's density [kg/m³], specific heat [J/(kg K)] and conductivity [W/(m K)].
- `ρc`, `cc`, `κc`: the ice's.
- `Lf ::Float64`: the latent heat of fusion [J/kg].
- `sfcc ::S`: the freezing curve (`AbstractSFCC`).
- `groups ::Vector{Group}`: held temperatures (`"temperature"`, `T`) and convective boundaries (`"convection"`, `h`,
  `Ta`), a later group winning; the other boundaries insulated.

The water and ice defaults are Yu et al.'s (2024) Table 1 (examples 3–6).

See also `ThermalPoints`, `ThermoMechanics`, `Physics`.
"""
struct Thermal{S<:AbstractSFCC}
    n         ::Any
    deforming ::Bool
    Cs        ::Any
    κs        ::Any
    ρl        ::Float64
    cl        ::Float64
    κl        ::Float64
    ρc        ::Float64
    cc        ::Float64
    κc        ::Float64
    Lf        ::Float64
    sfcc      ::S
    groups    ::Vector{Group}
end
function Thermal(; Cs, κs, n=0.0, deforming::Bool=false, ρl::Real=1000.0, cl::Real=4200.0, κl::Real=0.6,
                 ρc::Real=917.0, cc::Real=2060.0, κc::Real=2.2, Lf::Real=3.34e5, sfcc::AbstractSFCC=NoFreezing(),
                 groups=Group[])
    for g ∈ groups
        g.kind ∈ thermal_group_kinds() || throw(ArgumentError("Thermal: a group of kind \"$(g.kind)\" is not thermal ($(join(thermal_group_kinds(), ", ")))"))
    end
    return Thermal(n, deforming, Cs, κs, Float64(ρl), Float64(cl), Float64(κl), Float64(ρc), Float64(cc), Float64(κc),
                   Float64(Lf), sfcc, collect(Group, groups))
end

"""
    ThermoMechanics(; β=0.0, dc=0.0, dφ=0.0, ηc=0.0, χ=0.0)

The coupling of the temperature and the mechanics, by zone: the skeleton's linear thermal expansivity `β` [1/K] (Yu et
al. 2024, Eq 29), the ice cementation's largest added cohesion `dc` [Pa] and friction angle `dφ` [rad] and its shape
factor `ηc` (Eqs 34, 36), and the share `χ` of the plastic work turned into heat (Taylor–Quinney; Yu et al. 2025).
Each a number, a `Dict` by zone name or a vector in the zones' order; `χ` one number.
"""
struct ThermoMechanics
    β  ::Any
    dc ::Any
    dφ ::Any
    ηc ::Any
    χ  ::Float64
end
function ThermoMechanics(; β=0.0, dc=0.0, dφ=0.0, ηc=0.0, χ::Real=0.0)
    return ThermoMechanics(β, dc, dφ, ηc, Float64(χ))
end

"""
    Hydraulic(; n, k, deforming=false, kJ=0, Kw=2.2e9, ρw=1000.0, retention=Saturated(), sides=String[], groups=Group[])

The pore water's physics, as a description (plain data): the porosity and the conductivity by zone, the water's
compressibility and density, the retention, and the drained boundaries. Evaluated on a body's mesh by
`hydraulic_points`.

# Fields
- `n ::Any`: the porosity by zone (a number, a `Dict` by zone name, or a vector in the zones' order); with
  `deforming`, the initial porosity `n₀`, the porosity then `n = 1 − (1 − n₀)/J` (incompressible grains, clamped).
- `deforming ::Bool`: whether the porosity follows the volume change.
- `k ::Any`: the hydraulic conductivity [m/s] by zone; times `J^kJ` (`kJ = 2`: Tang et al.'s `k ∝ λ²` in one
  dimension, large strain).
- `kJ ::Int`: the conductivity's exponent of `J` (0: constant).
- `Kw ::Float64`: the water's bulk modulus [Pa] (`Inf`: incompressible).
- `ρw ::Float64`: the water's density [kg/m³].
- `retention ::R`: the soil–water retention (`retention.jl`), `Saturated()` by default.
- `sides ::Vector{String}`: the domain's drained sides (`"left"`, `"right"`, `"bottom"`, `"top"`), the pore pressure
  held at zero there; every vertex on them (`Physics`'s `L`).
- `groups ::Vector{Group}`: drained boundaries (`"drained"`, held at zero) and held pressures (`"pressure"`, `p`
  [Pa]), a later group winning.

See also `HydraulicPoints`, `Physics`.
"""
struct Hydraulic{R<:Retention}
    n         ::Any
    deforming ::Bool
    k         ::Any
    kJ        ::Int
    Kw        ::Float64
    ρw        ::Float64
    retention ::R
    sides     ::Vector{String}
    groups    ::Vector{Group}
end
function Hydraulic(; n, k, deforming::Bool=false, kJ::Integer=0, Kw::Real=2.2e9, ρw::Real=1000.0,
                   retention::Retention=Saturated(), sides=String[], groups=Group[])
    for g ∈ groups
        g.kind ∈ hydraulic_group_kinds() || throw(ArgumentError("Hydraulic: a group of kind \"$(g.kind)\" is not hydraulic ($(join(hydraulic_group_kinds(), ", ")))"))
    end
    for sd ∈ sides
        sd ∈ ("left", "right", "bottom", "top") || throw(ArgumentError("Hydraulic: no side \"$sd\" (left, right, bottom, top)"))
    end
    return Hydraulic(n, deforming, k, Int(kJ), Float64(Kw), Float64(ρw), retention, collect(String, sides), collect(Group, groups))
end

"""
    Physics(; zones=Zone[], L=Float64[], tol=1e-9, thermal=nothing, hydraulic=nothing, thermomechanics=nothing)

What a body is made of and its boundary conditions, by part (one per field: `thermal` for the temperature,
`hydraulic` for the pore pressure) and by coupling (`thermomechanics`), as descriptions (plain data). The values given
by zone refer to `zones` (shapes, in order: a point belongs to the last zone containing it, else to the first), found
at each point's initial position.

# Fields
- `zones ::Vector{Zone}`: where the values by zone apply (none: the whole body one zone).
- `L ::Vector{Float64}`: the domain's size [m], its lower corner at the origin, where its sides are (none: no side).
- `tol ::Float64`: the geometric tolerance [m] of the groups (`group_members`) and the sides.
- `thermal ::Union{Thermal,Nothing}`: the temperature's part.
- `hydraulic ::Union{Hydraulic,Nothing}`: the pore pressure's part.
- `thermomechanics ::Union{ThermoMechanics,Nothing}`: the coupling of the temperature and the mechanics.
"""
struct Physics
    zones           ::Vector{Zone}
    L               ::Vector{Float64}
    tol             ::Float64
    thermal         ::Union{Thermal,Nothing}
    hydraulic       ::Union{Hydraulic,Nothing}
    thermomechanics ::Union{ThermoMechanics,Nothing}
end
function Physics(; zones=Zone[], L=Float64[], tol::Real=1.0e-9, thermal=nothing, hydraulic=nothing, thermomechanics=nothing)
    if hydraulic !== nothing && !isempty(hydraulic.sides) && length(L) != 2
        throw(ArgumentError("Physics: drained sides need the domain's size L"))
    end
    return Physics(collect(Zone, zones), Float64.(collect(L)), Float64(tol), thermal, hydraulic, thermomechanics)
end

# the nodes' initial positions (`x − u`; the current ones without `u`) and the zone of each quadrature point there
function initial_zones(P::Physics, mesh::TriMesh, u)
    geo = Geometry(mesh)
    X   = u === nothing ? mesh.x : [mesh.x[i] - u[i] for i ∈ eachindex(mesh.x)]
    e2n = mesh.e2n
    NN, NQ = size(e2n, 1), size(geo.dΩ, 1)
    Xq  = [sum(geo.N[q][a] * X[e2n[a, e]] for a ∈ 1:NN) for q ∈ 1:NQ, e ∈ axes(e2n, 2)]
    return X, [zone_index(P.zones, x) for x ∈ Xq]
end

# the porosity at the quadrature points (zones `zq`): its values by zone, or, `deforming`, 1 − (1 − n₀)/J, clamped
function porosity(n, deforming::Bool, P::Physics, zq, J, what)
    n0 = zone_values(n, P.zones, "$what n")
    deforming || return [n0[z] for z ∈ zq]
    J === nothing && throw(ArgumentError("$what: a deforming porosity needs the body's J"))
    return [clamp(1 - (1 - n0[zq[i]]) / J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(zq)]
end

"""
    thermal_points(P, mesh; u=nothing, J=nothing) -> ThermalPoints

The temperature's physics `P.thermal` (with `P.thermomechanics`) evaluated on `mesh`: each quadrature point's zone
values found at its initial position (`x − u`, the nodes' displacement `u`; the current one without), the porosity
from `J` when `deforming`, the held vertices and convective edges from the groups at the vertices' initial positions.
`thermal_points(P, B)` evaluates it on a body.
"""
function thermal_points(P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing) where {T2}
    th = P.thermal
    th === nothing && throw(ArgumentError("thermal_points: the physics has no thermal part"))
    tm = something(P.thermomechanics, ThermoMechanics())
    X, zq = initial_zones(P, mesh, u)
    nv  = mesh.nv
    e2n = mesh.e2n
    at(v, what) = (vals = zone_values(v, P.zones, what); [vals[z] for z ∈ zq])
    n   = porosity(th.n, th.deforming, P, zq, J, "Thermal")
    held, Tb = falses(nv), zeros(nv)
    conv = Dict{Int,NTuple{2,Float64}}()
    if !isempty(th.groups)
        bnd = PFEMDraw.boundary_vertices(e2n[1:3, :], nv)
        for g ∈ th.groups, k ∈ group_vertices(g, X[1:nv], bnd, P.tol)
            if g.kind == "temperature"
                held[k], Tb[k] = true, g.values["T"]
            else
                conv[k] = (g.values["h"], g.values["Ta"])
            end
        end
    end
    edges = [(a, b) for (a, b) ∈ boundary_edges(mesh) if haskey(conv, a) && haskey(conv, b)]
    return ThermalPoints(n, at(th.Cs, "Thermal Cs"), at(th.κs, "Thermal κs"), th.ρl, th.cl, th.κl, th.ρc, th.cc, th.κc,
                         th.Lf, th.sfcc, collect(held), Tb, edges, [conv[a][1] for (a, _) ∈ edges],
                         [conv[a][2] for (a, _) ∈ edges], at(tm.β, "ThermoMechanics β"), at(tm.dc, "ThermoMechanics dc"),
                         at(tm.dφ, "ThermoMechanics dφ"), at(tm.ηc, "ThermoMechanics ηc"), tm.χ)
end
function thermal_points(P::Physics, B::Body)
    return thermal_points(P, B.mesh; B.u, B.J)
end

# the drivers given the physics instead of its points: evaluated on the rigid mesh (`heat!`) or the body (`relax!`)
function heat!(T::Vector{T2}, mesh::TriMesh{T2}, P::Physics; options...) where {T2}
    return heat!(T, mesh, thermal_points(P, mesh); options...)
end

"""
    hydraulic_points(P, mesh; u=nothing, J=nothing) -> HydraulicPoints

The pore water's physics `P.hydraulic` evaluated on `mesh`: each quadrature point's porosity and conductivity from its
zone at its initial position (`x − u`), the porosity from `J` when `deforming`, the conductivity times `J^kJ`; the
drained vertices those on the drained sides and those the groups pick, at the vertices' initial positions.
`hydraulic_points(P, B)` evaluates it on a body.
"""
function hydraulic_points(P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing) where {T2}
    hy = P.hydraulic
    hy === nothing && throw(ArgumentError("hydraulic_points: the physics has no hydraulic part"))
    X, zq = initial_zones(P, mesh, u)
    nv  = mesh.nv
    n   = porosity(hy.n, hy.deforming, P, zq, J, "Hydraulic")
    kz  = zone_values(hy.k, P.zones, "Hydraulic k")
    k   = [kz[z] for z ∈ zq]
    if hy.kJ != 0
        J === nothing && throw(ArgumentError("Hydraulic: a conductivity following J needs the body's J"))
        k .*= J .^ hy.kJ
    end
    dr  = isempty(hy.sides) ? falses(nv) : [on_sides(X[i], hy.sides, P.L, P.tol) for i ∈ 1:nv]
    hp  = zeros(T2, nv)
    if !isempty(hy.groups)
        bnd = PFEMDraw.boundary_vertices(mesh.e2n[1:3, :], nv)
        for g ∈ hy.groups, i ∈ group_vertices(g, X[1:nv], bnd, P.tol)   # in order: a later group wins
            dr[i], hp[i] = true, g.kind == "drained" ? zero(T2) : T2(g.values["p"])
        end
    end
    return HydraulicPoints{T2}(n, k, hy.Kw, hy.ρw, collect(Bool, dr), hy.retention; held=hp)
end
function hydraulic_points(P::Physics, B::Body)
    return hydraulic_points(P, B.mesh; B.u, B.J)
end

# the drivers given the physics instead of its points
function darcy!(pw::Vector{T2}, mesh::TriMesh{T2}, P::Physics; options...) where {T2}
    return darcy!(pw, mesh, hydraulic_points(P, mesh); options...)
end
function thermo_flow!(T::Vector{T2}, pw::Vector{T2}, mesh::TriMesh{T2}, P::Physics; options...) where {T2}
    return thermo_flow!(T, pw, mesh, thermal_points(P, mesh), hydraulic_points(P, mesh); options...)
end
