export Group, Physics, Mechanics, Thermal, ThermoMechanics, ThermoHydraulic, Hydraulic, thermal_points, hydraulic_points, get_group_kinds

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
- `name ::String`: the group's name, for messages (a case's group's; empty by default).

# Throws
- `ArgumentError`: a kind not in `get_group_kinds()`, or a kind's values missing (`get_group_values`: a `temperature`
  without `T`, a `head` without `hw`, …).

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
    name     ::String
end
function Group(shape::PFEMDraw.AbstractShape, kind::AbstractString; boundary::Bool=true, name::AbstractString="", values...)
    kind ∈ get_group_kinds() || throw(ArgumentError("group \"$name\": kind \"$kind\" is not one of $(get_group_kinds())"))
    vals = Dict{String,Float64}(String(k) => Float64(v) for (k, v) ∈ values)
    msg  = missing_group_values(name, kind, vals)
    isnothing(msg) || throw(ArgumentError(msg))
    return Group(shape, String(kind), vals, boundary, String(name))
end

"""
    get_group_kinds() -> Vector{String}

The kinds a group of picked nodes may be, in the order offered, the sides' kinds: `free` (nothing held), `roller` (one
component held: which one from how the group's nodes lie, `case_groups`) and `fixed` (both); then `displacement`: the
components the group's values give (`ux`, `uz` [m], the group's settings, `case.settings.group_values`) held at those
values at full load, `load!` applying them in proportion to the load (a blank one is free); `force`: a dead load, the
force `fx`, `fz` [N/m, per unit thickness] (the group's values) on the group at full load, shared equally by its nodes
(`node_force`), applied likewise; it holds nothing, so its nodes keep what the sides give them; `traction`: a
distributed dead load `tx`, `tz` [Pa] on the group's boundary edges, as consistent nodal forces (`node_force`), holding
nothing either; `drained` (saturated cases, `hydraulic.status`): its nodes' pore pressure held at zero (`Hydraulic`); `pressure`
likewise, held at its value `p` [Pa] (shown in kPa); `head`, an inflow from free water whose surface is at the height
`hw` [m]: its nodes below it held at the hydrostatic `ρw G (hw − z)` (z their current height), those above it left
free (no flux); `seepage`, a seepage face: its nodes held at zero where saturated (`pw ≥ 0` at the step's start),
free (no flux) where not (Hidano et al. 2024, §5.3: their free surface, impermeable while unsaturated); for all four the skeleton's
conditions left to the sides. A stage's `load` (`LoadHistory`) scales the held values `p` and `hw` over its time, as
the forces. A group replaces what the
sides give its nodes (`node_fixed`), so a `free` group releases nodes on a held side. Thermal kinds (`Thermal`):
`temperature`, the group's nodes held at the temperature `T` [K], and `convection`, the boundary edges between the
group's nodes exchanging heat with the ambient temperature `Ta` [K] through the coefficient `h` [W/(m² K)] (Yu et al.
2024, Eq 24); they hold no displacement and leave the sides' and other groups' conditions as they are.
"""
function get_group_kinds()
    return ["free", "roller", "fixed", "displacement", "force", "traction", "drained", "pressure", "head", "seepage", "temperature",
            "convection"]
end

# the group kinds that hold or load the skeleton (`Mechanics`)
function mechanical_group_kinds()
    return ("free", "roller", "fixed", "displacement", "force", "traction")
end
# the group kinds that are thermal boundary conditions only (`Thermal`), not mechanical (`Mechanics`)
function thermal_group_kinds()
    return ("temperature", "convection")
end
# the group kinds that are hydraulic boundary conditions (`Hydraulic`)
function hydraulic_group_kinds()
    return ("drained", "pressure", "head", "seepage")
end
function load_group_kinds()
    return ("force", "traction")
end

# the values each group kind needs: `any` of the keys (a component each, one at least) or `all` of them
function get_group_values()
    return (; displacement=(; keys=("ux", "uz"), need=:any), force=(; keys=("fx", "fz"), need=:any),
            traction=(; keys=("tx", "tz"), need=:any), temperature=(; keys=("T",), need=:all),
            pressure=(; keys=("p",), need=:all), head=(; keys=("hw",), need=:all), convection=(; keys=("h", "Ta"), need=:all))
end

# what a group of `kind` with the values `vals` lacks, as a message, or nothing
function missing_group_values(name, kind, vals)
    table = get_group_values()
    haskey(table, Symbol(kind)) || return nothing
    t   = table[Symbol(kind)]
    has = [haskey(vals, k) for k ∈ t.keys]
    (t.need == :any ? any(has) : all(has)) && return nothing
    what = t.need == :any ? "a value for $(join(t.keys, " or "))$(length(t.keys) > 1 ? " (or both)" : "")" :
                            join(t.keys, " and ")
    return "group \"$name\": a $kind group needs $what"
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

# a value given by zone, checked when a part is made (its zones are matched later, `zone_values`): a number, a `Dict`
# of numbers by zone name, or a vector of numbers in the zones' order
function by_zone(v, what::AbstractString)
    v isa Real && return v
    v isa AbstractDict && all(k -> k isa AbstractString, keys(v)) && all(x -> x isa Real, values(v)) && return v
    v isa AbstractVector && all(x -> x isa Real, v) && return v
    throw(ArgumentError("$what: a number, a Dict of numbers by zone name or a vector of numbers in the zones' order, not $(repr(v))"))
end
# a constitutive model given by zone, likewise
function models_by_zone(v)
    v isa AbstractConstitutiveModel && return v
    v isa AbstractDict && all(k -> k isa AbstractString, keys(v)) && all(x -> x isa AbstractConstitutiveModel, values(v)) && return v
    v isa AbstractVector && all(x -> x isa AbstractConstitutiveModel, v) && return v
    throw(ArgumentError("Mechanics model: a model, a Dict of models by zone name or a vector of models, not $(repr(v))"))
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
    return Thermal(by_zone(n, "Thermal n"), deforming, by_zone(Cs, "Thermal Cs"), by_zone(κs, "Thermal κs"), Float64(ρl), Float64(cl), Float64(κl), Float64(ρc), Float64(cc), Float64(κc),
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
    return ThermoMechanics(by_zone(β, "ThermoMechanics β"), by_zone(dc, "ThermoMechanics dc"), by_zone(dφ, "ThermoMechanics dφ"),
                           by_zone(ηc, "ThermoMechanics ηc"), Float64(χ))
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
- `groups ::Vector{Group}`: drained boundaries (`"drained"`, held at zero), held pressures (`"pressure"`, `p` [Pa]),
  inflows from free water (`"head"`, its surface `hw` [m]) and seepage faces (`"seepage"`), a later group winning
  (`get_group_kinds`).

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
    return Hydraulic(by_zone(n, "Hydraulic n"), deforming, by_zone(k, "Hydraulic k"), Int(kJ), Float64(Kw), Float64(ρw), retention, collect(String, sides), collect(Group, groups))
end

"""
    ThermoHydraulic(; impedance=0.0)

The coupling of the temperature and the pore water: the ice's impedance `Ω` on the conductivity
(`ice_conductivity`, Yu et al. 2024), 0 by default (none).
"""
struct ThermoHydraulic
    impedance ::Float64
end
function ThermoHydraulic(; impedance::Real=0.0)
    return ThermoHydraulic(Float64(impedance))
end

"""
    Mechanics(; model, ρ, law=HenckySolid(), sides=Sides(), groups=Group[])

The skeleton's physics, as a description (plain data): the constitutive model and the density by zone, the elastic
law, the domain's sides and the groups of nodes holding or loading it. A body is built from it (`Body(D, P)`, `Body(mesh, P)`).

# Fields
- `model ::Any`: the constitutive model (`VonMises`, `DruckerPrager`, `CappedDruckerPrager`), one for every zone, or
  by zone (a `Dict` by zone name, or a vector in the zones' order).
- `ρ ::Any`: the density [kg/m³] by zone (the mixture's when saturated).
- `law ::AbstractElasticLaw`: `HenckySolid()` (finite strain) or `HypoelasticSolid()`.
- `sides ::Sides`: the domain's sides.
- `groups ::Vector{Group}`: the mechanical groups (`mechanical_group_kinds`): `free`, `roller`, `fixed`,
  `displacement` (`ux`, `uz`), `force` (`fx`, `fz`), `traction` (`tx`, `tz`).
"""
struct Mechanics
    model  ::Any
    ρ      ::Any
    law    ::AbstractElasticLaw
    sides  ::Sides
    groups ::Vector{Group}
end
function Mechanics(; model, ρ, law::AbstractElasticLaw=HenckySolid(), sides::Sides=Sides(), groups=Group[])
    for g ∈ groups
        g.kind ∈ mechanical_group_kinds() || throw(ArgumentError("Mechanics: a group of kind \"$(g.kind)\" is not mechanical ($(join(mechanical_group_kinds(), ", ")))"))
    end
    return Mechanics(models_by_zone(model), by_zone(ρ, "Mechanics ρ"), law, sides, collect(Group, groups))
end

# the models by zone, in the zones' order
function zone_models(v, zones::AbstractVector{Zone})
    nz = max(length(zones), 1)
    v isa AbstractConstitutiveModel && return fill(v, nz)
    if v isa AbstractDict
        missing = [z.name for z ∈ zones if !haskey(v, z.name)]
        isempty(missing) || throw(ArgumentError("Mechanics model: no model for the zone(s) $(join(missing, ", "))"))
        return [v[z.name] for z ∈ zones]
    end
    length(v) == nz || throw(ArgumentError("Mechanics model: $(length(v)) models for $nz zone(s)"))
    return collect(v)
end

"""
    body_groups(groups, xv, tri, tol) -> (; member, held, shift, force, traction)

The mechanical groups (`Mechanics`'s) on the particles (vertices `xv` of the triangles `tri`, 3 × triangles), as `Body`
takes them: `member`, each particle's groups as bits (group `g`: bit `g`), picked among the boundary vertices
(`group_vertices`); `held`, the components each group holds; `shift`, the displacement [m] each holds them at, at full
load (zero but for a `displacement` group); `force`, the force [N/m] on each at full load (zero but for a `force`
group), or its traction [Pa] (a `traction` group, flagged in `traction`). A `free` group holds nothing, a `fixed` one
both components, a `displacement` one those it has a value for (`ux`, `uz`). A `roller` group slides along the
direction its nodes spread over most: wider in x than in z, z is held; otherwise x is (a stated choice).

# Throws
- `ArgumentError`: a roller group with fewer than two nodes (no direction: use `fixed`), more than 64 (a group's
  missing values are refused when it is made, `Group`).
"""
function body_groups(groups::AbstractVector{Group}, xv, tri, tol)
    mech     = [g for g ∈ groups if g.kind ∈ mechanical_group_kinds()]
    length(mech) ≤ 64 || throw(ArgumentError("at most 64 groups of nodes, got $(length(mech))"))
    member   = zeros(UInt64, length(xv))
    held     = SVector{2,Bool}[]
    shift    = SVector{2,Float64}[]
    force    = SVector{2,Float64}[]
    traction = Bool[]
    bnd      = PFEMDraw.boundary_vertices(tri, length(xv))
    for (j, g) ∈ enumerate(mech)
        kind = g.kind
        ks   = group_vertices(g, xv, bnd, tol)
        h = kind ∈ ("free", "force", "traction") ? SVector(false, false) : SVector(true, true)
        s = SVector(0.0, 0.0)
        f = SVector(0.0, 0.0)
        if kind ∈ load_group_kinds()                         # a dead load: nothing held, the sides' kept
            a, b = kind == "force" ? ("fx", "fz") : ("tx", "tz")
            f = SVector(get(g.values, a, 0.0), get(g.values, b, 0.0))
        end
        if kind == "displacement"
            ux, uz = get(g.values, "ux", nothing), get(g.values, "uz", nothing)
            h = SVector(!isnothing(ux), !isnothing(uz))
            s = SVector(something(ux, 0.0), something(uz, 0.0))
        end
        if kind == "roller"
            length(ks) ≥ 2 || throw(ArgumentError("group \"$(g.name)\": a roller needs at least two nodes to slide along; " *
                                                  "it has $(length(ks)) (use fixed)"))
            dx = maximum(k -> xv[k][1], ks) - minimum(k -> xv[k][1], ks)
            dz = maximum(k -> xv[k][2], ks) - minimum(k -> xv[k][2], ks)
            h = dx ≥ dz ? SVector(false, true) : SVector(true, false)
        end
        push!(held, h)
        push!(shift, s)
        push!(force, f)
        push!(traction, kind == "traction")
        for k ∈ ks
            member[k] |= one(UInt64) << (j - 1)
        end
    end
    return (; member, held, shift, force, traction)
end

"""
    Physics(; zones=Zone[], L=Float64[], tol=1e-9, G=9.81, mechanics=nothing, thermal=nothing, hydraulic=nothing,
              thermomechanics=nothing, thermohydraulic=nothing)

What a body is made of and its boundary conditions, by part (one per field: `mechanics` for the displacement,
`thermal` for the temperature, `hydraulic` for the pore pressure) and by coupling (`thermomechanics`,
`thermohydraulic`), as descriptions (plain data), under the gravity `G`. The values given by zone refer to `zones` (shapes, in order: a point belongs to the last zone containing it, else to the first), found
at each point's initial position.

# Fields
- `zones ::Vector{Zone}`: where the values by zone apply (none: the whole body one zone).
- `L ::Vector{Float64}`: the domain's size [m], its lower corner at the origin, where its sides are (none: no side).
- `tol ::Float64`: the geometric tolerance [m] of the groups (`group_members`) and the sides.
- `G ::Float64`: the gravity [m/s²], downwards along z.
- `mechanics ::Union{Mechanics,Nothing}`: the displacement's part.
- `thermal ::Union{Thermal,Nothing}`: the temperature's part.
- `hydraulic ::Union{Hydraulic,Nothing}`: the pore pressure's part.
- `thermomechanics ::Union{ThermoMechanics,Nothing}`: the coupling of the temperature and the mechanics.
- `thermohydraulic ::Union{ThermoHydraulic,Nothing}`: the coupling of the temperature and the pore water.
"""
struct Physics
    zones           ::Vector{Zone}
    L               ::Vector{Float64}
    tol             ::Float64
    G               ::Float64
    mechanics       ::Union{Mechanics,Nothing}
    thermal         ::Union{Thermal,Nothing}
    hydraulic       ::Union{Hydraulic,Nothing}
    thermomechanics ::Union{ThermoMechanics,Nothing}
    thermohydraulic ::Union{ThermoHydraulic,Nothing}
end
function Physics(; zones=Zone[], L=Float64[], tol::Real=1.0e-9, G::Real=9.81, mechanics=nothing, thermal=nothing,
                 hydraulic=nothing, thermomechanics=nothing, thermohydraulic=nothing)
    if hydraulic !== nothing && !isempty(hydraulic.sides) && length(L) != 2
        throw(ArgumentError("Physics: drained sides need the domain's size L"))
    end
    return Physics(collect(Zone, zones), Float64.(collect(L)), Float64(tol), Float64(G), mechanics, thermal, hydraulic,
                   thermomechanics, thermohydraulic)
end

# the nodes' initial positions (`x − u`; the current ones without `u`) and the zone of each quadrature point there
function initial_zones(P::Physics, mesh::TriMesh, u)
    geo = FiniteElements(mesh)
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

"""
    hydraulic_points(P, mesh; u=nothing, J=nothing, pw=nothing, f=1) -> HydraulicPoints

The pore water's physics `P.hydraulic` evaluated on `mesh`: each quadrature point's porosity and conductivity from its
zone at its initial position (`x − u`), the porosity from `J` when `deforming`, the conductivity times `J^kJ`; the
held vertices those on the drained sides and those the groups pick, at the vertices' initial positions, in order (a
later group winning): `drained` at zero, `pressure` at `f p`, `head` at `ρw G (f hw − z)` below the water's surface
(`z` the vertex's current height; above it, not held), `seepage` at zero where `pw ≥ 0` (the pore pressure at the
step's start, needed then). `f` is the stage's load factor (`LoadHistory`; 1 without). `hydraulic_points(P, B; f)`
evaluates it on a body, its pore pressure `B.pw`.
"""
function hydraulic_points(P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing, pw=nothing, f::Real=1) where {T2}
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
            if g.kind == "drained"
                dr[i], hp[i] = true, zero(T2)
            elseif g.kind == "pressure"
                dr[i], hp[i] = true, T2(f * g.values["p"])
            elseif g.kind == "head"
                hw = f * g.values["hw"]
                hw > mesh.x[i][2] && ((dr[i], hp[i]) = (true, T2(hy.ρw * P.G * (hw - mesh.x[i][2]))))
            else                                                 # seepage: held at zero where saturated
                pw === nothing && throw(ArgumentError("hydraulic_points: a seepage face needs the pore pressure pw"))
                pw[i] ≥ 0 && ((dr[i], hp[i]) = (true, zero(T2)))
            end
        end
    end
    return HydraulicPoints{T2}(n, k, hy.Kw, hy.ρw, collect(Bool, dr), hy.retention; held=hp)
end
function hydraulic_points(P::Physics, B::Body; f::Real=1)
    return hydraulic_points(P, B.mesh; B.u, B.J, B.pw, f)
end

"""
    Body(mesh, P::Physics; spacing=nothing) -> Body

A body of the mesh `mesh` made of `P`'s mechanics: each quadrature point's model and density from its zone, the
elastic law, the sides and the groups of nodes (`body_groups`); `spacing`, the particles' (one per vertex, for the
remesh). Without mechanics (`P.mechanics === nothing`) the body is rigid: no model (`nothing` at every point), no
density, nothing held; a `Problem` then refuses a stage solving its displacement, and its temperature and pore
pressure are solved through it.
"""
function Body(mesh::TriMesh{T2}, P::Physics; spacing=nothing) where {T2}
    m = P.mechanics
    if m === nothing
        B = Body(mesh, nothing, zero(T2); spacing)
        B.physics = P
        return B
    end
    xq = FiniteElements(mesh).xq
    zq = [zone_index(P.zones, x) for x ∈ xq]
    models = zone_models(m.model, P.zones)
    ρz     = zone_values(m.ρ, P.zones, "Mechanics ρ")
    nv     = mesh.nv
    groups = isempty(m.groups) ? nothing : body_groups(m.groups, mesh.x[1:nv], mesh.e2n[1:3, :], P.tol)
    B = Body(mesh, [models[z] for z ∈ zq], [ρz[z] for z ∈ zq]; m.law, fixed=m.sides, spacing, groups)
    B.physics = P
    return B
end
