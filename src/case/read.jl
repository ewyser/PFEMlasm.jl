# A case read into PFEMlasm's descriptions: its options and zone values, its discretisation, its physics, its body.

# a group of nodes' kind (`""` when none is set) and its values: those its kind takes (`group_value_keys`; the window
# keeps a group's values when its kind changes, `check_case` warns of the others)
function group_kind(case::Case, g)
    return get(case.settings.groups, g.name, "")
end
function group_values(case::Case, g)
    keep = group_value_keys(group_kind(case, g))
    return Dict{String,Any}(k => v for (k, v) ∈ get(case.settings.group_values, g.name, Dict{String,Any}()) if k ∈ keep)
end

# the zone at the point `x` (its index; the first zone where none contains it)
function case_zone(case::Case, x)
    return max(PFEMDraw.zone_at(case, (x[1], x[2])), 1)
end

# the geometric tolerance: 1e-9 of the domain's size
function case_tol(case::Case)
    return 1.0e-9 * maximum(case.layout.L)
end

# the porosity at the quadrature points, from each point's zone (`zq`) and volume ratio `J`: 1 − (1 − n₀)/J, clamped
function case_porosity(case::Case, zq, J)
    return [clamp(1 - (1 - zone_value(case, zq[i], "n0")) / J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(J)]
end

"""
    case_option(case, key) -> value

An option (`"mesh.element"`, …) or a run setting (`"G"`) of the case: its value, else the catalog's default; a value
given read through its catalog field (`PFEMDraw.field_value`, as a period's, `period_option`).

# Throws
- `ArgumentError`: a value its field does not take (a menu's value not offered, `material.model = "MC"`; a number
  not a number or below its minimum). Until 2026-11-16 the raw value was returned, and the readers fell through to a
  default (`"MC"` read as `CappedDruckerPrager`, an unknown law as Hencky, an unknown freezing curve as none).
"""
function case_option(case::Case, key::AbstractString)
    cat = case_catalog()
    i   = findfirst(f -> f.key == key, cat.options)
    if isnothing(i)
        f = PFEMDraw.field(cat.run, key)
        x = get(case.settings.run, key, nothing)
    else
        f = cat.options[i]
        x = PFEMDraw.getoption(case.settings.options, PFEMDraw.key_path(key)...)
    end
    return isnothing(x) ? f.default : PFEMDraw.field_value(f, x)
end

# a zone property of zone `k`: the zone's value, else the case's default, else the catalog's; a value given read through
# its catalog field (`case_option`'s rule)
function zone_value(case::Case, k::Int, key::String)
    s = case.settings
    f = PFEMDraw.field(case_catalog().zone, key)
    v = get(get(s.zones, case.layout.zones[k].name, Dict{String,Any}()), key, nothing)
    isnothing(v) || return Float64(PFEMDraw.field_value(f, v))
    haskey(s.defaults, key) && return Float64(PFEMDraw.field_value(f, s.defaults[key]))
    return Float64(f.default)
end

# the case's element
function case_element(case::Case)
    return getfield(get_elements(), Symbol(case_option(case, "mesh.element")))
end

"""
    case_discretization(case, C=case_continuum(case)) -> Discretization

How the case's continuum `C` is discretized (`Discretization`). In space: its space's zones, its element
(`mesh.element`), and each zone's number of elements by the option `mesh.sizing`: `elements`, the zone value
`mesh.elements`; `h`, from one element size `mesh.h` (each zone's count from its area); the mixed formulation with
`solver.formulation = "mixed"` (on a P2+ element; on another, `check_case` reports it). In time, one entry per period
of `C` (each period's `steps`, `case_time_steps`). Meshing reads the space only: `case_mesh` and `zone_sizes` give it the case's space with no
physics and no time, so that a case whose physics is not complete yet (in the window) meshes.
"""
function case_discretization(case::Case, C::Continuum=case_continuum(case))
    el    = case_element(case)
    mixed = case_option(case, "solver.formulation") == "mixed" && has_pressure(el)
    steps = isempty(C.time.periods) ? nothing : [case_time_steps(case, p) for p ∈ case_periods(case)]
    if case_option(case, "mesh.sizing") == "h"
        return Discretization(C; element=el, h=Float64(case_option(case, "mesh.h")), mixed, steps)
    end
    N = [zone_value(case, k, "mesh.elements") for k ∈ eachindex(case.layout.zones)]
    return Discretization(C; element=el, elements=N, mixed, steps)
end

# the case's space with no physics: what meshing needs
function case_geometry(case::Case)
    return Continuum(case_space(case), Time(), Physics())
end

# each zone's element size, area and number of elements (`zone_sizes`), the case's
function zone_sizes(case::Case, p=PFEMDraw.partition(case; background=false))
    return zone_sizes(case_discretization(case, case_geometry(case)), p)
end

"""
    case_mesh(case) -> (xv, tri, zone, spacing)

The case's zones meshed (`triangulate_zones` of `case_discretization`): `xv` the vertices (the particles), `tri`
3 × elements, `zone` each element's zone, `spacing` each particle's.
"""
function case_mesh(case::Case)
    return triangulate_zones(case_discretization(case, case_geometry(case)))
end

"""
    case_groups(case, xv, tri) -> (; member, held, shift, force, traction)

The case's groups of nodes (`case.layout.groups`, their kinds in `case.settings.groups`, `get_group_kinds`) on the
particles (vertices `xv` of the triangles `tri`, 3 × triangles), as `Body` takes them: `member`, each particle's groups
as bits (group `g`: bit `g`), found among the boundary vertices as the window shows them
(`PFEMDraw.boundary_vertices`, `PFEMDraw.group_members`: a `Spot`'s nearest boundary vertex, a `Block`'s within
round-off, a `Polygon`'s inside): a node held inside the material is not a boundary condition, so a group never holds
one; `held`, the components each group holds; `shift`, the displacement [m] each holds them at, at full load (zero but
for a `displacement` group); `force`, the force [N/m] on each at full load (zero but for a `force` group), or its traction [Pa] (a `traction`
group, flagged in `traction`). The
particles keep their groups through every remesh:
a group follows the material. A group's nodes take its condition instead of their sides' (`node_fixed`).

A `free` group holds nothing, a `fixed` one both components, a `displacement` one those it has a value for (`ux`, `uz`). A `roller` group slides along the direction its nodes spread over most: wider in
x than in z (nodes on a horizontal surface), z is held; otherwise (a vertical one) x is. A node's two components are
held separately, so a roller slides along x or z only; a group along a slope takes the nearer one (a stated choice).

# Throws
- `ArgumentError`: when a group's kind is not one of `get_group_kinds()`, a roller group has fewer than two nodes
  (no direction: use `fixed`), a displacement group has neither `ux` nor `uz`, a force group neither `fx` nor `fz`, or
  there are more than 64 groups.
"""
function case_groups(case::Case, xv, tri)
    length(case.layout.groups) ≤ 64 || throw(ArgumentError("at most 64 groups of nodes, got $(length(case.layout.groups))"))
    C = case_continuum(case)
    m = C.physics.mechanics
    return body_groups(m === nothing ? GroupCondition[] : m.groups, C.space, xv, tri)
end

# each side's condition by name (`Mechanics`'s `sides`): the case's, else the catalog's default
function case_sides(case::Case)
    return Dict{String,String}(sd => get(case.settings.sides, sd, case_catalog().side) for sd ∈ get_side_names())
end

# a node's fixed components from the domain's sides it lies on (`Sides`): a roller side fixes the normal component, a
# fixed one both, a free one none
function case_fixity(case::Case)
    kind = case_sides(case)
    return Sides(case.layout.L; left=kind["left"], right=kind["right"], bottom=kind["bottom"], top=kind["top"],
                 tol=case_tol(case))
end

"""
    case_space(case) -> Space

The case's space: its layout's domain (`L`), zones and groups (their shapes; a group a boundary target), with the
case's geometric tolerance (`case_tol`).
"""
function case_space(case::Case)
    groups = [Group(g.name, g.shape) for g ∈ case.layout.groups]
    return Space(; L=case.layout.L, zones=case.layout.zones, groups, tol=case_tol(case))
end

"""
    case_continuum(case) -> Continuum

The case's continuum: its space (`case_space`) and its physics as a description (`Physics`, plain data) by zone: the
mechanics (`Mechanics`: each zone's model from `E`, `nu`, `c0`, `phi`, `psi`, `sigma_t` and `material.model`, its
density `rho0`, the mixture's `(1 − n0) rho0 + n0 rho_w` when saturated, the elastic law `material.law`, the sides
(`case_sides`) and the mechanical group conditions); with `thermal.status` the temperature's (`Thermal`: each zone's `n0`, the
porosity following the volume change, `rho_s`·`cs`, `kappa_s`; the freezing curve `thermal.sfcc`; the water's and
ice's constants `thermal.*`; the `temperature` and `convection` groups) and its coupling (`ThermoMechanics`: `beta_s`,
`dc_max`, `dphi_max`, `eta_c`, `thermal.chi`); with `hydraulic.status` the pore water's (`Hydraulic`: each zone's
`n0`, following the volume change, and `kw`; `hydraulic.Kw`, `hydraulic.rho_w`; the drained sides
`hydraulic.drained`, the `drained`, `pressure`, `head` and `seepage` groups). Its time: the initial temperature, each
zone's `T0`, with the thermal physics, and its periods (`case_periods`, `case_period`). Sides, groups and zones are found at each point's initial
position, `x − u` (the material's, as the case describes it): at the current one, a column that settled 1 cm had no
vertex left on its drained top, which then stopped draining after the first step.
"""
function case_continuum(case::Case)
    zones  = case.layout.zones
    isempty(zones) && throw(ArgumentError("no zone"))
    for g ∈ case.layout.groups
        kind = group_kind(case, g)
        kind ∈ get_group_kinds() || throw(ArgumentError("group \"$(g.name)\": kind \"$kind\" is not one of $(get_group_kinds())"))
    end
    byzone(key) = [zone_value(case, k, key) for k ∈ eachindex(zones)]
    groups(kinds) = [GroupCondition(g.name, kind; (Symbol(k) => v for (k, v) ∈ group_values(case, g))...)
                     for g ∈ case.layout.groups for kind ∈ (group_kind(case, g),) if kind ∈ kinds]
    on(key) = case_option(case, key) == "on"
    law   = case_option(case, "material.law") == "hypoelastic" ? HypoelasticSolid() : HenckySolid()
    kind  = case_option(case, "material.model")
    function model(k)
        K, G = get_elastic_moduli(zone_value(case, k, "E"), zone_value(case, k, "nu"))
        c = zone_value(case, k, "c0")
        kind == "VM" && return VonMises{Float64,2}(G, K, 0.0, c, c)
        φ = zone_value(case, k, "phi")
        kind == "DP" && return DruckerPrager{Float64,2}(G, K, 0.0, c, c, φ)
        return CappedDruckerPrager{Float64,2}(G, K, 0.0, c, c, φ, zone_value(case, k, "psi"), -zone_value(case, k, "sigma_t"))
    end
    ρw    = Float64(case_option(case, "hydraulic.rho_w"))
    function density(k)                                     # saturated: rho0 is the grains', the body's the mixture's
        on("hydraulic.status") || return zone_value(case, k, "rho0")
        n0 = zone_value(case, k, "n0")
        return (1 - n0) * zone_value(case, k, "rho0") + n0 * ρw
    end
    mechanics = on("mechanical.status") ?                     # off: a rigid body, no mechanics (what evolves follows)
        Mechanics(; model=[model(k) for k ∈ eachindex(zones)], ρ=[density(k) for k ∈ eachindex(zones)], law,
                  sides=case_sides(case), groups=groups(mechanical_group_kinds())) : nothing
    thermal, tm = nothing, nothing
    if on("thermal.status")
        opt(k) = Float64(case_option(case, "thermal.$k"))
        thermal = Thermal(; n=byzone("n0"), deforming=true, Cs=byzone("rho_s") .* byzone("cs"), κs=byzone("kappa_s"),
                          ρl=opt("rho_l"), cl=opt("cl"), κl=opt("kappa_l"), ρc=opt("rho_c"), cc=opt("cc"), κc=opt("kappa_c"),
                          Lf=opt("Lf"), sfcc=case_sfcc(case), groups=groups(thermal_group_kinds()))
        mechanics === nothing ||
            (tm = ThermoMechanics(; β=byzone("beta_s"), dc=byzone("dc_max"), dφ=byzone("dphi_max"), ηc=byzone("eta_c"), χ=opt("chi")))
    end
    hydraulic = nothing
    if on("hydraulic.status")
        hg = [GroupCondition(g.name, kind; (Symbol(k) => Float64(v) for (k, v) ∈ group_values(case, g))...)
              for g ∈ case.layout.groups for kind ∈ (group_kind(case, g),) if kind ∈ hydraulic_group_kinds()]
        hydraulic = Hydraulic(; n=byzone("n0"), deforming=true, k=byzone("kw"), Kw=Float64(case_option(case, "hydraulic.Kw")),
                              ρw, sides=String.(case_option(case, "hydraulic.drained")), groups=hg)
    end
    th = thermal !== nothing && hydraulic !== nothing ?
         ThermoHydraulic(; impedance=Float64(case_option(case, "hydraulic.impedance"))) : nothing
    physics = Physics(; G=Float64(case_option(case, "G")), mechanics, thermal, hydraulic, thermomechanics=tm,
                      thermohydraulic=th)
    initial = thermal === nothing ? Initial() : Initial(; T=byzone("T0"))
    periods = [case_period(case, p) for p ∈ case_periods(case)]
    return Continuum(case_space(case), Time(; initial, periods), physics)
end

"""
    case_body(case) -> Body

The case's body, its continuum discretized, `Body(case_discretization(case))`: its zones meshed with
its element, each quadrature point's material from its zone, the elastic law, the nodes fixed by the sides they lie on
and the particles pinned by its groups of nodes; with the thermal physics, each vertex's initial temperature from the
zones' `T0` (`initial_state!`).
"""
function case_body(case::Case)
    return Body(case_discretization(case))
end

# the case's freezing curve (`thermal.sfcc`)
function case_sfcc(case::Case)
    kind = case_option(case, "thermal.sfcc")
    opt(k) = Float64(case_option(case, "thermal.$k"))
    kind == "exponential" && return ExponentialSFCC(; Sres=opt("Sres"), Tf=opt("Tf"), M=opt("M"))
    kind == "vanGenuchten" && return VanGenuchtenSFCC(; λ=opt("lambda"), P0=opt("P0"), ρc=opt("rho_c"), Lf=opt("Lf"))
    return NoFreezing()
end

# the quadrature points' initial positions: the element's shape functions on its nodes' initial positions
function initial_points(B, geo::FiniteElements{T2,NN,NQ}, X) where {T2,NN,NQ}
    e2n = B.mesh.e2n
    return [sum(geo.N[q][a] * X[e2n[a, e]] for a ∈ 1:NN) for q ∈ 1:NQ, e ∈ axes(e2n, 2)]
end
