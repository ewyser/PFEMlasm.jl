# A case read into PFEMlasm's descriptions: its options and zone values, its discretisation, its physics, its discretum.

# a group of nodes' kind (`""` when none is set) and its values: those its kind takes (`condition_keys`; the window
# keeps a group's values when its kind changes, `check_case` warns of the others)
function group_kind(case::Case, g)
    return get(case.settings.groups, g.name, "")
end
function group_values(case::Case, g)
    keep = condition_keys(group_kind(case, g))
    return Dict{String,Any}(k => v for (k, v) ∈ get(case.settings.group_values, g.name, Dict{String,Any}()) if k ∈ keep)
end

"""
    group_condition(case, g) -> Pair

A group of the case's layout with its condition, `shape => what`: its shape the place (`Place`), its kind and values
(`group_kind`, `group_values`) the condition (an `AbstractCondition`; `condition`, through `get_condition_kinds`, the
one table of the case's strings). The group's name stays the case's: the window names what it picks. `head` (with `hw`) was renamed
`hydrostatic` (with `surface`) on 2026-11-16 and is refused with that message.

# Throws
- `ArgumentError`: an unknown kind, or a value its kind needs missing, the group named.
"""
function group_condition(case::Case, g)
    kind = group_kind(case, g)
    kind == "head" && throw(ArgumentError("group \"$(g.name)\": the kind head is now hydrostatic, its value hw now surface"))
    c = try
        condition(kind, group_values(case, g))
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("group \"$(g.name)\": $(err.msg)"))
    end
    return g.shape => c
end

# the geometric tolerance: 1e-9 of the domain's size
function case_tol(case::Case)
    return 1.0e-9 * maximum(case.layout.L)
end

"""
    case_option(case, key) -> value

An option (`"discretization.element"`, `"evolution.G"`, …) or a run setting of the case: its value, else the catalog's default; a value
given read through its catalog field (`PFEMDraw.field_value`, as a period's, `period_option`).

# Throws
- `ArgumentError`: a value its field does not take (a menu's value not offered, `material.mechanical.model = "MC"`; a number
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

"""
    set_option!(case, key, value) -> case

The case's option `key` (`"discretization.h"`, …: by part, `get_catalog`) set to `value`, in its settings, nested by
the key's parts as a case file holds it: what a script changes before a run (a finer mesh, no recording). Not checked
here: `check_case` and the readers read it through its catalog field (`case_option`).
"""
function set_option!(case::Case, key::AbstractString, value)
    PFEMDraw.setoption!(case.settings.options, PFEMDraw.key_path(key)..., value)
    return case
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
    return getfield(get_elements(), Symbol(case_option(case, "discretization.element")))
end

"""
    case_discretization_plan(case, C=case_continuum(case)) -> (; meshing, mixed)

How the case's continuum `C` is to be discretized in space, checked without meshing (`discretization_plan`;
`discretize(C, plan)` carries it out, `case_discretum`): its space's zones, its element (`discretization.element`), and each
zone's number of elements by the option `discretization.sizing`: `elements`, the zone value `discretization.elements`; `h`, from one
element size `discretization.h` (each zone's count from its area); the mixed formulation with `discretization.formulation = "mixed"` (on
a P2+ element; on another, `check_case` reports it). The steps in time are the sequence's (`case_sequence`). Meshing
reads the space only: `case_mesh` and `zone_sizes` give it the case's space with no material and no fields, so that
a case whose physics is not complete yet (in the window) meshes.
"""
function case_discretization_plan(case::Case, C::Continuum=case_continuum(case))
    el    = case_element(case)
    mixed = case_option(case, "discretization.formulation") == "mixed"   # checked by the plan (`check_mixed`)
    if case_option(case, "discretization.sizing") == "h"
        return discretization_plan(C; element=el, h=Float64(case_option(case, "discretization.h")), mixed)
    end
    N = [zone_value(case, k, "discretization.elements") for k ∈ eachindex(case.layout.zones)]
    return discretization_plan(C; element=el, elements=N, mixed)
end

# the case's space with no material and no fields: what meshing needs
function case_geometry(case::Case)
    return Continuum(; space=case_space(case))
end

# each zone's element size, area and number of elements (`zone_sizes`), the case's
function zone_sizes(case::Case, p=PFEMDraw.partition(case; background=false))
    C = case_geometry(case)
    return zone_sizes(C.space, case_discretization_plan(case, C).meshing, p)
end

"""
    case_mesh(case) -> (xv, tri, zone, spacing)

The case's zones meshed (`triangulate_zones` of `case_discretization_plan`): `xv` the vertices (the particles), `tri`
3 × elements, `zone` each element's zone, `spacing` each particle's.
"""
function case_mesh(case::Case)
    C = case_geometry(case)
    return triangulate_zones(C.space, case_discretization_plan(case, C).meshing)
end

"""
    case_groups(case, xv, tri) -> (; member, held, shift, force, traction)

The case's groups of nodes (`case.layout.groups`, their kinds in `case.settings.groups`, `get_group_kinds`) on the
particles (vertices `xv` of the triangles `tri`, 3 × triangles), as the discretum reads them (`mechanical_table`): `member`, each particle's mechanical
conditions as bits (the case's `j`-th mechanical condition: bit `j`; not its place's), its places (the groups' shapes) found among the boundary vertices as the window shows them
(`PFEMDraw.boundary_vertices`, `PFEMDraw.group_members`: a `Spot`'s nearest boundary vertex, a `Block`'s within
round-off, a `Polygon`'s inside): a node held inside the material is not a boundary condition, so a group never holds
one; `held`, the components each condition holds; `shift`, the displacement [m] each holds them at, at full load (zero but
for a `displacement` group); `force`, the force [N/m] on each at full load (zero but for a `force` group), or its traction [Pa] (a `traction`
group, flagged in `traction`): `vertex_table` of the case's mechanical conditions (`group_condition`). A
discretum's particles keep their places through every remesh (`D.particles.member`, `place_bits!`), the table
read on them again at each step: a group follows the material. A group's nodes take its condition instead of their walls' (`node_fixed`).

A `free` group holds nothing, a `fixed` one both components, a `displacement` one those it has a value for (`ux`, `uz`). A `roller` group slides along the direction its nodes spread over most: wider in
x than in z (nodes on a horizontal surface), z is held; otherwise (a vertical one) x is. A node's two components are
held separately, so a roller slides along x or z only; a group along a slope takes the nearer one (a stated choice).

# Throws
- `ArgumentError`: when a group's kind is not one of `get_group_kinds()` (`group_condition`), a roller group has fewer than two nodes
  (no direction: use `fixed`), a displacement group has neither `ux` nor `uz`, a force group neither `fx` nor `fz`, or
  there are more than 64 groups.
"""
function case_groups(case::Case, xv, tri)
    length(case.layout.groups) ≤ max_places() ||
        throw(ArgumentError("at most $(max_places()) groups of nodes, got $(length(case.layout.groups))"))
    return vertex_table(mechanical_on(case_conditions(case)), case_space(case), xv, tri)
end

# each side's wall by name (the `Conditions`' walls): the case's kind, else the catalog's default, as a
# `SideCondition` (`condition`); a kind that is not a side's refused (until 2026-11-17 a `MethodError`: `drained`)
function case_sides(case::Case)
    function side(sd)
        kind = get(case.settings.sides, sd, case_catalog().side)
        kind ∈ get_side_kinds() || throw(ArgumentError(side_kind_error(sd, kind)))
        return sd => condition(kind)
    end
    return Dict{String,SideCondition}(side(sd) for sd ∈ get_side_names())
end
function side_kind_error(sd, kind)
    return "side $sd: \"$kind\" is not a side's kind ($(join(get_side_kinds(), ", ")))" *
           (kind == "drained" ? "; a drained side is set under evolution.drained" : "")
end


"""
    case_space(case) -> Space

The case's space: its layout's domain (`L`) and zones, with the case's geometric tolerance (`case_tol`). Its groups are
places of its conditions (`case_conditions`).
"""
function case_space(case::Case)
    return Space(; L=case.layout.L, zones=case.layout.zones, tol=case_tol(case))
end

"""
    case_continuum(case) -> Continuum

The case's continuum, a body: its space (`case_space`), its material as a description (`Material`, plain data: the
skeleton by zone, `Skeleton`: the grains' density `material.rho_s`, the porosity `material.n0` following the volume change; its
mechanical part, the model from `material.mechanical.E`, `material.mechanical.nu`, `material.mechanical.c0`, `material.mechanical.phi`, `material.mechanical.psi`, `material.mechanical.sigma_t` and `material.mechanical.model`, the elastic law
`material.mechanical.law`; its thermal part, `material.thermal.cs`, `material.thermal.kappa_s`, `material.thermal.beta_s`, `material.thermal.chi`; its hydraulic part, `material.hydraulic.kw`; its freezing, the
curve `material.freezing.sfcc`, the ice cementation `material.freezing.dc_max`, `material.freezing.dphi_max`, `material.freezing.eta_c`, `material.freezing.impedance`; the water and ice,
`Water`, `Ice`: `material.water.*`, `material.ice.*`), every part read whatever the fields (a material describes itself); and its fields (`Fields`), those switched on (`case_unknowns`:
`fields.u`, `fields.T`, `fields.pw`), the temperature from each zone's `fields.T0`, the pore pressure
from zero. Its conditions are its evolution's (`case_conditions`, `case_evolution`).
"""
function case_continuum(case::Case)
    zones  = case.layout.zones
    isempty(zones) && throw(ArgumentError("no zone"))
    byzone(key) = [zone_value(case, k, key) for k ∈ eachindex(zones)]
    law   = case_option(case, "material.mechanical.law") == "hypoelastic" ? HypoelasticSolid() : HenckySolid()
    kind  = case_option(case, "material.mechanical.model")
    function model(k)
        K, G = get_elastic_moduli(zone_value(case, k, "material.mechanical.E"), zone_value(case, k, "material.mechanical.nu"))
        c = zone_value(case, k, "material.mechanical.c0")
        kind == "VM" && return VonMises{Float64,2}(G, K, 0.0, c, c)
        φ = zone_value(case, k, "material.mechanical.phi")
        kind == "DP" && return DruckerPrager{Float64,2}(G, K, 0.0, c, c, φ)
        return CappedDruckerPrager{Float64,2}(G, K, 0.0, c, c, φ, zone_value(case, k, "material.mechanical.psi"), -zone_value(case, k, "material.mechanical.sigma_t"))
    end
    opt(k) = Float64(case_option(case, k))
    skeleton = Skeleton(; ρs=byzone("material.rho_s"), n=byzone("material.n0"), deforming=true,
                        mechanical=MechanicalSkeleton(; model=[model(k) for k ∈ eachindex(zones)], law),
                        thermal=ThermalSkeleton(; cs=byzone("material.thermal.cs"), κs=byzone("material.thermal.kappa_s"), β=byzone("material.thermal.beta_s"),
                                                  χ=opt("material.thermal.chi")),
                        hydraulic=HydraulicSkeleton(; k=byzone("material.hydraulic.kw")),
                        freezing=Freezing(; curve=case_sfcc(case), dc=byzone("material.freezing.dc_max"), dφ=byzone("material.freezing.dphi_max"),
                                            ηc=byzone("material.freezing.eta_c"), impedance=opt("material.freezing.impedance")))
    water = Water(; ρw=opt("material.water.rho"), Kw=opt("material.water.Kw"), cw=opt("material.water.c"), κw=opt("material.water.kappa"), Tm=opt("material.water.Tm"))
    ice   = Ice(; ρc=opt("material.ice.rho"), cc=opt("material.ice.c"), κc=opt("material.ice.kappa"), Lf=opt("material.ice.Lf"))
    unknowns = case_unknowns(case)                            # the fields switched on (mechanical off: a rigid body)
    if :T ∈ unknowns                                          # in K: named by zone, before `Fields` refuses it
        for (k, z) ∈ enumerate(zones)
            T0 = zone_value(case, k, "fields.T0")
            T0 > 0 || throw(ArgumentError("zone \"$(z.name)\": T0 = $T0 K, positive (in K)"))
        end
    end
    fields = Fields(; u=:u ∈ unknowns ? 0 : nothing, T=:T ∈ unknowns ? byzone("fields.T0") : nothing,
                      pw=:pw ∈ unknowns ? 0.0 : nothing)
    return Continuum(; space=case_space(case), material=Material(; skeleton, water, ice), fields)
end

"""
    case_conditions(case) -> Conditions

The case's conditions, those of the fields switched on (`case_unknowns`; the window keeps the others, `check_case`
warns): the gravity `evolution.G`; in order, the walls (`case_sides`), the drained sides (`evolution.drained`), each group's
condition by its kind on its shape (`group_condition`). The drained sides, the groups and the zones are found at each
point's initial position, `x − u` (the
material's, as the case describes it): at the current one, a column that settled 1 cm had no vertex left on its
drained top, which then stopped draining after the first step. The case's evolution's first period gives them
(`case_evolution`).
"""
function case_conditions(case::Case)
    unknowns = case_unknowns(case)
    on       = Pair{Place,AbstractCondition}[]
    if :u ∈ unknowns
        w = case_sides(case)
        append!(on, [Symbol(sd) => w[sd] for sd ∈ get_side_names()])
    end
    :pw ∈ unknowns && append!(on, [Symbol(sd) => Drained() for sd ∈ String.(case_option(case, "evolution.drained"))])
    kept(p) = any(n -> last(p) isa getfield(get_unknown_fields(), n).condition, unknowns)
    append!(on, filter(kept, [group_condition(case, g) for g ∈ case.layout.groups]))
    return Conditions(on; G=Float64(case_option(case, "evolution.G")))
end

"""
    case_evolution(case) -> Evolution

The case's evolution: its periods (`case_periods`, `case_period`), the first under the case's conditions
(`case_conditions`), the others keeping them.
"""
function case_evolution(case::Case)
    ps = [case_period(case, p) for p ∈ case_periods(case)]
    first = ps[1]
    ps[1] = Period(first.duration, first.inertia, first.plastic, first.loading, case_conditions(case), first.evolves)
    return Evolution(ps)
end

"""
    case_discretum(case) -> Discretum

The case's continuum discretized, `discretize(C, case_discretization_plan(case, C))`: its zones meshed with its element,
each quadrature point's zone (so its material) recorded; with the thermal physics, each
vertex's initial temperature from the zones' `fields.T0` (`initial_values!`). It stands, at rest, under the case's conditions
(`stand_under!`, `case_conditions`: checked as a period's are), what the window's previews and a
script reading it before a run see; its sequence's first period gives the same (`case_sequence`).
"""
function case_discretum(case::Case)
    C = case_continuum(case)
    return stand_under!(discretize(C, case_discretization_plan(case, C)), case_conditions(case))
end

# the case's freezing curve (`material.freezing.sfcc`)
function case_sfcc(case::Case)
    kind = case_option(case, "material.freezing.sfcc")
    opt(k) = Float64(case_option(case, "material.freezing.$k"))
    kind == "exponential" && return ExponentialSFCC(; Sres=opt("Sres"), M=opt("M"))   # its T_f the water's T_m
    kind == "vanGenuchten" && return VanGenuchtenSFCC(; λ=opt("lambda"), P0=opt("P0"))
    return NoFreezing()
end
