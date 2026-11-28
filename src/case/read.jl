# Reading a case: its options and zone values, its continuum and conditions, its discretization plan and discretum.

# a group's kind (`""` when none is set) and its values, those its kind takes (`condition_keys`); the window keeps a
# group's other values when its kind changes, and `check_case` warns of them
function group_kind(case::Case, g)
    return get(case.settings.groups, g.name, "")
end
function group_values(case::Case, g)
    keep = condition_keys(group_kind(case, g))
    return Dict{String,Any}(k => v for (k, v) ∈ get(case.settings.group_values, g.name, Dict{String,Any}()) if k ∈ keep)
end

"""
    group_condition(case, g) -> Pair

The group `g` of the case's layout as `shape => condition`: its shape is the place (`Place`), and its kind and values
(`group_kind`, `group_values`) make the condition (`condition`, through `get_condition_kinds`, the one table of the
case's strings). The old kind `head` (value `hw`) is refused with a message naming `hydrostatic` (value `surface`).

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

# the geometric tolerance: 1e-9 of the domain's size, a stated choice
function case_tol(case::Case)
    return 1.0e-9 * maximum(case.layout.L)
end

"""
    case_option(case, key) -> value

The value of the case's option `key` (`"discretization.element"`, `"evolution.G"`, …; see `get_catalog`), read
through its catalog field (`PFEMDraw.field_value`), else the catalog's default. A period's settings follow the same
rule (`period_option`).

# Throws
- `ArgumentError`: a key that is not an option, or a value its field does not take: a menu value not offered
  (`material.mechanical.model = "MC"`), or a number that is not one or is below its minimum.
"""
function case_option(case::Case, key::AbstractString)
    f = PFEMDraw.field(case_catalog().options, key)
    x = PFEMDraw.getoption(case.settings.options, PFEMDraw.key_path(key)...)
    return isnothing(x) ? f.default : PFEMDraw.field_value(f, x)
end

"""
    set_option!(case, key, value) -> case

Sets the case's option `key` (`"discretization.h"`, …; see `get_catalog`) to `value`, nested by the key's parts as a
case file holds it: what a script changes before a run (a finer mesh, no recording). The value is not checked here;
`check_case` and the readers check it through its catalog field (`case_option`).
"""
function set_option!(case::Case, key::AbstractString, value)
    PFEMDraw.setoption!(case.settings.options, PFEMDraw.key_path(key)..., value)
    return case
end

# the zone value `key` of zone `k`: the zone's own, else the case's default, else the catalog's; a value given is read
# through its catalog field (as in `case_option`)
function zone_value(case::Case, k::Int, key::String)
    s = case.settings
    f = PFEMDraw.field(case_catalog().zone, key)
    v = get(get(s.zones, case.layout.zones[k].name, Dict{String,Any}()), key, nothing)
    isnothing(v) || return Float64(PFEMDraw.field_value(f, v))
    haskey(s.defaults, key) && return Float64(PFEMDraw.field_value(f, s.defaults[key]))
    return Float64(f.default)
end

# the case's element (`discretization.element`)
function case_element(case::Case)
    return getfield(get_elements(), Symbol(case_option(case, "discretization.element")))
end

"""
    case_discretization_plan(case, C=case_continuum(case)) -> (; meshing, mixed)

How the case's continuum `C` is to be discretized in space, checked without meshing (`discretization_plan`;
`case_discretum` carries it out). The plan holds the zones, the element (`discretization.element`), each zone's number
of elements, and whether the formulation is mixed (`discretization.formulation = "mixed"`, on a P2+ element). With
`discretization.sizing = "elements"` each zone's number is its zone value `discretization.elements`; with `"h"` it
follows from the zone's area and the one element size `discretization.h`.

Meshing reads the space only, so `case_mesh` and `zone_sizes` pass a continuum with no material and no fields: a case
whose physics is not complete yet (in the window) still meshes.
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

# each zone's element size, area and number of elements, for the case (`zone_sizes`)
function zone_sizes(case::Case, p=PFEMDraw.partition(case; background=false))
    C = case_geometry(case)
    return zone_sizes(C.space, case_discretization_plan(case, C).meshing, p)
end

"""
    case_mesh(case) -> (xv, tri, zone, spacing)

The case's zones meshed (`triangulate_zones` of `case_discretization_plan`): the vertices `xv` (the particles), the
triangles `tri` (3 × elements), each element's zone `zone`, and each particle's `spacing`.
"""
function case_mesh(case::Case)
    C = case_geometry(case)
    return triangulate_zones(C.space, case_discretization_plan(case, C).meshing)
end

"""
    case_groups(case, xv, tri) -> (; member, held, shift, force, traction)

The case's mechanical conditions on its groups, on the particles at the vertices `xv` of the triangles `tri`
(3 × triangles), as the window shows them (`vertex_table`; the fields are those of `mechanical_table`).

A group's nodes are found among the boundary vertices (`PFEMDraw.group_members`): a `Spot` takes its nearest one, a
`Block` those within round-off, a `Polygon` those inside. A group never holds a node inside the material, which would
not be a boundary condition. A group's nodes take its condition instead of their walls' (`node_fixed`). A discretum's
particles keep their places through every remesh (`D.particles.member`, `place_bits!`), so a group follows the material.

A `free` group holds nothing, a `fixed` one both components, a `displacement` one those it has a value for (`ux`,
`uz`). A `roller` group slides along the direction its nodes spread over most: if wider in x than in z (a horizontal
surface), z is held; otherwise x is. A node's two components are held separately, so a roller slides along x or z
only, and a group along a slope takes the nearer one (a stated choice).

# Throws
- `ArgumentError`: a group's kind not one of `get_group_kinds()` (`group_condition`), a roller group of fewer than
  two nodes (no direction: use `fixed`), a displacement group with neither `ux` nor `uz`, a force group with neither
  `fx` nor `fz`, or more than 64 groups.
"""
function case_groups(case::Case, xv, tri)
    length(case.layout.groups) ≤ max_places() ||
        throw(ArgumentError("at most $(max_places()) groups of nodes, got $(length(case.layout.groups))"))
    return vertex_table(mechanical_on(case_conditions(case)), case_space(case), xv, tri)
end

# each side's wall by name, as a `SideCondition`: the case's kind, else the catalog's default; a kind that is not a
# side's (such as `drained`) is refused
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

The case's space: its layout's domain (`L`) and zones, with the geometric tolerance `case_tol`. The groups are not part
of it: they are the places of the conditions (`case_conditions`).
"""
function case_space(case::Case)
    return Space(; L=case.layout.L, zones=case.layout.zones, tol=case_tol(case))
end

"""
    case_continuum(case) -> Continuum

The case's continuum: its space (`case_space`), its material and its fields. The material (`Material`) is read from
the `material` keys (`get_catalog`): the skeleton by zone (`Skeleton`, with its mechanical, thermal, hydraulic and
freezing parts; the porosity follows the volume change) and the water and ice (`Water`, `Ice`). Every part is read
whatever fields are switched on, since a material describes itself. The fields (`Fields`) are those switched on
(`case_unknowns`): the temperature starts at each zone's `fields.T0`, the pore pressure at zero.

The conditions are not part of it: they are the evolution's (`case_evolution`, `case_conditions`). A case with no zone,
or with a zone's `fields.T0` not positive (in K), is refused.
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
    if :T ∈ unknowns                                          # T0 in K, checked here to name the zone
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

The case's conditions for the fields switched on (`case_unknowns`): the gravity `evolution.G`, then in order the walls
(`case_sides`), the drained sides (`evolution.drained`) and each group's condition (`group_condition`). The window keeps
the groups of a field switched off, and `check_case` warns of them. The case's first period stands under these
conditions (`case_evolution`).

The drained sides, the groups and the zones are found at each point's initial position, `x − u`, where the case
describes the material: at the current position, a column that settled 1 cm had no vertex left on its drained top,
which then stopped draining after the first step.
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

The case's evolution: its periods (`case_periods`, each read by `case_period`), the first under the case's conditions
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

The case's continuum discretized (`discretize(C, case_discretization_plan(case, C))`): its zones meshed with its
element, each quadrature point's zone (so its material) recorded, and with the thermal physics each vertex's initial
temperature from its zone's `fields.T0` (`initial_values!`). It stands at rest under the case's conditions
(`stand_under!`, `case_conditions`), checked as a period's are. This is what the window's previews and a script see
before a run; the first period of `case_sequence` stands under the same conditions.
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
