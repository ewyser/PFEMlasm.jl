# The continuum evaluated on a mesh: its physics' values at the quadrature points and the vertices, the nodes its
# groups pick, and the discretum built from it. The numerics' reading of the continuum (`continuum/`), which knows no mesh.

export thermal_points, hydraulic_points

# the vertices the group a condition is on picks (among the boundary ones `bnd`, unless the group is not a boundary
# target) at their initial positions `X`
function group_vertices(c::GroupCondition, space::Space, X, bnd)
    return group_vertices(space_group(space, c.group), space, X, bnd)
end
function group_vertices(g::Group, space::Space, X, bnd)
    g.boundary && return PFEMDraw.group_members(g.shape, X, bnd; tol=space.tol)
    return PFEMDraw.group_members(g.shape, X; tol=space.tol)
end

# the nodes' fixity from the domain's sides (`Sides`, at their current positions): the mechanics' side conditions (a
# kind by side name, free where not given) on the space's domain
function side_fixity(space::Space, C::Conditions)
    return side_fixity(space, mechanical_sides(C))
end
function side_fixity(space::Space, sides::AbstractDict)
    kind(sd) = get(sides, sd, Free())
    return Sides((space.L[1], space.L[2]); left=kind("left"), right=kind("right"), bottom=kind("bottom"), top=kind("top"),
                 tol=space.tol)
end

# the most groups (and mechanical group conditions) a particle's bits hold: a `UInt64`'s
max_groups() = 64

"""
    space_membership(space, xv, tri) -> Vector{UInt64}

The space's groups each particle (vertex `xv` of the triangles `tri`, 3 × triangles) belongs to, as bits (the space's
group `g`: bit `g`): a group's vertices picked among the boundary vertices (`group_vertices`; or every vertex, for a group
with `boundary = false`). What the discretum keeps (`D.particles.member`): the particles carry it through every remesh, so a group
follows the material, whatever condition the physics in force puts on it.

# Throws
- `ArgumentError`: more than 64 groups.
"""
function space_membership(space::Space, xv, tri)
    length(space.groups) ≤ max_groups() || throw(ArgumentError("at most $(max_groups()) groups, got $(length(space.groups))"))
    member = zeros(UInt64, length(xv))
    bnd    = PFEMDraw.boundary_vertices(tri, length(xv))
    for (g, sg) ∈ enumerate(space.groups), k ∈ group_vertices(sg, space, xv, bnd)
        member[k] |= one(UInt64) << (g - 1)
    end
    return member
end

"""
    mechanical_table(groups, space, member, X) -> (; member, held, shift, force, traction)

The mechanical group conditions `groups` (the `Conditions`' `mechanical_groups`) on the particles: `member`, each
particle's conditions as bits (condition `j`: bit `j`), those of its space groups (`member`, `space_membership`'s);
`held`, the components each condition holds; `shift`, the displacement [m] it holds them at, at full load (zero but for
a `Displacement`); `force`, the force [N/m] on its group at full load (zero but for a `Force`), or its traction [Pa] (a
`Traction`, flagged in `traction`): each condition's (`held_components`, `held_shift`, `group_load`). A `Free` group
holds nothing, a `Fixed` one both components, a `Displacement` those it has a value for. A `Roller` group slides along
the direction its particles spread over most at their initial positions `X` (one per particle): wider in x than in z, z
is held; otherwise x is (a stated choice). Read from the physics in force at each step (`mechanical_table(D)`), so a
period may change them.

# Throws
- `ArgumentError`: a roller group with fewer than two nodes (no direction: use `Fixed`), more than 64 conditions.
"""
function mechanical_table(groups::AbstractVector{GroupCondition}, space::Space, member::AbstractVector{UInt64}, X)
    mech     = [g for g ∈ groups if g.condition isa MechanicalCondition]
    length(mech) ≤ max_groups() || throw(ArgumentError("at most $(max_groups()) mechanical group conditions, got $(length(mech))"))
    table    = zeros(UInt64, length(member))
    held     = SVector{2,Bool}[]
    shift    = SVector{2,Float64}[]
    force    = SVector{2,Float64}[]
    traction = Bool[]
    for (j, g) ∈ enumerate(mech)
        c   = g.condition
        bit = one(UInt64) << (group_index(space, g.group) - 1)
        ks  = [k for k ∈ eachindex(member) if member[k] & bit != 0]
        push!(held, c isa Roller ? roller_components(g, X, ks) : held_components(c))
        push!(shift, held_shift(c))
        push!(force, group_load(c))                          # a dead load: nothing held, the sides' kept
        push!(traction, c isa Traction)
        for k ∈ ks
            table[k] |= one(UInt64) << (j - 1)
        end
    end
    return (; member=table, held, shift, force, traction)
end

# the mechanical group conditions on the vertices `xv` of the triangles `tri`, as the window and the case layer show
# them (`case_groups`): `mechanical_table` of the particles' membership at those positions
function vertex_groups(groups::AbstractVector{GroupCondition}, space::Space, xv, tri)
    return mechanical_table(groups, space, space_membership(space, xv, tri), xv)
end

# the component a roller group holds: across the direction its nodes `ks` spread over most (wider in x than in z: z)
function roller_components(g::GroupCondition, xv, ks)
    length(ks) ≥ 2 || throw(ArgumentError("group \"$(g.group)\": a roller needs at least two nodes to slide along; " *
                                          "it has $(length(ks)) (use fixed)"))
    dx = maximum(k -> xv[k][1], ks) - minimum(k -> xv[k][1], ks)
    dz = maximum(k -> xv[k][2], ks) - minimum(k -> xv[k][2], ks)
    return dx ≥ dz ? SVector(false, true) : SVector(true, false)
end

# the nodes' initial positions (`x − u`; the current ones without `u`) and the zone of each quadrature point: `zone`
# given (a discretum's `state.zone`, the one source of a point's zone once it exists, carried through a remesh), else
# found at the point's initial position (a mesh without a discretum, or the discretum being made). Until 2026-11-17 a
# discretum's points were looked up again here, and after a remesh a few took their model from one zone (`state.zone`)
# and their conductivity, porosity or β from another
function initial_zones(space::Space, mesh::TriMesh{T2}, u; zone=nothing) where {T2}
    X   = u === nothing ? mesh.x : [mesh.x[i] - u[i] for i ∈ eachindex(mesh.x)]
    zone === nothing || return X, zone
    N   = quadrature_shapes(mesh.element, T2)                # the shape functions only: no geometry of the mesh
    e2n = mesh.e2n
    NN, NQ = size(e2n, 1), length(N)
    Xq  = [sum(N[q][a] * X[e2n[a, e]] for a ∈ 1:NN) for q ∈ 1:NQ, e ∈ axes(e2n, 2)]
    return X, [zone_index(space.zones, x) for x ∈ Xq]
end

# the grains' heat capacity per unit volume of grains `ρs·cs` [J/(m³ K)] by zone (`thermal_points`, `initial_state!`)
function grains_capacity(sk::Skeleton, zones)
    return zone_values(sk.ρs, zones, "Skeleton ρs") .* zone_values(sk.cs, zones, "Skeleton cs")
end

# the porosity at the quadrature points (zones `zq`): its values by zone, or, `deforming`, 1 − (1 − n₀)/J, clamped
function porosity(n, deforming::Bool, space::Space, zq, J, what)
    n0 = zone_values(n, space.zones, "$what n")
    deforming || return [n0[z] for z ∈ zq]
    J === nothing && throw(ArgumentError("$what: a deforming porosity needs the discretum's J"))
    return [clamp(1 - (1 - n0[zq[i]]) / J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(zq)]
end

"""
    thermal_points(C, mesh; u=nothing, J=nothing) -> ThermalPoints

The continuum `C`'s temperature physics (`thermal`, with `thermomechanics`) evaluated on `mesh`: each quadrature point's zone
values found at its initial position (`x − u`, the nodes' displacement `u`; the current one without), the porosity
from `J` when `deforming`, the held vertices and convective edges from the groups at the vertices' initial positions.
`thermal_points(C, D)` evaluates it on a discretum; `thermal_points(D)` the discretum's physics in force (`D.physics`) on its
space.
"""
function thermal_points(C::Continuum, mesh::TriMesh; u=nothing, J=nothing)
    return thermal_points(C.space, C.physics, mesh; u, J)
end
function thermal_points(space::Space, P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing, zone=nothing) where {T2}
    has_field(P, :T) || throw(ArgumentError("thermal_points: the problem has no temperature"))
    tg = thermal_groups(P.conditions)
    sk, wa, ic = P.skeleton, P.water, P.ice
    X, zq = initial_zones(space, mesh, u; zone)
    nv  = mesh.nv
    e2n = mesh.e2n
    at(v, what) = (vals = zone_values(v, space.zones, what); [vals[z] for z ∈ zq])
    n   = porosity(sk.n, sk.deforming, space, zq, J, "Skeleton")
    Cz  = grains_capacity(sk, space.zones)
    held, Tb = falses(nv), zeros(nv)
    conv = Dict{Int,NTuple{2,Float64}}()
    if !isempty(tg)
        bnd = PFEMDraw.boundary_vertices(e2n[1:3, :], nv)
        for g ∈ tg, k ∈ group_vertices(g, space, X[1:nv], bnd)   # in order: a later group sets the vertex's
            apply_thermal!(held, Tb, conv, g.condition, k)                 # whole condition (until 2026-11-16 a vertex
        end                                                                # could be both held and convective)
    end
    edges = [(a, b) for (a, b) ∈ boundary_edges(mesh) if haskey(conv, a) && haskey(conv, b)]
    return ThermalPoints(n, [Cz[z] for z ∈ zq], at(sk.κs, "Skeleton κs"), wa.ρw, wa.cw, wa.κw, ic.ρc, ic.cc, ic.κc,
                         ic.Lf, sk.freezing, collect(held), Tb, edges, [conv[a][1] for (a, _) ∈ edges],
                         [conv[a][2] for (a, _) ∈ edges], at(sk.β, "Skeleton β"), at(sk.dc, "Skeleton dc"),
                         at(sk.dφ, "Skeleton dφ"), at(sk.ηc, "Skeleton ηc"), sk.χ)
end
function thermal_points(C::Continuum, D::Discretum)
    return thermal_points(C.space, C.physics, D.mesh; u=nodal_displacement(D), D.state.J, D.state.zone)
end
function thermal_points(D::Discretum)
    return thermal_points(D.continuum.space, D.physics, D.mesh; u=nodal_displacement(D), D.state.J, D.state.zone)
end

"""
    hydraulic_points(C, mesh; u=nothing, J=nothing, pw=nothing, f=1) -> HydraulicPoints

The continuum `C`'s pore water physics (`hydraulic`) evaluated on `mesh`: each quadrature point's porosity and conductivity from its
zone at its initial position (`x − u`), the porosity from `J` when `deforming`, the conductivity times `J^kJ`; the
held vertices those on the drained sides and those the groups pick, at the vertices' initial positions, in order (a
later group winning, `hydraulic_hold`): `Drained` at zero, `HeldPressure` at `f p`, `HydrostaticPressure` at
`ρw G (f s − z)` below the water's surface `s` (`z` the vertex's current height; above it, not held), `Seepage` at zero
where `pw ≥ 0` (the pore pressure at the
step's start, needed then). `f` is the period's load factor (`LoadHistory`; 1 without). `hydraulic_points(C, D; f)`
evaluates it on a discretum, its pore pressure `D.hydraulic.pw`; `hydraulic_points(D; f)` the discretum's physics in force (`D.physics`).
"""
function hydraulic_points(C::Continuum, mesh::TriMesh; u=nothing, J=nothing, pw=nothing, f::Real=1)
    return hydraulic_points(C.space, C.physics, mesh; u, J, pw, f)
end
function hydraulic_points(space::Space, P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing, pw=nothing, f::Real=1,
                          held::Real=f, gravity::Real=1, zone=nothing) where {T2}
    has_field(P, :pw) || throw(ArgumentError("hydraulic_points: the problem has no pore pressure"))
    hg, ds = hydraulic_groups(P.conditions), drained_sides(P.conditions)
    X, zq = initial_zones(space, mesh, u; zone)
    nv  = mesh.nv
    sk, wa = P.skeleton, P.water
    n   = porosity(sk.n, sk.deforming, space, zq, J, "Skeleton")
    kz  = zone_values(sk.k, space.zones, "Skeleton k")
    k   = [kz[z] for z ∈ zq]
    if sk.kJ != 0
        J === nothing && throw(ArgumentError("Skeleton: a conductivity following J needs the discretum's J"))
        k .*= J .^ sk.kJ
    end
    dr  = isempty(ds) ? falses(nv) : [on_sides(X[i], ds, space.L, space.tol) for i ∈ 1:nv]
    hp  = zeros(T2, nv)
    if !isempty(hg)
        bnd = PFEMDraw.boundary_vertices(mesh.e2n[1:3, :], nv)
        at  = (; f, held, ρwG=wa.ρw * P.conditions.G * gravity, pw)    # what a condition's value reads: the load, the water, pw
        for g ∈ hg, i ∈ group_vertices(g, space, X[1:nv], bnd)   # in order: a later group sets the vertex's
            dr[i], hp[i] = hydraulic_hold(g.condition, mesh.x[i], i, at, T2)   # whole condition, over the sides'
        end                                                  # (until 2026-11-16 a hydrostatic group above its surface or
    end                                                      # an unsaturated seepage face could not free a held vertex)
    return HydraulicPoints{T2}(n, k, wa.Kw, wa.ρw, collect(Bool, dr), sk.retention; value=hp)
end

# a thermal condition set on vertex `k`, its whole condition: held at a temperature (its convection cleared), or
# convective (its hold cleared)
function apply_thermal!(held, value, conv, c::HeldTemperature, k::Int)
    held[k], value[k] = true, c.T
    delete!(conv, k)
    return nothing
end
function apply_thermal!(held, value, conv, c::Convection, k::Int)
    held[k], value[k] = false, zero(value[k])
    conv[k] = (c.h, c.Ta)
    return nothing
end

# a hydraulic condition on vertex `i` at the current position `x`: whether its pore pressure is held, and at what; `at`
# the period's load factor `f`, `ρw G` and the pore pressure at the step's start `pw` (a seepage face's test)
function hydraulic_hold(::Drained, x, i, at, ::Type{T2}) where {T2}
    return true, zero(T2)
end
function hydraulic_hold(c::HeldPressure, x, i, at, ::Type{T2}) where {T2}
    return true, T2(at.held * c.p)
end
function hydraulic_hold(c::HydrostaticPressure, x, i, at, ::Type{T2}) where {T2}   # held below its surface, free
    s = at.f * c.surface                                                            # (no flux) above
    return s > x[2] ? (true, T2(at.ρwG * (s - x[2]))) : (false, zero(T2))
end
function hydraulic_hold(::Seepage, x, i, at, ::Type{T2}) where {T2}   # held at zero where saturated, free where not
    at.pw === nothing && throw(ArgumentError("hydraulic_points: a seepage face needs the pore pressure pw"))
    return at.pw[i] ≥ 0, zero(T2)
end
function hydraulic_points(C::Continuum, D::Discretum; f::Real=1, held::Real=f, gravity::Real=1)
    return hydraulic_points(C.space, C.physics, D.mesh; u=nodal_displacement(D), D.state.J, D.hydraulic.pw, f, held, gravity,
                            D.state.zone)
end
function hydraulic_points(D::Discretum; f::Real=1, held::Real=f, gravity::Real=1)
    return hydraulic_points(D.continuum.space, D.physics, D.mesh; u=nodal_displacement(D), D.state.J, D.hydraulic.pw, f,
                            held, gravity, D.state.zone)
end
# the pore pressure's physics on the discretum at the time `t` of the period `p`: its held pressures at the period's load
# factor (`load_factor`: its `LoadHistory`, else its ramp), as every load and held value; a hydrostatic head under the
# gravity in force (ramped) up to its surface, which a `LoadHistory` scales (`water_factor`). Until 2026-11-17 the held
# pressures and heads ignored the ramp: a ramped first period held the full head on an unloaded skeleton
function hydraulic_points(D::Discretum, p::Period, t::Real)
    return hydraulic_points(D; f=water_factor(p, t), held=load_factor(p, t), gravity=ramp_factor(p, t))
end

# the discretum's density by zone [kg/m³]: the grains and the water filling the pores, (1 − n₀)ρs + n₀ Sw ρw (the
# porosity at the start; the mixture's density then follows the volume through ρ₀/J, and the water gained when
# unsaturated). `wet`: the problem has water in its pores (the temperature, whose freezing reads it, or the pore
# pressure); else they are empty, (1 − n₀)ρs (until 2026-11-17 a dry body counted the water of its porosity, a water
# density the window does not show it)
function mixture_density(sk::Skeleton, water::Water, zones; wet::Bool=true)
    nz, ρs = zone_values(sk.n, zones, "Skeleton n"), zone_values(sk.ρs, zones, "Skeleton ρs")
    return [mixture_density(nz[z], ρs[z], wet ? water.ρw : 0.0) for z ∈ eachindex(nz)]
end
# the formula, at a porosity `n`, the grains' density `ρs` and the water's `ρw` filling the pores to `Sw`
@inline function mixture_density(n::Real, ρs::Real, ρw::Real, Sw::Real=1)
    return (1 - n) * ρs + n * Sw * ρw
end

"""
    continuum_fields(C) -> Vector{Symbol}

The fields a discretum of the continuum `C` holds unknowns for (`AbstractUnknowns`): those of its physics and of every
period's (`physics_fields`), each once.
"""
function continuum_fields(C::Continuum)
    names = Symbol[physics_fields(C.physics)...]
    for p ∈ C.time.periods
        p.physics === nothing || append!(names, physics_fields(p.physics))
    end
    return unique(names)
end

"""
    make_discretum(mesh, C, steps, mixed; spacing=nothing) -> Discretum

What `discretize` builds through: a discretum of the mesh `mesh` made of the continuum `C` (its time discretization
`steps`, `mixed`): each quadrature point's zone and
density from its zone (`mixture_density`; its model read from the zone, `point_models`), each particle's groups
(`space_membership`; the conditions on them are read from the physics in force, `mechanical_table`); `spacing`, the particles' (one per vertex, for the remesh); its physics in force `C.physics`, its
initial state `C.time.initial` (`initial_state!`). Without mechanics the discretum is rigid: no density, nothing held; a `Problem` then refuses a period solving its displacement, and its temperature and
pore pressure are solved through it.
"""
function make_discretum(mesh::TriMesh{T2}, C::Continuum, steps, mixed::Bool; spacing=nothing) where {T2}
    space, sk = C.space, C.physics.skeleton
    _, zq = initial_zones(space, mesh, nothing)              # each point's zone, from now on `state.zone`'s
    member = space_membership(space, mesh.x[1:mesh.nv], mesh.e2n[1:3, :])
    D = if !has_field(C.physics, :u)
        new_discretum(mesh, State(zq, zeros(T2, size(zq)), sk === nothing ? HenckySolid() : sk.law), C, steps, mixed, C.physics, continuum_fields(C);
                 spacing, member)
    else
        ρz     = mixture_density(sk, C.physics.water, space.zones; wet=any(∈(continuum_fields(C)), (:T, :pw)))
        zone_models(sk.model, space.zones)                    # checked: one model per zone
        new_discretum(mesh, State(zq, T2[ρz[z] for z ∈ zq], sk.law), C, steps, mixed, C.physics, continuum_fields(C); spacing, member)
    end
    mechanical_table(D)                                      # checked: a roller has a direction
    initial_state!(D, C)
    wet_density!(D, C)
    return D
end

# the discretum's density at the start with the water actually in its pores: (1 − n₀)ρs + n₀ Sw(pw₀) ρw at each quadrature
# point, Sw from the skeleton's retention at the initial pore pressure (`initial_state!`); only an unsaturated discretum's
# changes (a `Saturated` retention gives `mixture_density`'s full pores, untouched: bit-identical). Without mechanics or
# without the pore pressure among the fields, nothing to do. Until 2026-11-16 a script gave the mixture's density
# itself (Hidano's slope: `(1 − n₀)ρs + n₀Sw₀ρw` as the case's `rho0`).
function wet_density!(D::Discretum{T2}, C::Continuum) where {T2}
    P = C.physics
    (!has_field(P, :u) || !has_field(P, :pw) || P.skeleton.retention isa Saturated) && return D
    sk, zones = P.skeleton, C.space.zones
    nz, ρs = zone_values(sk.n, zones, "Skeleton n"), zone_values(sk.ρs, zones, "Skeleton ρs")
    zq = D.state.zone
    N  = quadrature_shapes(D.mesh.element, T2)
    W  = p1_weights(Val(size(D.mesh.e2n, 1)), T2)
    for e ∈ axes(D.state.ρ₀, 2), q ∈ axes(D.state.ρ₀, 1)
        z  = zq[q, e]
        Sw = saturation(sk.retention, dot(W * N[q], corners(D.hydraulic.pw, D.mesh.e2n, e)))
        D.state.ρ₀[q, e] = mixture_density(nz[z], ρs[z], P.water.ρw, Sw)
    end
    return D
end

"""
    initial_state!(D, C) -> D

The continuum's initial temperature and pore pressure (`C.time.initial`) set on the discretum's vertices, each one not
given left as it is (0). Given as a function, its value at the vertex. Given by zone, each vertex takes the zones of
its elements (each element's zone at its centroid): one zone, its value; between zones, for the pore pressure the mean
of theirs, for the temperature that of their mean heat content, one value per zone whatever the number of its
elements, with the zones' mean porosity and grains' heat capacity (`mean_enthalpy_temperature`, a stated choice: a
vertex on a frozen inclusion's edge then holds half its share of ice, so the inclusion holds its own ice,
`dump/thermal/th2.jl`). (In the case layer until the continuum had a time, with the mean of the grains' density times
the mean of their specific heat; the same where the zones' grains agree, as in every case file.)
"""
function initial_state!(D::Discretum{T2}, C::Continuum; fields=(:T, :pw)) where {T2}
    ini = C.time.initial
    ini = Initial(:T ∈ fields && D.thermal !== nothing ? ini.T : nothing, :pw ∈ fields && D.hydraulic !== nothing ? ini.pw : nothing)
    ini.T === nothing && ini.pw === nothing && return D
    nv, X = D.mesh.nv, initial_positions(D)
    zs = [Set{Int}() for _ ∈ 1:nv]                           # each vertex's zones: those of its elements' points
    for e ∈ axes(D.mesh.e2n, 2), q ∈ axes(D.state.zone, 1), i ∈ D.mesh.e2n[1:3, e]
        push!(zs[i], D.state.zone[q, e])
    end
    if ini.T !== nothing
        if ini.T isa Function
            D.thermal.T[1:nv] .= [T2(ini.T(X[i])) for i ∈ 1:nv]
        else
            Pt = first(P for P ∈ [C.physics; [p.physics for p ∈ C.time.periods if p.physics !== nothing]] if has_field(P, :T))
            th = thermal_points(C.space, Pt, D.mesh; u=nodal_displacement(D), D.state.J, D.state.zone)   # the physics
                                                                                     # with the temperature (a period's)
            Tz = zone_values(ini.T, C.space.zones, "Initial T")
            nz = zone_values(C.physics.skeleton.n, C.space.zones, "Skeleton n")
            Cz = grains_capacity(C.physics.skeleton, C.space.zones)
            function vertex_temperature(z)
                isempty(z) && return 0.0
                length(z) == 1 && return Tz[first(z)]
                mean(v) = sum(k -> v[k], z) / length(z)
                return mean_enthalpy_temperature(th, mean(nz), mean(Cz), [Tz[k] for k ∈ z])
            end
            D.thermal.T[1:nv] .= [vertex_temperature(z) for z ∈ zs]
        end
    end
    if ini.pw !== nothing
        if ini.pw isa Function
            D.hydraulic.pw[1:nv] .= [T2(ini.pw(X[i])) for i ∈ 1:nv]
        else
            pz = zone_values(ini.pw, C.space.zones, "Initial pw")
            D.hydraulic.pw[1:nv] .= [isempty(z) ? 0.0 : sum(k -> pz[k], z) / length(z) for z ∈ zs]
        end
    end
    return D
end

"""
    discretize(C::Continuum; element=T7Element(), elements=nothing, h=nothing, min_angle=25.0, mixed=false, steps=nothing) -> Discretum
    discretize(C::Continuum, mesh; spacing=nothing, mixed=false, steps=nothing) -> Discretum

The continuum `C` discretized in space and in time: what the periods solve (`Problem`). In space, its zones meshed into
elements `element` (each zone asked for `elements`, a number for every zone, a `Dict` by zone name or a vector in the
zones' order, or one element size `h` [m], each zone's count `2A/h²` from its area `A`; no angle below `min_angle`,
`triangulate_zones`), or the mesh given (`mesh`, a `TriMesh`, its particles' `spacing` given or none). With `mixed`,
the P2+/P1disc mixed formulation for the mechanics' periods (a `T7Element`/`T7StraightElement`; a consolidation always
takes it). In time, one entry of `steps` per period of `C.time`: `TimeSteps` for a period with a duration, `LoadSteps`
for an equilibrium (`LoadSteps()` there by default). Everything is checked before meshing (`discretization_plan`); the discretum keeps the continuum, the steps and `mixed` (`D.continuum`, `D.steps`, `D.mixed`), its physics in force the
continuum's until a period gives another (`D.physics`).

# Throws
- `ArgumentError`: as `discretization_plan` (the sizes, the domain, the steps, `mixed` without a P2+ element).

# Examples
```julia
C = Continuum(Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))]),
              Time(; periods=[Period(), Period(; duration=1.0)]), P)          # P a Physics
D = discretize(C; h=0.5, steps=[LoadSteps(10), TimeSteps(0.01)])
```
"""
function discretize(C::Continuum; kwargs...)
    return discretize(C, discretization_plan(C; kwargs...))
end
function discretize(C::Continuum, mesh::TriMesh; kwargs...)
    return discretize(C, discretization_plan(C, mesh; kwargs...))
end
# the plan carried out: the space meshed, the discretum made on it
function discretize(C::Continuum, plan::NamedTuple)
    m = mesh_space(C.space, plan.meshing)
    return make_discretum(m.mesh, C, plan.steps, plan.mixed; spacing=m.spacing)
end
