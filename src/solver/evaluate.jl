# The continuum evaluated on a mesh: its physics' values at the quadrature points and the vertices, the nodes its
# groups pick, and the body built from it. The numerics' reading of the continuum (`continuum/`), which knows no mesh.

export thermal_points, hydraulic_points

# the vertices the group a condition is on picks (among the boundary ones `bnd`, unless the group is not a boundary
# target) at their initial positions `X`
function group_vertices(c::GroupCondition, space::Space, X, bnd)
    g = space_group(space, c.group)
    g.boundary && return PFEMDraw.group_members(g.shape, X, bnd; tol=space.tol)
    return PFEMDraw.group_members(g.shape, X; tol=space.tol)
end

# the nodes' fixity from the domain's sides (`Sides`, at their current positions): the mechanics' side conditions (a
# kind by side name, free where not given) on the space's domain
function side_fixity(space::Space, m::Mechanics)
    return side_fixity(space, m.sides)
end
function side_fixity(space::Space, sides::AbstractDict)
    kind(sd) = get(sides, sd, "free")
    return Sides((space.L[1], space.L[2]); left=kind("left"), right=kind("right"), bottom=kind("bottom"), top=kind("top"),
                 tol=space.tol)
end

"""
    body_groups(groups, space, xv, tri) -> (; member, held, shift, force, traction)

The mechanical group conditions (`Mechanics`'s, on `space`'s groups) on the particles (vertices `xv` of the triangles `tri`, 3 × triangles), as `Body`
takes them: `member`, each particle's groups as bits (group `g`: bit `g`), picked among the boundary vertices
(`group_vertices`); `held`, the components each group holds; `shift`, the displacement [m] each holds them at, at full
load (zero but for a `displacement` group); `force`, the force [N/m] on each at full load (zero but for a `force`
group), or its traction [Pa] (a `traction` group, flagged in `traction`). A `free` group holds nothing, a `fixed` one
both components, a `displacement` one those it has a value for (`ux`, `uz`). A `roller` group slides along the
direction its nodes spread over most: wider in x than in z, z is held; otherwise x is (a stated choice).

# Throws
- `ArgumentError`: a roller group with fewer than two nodes (no direction: use `fixed`), more than 64 (a group's
  missing values are refused when it is made, `GroupCondition`).
"""
function body_groups(groups::AbstractVector{GroupCondition}, space::Space, xv, tri)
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
        ks   = group_vertices(g, space, xv, bnd)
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
            length(ks) ≥ 2 || throw(ArgumentError("group \"$(g.group)\": a roller needs at least two nodes to slide along; " *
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

# the nodes' initial positions (`x − u`; the current ones without `u`) and the zone of each quadrature point there
function initial_zones(space::Space, mesh::TriMesh{T2}, u) where {T2}
    N   = quadrature_shapes(mesh.element, T2)                # the shape functions only: no geometry of the mesh
    X   = u === nothing ? mesh.x : [mesh.x[i] - u[i] for i ∈ eachindex(mesh.x)]
    e2n = mesh.e2n
    NN, NQ = size(e2n, 1), length(N)
    Xq  = [sum(N[q][a] * X[e2n[a, e]] for a ∈ 1:NN) for q ∈ 1:NQ, e ∈ axes(e2n, 2)]
    return X, [zone_index(space.zones, x) for x ∈ Xq]
end

# the porosity at the quadrature points (zones `zq`): its values by zone, or, `deforming`, 1 − (1 − n₀)/J, clamped
function porosity(n, deforming::Bool, space::Space, zq, J, what)
    n0 = zone_values(n, space.zones, "$what n")
    deforming || return [n0[z] for z ∈ zq]
    J === nothing && throw(ArgumentError("$what: a deforming porosity needs the body's J"))
    return [clamp(1 - (1 - n0[zq[i]]) / J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(zq)]
end

"""
    thermal_points(C, mesh; u=nothing, J=nothing) -> ThermalPoints

The continuum `C`'s temperature physics (`thermal`, with `thermomechanics`) evaluated on `mesh`: each quadrature point's zone
values found at its initial position (`x − u`, the nodes' displacement `u`; the current one without), the porosity
from `J` when `deforming`, the held vertices and convective edges from the groups at the vertices' initial positions.
`thermal_points(C, B)` evaluates it on a body; `thermal_points(B)` the body's physics in force (`B.physics`) on its
space.
"""
function thermal_points(C::Continuum, mesh::TriMesh; u=nothing, J=nothing)
    return thermal_points(C.space, C.physics, mesh; u, J)
end
function thermal_points(space::Space, P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing) where {T2}
    th = P.thermal
    th === nothing && throw(ArgumentError("thermal_points: the physics has no thermal part"))
    tm = something(P.thermomechanics, ThermoMechanics())
    X, zq = initial_zones(space, mesh, u)
    nv  = mesh.nv
    e2n = mesh.e2n
    at(v, what) = (vals = zone_values(v, space.zones, what); [vals[z] for z ∈ zq])
    n   = porosity(th.n, th.deforming, space, zq, J, "Thermal")
    held, Tb = falses(nv), zeros(nv)
    conv = Dict{Int,NTuple{2,Float64}}()
    if !isempty(th.groups)
        bnd = PFEMDraw.boundary_vertices(e2n[1:3, :], nv)
        for g ∈ th.groups, k ∈ group_vertices(g, space, X[1:nv], bnd)   # in order: a later group sets the vertex's
            if g.kind == "temperature"                                     # whole condition (until 2026-11-16 a vertex
                held[k], Tb[k] = true, g.values["T"]                       # could be both held and convective)
                delete!(conv, k)
            else
                held[k], Tb[k] = false, zero(Tb[k])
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
function thermal_points(C::Continuum, B::Body)
    return thermal_points(C.space, C.physics, B.mesh; B.u, B.J)
end
function thermal_points(B::Body)
    return thermal_points(body_space(B), B.physics, B.mesh; B.u, B.J)
end

"""
    hydraulic_points(C, mesh; u=nothing, J=nothing, pw=nothing, f=1) -> HydraulicPoints

The continuum `C`'s pore water physics (`hydraulic`) evaluated on `mesh`: each quadrature point's porosity and conductivity from its
zone at its initial position (`x − u`), the porosity from `J` when `deforming`, the conductivity times `J^kJ`; the
held vertices those on the drained sides and those the groups pick, at the vertices' initial positions, in order (a
later group winning): `drained` at zero, `pressure` at `f p`, `head` at `ρw G (f hw − z)` below the water's surface
(`z` the vertex's current height; above it, not held), `seepage` at zero where `pw ≥ 0` (the pore pressure at the
step's start, needed then). `f` is the period's load factor (`LoadHistory`; 1 without). `hydraulic_points(C, B; f)`
evaluates it on a body, its pore pressure `B.pw`; `hydraulic_points(B; f)` the body's physics in force (`B.physics`).
"""
function hydraulic_points(C::Continuum, mesh::TriMesh; u=nothing, J=nothing, pw=nothing, f::Real=1)
    return hydraulic_points(C.space, C.physics, mesh; u, J, pw, f)
end
function hydraulic_points(space::Space, P::Physics, mesh::TriMesh{T2}; u=nothing, J=nothing, pw=nothing, f::Real=1) where {T2}
    hy = P.hydraulic
    hy === nothing && throw(ArgumentError("hydraulic_points: the physics has no hydraulic part"))
    X, zq = initial_zones(space, mesh, u)
    nv  = mesh.nv
    n   = porosity(hy.n, hy.deforming, space, zq, J, "Hydraulic")
    kz  = zone_values(hy.k, space.zones, "Hydraulic k")
    k   = [kz[z] for z ∈ zq]
    if hy.kJ != 0
        J === nothing && throw(ArgumentError("Hydraulic: a conductivity following J needs the body's J"))
        k .*= J .^ hy.kJ
    end
    dr  = isempty(hy.sides) ? falses(nv) : [on_sides(X[i], hy.sides, space.L, space.tol) for i ∈ 1:nv]
    hp  = zeros(T2, nv)
    if !isempty(hy.groups)
        bnd = PFEMDraw.boundary_vertices(mesh.e2n[1:3, :], nv)
        for g ∈ hy.groups, i ∈ group_vertices(g, space, X[1:nv], bnd)   # in order: a later group sets the vertex's
            if g.kind == "drained"                                         # whole condition, over the sides' (until
                dr[i], hp[i] = true, zero(T2)                              # 2026-11-16 a head above its surface or an
            elseif g.kind == "pressure"                                    # unsaturated seepage face could not free a
                dr[i], hp[i] = true, T2(f * g.values["p"])                 # vertex held before)
            elseif g.kind == "head"                              # held below its surface, free (no flux) above
                hw = f * g.values["hw"]
                dr[i], hp[i] = hw > mesh.x[i][2] ? (true, T2(hy.ρw * P.G * (hw - mesh.x[i][2]))) : (false, zero(T2))
            else                                                 # seepage: held at zero where saturated, free where not
                pw === nothing && throw(ArgumentError("hydraulic_points: a seepage face needs the pore pressure pw"))
                dr[i], hp[i] = pw[i] ≥ 0, zero(T2)
            end
        end
    end
    return HydraulicPoints{T2}(n, k, hy.Kw, hy.ρw, collect(Bool, dr), hy.retention; held=hp)
end
function hydraulic_points(C::Continuum, B::Body; f::Real=1)
    return hydraulic_points(C.space, C.physics, B.mesh; B.u, B.J, B.pw, f)
end
function hydraulic_points(B::Body; f::Real=1)
    return hydraulic_points(body_space(B), B.physics, B.mesh; B.u, B.J, B.pw, f)
end

# the space of the continuum the body discretizes
function body_space(B::Body)
    B.discretization === nothing && throw(ArgumentError("the body has no continuum (build it with Body(D))"))
    return B.discretization.continuum.space
end

"""
    continuum_body(mesh, C::Continuum; spacing=nothing) -> Body

What `Body(D)` builds through: a body of the mesh `mesh` made of the continuum `C`: each quadrature point's model and
density from its zone, the elastic law, the nodes' fixity from the sides (`side_fixity`) and the group conditions
(`body_groups`); `spacing`, the particles' (one per vertex, for the remesh); its physics in force `C.physics`, its
initial state `C.time.initial` (`initial_state!`). Without mechanics the body is rigid: no model (`nothing` at every
point), no density, nothing held; a `Problem` then refuses a period solving its displacement, and its temperature and
pore pressure are solved through it.
"""
function continuum_body(mesh::TriMesh{T2}, C::Continuum; spacing=nothing) where {T2}
    m, space = C.physics.mechanics, C.space
    B = if m === nothing
        Body(mesh, nothing, zero(T2); spacing)
    else
        xq = FiniteElements(mesh).xq
        zq = [zone_index(space.zones, x) for x ∈ xq]
        models = zone_models(m.model, space.zones)
        ρz     = zone_values(m.ρ, space.zones, "Mechanics ρ")
        nv     = mesh.nv
        groups = isempty(m.groups) ? nothing : body_groups(m.groups, space, mesh.x[1:nv], mesh.e2n[1:3, :])
        Body(mesh, [models[z] for z ∈ zq], [ρz[z] for z ∈ zq]; m.law, fixed=side_fixity(space, m), spacing, groups)
    end
    B.physics = C.physics
    initial_state!(B, C)
    return B
end

"""
    initial_state!(B, C) -> B

The continuum's initial temperature and pore pressure (`C.time.initial`) set on the body's vertices, each one not
given left as it is (0). Given as a function, its value at the vertex. Given by zone, each vertex takes the zones of
its elements (each element's zone at its centroid): one zone, its value; between zones, for the pore pressure the mean
of theirs, for the temperature that of their mean heat content, one value per zone whatever the number of its
elements, with the zones' mean porosity and grains' heat capacity (`mean_enthalpy_temperature`, a stated choice: a
vertex on a frozen inclusion's edge then holds half its share of ice, so the inclusion holds its own ice,
`dump/thermal/th2.jl`). (In the case layer until the continuum had a time, with the mean of the grains' density times
the mean of their specific heat; the same where the zones' grains agree, as in every case file.)
"""
function initial_state!(B::Body{T2}, C::Continuum) where {T2}
    ini = C.time.initial
    ini.T === nothing && ini.pw === nothing && return B
    nv, X = B.mesh.nv, B.mesh.x .- B.u
    zs = [Set{Int}() for _ ∈ 1:nv]
    for e ∈ axes(B.mesh.e2n, 2)
        v = B.mesh.e2n[1:3, e]
        c = sum(X[v]) / 3
        z = zone_index(C.space.zones, c)
        foreach(i -> push!(zs[i], z), v)
    end
    if ini.T !== nothing
        if ini.T isa Function
            B.T[1:nv] .= [T2(ini.T(X[i])) for i ∈ 1:nv]
        else
            th = thermal_points(C, B)
            Tz = zone_values(ini.T, C.space.zones, "Initial T")
            nz = zone_values(C.physics.thermal.n, C.space.zones, "Thermal n")
            Cz = zone_values(C.physics.thermal.Cs, C.space.zones, "Thermal Cs")
            function vertex_temperature(z)
                isempty(z) && return 0.0
                length(z) == 1 && return Tz[first(z)]
                mean(v) = sum(k -> v[k], z) / length(z)
                return mean_enthalpy_temperature(th, mean(nz), mean(Cz), [Tz[k] for k ∈ z])
            end
            B.T[1:nv] .= [vertex_temperature(z) for z ∈ zs]
        end
    end
    if ini.pw !== nothing
        if ini.pw isa Function
            B.pw[1:nv] .= [T2(ini.pw(X[i])) for i ∈ 1:nv]
        else
            pz = zone_values(ini.pw, C.space.zones, "Initial pw")
            B.pw[1:nv] .= [isempty(z) ? 0.0 : sum(k -> pz[k], z) / length(z) for z ∈ zs]
        end
    end
    return B
end

"""
    Body(D::Discretization) -> Body

The continuum `D` discretizes, meshed as `D` says (`discretize`): `continuum_body(mesh, D.continuum; spacing)`, the
particles' spacing the zones' element sizes (or the one given with a mesh); the body keeps `D` (`B.discretization`: the
continuum, its space and its history, and their time steps) and the physics in force (`B.physics`, the continuum's
until a period gives another). What the periods solve.
"""
function Body(D::Discretization)
    m = discretize(D)
    B = continuum_body(m.mesh, D.continuum; spacing=m.spacing)
    B.discretization = D
    return B
end
