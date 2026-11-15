# The continuum evaluated on a mesh: its physics' values at the quadrature points and the vertices, the nodes its
# groups pick, and the body built from it. The numerics' reading of the continuum (`continuum/`), which knows no mesh.

export thermal_points, hydraulic_points

# the vertices a group picks (among the boundary ones `bnd`, unless the group is not a boundary condition) at their
# initial positions `X`
function group_vertices(g::Group, X, bnd, tol)
    g.boundary && return PFEMDraw.group_members(g.shape, X, bnd; tol)
    return PFEMDraw.group_members(g.shape, X; tol)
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

"""
    Body(D::Discretization, P::Physics) -> Body

A body meshed as `D` says (`discretize`) and made of `P` (`Body(mesh, P; spacing)`, the particles' spacing the zones'
element sizes): what is solved, from its two descriptions.
"""
function Body(D::Discretization, P::Physics)
    m = discretize(D)
    return Body(m.mesh, P; spacing=m.spacing)
end
