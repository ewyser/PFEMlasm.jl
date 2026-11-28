# The continuum evaluated on a mesh (`continuum/` knows no mesh): the vertices a place picks, and the material and the
# conditions at the quadrature points and the vertices.

export thermal_points, hydraulic_points

# the vertices a place picks at the positions `X` (the initial ones, `x − u`), `bnd` the boundary ones: a side, every
# vertex on it; a shape, the boundary vertices in it; `Inside(shape)`, every vertex in it
function place_vertices(p::Symbol, space::Space, X, bnd)
    sd = (String(p),)
    return [i for i ∈ eachindex(X) if on_sides(X[i], sd, space.L, space.tol)]
end
function place_vertices(p::PFEMDraw.AbstractShape, space::Space, X, bnd)
    return PFEMDraw.group_members(p, X, bnd; tol=space.tol)
end
function place_vertices(p::Inside, space::Space, X, bnd)
    return PFEMDraw.group_members(p.shape, X; tol=space.tol)
end

# the vertices a place picks on `mesh` at the initial positions (`x − u`, the current ones without `u`), tested anew
# at each call: the pick for a mesh without particles (the mesh-only `thermal_points`, `hydraulic_points`)
function geometric_picks(space::Space, mesh::TriMesh, u)
    nv  = mesh.nv
    X   = u === nothing ? mesh.x[1:nv] : [mesh.x[i] - u[i] for i ∈ 1:nv]
    bnd = PFEMDraw.boundary_vertices(mesh.e2n[1:3, :], nv)
    return p -> place_vertices(p, space, X, bnd)
end

# the walls of the conditions `C` (a `SideCondition` by side name, `Free` where none is given) on the space's domain,
# as a `Sides` tested at the nodes' current positions
function side_fixity(space::Space, C::Conditions)
    return side_fixity(space, walls(C))
end
function side_fixity(space::Space, sides::AbstractDict)
    kind(sd) = get(sides, sd, Free())
    return Sides((space.L[1], space.L[2]); left=kind("left"), right=kind("right"), bottom=kind("bottom"), top=kind("top"),
                 tol=space.tol)
end

# the most places (and mechanical conditions on places) a particle's bits hold: a `UInt64`'s
max_places() = 64

"""
    place_membership(space, places, xv, tri) -> Vector{UInt64}

The places each vertex `xv` of the triangles `tri` belongs to, as bits: bit `g` for `places[g]`, picked by
`place_vertices`. The discretum keeps such bits for its particles (`D.particles.member`).

# Throws
- `ArgumentError`: more than 64 places.
"""
function place_membership(space::Space, places::AbstractVector, xv, tri)
    member = zeros(UInt64, length(xv))
    return add_places!(member, space, places, 0, xv, PFEMDraw.boundary_vertices(tri, length(xv)))
end
# sets the places' bits in `member`, the first place's bit `n + 1` (`n` places already held)
function add_places!(member, space::Space, places, n::Int, X, bnd)
    n + length(places) ≤ max_places() ||
        throw(ArgumentError("at most $(max_places()) places, got $(n + length(places))"))
    for (g, p) ∈ enumerate(places), k ∈ place_vertices(p, space, X, bnd)
        member[k] |= one(UInt64) << (n + g - 1)
    end
    return member
end

"""
    mechanical_table(on, member, bit, X) -> (; member, held, shift, force, traction)

The mechanical conditions on places `on` (`place => what`, the walls apart) read on the particles, whose places are
the bits `member` (place `p` at bit `bit(p)`). For each condition `j` it returns:
- `member`: each particle's conditions as bits (condition `j` at bit `j`);
- `held`: the components it holds: none for `Free`, both for `Fixed`, those given for a `Displacement`;
- `shift`: the displacement [m] it holds them at, at full load;
- `force`: the force [N/m] on its place at full load, or the traction [Pa] of a `Traction`;
- `traction`: whether it is a `Traction`.

A `Roller` on a shape holds z if its particles spread wider in x than in z at their initial positions `X`, else x (a
stated choice).

# Throws
- `ArgumentError`: a roller on fewer than two nodes (no direction: use `Fixed`), more than 64 conditions.
"""
function mechanical_table(on::AbstractVector, member::AbstractVector{UInt64}, bit, X)
    length(on) ≤ max_places() || throw(ArgumentError("at most $(max_places()) mechanical conditions on places, got $(length(on))"))
    table    = zeros(UInt64, length(member))
    held     = SVector{2,Bool}[]
    shift    = SVector{2,Float64}[]
    force    = SVector{2,Float64}[]
    traction = Bool[]
    for (j, p) ∈ enumerate(on)
        c   = last(p)
        b   = one(UInt64) << (bit(first(p)) - 1)
        ks  = [k for k ∈ eachindex(member) if member[k] & b != 0]
        push!(held, c isa Roller ? roller_components(first(p), X, ks) : held_components(c))
        push!(shift, held_shift(c))
        push!(force, place_load(c))                          # a dead load: nothing held, the walls' kept
        push!(traction, c isa Traction)
        for k ∈ ks
            table[k] |= one(UInt64) << (j - 1)
        end
    end
    return (; member=table, held, shift, force, traction)
end

# the mechanical conditions on places `on` at the vertices `xv` of the triangles `tri`, as the window and the case layer
# show them (`case_groups`)
function vertex_table(on::AbstractVector, space::Space, xv, tri)
    places = unique(first.(on))
    return mechanical_table(on, place_membership(space, places, xv, tri), p -> findfirst(isequal(p), places), xv)
end

# the component a roller holds: across the direction its nodes `ks` spread over most (wider in x than in z: z)
function roller_components(place, xv, ks)
    length(ks) ≥ 2 || throw(ArgumentError("$(place_name(place)): a roller needs at least two nodes to slide along; " *
                                          "it has $(length(ks)) (use Fixed)"))
    dx = maximum(k -> xv[k][1], ks) - minimum(k -> xv[k][1], ks)
    dz = maximum(k -> xv[k][2], ks) - minimum(k -> xv[k][2], ks)
    return dx ≥ dz ? SVector(false, true) : SVector(true, false)
end

# the nodes' initial positions (`x − u`, the current ones without `u`) and each quadrature point's zone there: what
# `discretize` turns into the points' properties (`point_properties`), and what the mesh-only evaluators read
function initial_zones(space::Space, mesh::TriMesh{T2}, u) where {T2}
    X   = u === nothing ? mesh.x : [mesh.x[i] - u[i] for i ∈ eachindex(mesh.x)]
    return X, [zone_index(space.zones, x) for x ∈ point_positions(mesh, X)]
end

# the quadrature points' positions (`NQ × elements`) for nodes at `X`, through the shape functions only (no geometry
# of the mesh); for `initial_zones` and `property_points`
function point_positions(mesh::TriMesh{T2}, X) where {T2}
    N   = quadrature_shapes(mesh.element, T2)
    e2n = mesh.e2n
    NN, NQ = size(e2n, 1), length(N)
    return [sum(N[q][a] * X[e2n[a, e]] for a ∈ 1:NN) for q ∈ 1:NQ, e ∈ axes(e2n, 2)]
end

# the grains' heat capacity per unit volume of grains `ρs·cs` [J/(m³ K)] by zone (`initial_values!`' mean between zones)
function grains_capacity(sk::Skeleton, zones)
    return zone_values(sk.ρs, zones, "Skeleton ρs") .* zone_values(sk.thermal.cs, zones, "ThermalSkeleton cs")
end

"""
    point_properties(space, sk, zq) -> Properties

Copies the skeleton `sk`'s values by zone to the points in the zones `zq` (`NQ × elements`): the `Properties` of a
discretum, or of the mesh-only evaluators. A part the skeleton lacks leaves its arrays `nothing`.
"""
function point_properties(space::Space, sk::Skeleton, zq::AbstractMatrix{Int})
    at(v, what) = v === nothing ? nothing : (vals = zone_values(v, space.zones, what); [vals[z] for z ∈ zq])
    of(part, f) = part === nothing ? nothing : at(getfield(part, f), "$(nameof(typeof(part))) $f")
    ms = sk.mechanical
    m  = ms === nothing ? nothing : (mz = zone_models(ms.model, space.zones); [mz[z] for z ∈ zq])
    th, hy, fr = sk.thermal, sk.hydraulic, sk.freezing
    return Properties{Float64,typeof(m)}(m, at(sk.ρs, "Skeleton ρs"), at(sk.n, "Skeleton n"), of(th, :cs), of(th, :κs),
                                         of(th, :β), of(hy, :k), of(fr, :dc), of(fr, :dφ), of(fr, :ηc))
end

# the porosity at the quadrature points: each point's initial `n₀`, or, when `deforming`, 1 − (1 − n₀)/J, clamped
function porosity(n0::AbstractMatrix, deforming::Bool, J, what)
    deforming || return n0
    J === nothing && throw(ArgumentError("$what: a deforming porosity needs the discretum's J"))
    return [clamp(1 - (1 - n0[i]) / J[i], 0.0, 1 - 1e-12) for i ∈ CartesianIndices(n0)]
end

"""
    thermal_points(space, M, c, mesh[, props]; u=nothing, J=nothing, pick) -> ThermalPoints
    thermal_points(D, c=standing(D)) -> ThermalPoints

The temperature's material `M` and the thermal conditions of `c`, evaluated on `mesh`. The points take their
properties from `props`, or else from their zones (`point_properties`), and their porosity from `J` when `deforming`.
The vertices the places pick (`pick(place)`, by default `place_vertices` at `x − u`) give the held vertices and the
convective edges; `c = nothing` gives the material's curves alone. `thermal_points(D, c)`, the drivers' form, reads
the discretum and its particles' bits (`place_picks`). The arrays are the properties' own, not copies.
"""
function thermal_points(space::Space, M::Material, c::Union{Conditions,Nothing}, mesh::TriMesh{T2}; u=nothing,
                        J=nothing, pick=nothing) where {T2}
    _, zq = initial_zones(space, mesh, u)
    return thermal_points(space, M, c, mesh, point_properties(space, M.skeleton, zq); u, J, pick)
end
function thermal_points(space::Space, M::Material, c::Union{Conditions,Nothing}, mesh::TriMesh{T2}, props::Properties;
                        u=nothing, J=nothing, pick=nothing) where {T2}
    M.skeleton === nothing && throw(ArgumentError("thermal_points: no skeleton"))
    M.skeleton.thermal === nothing && throw(ArgumentError("thermal_points: the skeleton has no thermal part (ThermalSkeleton)"))
    tg = c === nothing ? Pair{Place,AbstractCondition}[] : thermal_on(c)
    sk, wa, ic = M.skeleton, M.water, M.ice
    nv  = mesh.nv
    e2n = mesh.e2n
    n   = porosity(props.n, sk.deforming, J, "Skeleton")
    held, Tb = falses(nv), zeros(nv)
    conv = Dict{Int,NTuple{2,Float64}}()
    if !isempty(tg)
        pick = something(pick, geometric_picks(space, mesh, u))
        for (p, cd) ∈ tg, k ∈ pick(p)                                  # in order: a later one sets the vertex's
            apply_thermal!(held, Tb, conv, cd, k)                          # whole condition, held or convective
        end
    end
    edges = [(a, b) for (a, b) ∈ boundary_edges(mesh) if haskey(conv, a) && haskey(conv, b)]
    none(a) = something(a, zeros(T2, size(props.n)))          # no freezing part: no cementation
    return ThermalPoints(n, props.ρs .* props.cs, props.κs, wa.ρw, wa.cw, wa.κw, ic.ρc, ic.cc, ic.κc,
                         ic.Lf, freezing_curve(sk), collect(held), Tb, edges, [conv[a][1] for (a, _) ∈ edges],
                         [conv[a][2] for (a, _) ∈ edges], props.β, none(props.dc), none(props.dφ), none(props.ηc),
                         sk.thermal.χ)
end
function thermal_points(D::Discretum, c::Conditions=standing(D))
    has_field(D, :T) || throw(ArgumentError("thermal_points: the body has no temperature"))
    pick = place_picks(D, first.(thermal_on(c)))
    return thermal_points(D.continuum.space, D.continuum.material, c, D.mesh, D.properties; u=nodal_displacement(D),
                          D.state.J, pick)
end

"""
    hydraulic_points(space, M, c, mesh[, props]; u=nothing, J=nothing, pw=nothing, f=1, held=f, gravity=1,
                     pick) -> HydraulicPoints
    hydraulic_points(D, c=standing(D); f=1, held=f, gravity=1), hydraulic_points(D, c, period, t) -> HydraulicPoints

The pore water's material `M` and the hydraulic conditions of `c`, evaluated on `mesh`. The points take their
properties from `props`, or else from their zones; the porosity follows `J` when `deforming`, the conductivity is
multiplied by `J^kJ`. The vertices the places pick (`pick(place)`) are held in order, a later condition winning
(`hydraulic_hold`):
- `Drained`: held at zero;
- `HeldPressure`: held at `held p`;
- `HydrostaticPressure`: held at `ρw G gravity (f s − z)` below the water's surface `s`, `z` the vertex's current
  height; free above it;
- `Seepage`: held at zero where `pw ≥ 0`, `pw` the pore pressure at the step's start (needed then).

`f` scales the surface (a `History`), `held` the held pressures and `gravity` the gravity. The discretum's forms
read its pore pressure and its particles' bits (`place_picks`); `hydraulic_points(D, c, period, t)` takes the
period's factors at its time `t`.
"""
function hydraulic_points(space::Space, M::Material, c::Conditions, mesh::TriMesh{T2}; u=nothing, J=nothing, pw=nothing,
                          f::Real=1, held::Real=f, gravity::Real=1, pick=nothing) where {T2}
    _, zq = initial_zones(space, mesh, u)
    return hydraulic_points(space, M, c, mesh, point_properties(space, M.skeleton, zq); u, J, pw, f, held, gravity, pick)
end
function hydraulic_points(space::Space, M::Material, c::Conditions, mesh::TriMesh{T2}, props::Properties; u=nothing,
                          J=nothing, pw=nothing, f::Real=1, held::Real=f, gravity::Real=1, pick=nothing) where {T2}
    M.skeleton === nothing && throw(ArgumentError("hydraulic_points: no skeleton"))
    M.skeleton.hydraulic === nothing &&
        throw(ArgumentError("hydraulic_points: the skeleton has no hydraulic part (HydraulicSkeleton)"))
    hg  = hydraulic_on(c)
    nv  = mesh.nv
    sk, wa = M.skeleton, M.water
    hy  = sk.hydraulic
    n   = porosity(props.n, sk.deforming, J, "Skeleton")
    k   = props.k                                            # the points' own, not written: scaled into a new array
    if hy.kJ != 0
        J === nothing && throw(ArgumentError("HydraulicSkeleton: a conductivity following J needs the discretum's J"))
        k = k .* J .^ hy.kJ
    end
    dr  = falses(nv)
    hp  = zeros(T2, nv)
    if !isempty(hg)
        pick = something(pick, geometric_picks(space, mesh, u))
        at  = (; f, held, ρwG=wa.ρw * c.G * gravity, pw)    # what a condition's value reads: the load, the water, pw
        for (p, cd) ∈ hg, i ∈ pick(p)                       # in order: a later one sets the vertex's
            dr[i], hp[i] = hydraulic_hold(cd, mesh.x[i], i, at, T2)    # whole condition, and may free it
        end
    end
    return HydraulicPoints{T2}(n, k, wa.Kw, wa.ρw, collect(Bool, dr), hy.retention; value=hp)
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
# holds the factors `f`, `held`, `ρw G` and the pore pressure at the step's start `pw` (a seepage face's test)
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
function hydraulic_points(D::Discretum, c::Conditions=standing(D); f::Real=1, held::Real=f, gravity::Real=1)
    has_field(D, :pw) || throw(ArgumentError("hydraulic_points: the body has no pore pressure"))
    pick = place_picks(D, first.(hydraulic_on(c)))
    return hydraulic_points(D.continuum.space, D.continuum.material, c, D.mesh, D.properties; u=nodal_displacement(D),
                            D.state.J, D.unknowns.pw, f, held, gravity, pick)
end
# the pore water on the discretum under `c` at the time `t` of the period `p`: the held pressures at the period's load
# factor (`load_factor`, its `History` or its ramp), as every load; a hydrostatic head under the gravity in force
# (`ramp_factor`) up to its surface, which a `History` scales (`water_factor`). So a ramped first period does not hold
# the full head on an unloaded skeleton
function hydraulic_points(D::Discretum, c::Conditions, p::Period, t::Real)
    return hydraulic_points(D, c; f=water_factor(p, t), held=load_factor(p, t), gravity=ramp_factor(p, t))
end

"""
    reference_density(D) -> Matrix{T2}

The density per reference volume [kg/m³] at each quadrature point (`NQ × elements`), derived from the properties
and the state, never stored: the grains and the water actually in the pores, `ρ₀ = (1 − n₀)ρs + n J Sw ρw`, the
pull-back of `ρ = (1 − n)ρs + n Sw ρw` (Sanavia et al. 2002, Eq 60; with a deforming porosity `n J = J − 1 + n₀`,
their Eq 67). `n` is the current porosity, `Sw` the saturation (1 without pore water), and `ρw` the water's density,
or 0 when the body has neither a temperature nor a pore pressure (its pores dry).
A `Step` takes it once, at the step's start (`S.ρ₀`), so the momentum's density lags one step (a stated choice;
Sanavia et al.'s is implicit, inside their Newton iteration).
"""
function reference_density(D::Discretum{T2}) where {T2}
    pr, M, J = D.properties, D.continuum.material, D.state.J
    sk  = M.skeleton
    ρw  = (has_field(D, :T) || has_field(D, :pw)) ? T2(M.water.ρw) : zero(T2)
    n   = porosity(pr.n, sk.deforming, J, "Skeleton")
    ret = has_field(D, :pw) ? sk.hydraulic.retention : Saturated()
    sat = !(ret isa Saturated)
    e2n = D.mesh.e2n
    N   = quadrature_shapes(D.mesh.element, T2)
    W   = p1_weights(Val(size(e2n, 1)), T2)
    ρ₀  = similar(J)
    for e ∈ axes(J, 2), q ∈ axes(J, 1)
        Sw = sat ? saturation(ret, dot(W * N[q], corners(D.unknowns.pw, e2n, e))) : one(T2)
        ρ₀[q, e] = (1 - pr.n[q, e]) * pr.ρs[q, e] + n[q, e] * J[q, e] * Sw * ρw
    end
    return ρ₀
end
