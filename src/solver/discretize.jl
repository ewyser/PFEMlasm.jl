# The continuum discretized: `discretize` meshes its space (`discretization_plan`, `mesh_space`) and makes the discretum
# on it (`make_discretum`), its density, its initial state (moved from `evaluate.jl` and the `fem` layer's export,
# 2026-11-18: a discretum is the solver's).

export discretize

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
        new_discretum(mesh, State(zq, zeros(T2, size(zq)), sk === nothing ? HenckySolid() : sk.law), C, steps, mixed, C.physics, physics_fields(C.physics);
                 spacing, member)
    else
        ρz     = mixture_density(sk, C.physics.water, space.zones; wet=any(∈(physics_fields(C.physics)), (:T, :pw)))
        zone_models(sk.model, space.zones)                    # checked: one model per zone
        new_discretum(mesh, State(zq, T2[ρz[z] for z ∈ zq], sk.law), C, steps, mixed, C.physics, physics_fields(C.physics); spacing, member)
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
function initial_state!(D::Discretum{T2}, C::Continuum) where {T2}
    ini = C.time.initial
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
            th = thermal_points(C.space, C.physics, D.mesh; u=nodal_displacement(D), D.state.J, D.state.zone)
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
