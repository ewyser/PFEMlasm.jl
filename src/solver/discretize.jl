# The continuum discretized: `discretize` meshes its space (`discretization_plan`, `mesh_space`) and makes the discretum
# on it (`make_discretum`), its density, its initial state (moved from `evaluate.jl` and the `fem` layer's export,
# 2026-11-18: a discretum is the solver's).

export discretize, set_properties!, property_points

"""
    make_discretum(mesh, C, steps, mixed; spacing=nothing) -> Discretum

What `discretize` builds through: a discretum of the mesh `mesh` made of the continuum `C` (its time discretization
`steps`, `mixed`): each quadrature point's properties copied from its zone (`point_properties`: the zones are the
continuum's from then on; a script may change a point's afterwards, `set_properties!`) and its density
(`mixture_density`), each particle's groups
(`space_membership`; the conditions on them are read from the physics in force, `mechanical_table`); `spacing`, the particles' (one per vertex, for the remesh); its physics in force `C.physics`, its
initial state `C.time.initial` (`initial_state!`). Without mechanics the discretum is rigid: no density, nothing held; a `Problem` then refuses a period solving its displacement, and its temperature and
pore pressure are solved through it.
"""
function make_discretum(mesh::TriMesh{T2}, C::Continuum, steps, mixed::Bool; spacing=nothing) where {T2}
    space, sk = C.space, C.physics.skeleton
    _, zq = initial_zones(space, mesh, nothing)              # each point's zone: translated into its properties here,
    member = space_membership(space, mesh.x[1:mesh.nv], mesh.e2n[1:3, :])   # once (`point_properties`)
    props = sk === nothing ? Properties{T2,Nothing}(ntuple(_ -> nothing, 10)...) : point_properties(space, sk, zq)
    fields = physics_fields(C.physics)
    law = sk === nothing ? HenckySolid() : sk.law
    D = new_discretum(mesh, State(T2, size(zq), law), props, C, steps, mixed, C.physics, fields; spacing, member)
    mechanical_table(D)                                      # checked: a roller has a direction
    initial_state!(D, C, zq)
    return D
end

"""
    property_points(D) -> Matrix{SVector{2,T2}}

Each quadrature point's initial position `X` (`NQ × elements`, through the shape functions at the nodes' `x − u`):
where to sample a field given in space (a random field of cohesion, conductivity, …) before `set_properties!`.
"""
function property_points(D::Discretum)
    return point_positions(D.mesh, initial_positions(D))
end

"""
    set_properties!(D; c₀, ϕ₀, ψ₀, cᵣ, Hp, pT, Gc, Kc, E, ν, ρs, n, cs, κs, β, k, dc, dφ, ηc) -> D

The points' properties overwritten (`D.properties`): each value a number (every point) or an `NQ × elements` array
(point by point: `property_points` gives where they are), after `discretize` copied each zone's and before the discretum
moves (refused once a period has been solved: the properties are fixed for a run, as the continuum's material). A
model's parameter is set by rebuilding each point's model through its own constructor (`with_parameters`, so its
checks run, e.g. `CappedDruckerPrager`'s), `E` and `ν` converted to `Gc`, `Kc` (`get_elastic_moduli`; the one not given
from the point's model), and `c₀` alone also setting `cᵣ` (no softening: the case layer's convention); every
property is range-checked as the skeleton's (`check_model`, positive densities, `0 ≤ n < 1`, …). The density
follows, derived (`reference_density`). What the zones gave stays in the continuum, which no longer describes these
points: a random field lives on the discretum only.

# Throws
- `ArgumentError`: a discretum that has moved; a property that is not one, or not of the point's model; an array not
  `NQ × elements`; a value out of its range.
"""
function set_properties!(D::Discretum{T2}; kw...) where {T2}
    (D.progress.solved > 0 || D.progress.t > 0) &&
        throw(ArgumentError("set_properties!: the discretum has moved: its properties are fixed for a run (set them " *
                            "after discretize, before solve!)"))
    pr, dims = D.properties, size(D.state.J)
    mkeys = (:Gc, :Kc, :Hp, :c₀, :cᵣ, :ϕ₀, :ψ₀, :pT, :E, :ν)
    pkeys = (:ρs, :n, :cs, :κs, :β, :k, :dc, :dφ, :ηc)
    for (key, v) ∈ kw
        key ∈ mkeys || key ∈ pkeys ||
            throw(ArgumentError("set_properties!: no property $key ($(join([mkeys..., pkeys...], ", ")))"))
        v isa Real || (v isa AbstractMatrix && size(v) == dims) ||
            throw(ArgumentError("set_properties!: $key is a number or an NQ × elements array $dims"))
    end
    val(v, i) = v isa Real ? v : v[i]
    model = pr.model
    mk = [key for key ∈ keys(kw) if key ∈ mkeys]
    if !isempty(mk)
        model === nothing && throw(ArgumentError("set_properties!: a rigid body has no constitutive model"))
        model = map(CartesianIndices(dims)) do i
            m  = pr.model[i]
            ch = Dict{Symbol,Any}()
            for key ∈ mk
                key ∈ (:E, :ν) && continue
                hasproperty(m, key) || throw(ArgumentError("set_properties!: $(nameof(typeof(m))) has no $key"))
                ch[key] = val(kw[key], i)
            end
            if :E ∈ mk || :ν ∈ mk                            # E and ν, the other one the point's
                E0 = 9m.Kc * m.Gc / (3m.Kc + m.Gc)
                ν0 = (3m.Kc - 2m.Gc) / (2(3m.Kc + m.Gc))
                ch[:Kc], ch[:Gc] = get_elastic_moduli(Float64(:E ∈ mk ? val(kw[:E], i) : E0), Float64(:ν ∈ mk ? val(kw[:ν], i) : ν0))
            end
            :c₀ ∈ mk && :cᵣ ∉ mk && hasproperty(m, :cᵣ) && (ch[:cᵣ] = ch[:c₀])   # no softening, as the case layer's
            mn = with_parameters(m; ch...)
            check_model(mn)
            mn
        end
    end
    ranges = (; ρs=(>(0), "positive"), n=(x -> 0 ≤ x < 1, "in [0, 1)"), cs=(>(0), "positive"),
              κs=(>=(0), "not negative"), k=(>(0), "positive"))
    function prop(key)
        old = getfield(pr, key)
        haskey(kw, key) || return old
        a = old === nothing ? zeros(T2, dims) : copy(old)
        for i ∈ CartesianIndices(dims)
            a[i] = val(kw[key], i)
        end
        if haskey(ranges, key)
            ok, what = ranges[key]
            all(ok, a) || throw(ArgumentError("set_properties!: $key must be $what"))
        end
        return a
    end
    D.properties = Properties{T2,typeof(model)}(model, (prop(key) for key ∈ pkeys)...)
    return D
end

# a model with its parameters `kw` replaced, made again through its own constructor (so checked), field by name
function with_parameters(m::T; kw...) where {T}
    return T((get(kw, f, getfield(m, f)) for f ∈ fieldnames(T))...)
end

"""
    initial_state!(D, C, zq) -> D

The continuum's initial temperature and pore pressure (`C.time.initial`) set on the discretum's vertices, each one not
given left as it is (0). Given as a function, its value at the vertex. Given by zone, each vertex takes the zones of
its elements' points (`zq`, the points' zones `make_discretum` translated: it runs inside `discretize`, before any
property is changed): one zone, its value; between zones, for the pore pressure the mean
of theirs, for the temperature that of their mean heat content, one value per zone whatever the number of its
elements, with the zones' mean porosity and grains' heat capacity (`mean_enthalpy_temperature`, a stated choice: a
vertex on a frozen inclusion's edge then holds half its share of ice, so the inclusion holds its own ice,
`dump/thermal/th2.jl`). (In the case layer until the continuum had a time, with the mean of the grains' density times
the mean of their specific heat; the same where the zones' grains agree, as in every case file.)
"""
function initial_state!(D::Discretum{T2}, C::Continuum, zq::AbstractMatrix{Int}) where {T2}
    ini = C.time.initial
    ini.T === nothing && ini.pw === nothing && return D
    nv, X = D.mesh.nv, initial_positions(D)
    zs = [Set{Int}() for _ ∈ 1:nv]                           # each vertex's zones: those of its elements' points
    for e ∈ axes(D.mesh.e2n, 2), q ∈ axes(zq, 1), i ∈ D.mesh.e2n[1:3, e]
        push!(zs[i], zq[q, e])
    end
    if ini.T !== nothing
        if ini.T isa Function
            D.thermal.T[1:nv] .= [T2(ini.T(X[i])) for i ∈ 1:nv]
        else
            th = thermal_points(C.space, C.physics, D.mesh, D.properties; u=nodal_displacement(D), D.state.J)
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
