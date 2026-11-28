# `discretize`: the continuum's space meshed (`discretization_plan`, `mesh_space`) and the discretum made on it
# (`make_discretum`), with its points' properties and its fields' initial values.

export discretize, set_properties!, property_points

"""
    make_discretum(mesh, C, mixed; spacing=nothing) -> Discretum

Builds the discretum of `C` on `mesh` for `discretize`: the points' properties from their zones
(`point_properties`), the particles with their `spacing` and in no place yet, the unknowns at their initial values
(`initial_values!`). Without the displacement the body is rigid: no density, nothing held, and the temperature and
the pore pressure are solved on the fixed mesh.
"""
function make_discretum(mesh::TriMesh{T2}, C::Continuum, mixed::Bool; spacing=nothing) where {T2}
    space, sk = C.space, C.material.skeleton
    _, zq = initial_zones(space, mesh, nothing)              # each point's zone, read once here (`point_properties`)
    props = sk === nothing ? Properties{T2,Nothing}(ntuple(_ -> nothing, 10)...) : point_properties(space, sk, zq)
    D = new_discretum(mesh, State(T2, size(zq), elastic_law(sk)), props, C, mixed; spacing)
    initial_values!(D, C, zq)
    return D
end

"""
    property_points(D) -> Matrix{SVector{2,T2}}

Each quadrature point's initial position (`NQ × elements`): where to sample a random field for `set_properties!`.
"""
function property_points(D::Discretum)
    return point_positions(D.mesh, initial_positions(D))
end

"""
    set_properties!(D; c₀, ϕ₀, ψ₀, cᵣ, Hp, pT, Gc, Kc, E, ν, ρs, n, cs, κs, β, k, dc, dφ, ηc) -> D

Overwrites the points' properties (`D.properties`) before the discretum moves, each value a number or an
`NQ × elements` array (at `property_points`). A model parameter is set through each point's model constructor
(`with_parameters`), so its checks run. `E` and `ν` become `Gc` and `Kc`, the one not given taken from the point's
model, and `c₀` alone also sets `cᵣ` (no softening, as in the case layer). Every property is range-checked as the
skeleton's (`check_model`).

# Throws
- `ArgumentError`: a discretum that has moved; a property that is not one, or not of the point's model; an array not
  `NQ × elements`; a value out of its range.
"""
function set_properties!(D::Discretum{T2}; kw...) where {T2}
    has_moved(D) &&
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
    initial_values!(D, C, zq) -> D

Sets the temperature and the pore pressure at the vertices to their initial values (`C.fields`); a profile or a
function is evaluated at the vertex's initial position (`value_at`). A value by zone takes the zones of the vertex's
elements' points (`zq`). Between zones a vertex takes their mean pore pressure, and the temperature of their mean heat
content, each zone counted once (`mean_enthalpy_temperature`, a stated choice): a vertex on a frozen inclusion's edge
then holds half its share of ice, so the inclusion holds its own ice (`dump/thermal/th2.jl`).
"""
function initial_values!(D::Discretum{T2}, C::Continuum, zq::AbstractMatrix{Int}) where {T2}
    ini, M = C.fields, C.material
    ini.T === nothing && ini.pw === nothing && return D
    nv, X = D.mesh.nv, initial_positions(D)
    zs = [Set{Int}() for _ ∈ 1:nv]                           # each vertex's zones: those of its elements' points
    for e ∈ axes(D.mesh.e2n, 2), q ∈ axes(zq, 1), i ∈ D.mesh.e2n[1:3, e]
        push!(zs[i], zq[q, e])
    end
    if ini.T !== nothing
        if !(ini.T isa ByZone)
            D.unknowns.T[1:nv] .= [T2(value_at(ini.T, X[i], M.water.ρw)) for i ∈ 1:nv]
            ini.T isa Linear && (Tmin = minimum(view(D.unknowns.T, 1:nv))) ≤ 0 &&   # a profile, where the body is
                throw(ArgumentError("discretize: the initial temperature (Linear) falls to $Tmin K in the body: positive (in K)"))
        else                                                 # the material's curves at the points (no condition)
            th = thermal_points(C.space, M, nothing, D.mesh, D.properties; u=nodal_displacement(D), D.state.J)
            Tz = zone_values(ini.T, C.space.zones, "Fields T")
            nz = zone_values(M.skeleton.n, C.space.zones, "Skeleton n")
            Cz = grains_capacity(M.skeleton, C.space.zones)
            function vertex_temperature(z)
                isempty(z) && return 0.0
                length(z) == 1 && return Tz[first(z)]
                mean(v) = sum(k -> v[k], z) / length(z)
                return mean_enthalpy_temperature(th, mean(nz), mean(Cz), [Tz[k] for k ∈ z])
            end
            D.unknowns.T[1:nv] .= [vertex_temperature(z) for z ∈ zs]
        end
    end
    if ini.pw !== nothing
        if !(ini.pw isa ByZone)
            D.unknowns.pw[1:nv] .= [T2(value_at(ini.pw, X[i], M.water.ρw)) for i ∈ 1:nv]
        else
            pz = zone_values(ini.pw, C.space.zones, "Fields pw")
            D.unknowns.pw[1:nv] .= [isempty(z) ? 0.0 : sum(k -> pz[k], z) / length(z) for z ∈ zs]
        end
    end
    return D
end

"""
    discretize(C::Continuum; element=T7Element(), elements=nothing, h=nothing, min_angle=25.0, mixed=false) -> Discretum
    discretize(C::Continuum, mesh; spacing=nothing, mixed=false) -> Discretum

Makes the continuum `C` numerical in space, as `sequence` makes the evolution numerical in time. The zones are meshed
into elements `element` with no angle below `min_angle`, each asked for `elements` (a number, a `Dict` by zone name,
or a vector) or, from one element size `h` [m], `2A/h²` elements for its area `A`; or the mesh is given. `mixed`
selects the P2+/P1disc mixed formulation for the mechanics (a `T7Element` or `T7StraightElement`; a consolidation
always takes it), a choice in space since it makes the pressure an unknown. Everything is checked before meshing
(`discretization_plan`).

# Throws
- `ArgumentError`: as `discretization_plan` (the sizes, the domain, `mixed` without a P2+ element).

# Examples
```julia
C = Continuum(; space=Space(; L=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6]))]),
                material=Material(; skeleton), fields=Fields(; u=0))
D = discretize(C; h=0.5, mixed=true)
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
    return make_discretum(m.mesh, C, plan.mixed; spacing=m.spacing)
end
