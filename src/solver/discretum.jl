# The discretum (the solution on its mesh), and the mechanical conditions its particles' places give its nodes.

export Discretum, stand_under!, standing

"""
    State{T2,ST}

The material's history at the quadrature points (`NQ × elements` each): a step starts from it, an accepted step
writes it, a remesh maps it (`map_state`).

# Fields
- `ϵ ::Matrix{ST}`: the elastic strain (logarithmic for Hencky; at zero and unread for the hypoelastic law).
- `τ ::Matrix{KirchhoffStress{T2}}`: the Kirchhoff stress [Pa].
- `ϵp ::Matrix{T2}`: the equivalent plastic strain.
- `J ::Matrix{T2}`: `det F`, from the initial configuration.
"""
struct State{T2,ST}
    ϵ    ::Matrix{ST}
    τ    ::Matrix{KirchhoffStress{T2}}
    ϵp   ::Matrix{T2}
    J    ::Matrix{T2}
end
# a state at rest on `dims = (NQ, elements)` points, with the strain type of the elastic `law`
function State(::Type{T2}, dims::Tuple{Int,Int}, law) where {T2}
    return State(fill(zero(strain_type(law, T2)), dims), fill(zero(KirchhoffStress{T2}), dims), zeros(T2, dims),
                 ones(T2, dims))
end

"""
    Properties{T2,MD}

The material at the quadrature points (`NQ × elements` each), fixed for a run. `discretize` copies it from the zones
(`point_properties`); a script may then overwrite it point by point (`set_properties!`). Through a remesh a new point
takes the values of an old point of its element, so a random field keeps its values. Only what is given is stored,
the rest derived (as in FEMTools).

# Fields
- `model ::MD`: the constitutive model at each point, a `Matrix`; `nothing` for a rigid body.
- `ρs`, `n ::Union{Matrix{T2},Nothing}`: the grains' density [kg/m³] and the initial porosity `n₀` (the `Skeleton`'s).
- `cs`, `κs`, `β ::Union{Matrix{T2},Nothing}`: the grains' specific heat [J/(kg K)], conductivity [W/(m K)] and
  thermal expansion [1/K] (the `ThermalSkeleton`'s).
- `k ::Union{Matrix{T2},Nothing}`: the hydraulic conductivity [m/s] (the `HydraulicSkeleton`'s; read times `J^kJ`).
- `dc`, `dφ`, `ηc ::Union{Matrix{T2},Nothing}`: the ice cementation's largest added cohesion [Pa], friction angle
  [rad] and shape factor (the `Freezing`'s).

A property is `nothing` where the skeleton lacks its part. One flat array per name (a stated choice: grouping them by
part would only add a level).
"""
struct Properties{T2,MD}
    model ::MD
    ρs    ::Union{Matrix{T2},Nothing}
    n     ::Union{Matrix{T2},Nothing}
    cs    ::Union{Matrix{T2},Nothing}
    κs    ::Union{Matrix{T2},Nothing}
    β     ::Union{Matrix{T2},Nothing}
    k     ::Union{Matrix{T2},Nothing}
    dc    ::Union{Matrix{T2},Nothing}
    dφ    ::Union{Matrix{T2},Nothing}
    ηc    ::Union{Matrix{T2},Nothing}
end
# the properties `p` taken at the old points `src[q, e] = (qo, eo)` (a remesh's), each array a new copy
function Properties(p::Properties{T2}, src::Matrix{Tuple{Int,Int}}) where {T2}
    take(a) = a === nothing ? nothing : [a[qo, eo] for (qo, eo) ∈ src]
    m = take(p.model)
    return Properties{T2,typeof(m)}(m, take(p.ρs), take(p.n), take(p.cs), take(p.κs), take(p.β), take(p.k), take(p.dc),
                                    take(p.dφ), take(p.ηc))
end


"""
    MechanicalUnknown{T2}

The mechanical unknowns at every node, interpolated to the new nodes through a remesh. The temperature
`D.unknowns.T` [K] and the pore pressure `D.unknowns.pw` [Pa] are plain vectors at the vertices instead, carried by
the particles.

# Fields
- `u ::Vector{SVector{2,T2}}`: the total displacement [m].
- `v ::Vector{SVector{2,T2}}`: the velocity [m/s] (`Δu/Δt` or zero after a step without inertia).
"""
struct MechanicalUnknown{T2}
    u ::Vector{SVector{2,T2}}
    v ::Vector{SVector{2,T2}}
end

# the unknowns at zero of the fields `fields`, on `nn` nodes and `nv` vertices
function zero_unknowns(::Type{T2}, fields, nn::Int, nv::Int) where {T2}
    make(n) = n === :u ? MechanicalUnknown(zeros(SVector{2,T2}, nn), zeros(SVector{2,T2}, nn)) : zeros(T2, nv)
    names = Tuple(n for n ∈ keys(get_unknown_fields()) if n ∈ fields)
    return NamedTuple{names}(map(make, names))
end

"""
    Particles{T2}

What the particles (the vertices) carry through every remesh besides their unknowns. A particle the remesh adds takes
the mean spacing of its edge's ends and the places both ends are in (`remesh!`).

# Fields
- `spacing ::Vector{T2}`: each particle's spacing [m] (NaN until `discretize` sets it).
- `member ::Vector{UInt64}`: the places each particle belongs to, bit `g` for `places[g]`; the bits move with it, so
  a place follows the material.
- `places ::Vector{Place}`: the place behind each bit, given when conditions first name it (`place_bits!`).

A place first met after a remesh picks the added particles at their interpolated initial positions, so slightly other
particles than at the start (accepted, a stated choice: requiring every place at `discretize` would bind the
discretum to its evolution).
"""
struct Particles{T2}
    spacing ::Vector{T2}
    member  ::Vector{UInt64}
    places  ::Vector{Place}
end

"""
    LoadReached

The load the discretum is in equilibrium with, held by value; the next period's load goes on from it (`load!`,
`held_increment`).

# Fields
- `gravity ::Float64`: the gravity reached [m/s²].
- `factor ::Float64`: the factor reached of the places' forces and held displacements, 0 at first.
- `conditions ::Union{Conditions,Nothing}`: the conditions it was reached under (`nothing` at first).
"""
struct LoadReached
    gravity    ::Float64
    factor     ::Float64
    conditions ::Union{Conditions,Nothing}
end

"""
    Progress

What the discretum has gone through, as facts about the body (no count of periods: that needs a sequence).

# Fields
- `t ::Float64`: the time reached [s].
- `load ::LoadReached`: the load the body stands under.
- `conditions ::Union{Conditions,Nothing}`: the conditions in force over the last period (`nothing` before any),
  which `standing` returns; a period of heat alone changes them without reaching a load.
- `interrupted ::Bool`: whether an error stopped a period part way; `solve!` then refuses the discretum.
"""
mutable struct Progress
    t           ::Float64
    load        ::LoadReached
    conditions  ::Union{Conditions,Nothing}
    interrupted ::Bool
end
Progress() = Progress(0.0, LoadReached(0.0, 0.0, nothing), nothing, false)

# whether the discretum has moved: time gone by, or a load reached (`set_properties!`, `stand_under!` and `period_plan`
# ask)
function has_moved(D)
    return D.progress.t > 0 || D.progress.load.factor > 0 || D.progress.load.gravity != 0
end

"""
    standing(D) -> Conditions

The conditions the discretum stands under (`D.progress.conditions`): those of its last period, or those
`stand_under!` gave it. The low-level functions (`node_fixed`, `relax!`, …) read them when given no `conditions`.

# Throws
- `ArgumentError`: the discretum stands under no conditions yet.
"""
function standing(D)
    c = D.progress.conditions
    c === nothing && throw(ArgumentError("the discretum stands under no conditions yet: a first period gives them " *
                                         "(Period(; conditions=Conditions(…))), or stand_under!(D, c), or conditions=… " *
                                         "to a low-level function"))
    return c
end

"""
    stand_under!(D, c) -> D

Makes the discretum, at rest, stand under the conditions `c` (checked as `solve!` checks a period's), for a script
that drives the low-level functions without a sequence, or a sequence whose first period gives no conditions.

# Throws
- `ArgumentError`: the discretum has moved, or it cannot stand under `c`.
"""
function stand_under!(D, c::Conditions)
    has_moved(D) && throw(ArgumentError("stand_under!: the discretum has moved: its conditions are its periods'"))
    check_under(D, c; who="stand_under!")
    D.progress.conditions = c
    return D
end

# `c` checked against `D`: each condition for a field it has, on a place its space has (`check_conditions`), and each
# roller with a direction (`mechanical_table`, which also gives new places their bits); `who` names the caller
function check_under(D, c::Conditions; who::AbstractString)
    check_conditions(D.continuum.space, keys(D.unknowns), c; who)
    has_field(D, :u) && mechanical_table(D, c)
    return nothing
end


"""
    Discretum{T2,M,ST,U}

A continuum discretized by triangles: the solution, never settings. It holds the state, updated Lagrangian (each
step's configuration is the next one's reference), and what the body has gone through. What holds and loads it comes
from the periods' conditions, which `solve!` passes, so the same discretum can be run with another sequence. A remesh
(`remesh!`) replaces its mesh and state.

# Fields
- `mesh ::M`: the current configuration, a `TriMesh`.
- `state ::State{T2,ST}`: the history at the quadrature points.
- `properties ::Properties{T2}`: the material at the quadrature points.
- `unknowns ::U`: the continuum's fields by name, exactly those it has: `u` a `MechanicalUnknown`, `T` and `pw`
  vectors at the vertices (a rigid body has no `u`, a dry one no `pw`).
- `particles ::Particles{T2}`: what the particles carry of their own.
- `continuum ::Continuum`: the continuum it discretizes, a reference.
- `mixed ::Bool`: whether the mechanics takes the mixed formulation (a choice in space: `discretize`'s).
- `progress ::Progress`: what it has gone through.

# Constructors
- `discretize(C; …)`, `discretize(C, mesh; …)`. The positional constructor checks the unknowns against the
  continuum's fields.
"""
mutable struct Discretum{T2,M,ST,U<:NamedTuple}
    mesh           ::M
    state          ::State{T2,ST}
    properties     ::Properties{T2}
    unknowns       ::U
    particles      ::Particles{T2}
    continuum      ::Continuum
    mixed          ::Bool
    progress       ::Progress
    function Discretum(mesh::M, state::State{T2,ST}, properties::Properties{T2}, unknowns::U, particles::Particles{T2},
                       continuum::Continuum, mixed::Bool, progress::Progress) where {T2,M,ST,U<:NamedTuple}
        keys(unknowns) == field_names(continuum.fields) &&
            all(((k, x),) -> x isa (k === :u ? MechanicalUnknown : Vector{T2}), pairs(unknowns)) ||
            throw(ArgumentError("Discretum: the unknowns $(keys(unknowns)) are not the continuum's fields " *
                                "$(field_names(continuum.fields)), a MechanicalUnknown for u, a vector for each other"))
        return new{T2,M,ST,U}(mesh, state, properties, unknowns, particles, continuum, mixed, progress)
    end
end

# a discretum at rest on `mesh` (for `discretize`): its fields' unknowns at zero, the particles' `spacing` (one per
# vertex, or NaN when not given), in no place yet
function new_discretum(mesh::TriMesh{T2}, state::State{T2}, props::Properties{T2}, C::Continuum, mixed::Bool;
                       spacing=nothing) where {T2}
    unknowns = zero_unknowns(T2, field_names(C.fields), length(mesh.x), mesh.nv)
    return Discretum(mesh, state, props, unknowns,
             Particles(isnothing(spacing) ? fill(T2(NaN), mesh.nv) : T2.(spacing), zeros(UInt64, mesh.nv), Place[]),
             C, mixed, Progress())
end

# whether the discretum has the field `name` (`:u`, `:T`, `:pw`)
function has_field(D::Discretum, name::Symbol)
    return haskey(D.unknowns, name)
end

# the nodes' displacement, `nothing` for a rigid body (the evaluators' `u`)
function nodal_displacement(D::Discretum)
    return has_field(D, :u) ? D.unknowns.u.u : nothing
end

"""
    initial_positions(D) -> Vector{SVector{2,T2}}

Each node's position in the initial configuration, `x − u`; the current one for a rigid body, which never moves.
"""
function initial_positions(D::Discretum)
    has_field(D, :u) || return copy(D.mesh.x)
    return D.mesh.x .- D.unknowns.u.u
end

"""
    mechanical_table(D, c=standing(D)) -> (; member, held, shift, force, traction)

The mechanical conditions on places of `c`, read on the particles of `D` (see `mechanical_table(on, member, bit, X)`),
the rollers' directions from their initial positions `x − u`. A place met for the first time gets its bit.
"""
function mechanical_table(D::Discretum, c::Conditions=standing(D))
    on = mechanical_on(c)
    place_bits!(D, first.(on))
    X  = initial_positions(D)[1:D.mesh.nv]
    ps = D.particles.places
    return mechanical_table(on, D.particles.member, p -> findfirst(isequal(p), ps), X)
end

"""
    place_bits!(D, places) -> D

Gives each place of `places` that the particles do not know yet (compared by value) the next bit, set on the
particles it picks at their initial positions `x − u` (`place_vertices`). The bits then follow the particles through
every remesh, so the same place in a later period targets the same material.

# Throws
- `ArgumentError`: more than 64 places.
"""
function place_bits!(D::Discretum, places)
    P   = D.particles
    new = unique([p for p ∈ places if !any(isequal(p), P.places)])
    isempty(new) && return D
    nv  = D.mesh.nv
    add_places!(P.member, D.continuum.space, new, length(P.places), initial_positions(D)[1:nv],
                PFEMDraw.boundary_vertices(D.mesh.e2n[1:3, :], nv))
    append!(P.places, new)
    return D
end

"""
    place_picks(D, places) -> Function

A function `pick(place)` that returns the vertices whose bits hold `place`, after giving the places of `places` met
for the first time their bits (`place_bits!`). The temperature and the pore pressure read their places through it
(`thermal_points`, `hydraulic_points`), as the mechanics does through `mechanical_table`.
"""
function place_picks(D::Discretum, places)
    place_bits!(D, places)
    ps, m = D.particles.places, D.particles.member
    function pick(p)
        b = one(UInt64) << (findfirst(isequal(p), ps) - 1)
        return [k for k ∈ eachindex(m) if m[k] & b != 0]
    end
    return pick
end

# the walls under the conditions `c` (`Sides`): a node's held components from its position
function side_fixity(D::Discretum, c::Conditions=standing(D))
    return side_fixity(D.continuum.space, c)
end

# the elastic law of the discretum's skeleton (Hencky without one: a rigid body's state, never read)
function elastic_law(D::Discretum)
    return elastic_law(D.continuum.material.skeleton)
end

"""
    point_models(D) -> Matrix

The constitutive model at each quadrature point of `D` (`D.properties.model`, `m[q, e]`).
"""
function point_models(D::Discretum)
    return D.properties.model
end

"""
    node_fixed(mesh, fixity, member, held; force=nothing) -> Vector{SVector{2,Bool}}

Each node's fixed components: what its conditions on places hold (`held[g]` for each bit `g` of its `member`,
combined), or, under none, what the walls hold at its position (`fixity(x)`). So a place overrides the walls (a
`Free` place releases them), and places on one node add up (a corner under a wall's roller and a base's is held both
ways). A condition that only loads its place (`force[g] ≠ 0`) does not count (`holding`). An edge node is in the
places both its edge's vertices share, a bubble node in those all three share (`node_members`): in Coombs' column,
one element wide, the diagonals' middle nodes thus stay free (a stated choice; pins per particle would hold them).
"""
function node_fixed(mesh::TriMesh, fixity, member, held; force=nothing)
    return held_by(node_members(mesh, member), mesh.x, held, force, fixity)
end
# the rule for points with the condition bits `m` at the positions `x`: what their holding conditions hold (`holding`),
# else the walls' (`fixity`); read by `node_fixed`, `vertex_held` and the window's `boundary_preview`
function held_by(m::AbstractVector{UInt64}, x, held, force, fixity)
    hm = holding(held, force)
    return SVector{2,Bool}[m[k] & hm == 0 ? fixity(x[k]) : place_pin(m[k] & hm, held) for k ∈ eachindex(m)]
end
# the discretum's under the conditions `c`: its conditions on places (`mechanical_table`) and its walls (`side_fixity`)
# at the nodes' current positions; a `Step` reads it once (`S.fixed`)
function node_fixed(D::Discretum, c::Conditions=standing(D))
    t = mechanical_table(D, c)
    return node_fixed(D.mesh, side_fixity(D, c), t.member, t.held; force=t.force)
end

# each node's condition bits: a vertex's own; an edge node's, those both its edge's vertices share; a bubble node's,
# those all three share (`node_fixed`'s rule)
function node_members(mesh::TriMesh, member)
    nm = zeros(UInt64, length(mesh.x))
    nm[1:mesh.nv] .= member
    NN = size(mesh.e2n, 1)
    for e ∈ axes(mesh.e2n, 2)
        a, b, c = mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e]
        if NN ≥ 6
            for (k, (i, j)) ∈ enumerate(((a, b), (b, c), (c, a)))
                nm[mesh.e2n[3 + k, e]] = member[i] & member[j]
            end
        end
        if NN == 7
            nm[mesh.e2n[7, e]] = member[a] & member[b] & member[c]
        end
    end
    return nm
end

"""
    node_shift(D, c=standing(D)) -> Vector{SVector{2,T2}}

The displacement [m] each node of `D` is held at under the conditions `c`, at full load: for each held component,
the value of the last of the node's conditions that holds it (as in `node_fixed`); zero for the others. The steps
apply it in proportion to the load factor (`held_increment`).
"""
function node_shift(D::Discretum{T2}, c::Conditions=standing(D)) where {T2}
    t  = mechanical_table(D, c)
    nm = node_members(D.mesh, t.member)
    function value(m)
        u = zero(SVector{2,T2})
        for g ∈ eachindex(t.held)
            (m >> (g - 1)) & one(UInt64) == 1 || continue
            u = SVector(t.held[g][1] ? t.shift[g][1] : u[1], t.held[g][2] ? t.shift[g][2] : u[2])
        end
        return u
    end
    return [value(m) for m ∈ nm]
end

# the tractions' consistent nodal forces added into `F`, on each boundary edge in a traction's place
function traction_forces!(F, D::Discretum{T2}, t) where {T2}
    e2n = D.mesh.e2n
    NN  = size(e2n, 1)
    for (e, k, a, b) ∈ boundary_slots(D.mesh)
        m = t.member[a] & t.member[b]
        m == 0 && continue
        L = norm(D.mesh.x[a] - D.mesh.x[b])
        for g ∈ eachindex(t.force)
            (t.traction[g] && (m >> (g - 1)) & one(UInt64) == 1) || continue
            f = t.force[g] * L
            if NN ≥ 6
                F[a] += f / 6; F[b] += f / 6; F[e2n[3 + k, e]] += 4f / 6
            else
                F[a] += f / 2; F[b] += f / 2
            end
        end
    end
    return F
end

"""
    node_force(D, c=standing(D)) -> Vector{SVector{2,T2}}

The force [N/m] on each node of `D` under the conditions `c`, at full load, as dead loads on the current
configuration. A force on a place is shared equally by its nodes (as in `node_fixed`), so the resultant is the
place's (a stated choice for a point load). A traction [Pa] gives consistent nodal forces on each boundary edge in its
place: `t L/6, 4t L/6, t L/6` on a quadratic edge, `t L/2` at each end of a linear one (exact for a uniform traction).
Equal shares would put q/3 on each corner of a quadratic edge instead of q/6, and a column one element wide then
settled 2.3–3% too much at its corners (`dump/hydro/oedometer.jl`).
"""
function node_force(D::Discretum{T2}, c::Conditions=standing(D)) where {T2}
    t  = mechanical_table(D, c)
    nm = node_members(D.mesh, t.member)
    F  = zeros(SVector{2,T2}, length(nm))
    any(t.traction) && traction_forces!(F, D, t)
    for g ∈ eachindex(t.force)
        (iszero(t.force[g]) || t.traction[g]) && continue
        ns = [n for n ∈ eachindex(nm) if (nm[n] >> (g - 1)) & one(UInt64) == 1]
        isempty(ns) && continue
        for n ∈ ns
            F[n] += t.force[g] / length(ns)
        end
    end
    return F
end

# the condition bits that decide what their nodes hold: all but a load's (a condition holding nothing, with a force,
# leaves its nodes to the walls or their other conditions)
function holding(held, force)
    m = typemax(UInt64)
    force === nothing && return m
    for g ∈ eachindex(held)
        (!any(held[g]) && !iszero(force[g])) && (m &= ~(one(UInt64) << (g - 1)))
    end
    return m
end

# the components held by the conditions whose bits are set in `m`
function place_pin(m::UInt64, held)
    p = SVector(false, false)
    for g ∈ eachindex(held)
        (m >> (g - 1)) & one(UInt64) == 1 && (p = p .| held[g])
    end
    return p
end

"""
    vertex_pins(D, c=standing(D)) -> Vector{SVector{2,Bool}}

The components each particle (vertex) of `D` is held in by the conditions of `c` on its places, walls not counted.
"""
function vertex_pins(D, c::Conditions=standing(D))
    t = mechanical_table(D, c)
    return [place_pin(m, t.held) for m ∈ t.member]
end

# each particle's (vertex's) held components under `c` at the positions `xv`: its places', else its position's
# (`node_fixed`'s rule)
function vertex_held(D, c::Conditions=standing(D), xv=D.mesh.x)
    t = mechanical_table(D, c)
    return held_by(t.member, xv, t.held, t.force, side_fixity(D, c))
end

# the strain a law stores: Hencky's logarithmic strain; the hypoelastic law's, unused (it updates the stress)
function strain_type(::HenckySolid, ::Type{T2}) where {T2}
    return LogarithmicStrain{T2}
end
function strain_type(::HypoelasticSolid, ::Type{T2}) where {T2}
    return InfinitesimalStrain{T2}
end

# the pressure the law and its return map work on (`plastic_step`): Kirchhoff for Hencky, Cauchy (`τ/J`) for the
# hypoelastic law; and the Kirchhoff stress with that pressure set to `p`
@inline function law_pressure(::HenckySolid, τ::KirchhoffStress, J)
    return τ.p
end
@inline function law_pressure(::HypoelasticSolid, τ::KirchhoffStress, J)
    return τ.p / J
end
@inline function with_pressure(::HenckySolid, τ::KirchhoffStress, p, J)
    return KirchhoffStress(p, τ.dev)
end
@inline function with_pressure(::HypoelasticSolid, τ::KirchhoffStress, p, J)
    return KirchhoffStress(J * p, τ.dev)
end
