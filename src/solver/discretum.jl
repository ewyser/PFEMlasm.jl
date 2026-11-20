# The discretum: its mesh, its state at the nodes and the quadrature points, the conditions its particles' places give.

export Discretum, State, Properties, Particles, Progress, LoadReached, stand_under!, standing, AbstractUnknown, MechanicalUnknown, ThermalUnknown, HydraulicUnknown

"""
    State{T2,ST}

The history of the material at the quadrature points (`NQ × elements` each): what a step starts from and what an
accepted step writes, mapped point by point through a remesh (`map_state`). What is fixed for the run is the point's
`Properties`; the elastic law is the skeleton's.

# Fields
- `ϵ ::Matrix{ST}`: the elastic strain: logarithmic for Hencky; for the hypoelastic law, which updates the stress, an
  `InfinitesimalStrain` left at zero (nothing reads it).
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
# the state at rest of `NQ × elements` points, the strain of the elastic `law`
function State(::Type{T2}, dims::Tuple{Int,Int}, law) where {T2}
    return State(fill(zero(strain_type(law, T2)), dims), fill(zero(KirchhoffStress{T2}), dims), zeros(T2, dims),
                 ones(T2, dims))
end

"""
    Properties{T2,MD}

The material at the quadrature points (`NQ × elements` each): what is fixed for a run, beside the `State`, what
evolves. `discretize` copies each zone's values to its points (`point_properties`), after which the zones are the
continuum's only; a script may then overwrite a property point by point (`set_properties!`: a random field of
cohesion or conductivity, as a material point carries its own in MPM), before the discretum moves. Through a remesh a
point keeps its values, a new point takes those of an old point of the element containing it (no fit: a random field
keeps its values). The rule is FEMTools': store what is given, derive the rest (the current porosity from `n` and `J`,
`ρs·cs`, the density).

# Fields
- `model ::MD`: the constitutive model (`Gc`, `Kc`, `Hp`, `c₀`, `cᵣ`, `ϕ₀`, …) at each point, a `Matrix`; `nothing`
  for a rigid body.
- `ρs`, `n`, `cs`, `κs`, `β`, `k`, `dc`, `dφ`, `ηc ::Union{Matrix{T2},Nothing}`: the grains' density [kg/m³] and the
  initial porosity `n₀` (the `Skeleton`'s own), the grains' specific heat [J/(kg K)], conductivity [W/(m K)] and
  thermal expansion [1/K] (its `ThermalSkeleton`'s), the hydraulic conductivity [m/s] (its `HydraulicSkeleton`'s, times
  `J^kJ` when read), the ice cementation's (its `Freezing`'s); `nothing` where the skeleton has not the part that
  gives it. Flat, one array per name, as `set_properties!` takes them (a stated choice: the parts at the points would
  only add a level; a part not given already leaves its arrays `nothing`).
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
# the properties of the points `src[q, e] = (qo, eo)` of `p` (a remesh's), each its own copy
function Properties(p::Properties{T2}, src::Matrix{Tuple{Int,Int}}) where {T2}
    take(a) = a === nothing ? nothing : [a[qo, eo] for (qo, eo) ∈ src]
    m = take(p.model)
    return Properties{T2,typeof(m)}(m, take(p.ρs), take(p.n), take(p.cs), take(p.κs), take(p.β), take(p.k), take(p.dc),
                                    take(p.dφ), take(p.ηc))
end


"""
    AbstractUnknown

The values of one field the discretum solves for (its primary unknowns), one type per field: `MechanicalUnknown` (the
displacement and the velocity at the nodes), `ThermalUnknown` (the temperature at the vertices), `HydraulicUnknown`
(the pore pressure at the vertices). A discretum holds one for each field its continuum has (`D.unknowns`, a
`NamedTuple` by the fields' names, `:u`, `:T`, `:pw`), and none for a field it has not: no `nothing` slot. The three
differ in where they live (`lives_at`) and what a remesh carries (`remesh_values`, `with_values`), each a method beside
its type.
"""
abstract type AbstractUnknown end

"""
    MechanicalUnknown{T2}

The mechanics' unknowns at the nodes (vertices, edge and bubble nodes), interpolated to the new nodes through a remesh
(the particles keep theirs).

# Fields
- `u ::Vector{SVector{2,T2}}`: the total displacement [m].
- `v ::Vector{SVector{2,T2}}`: the velocity [m/s] (the dynamic solve's, `step!`/`run!`; a step without inertia sets it,
  `Δu/Δt` or zero).
"""
struct MechanicalUnknown{T2} <: AbstractUnknown
    u ::Vector{SVector{2,T2}}
    v ::Vector{SVector{2,T2}}
end

"""
    ThermalUnknown{T2}

The temperature at the vertices (the particles), linear in each element, kept by the particles through a remesh.

# Fields
- `T ::Vector{T2}`: the temperature [K]; its initial value the continuum's (`Fields(; T)`).
"""
struct ThermalUnknown{T2} <: AbstractUnknown
    T ::Vector{T2}
end

"""
    HydraulicUnknown{T2}

The pore pressure at the vertices (the particles), linear in each element, kept by the particles through a remesh.

# Fields
- `pw ::Vector{T2}`: the pore pressure [Pa], positive in compression; its initial value the continuum's
  (`Fields(; pw)`).
"""
struct HydraulicUnknown{T2} <: AbstractUnknown
    pw ::Vector{T2}
end

# where an unknown lives: every node (the displacement), or the vertices, the particles (the temperature, the pore
# pressure)
function lives_at(::MechanicalUnknown)
    return :nodes
end
function lives_at(::ThermalUnknown)
    return :vertices
end
function lives_at(::HydraulicUnknown)
    return :vertices
end

# the values a remesh carries with the particles (a vertex unknown's), and the unknown made again from those the
# remesh gives (`remesh!`); the displacement and velocity are mapped by `remesh!` itself (every node)
function remesh_values(U::ThermalUnknown)
    return U.T
end
function remesh_values(U::HydraulicUnknown)
    return U.pw
end
function with_values(::ThermalUnknown, T)
    return ThermalUnknown(T)
end
function with_values(::HydraulicUnknown, pw)
    return HydraulicUnknown(pw)
end

# the unknowns of the fields `fields` (names: `:u`, `:T`, `:pw`, in `get_unknown_fields()`'s order) at zero, on a mesh
# of `nn` nodes and `nv` vertices
function zero_unknowns(::Type{T2}, fields, nn::Int, nv::Int) where {T2}
    make(n) = n === :u  ? MechanicalUnknown(zeros(SVector{2,T2}, nn), zeros(SVector{2,T2}, nn)) :
              n === :T  ? ThermalUnknown(zeros(T2, nv)) : HydraulicUnknown(zeros(T2, nv))
    names = Tuple(n for n ∈ keys(get_unknown_fields()) if n ∈ fields)
    return NamedTuple{names}(map(make, names))
end

"""
    Particles{T2}

What the particles (the vertices) carry of their own through every remesh, besides the unknowns at them: an added
particle takes its edge's ends' mean spacing and the places both are in (`remesh!`).

# Fields
- `spacing ::Vector{T2}`: each particle's spacing [m], what the remesh keeps (`remesh!`); NaN until set (`discretize` sets
  each zone's element size, or the spacing given with a mesh).
- `member ::Vector{UInt64}`: the places each particle belongs to, bit `g` for `places[g]`, whatever its position: a
  place follows the material. The conditions on the places are the periods', those in force read at each step, by
  every field (`mechanical_table`, `thermal_points`, `hydraulic_points`: `place_picks`).
- `places ::Vector{Place}`: the place behind each bit, in the order met: a place gets its bit the first time
  conditions bring it to the discretum (`place_bits!`: `solve!` resolves every period's before the first is run), its
  particles picked at their initial positions `x − u`. For a particle a remesh added, that position is interpolated,
  so a place first brought after a remesh may pick slightly other particles than had it been met at the start
  (accepted, a stated choice: requiring every place at `discretize` would bind the discretum to its evolution).
"""
struct Particles{T2}
    spacing ::Vector{T2}
    member  ::Vector{UInt64}
    places  ::Vector{Place}
end

"""
    LoadReached

The load a discretum stands under, a fact about the body, held by value: what it is in equilibrium with, which the
next period's ramp and held increments start from (`load!`, `held_increment`, `hold_period_start!`).

# Fields
- `gravity ::Float64`: the gravity reached [m/s²].
- `factor ::Float64`: the factor of its groups' forces and held displacements (`node_force`, `node_shift`), 0 at
  first. Each step applies the load from there (`load!`, `run!`): a later equilibrium starts from the full load, not
  from zero, and a held displacement is applied once, whatever the periods (`held_increment`).
- `conditions ::Union{Conditions,Nothing}`: the conditions the load was reached under (`nothing` at first): the held
  displacements the body stands at are theirs times `factor`, so a period under other conditions applies the
  difference (`held_increment`). Compared by value.
"""
struct LoadReached
    gravity    ::Float64
    factor     ::Float64
    conditions ::Union{Conditions,Nothing}
end

"""
    Progress

What the discretum has gone through, as facts about the body: the time it has reached, the load it stands under, the
conditions in force over the last period it went through. No count of periods: a count means something only beside a
sequence, which the discretum does not hold (`solve!` returns how far it got).

# Fields
- `t ::Float64`: the time it has reached [s] (the periods in time gone through).
- `load ::LoadReached`: the load it stands under, and the conditions it was reached under.
- `conditions ::Union{Conditions,Nothing}`: the conditions in force over the last period it went through (`nothing`
  before any): what a later sequence's first period without conditions keeps (`conditions_in_force`), and what the
  low-level functions read by default (`standing`). Not always the load's: a period of heat alone changes the
  conditions without reaching a load under them.
- `interrupted ::Bool`: a period stopped by an error part way (`solve!`): the discretum has moved past where `t` says,
  so no `solve!` takes it any more (until 2026-11-16 that period was run again from its start on the moved discretum).
"""
mutable struct Progress
    t           ::Float64
    load        ::LoadReached
    conditions  ::Union{Conditions,Nothing}
    interrupted ::Bool
end
Progress() = Progress(0.0, LoadReached(0.0, 0.0, nothing), nothing, false)

# whether the discretum has moved: time gone by, or a load reached (what `set_properties!` and the hydrostatic start's
# check ask)
function has_moved(D)
    return D.progress.t > 0 || D.progress.load.factor > 0 || D.progress.load.gravity != 0
end

"""
    standing(D) -> Conditions

The conditions the discretum stands under (`D.progress.conditions`: those in force over the last period it went
through, or those `stand_under!` gave it): what the low-level functions (`node_fixed`, `relax!`, `remesh!`,
`thermal_points`, …) read when no `conditions` are given. The drivers (`solve!`, `load!`, `run!`) pass the period's.

# Throws
- `ArgumentError`: a discretum that stands under none yet.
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

The discretum, at rest, taken to stand under the conditions `c` (`D.progress.conditions`), its load still zero: for a
script that drives the low-level functions (`relax!`, `step!`, `remesh!`, …) without a sequence, and for a sequence
whose first period gives no conditions.

Checked as `solve!` checks a period's (`check_under`).

# Throws
- `ArgumentError`: a discretum that has moved (its conditions are those of the periods it went through); conditions it
  cannot stand under (`check_under`).
"""
function stand_under!(D, c::Conditions)
    has_moved(D) && throw(ArgumentError("stand_under!: the discretum has moved: its conditions are its periods'"))
    check_under(D, c; who="stand_under!")
    D.progress.conditions = c
    return D
end

# the conditions `c` checked against the discretum `D`: each for a field it has, on a group or side its space has
# (`check_conditions`), a roller group with a direction (`mechanical_table`); what `stand_under!` and `solve!`
# (`period_plan`) check (`who`, for the messages)
function check_under(D, c::Conditions; who::AbstractString)
    check_conditions(D.continuum.space, keys(D.unknowns), c; who)
    has_field(D, :u) && mechanical_table(D, c)
    return nothing
end


"""
    Discretum{T2,M,ST,U}

A continuum discretized by triangles (`mesh.element`): the solution, never settings. Its state at the nodes and the
quadrature points, updated Lagrangian (each step's configuration the reference of the next), and what it has gone
through (`progress`). What it is made of is the continuum's material (`D.continuum.material`) and its points'
properties (`D.properties`); what holds and loads it is the evolution's (the periods' conditions, passed by `solve!`):
read, not copied. The same discretum can be run with another sequence (`solve!(D, S)`).

# Fields
- `mesh ::M`: the current configuration, a `TriMesh` of one element.
- `state ::State{T2,ST}`: the history at the quadrature points (`ϵ`, `τ`, `ϵp`, `J`).
- `properties ::Properties{T2}`: the material at the quadrature points (the model, `ρs`, `n`, `cs`, `κs`, `β`, `k`, the
  ice cementation's), copied from the zones by `discretize`, changed point by point by `set_properties!`.
- `unknowns ::U`: the values of the continuum's fields, one `AbstractUnknown` by field name, exactly those it has
  (`(; u=MechanicalUnknown(u, v), T=ThermalUnknown(T))`): no displacement for a rigid body (its mesh never moves), no
  pore pressure for a dry one.
- `particles ::Particles{T2}`: what the particles carry of their own (`spacing`, `member`, `places`).
- `continuum ::Continuum`: what it is a discretization of, a reference: its space (the domain, its zones), its
  material and its fields.
- `mixed ::Bool`: the mixed formulation of its mechanics' periods (`discretize`'s: a choice in space, it makes the
  pressure an unknown).
- `progress ::Progress`: what it has gone through: the time, the load it stands under, the conditions in force, whether
  a period stopped part way (`interrupted`).

Mutable: a remesh (`remesh!`) replaces the mesh and the state. `T2` is the float type, `M` the mesh's type, `ST` the
strain's, `U` the unknowns' `NamedTuple`.

# Constructors
- `discretize(C; element, elements | h, min_angle, mixed)`, `discretize(C, mesh; spacing, mixed)`: the
  continuum `C` discretized (`discretize.jl`). The positional constructor checks the unknowns against the continuum's
  fields.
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
        keys(unknowns) == field_names(continuum.fields) && all(u -> u isa AbstractUnknown, unknowns) ||
            throw(ArgumentError("Discretum: the unknowns $(keys(unknowns)) are not the continuum's fields " *
                                "$(field_names(continuum.fields)), one AbstractUnknown each"))
        return new{T2,M,ST,U}(mesh, state, properties, unknowns, particles, continuum, mixed, progress)
    end
end

# a discretum at rest on `mesh` with the state `state`, of the continuum `C` (`mixed`): the unknowns of its fields at
# zero, the particles' `spacing` (one per vertex, or nothing), in no place yet (`place_bits!`); `discretize`'s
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

# the nodes' displacement, `nothing` for a rigid body (what the evaluators take: `initial_zones`)
function nodal_displacement(D::Discretum)
    return has_field(D, :u) ? D.unknowns.u.u : nothing
end

"""
    initial_positions(D) -> Vector{SVector{2,T2}}

Each node's position in the initial configuration, `x − u` (the current one for a rigid body, which never moves).
"""
function initial_positions(D::Discretum)
    has_field(D, :u) || return copy(D.mesh.x)
    return D.mesh.x .- D.unknowns.u.u
end

"""
    mechanical_table(D, c=standing(D)) -> (; member, held, shift, force, traction)

The mechanical conditions on places of the conditions `c` on `D`'s particles (`mechanical_table(on, member, bit, X)`),
the rollers' directions from the particles' initial positions `x − u`; a place met for the first time given its bit
(`place_bits!`).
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

The places among `places` the discretum's particles do not yet know (`D.particles.places`, compared by value), each
given the next bit: the particles it picks at their initial positions `x − u` (`place_vertices`: a shape among the
boundary vertices, `Inside` among all, a side those on it). Once given, a place's bits follow the particles through
every remesh; the same place in a later period is the same target.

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

What a place picks on `D`'s particles, `pick(place)` the vertices whose bits hold it, the places among `places` met for
the first time given their bits (`place_bits!`). The temperature's and the pore pressure's reading of their places
(`thermal_points`, `hydraulic_points`), as the mechanics' (`mechanical_table`): one reading for every field (until
2026-11-20 those two picked their vertices anew at each step, at the initial positions `x − u`).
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

Each node's fixed components. A node in no place: those of its position (`fixity(x)`, the walls). A node in
places: their conditions' only (`held[g]` for each condition `g` in its `member` bits, combined), whatever its position, so
a place replaces what the walls give its nodes (a `free` place releases them; asked for by the user, as a later zone wins its
points), while places on one node add up (a corner in a wall's and a base's roller shape is held both ways). A vertex's
places are its own; an edge node's, the places both its edge's vertices belong to; a bubble node's, those all three do.
So a node between particles of different places, or beside a particle in none, takes its position's: in a column one
element wide, the diagonals' middle nodes lie between the two walls' rollers and stay free (with pins per particle
rather than per place they were held, a stated choice made the first time, found by Coombs' column set by places).
A place of `force` that holds nothing (a load, `force[g] ≠ 0`) does not count: its nodes keep their walls' or their
other places' condition (`holding`).
"""
function node_fixed(mesh::TriMesh, fixity, member, held; force=nothing)
    return held_by(node_members(mesh, member), mesh.x, held, force, fixity)
end
# the rule, for points with the places' bits `m` at the positions `x`: those its holding places hold, else its walls'
# (`fixity`); a load's place holds nothing of its own (`holding`). What `node_fixed`, `vertex_held` and the window's
# `boundary_preview` read
function held_by(m::AbstractVector{UInt64}, x, held, force, fixity)
    hm = holding(held, force)
    return SVector{2,Bool}[m[k] & hm == 0 ? fixity(x[k]) : group_pin(m[k] & hm, held) for k ∈ eachindex(m)]
end
# the discretum's, under the conditions `c`: their mechanical conditions on places (`mechanical_table`) and
# walls (`side_fixity`), at the nodes' current positions; a `Step` reads it once (`S.fixed`)
function node_fixed(D::Discretum, c::Conditions=standing(D))
    t = mechanical_table(D, c)
    return node_fixed(D.mesh, side_fixity(D, c), t.member, t.held; force=t.force)
end

# each node's places as bits: a vertex's own; an edge node's, those both its edge's vertices belong to; a bubble
# node's, those all three do (`node_fixed`'s rule)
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

The displacement [m] each node of `D` is held at, at full load, under the conditions `c`: by its places (`node_members`, `node_fixed`'s rule),
each held component the value of the last of its places' conditions that holds it (`mechanical_table`'s `shift`); zero
for the others. `load!` applies it in proportion to the load.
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

# the traction places' consistent nodal forces, added into F: each boundary edge (in one element only) whose two
# vertices are in a traction's place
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

The force [N/m] on each node of `D` at full load under the conditions `c`: each condition on a place's (`mechanical_table`'s `force`) shared equally by the nodes it has
(`node_members`, `node_fixed`'s rule: vertices, and edge and bubble nodes between them), a stated choice for a point
load (the resultant is the place's); for a traction place (`traction`), its traction [Pa] times each boundary edge's
length whose two vertices are in the place, as consistent nodal forces (`t L/6, 4t L/6, t L/6` on a quadratic edge,
`t L/2` at each end of a linear one; exact for a uniform traction), on the current configuration. Equal shares on a
distributed load put q/3 on each corner of a quadratic edge instead of q/6: a column one element wide then settled
2.3–3% too much at its corners (`dump/hydro/oedometer.jl`). Dead loads: their direction is fixed.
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

# the places that decide what their nodes hold, as bits: all but a load's (a place holding nothing with a force: its
# nodes keep what the walls or their other places give them)
function holding(held, force)
    m = typemax(UInt64)
    force === nothing && return m
    for g ∈ eachindex(held)
        (!any(held[g]) && !iszero(force[g])) && (m &= ~(one(UInt64) << (g - 1)))
    end
    return m
end

# the components held by the places whose bits are set in `m`
function group_pin(m::UInt64, held)
    p = SVector(false, false)
    for g ∈ eachindex(held)
        (m >> (g - 1)) & one(UInt64) == 1 && (p = p .| held[g])
    end
    return p
end

"""
    vertex_pins(D, c=standing(D)) -> Vector{SVector{2,Bool}}

The components each particle (vertex) of `D` is held in by its places under the conditions `c`, whatever its
position.
"""
function vertex_pins(D, c::Conditions=standing(D))
    t = mechanical_table(D, c)
    return [group_pin(m, t.held) for m ∈ t.member]
end

# each particle's (vertex's) held components under the conditions `c`: its places', else its position's (`node_fixed`'s
# rule)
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
