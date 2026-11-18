# The discretum: its mesh, its state at the nodes and the quadrature points, the conditions its groups of nodes give.

export Discretum, State, Properties, Particles, Progress, AbstractUnknowns, MechanicalUnknowns, ThermalUnknowns, HydraulicUnknowns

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

Until 2026-11-18 it also held each point's `zone`, which every reader of the material translated again
(`models[zone[q, e]]`): the material is now at the points (`Properties`); and the reference density `ρ₀`, now derived
from the properties and the state (`reference_density`, Sanavia et al. 2002, Eq 67).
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
- `ρs`, `n`, `cs`, `κs`, `β`, `k`, `dc`, `dφ`, `ηc ::Union{Matrix{T2},Nothing}`: the grains' density [kg/m³], the
  initial porosity `n₀`, the grains' specific heat [J/(kg K)] and conductivity [W/(m K)], the thermal expansion [1/K],
  the hydraulic conductivity [m/s] (times `J^kJ` when read), the ice cementation's (`Skeleton`'s); `nothing` where the
  skeleton gives none.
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
    AbstractUnknowns

The values of a field the discretum solves for (its primary unknowns), one subtype per field: `MechanicalUnknowns` (the
displacement and the velocity at the nodes), `ThermalUnknowns` (the temperature at the vertices), `HydraulicUnknowns`
(the pore pressure at the vertices). A discretum holds those of the fields its problem has (`D.mechanical`, `D.thermal`,
`D.hydraulic`; `nothing` for one it has not: a rigid body, a dry one); `get_unknown_fields()` names them (`:u`, `:T`,
`:pw`), and a period's `unknowns` says which of them evolve over it.
"""
abstract type AbstractUnknowns end

"""
    MechanicalUnknowns{T2}

The mechanics' unknowns at the nodes (vertices, edge and bubble nodes), interpolated to the new nodes through a remesh
(the particles keep theirs).

# Fields
- `u ::Vector{SVector{2,T2}}`: the total displacement [m].
- `v ::Vector{SVector{2,T2}}`: the velocity [m/s] (the dynamic solve's, `step!`/`run!`; a step without inertia sets it,
  `Δu/Δt` or zero).
"""
struct MechanicalUnknowns{T2} <: AbstractUnknowns
    u ::Vector{SVector{2,T2}}
    v ::Vector{SVector{2,T2}}
end

"""
    ThermalUnknowns{T2}

The temperature at the vertices (the particles), linear in each element, kept by the particles through a remesh.

# Fields
- `T ::Vector{T2}`: the temperature [K]; 0 until the continuum's initial state sets it (`Initial(; T)`).
"""
struct ThermalUnknowns{T2} <: AbstractUnknowns
    T ::Vector{T2}
end

"""
    HydraulicUnknowns{T2}

The pore pressure at the vertices (the particles), linear in each element, kept by the particles through a remesh.

# Fields
- `pw ::Vector{T2}`: the pore pressure [Pa], positive in compression; 0 until the initial state sets it
  (`Initial(; pw)`).
"""
struct HydraulicUnknowns{T2} <: AbstractUnknowns
    pw ::Vector{T2}
end

"""
    Particles{T2}

What the particles (the vertices) carry of their own through every remesh, besides the unknowns at them: an added
particle takes its edge's ends' mean spacing and the groups both are in (`remesh!`).

# Fields
- `spacing ::Vector{T2}`: each particle's spacing [m], what the remesh keeps (`remesh!`); NaN until set (`discretize` sets
  each zone's element size, or the spacing given with a mesh).
- `member ::Vector{UInt64}`: the space's groups each particle belongs to, bit `g` for the space's group `g`
  (`space_membership`), whatever its position: a group follows the material. The conditions on the groups are the
  physics in force's, read at each step (`mechanical_table`).
"""
struct Particles{T2}
    spacing ::Vector{T2}
    member  ::Vector{UInt64}
end

"""
    Progress

How far the discretum has gone through its continuum's history, and the load it stands under.

# Fields
- `solved ::Int`: how many periods it has gone through (`solve!`; `extend!` adds periods).
- `t ::Float64`: the time it has reached [s] (the periods solved' durations).
- `gravity ::Float64`: the gravity it stands under [m/s²].
- `factor ::Float64`: the factor of its groups' forces and held displacements (`node_force`, `node_shift`): the load
  reached, 0 at first. Each step applies the load from there (`load!`, `run!`): a later equilibrium starts from the
  full load, not from zero, and a held displacement is applied once, whatever the periods (`held_increment`).
- `conditions ::Union{Conditions,Nothing}`: the conditions it reached that load under (a reference to the physics'
  then; `nothing` at first): the held displacements it stands at are theirs times `factor`, so a period that changes a
  held displacement applies the difference (`held_increment`; until 2026-11-17 it was ignored once at full load).
- `interrupted ::Bool`: a period stopped by an error part way (`solve!`): the discretum has moved past where `solved` and `t`
  say, so no `Problem` takes it any more (until 2026-11-16 a new problem ran that period again from its start on the
  moved discretum).
"""
mutable struct Progress
    solved      ::Int
    t           ::Float64
    gravity     ::Float64
    factor      ::Float64
    conditions  ::Union{Conditions,Nothing}
    interrupted ::Bool
end
Progress() = Progress(0, 0.0, 0.0, 0.0, nothing, false)


"""
    Discretum{T2,M,ST}

A continuum discretized by triangles (`mesh.element`): its state at the nodes and the quadrature points, updated
Lagrangian (each step's configuration the reference of the next), and the history it has gone through. What it is
made of (the material) and what holds and loads it (the conditions) are the physics in force's (`physics`), read
there, not copied.

# Fields
- `mesh ::M`: the current configuration, a `TriMesh` of one element.
- `state ::State{T2,ST}`: the history at the quadrature points (`ϵ`, `τ`, `ϵp`, `J`).
- `properties ::Properties{T2}`: the material at the quadrature points (the model, `ρs`, `n`, `cs`, `κs`, `β`, `k`, the
  ice cementation's), copied from the zones by `discretize`, changed point by point by `set_properties!`.
- `mechanical ::Union{MechanicalUnknowns{T2},Nothing}`: the displacement `u` and velocity `v` at the nodes; `nothing`
  for a rigid body (no displacement among its fields: its mesh never moves).
- `thermal ::Union{ThermalUnknowns{T2},Nothing}`: the temperature `T` at the vertices; `nothing` without it.
- `hydraulic ::Union{HydraulicUnknowns{T2},Nothing}`: the pore pressure `pw` at the vertices; `nothing` for a dry body.
  A discretum has the unknowns of its problem's fields (`Physics(; fields)`). Until 2026-11-17 every discretum had `u`,
  `v`, `T` and `pw`, zero when unused.
- `particles ::Particles{T2}`: what the particles carry of their own (`spacing`, `member`).
- `physics ::Physics`: the physics in force (`discretize`: the continuum's; `solve!` sets a period's, which the periods
  read: the material, the conditions, the fields).
- `continuum ::Continuum`: what it is a discretization of, a reference: its space (zones, groups, sides) and its
  history (the initial state, the periods; `extend!` appends to it).
- `steps ::Vector{Union{TimeSteps,LoadSteps}}`: its time discretization, one per period of the continuum's time.
- `mixed ::Bool`: the mixed formulation of its mechanics' periods (`discretize`'s).
- `progress ::Progress`: how far it has gone (`solved`, `t`), the load it stands under (`gravity`, `factor`), whether
  a period stopped part way (`interrupted`).

Mutable: a remesh (`remesh!`) replaces the mesh and the state. `T2` is the float type, `M` the mesh's type, `ST` the
strain's.

# Constructors
- `discretize(C; element, elements | h, min_angle, mixed, steps)`, `discretize(C, mesh; spacing, mixed, steps)`: the
  continuum `C` discretized (`discretize.jl`), the only way to make one (until 2026-11-17 `Body(Discretization(C, …))`,
  and before that also `Body(mesh, model, ρ₀; law, fixed, groups)`, which kept copies of the model, the law and the
  conditions).
"""
mutable struct Discretum{T2,M,ST}
    mesh           ::M
    state          ::State{T2,ST}
    properties     ::Properties{T2}
    mechanical     ::Union{MechanicalUnknowns{T2},Nothing}
    thermal        ::Union{ThermalUnknowns{T2},Nothing}
    hydraulic      ::Union{HydraulicUnknowns{T2},Nothing}
    particles      ::Particles{T2}
    physics        ::Physics
    continuum      ::Continuum
    steps          ::Vector{Union{TimeSteps,LoadSteps}}
    mixed          ::Bool
    progress       ::Progress
end

# a discretum at rest on `mesh` with the state `state`, of the continuum `C` (its time discretization `steps`, `mixed`) and
# its physics in force `P`: the
# unknowns of the fields `fields` (names, the physics') at zero, the particles' `spacing` (one per vertex, or nothing)
# and groups (`member`, `space_membership`); `discretize`'s (`make_discretum`)
function new_discretum(mesh::TriMesh{T2}, state::State{T2}, props::Properties{T2}, C::Continuum, steps, mixed::Bool, P,
                       fields; spacing=nothing, member=zeros(UInt64, mesh.nv)) where {T2}
    length(member) == mesh.nv || throw(ArgumentError("Discretum: one group membership per vertex ($(mesh.nv)), got $(length(member))"))
    D = Discretum(mesh, state, props, nothing, nothing, nothing,
             Particles(isnothing(spacing) ? fill(T2(NaN), mesh.nv) : T2.(spacing), UInt64.(member)), P, C,
             collect(Union{TimeSteps,LoadSteps}, steps), mixed, Progress())
    return add_unknowns!(D, fields)
end

# the unknowns of the fields `fields` (names: `:u`, `:T`, `:pw`) the discretum `D` does not hold yet, at zero
# (`MechanicalUnknowns` at every node, `ThermalUnknowns`, `HydraulicUnknowns` at every vertex)
function add_unknowns!(D::Discretum{T2}, fields) where {T2}
    nn, nv = length(D.mesh.x), D.mesh.nv
    (:u ∈ fields && D.mechanical === nothing) && (D.mechanical = MechanicalUnknowns(zeros(SVector{2,T2}, nn), zeros(SVector{2,T2}, nn)))
    (:T ∈ fields && D.thermal === nothing) && (D.thermal = ThermalUnknowns(zeros(T2, nv)))
    (:pw ∈ fields && D.hydraulic === nothing) && (D.hydraulic = HydraulicUnknowns(zeros(T2, nv)))
    return D
end

# the nodes' displacement, `nothing` for a rigid body (what the evaluators take: `initial_zones`)
function nodal_displacement(D::Discretum)
    return D.mechanical === nothing ? nothing : D.mechanical.u
end

"""
    initial_positions(D) -> Vector{SVector{2,T2}}

Each node's position in the initial configuration, `x − u` (the current one for a rigid body, which never moves).
"""
function initial_positions(D::Discretum)
    D.mechanical === nothing && return copy(D.mesh.x)
    return D.mesh.x .- D.mechanical.u
end

"""
    mechanical_table(D) -> (; member, held, shift, force, traction)

The mechanical group conditions of the physics in force on `D`'s particles (`mechanical_table(groups, space, member,
X)`), the rollers' directions from the particles' initial positions `x − u`.
"""
function mechanical_table(D::Discretum, C::Conditions=D.physics.conditions)
    X  = initial_positions(D)[1:D.mesh.nv]
    return mechanical_table(mechanical_groups(C), D.continuum.space, D.particles.member, X)
end

# the domain's sides of the physics in force (`Sides`): a node's held components from its position
function side_fixity(D::Discretum)
    return side_fixity(D.continuum.space, D.physics.conditions)
end

# the elastic law of the discretum's skeleton (Hencky without one: a rigid body's state, never read)
function elastic_law(D::Discretum)
    sk = D.physics.skeleton
    return sk === nothing ? HenckySolid() : sk.law
end

"""
    point_models(D) -> Matrix

The constitutive model at each quadrature point of `D` (`D.properties.model`, `m[q, e]`). Until 2026-11-18 a
`PointModels` built at each step, `models[zone[q, e]]`.
"""
function point_models(D::Discretum)
    return D.properties.model
end

"""
    node_fixed(mesh, fixity, member, held; force=nothing) -> Vector{SVector{2,Bool}}

Each node's fixed components. A node in no group of nodes: those of its position (`fixity(x)`, the sides). A node in
groups: theirs only (`held[g]` for each group `g` in its `member` bits, combined), whatever its position, so a group
replaces what the sides give its nodes (a `free` group releases them; asked for by the user, as a later zone wins its
points), while groups on one node add up (a corner in a wall's and a base's roller group is held both ways). A vertex's
groups are its own; an edge node's, the groups both its edge's vertices belong to; a bubble node's, those all three do.
So a node between particles of different groups, or beside a particle in none, takes its position's: in a column one
element wide, the diagonals' middle nodes lie between the two walls' rollers and stay free (with pins per particle
rather than per group they were held, a stated choice made the first time, found by Coombs' column set by groups).
A group of `force` that holds nothing (a load, `force[g] ≠ 0`) does not count: its nodes keep their sides' or their
other groups' condition (`holding`).
"""
function node_fixed(mesh::TriMesh, fixity, member, held; force=nothing)
    return held_by(node_members(mesh, member), mesh.x, held, force, fixity)
end
# the rule, for points with the groups' bits `m` at the positions `x`: those its holding groups hold, else its sides'
# (`fixity`); a load's group holds nothing of its own (`holding`). What `node_fixed`, `vertex_held` and the window's
# `boundary_preview` read (until 2026-11-17 each wrote it out)
function held_by(m::AbstractVector{UInt64}, x, held, force, fixity)
    hm = holding(held, force)
    return SVector{2,Bool}[m[k] & hm == 0 ? fixity(x[k]) : group_pin(m[k] & hm, held) for k ∈ eachindex(m)]
end
# the discretum's, under the physics in force: its mechanical group conditions (`mechanical_table`) and sides (`side_fixity`),
# at the nodes' current positions; a `Step` reads it once (`S.fixed`)
function node_fixed(D::Discretum, t=mechanical_table(D))
    return node_fixed(D.mesh, side_fixity(D), t.member, t.held; force=t.force)
end

# each node's groups as bits: a vertex's own; an edge node's, those both its edge's vertices belong to; a bubble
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
    node_shift(D) -> Vector{SVector{2,T2}}

The displacement [m] each node of `D` is held at, at full load: by its groups (`node_members`, `node_fixed`'s rule),
each held component the value of the last of its group conditions that holds it (`mechanical_table`'s `shift`); zero
for the others. `load!` applies it in proportion to the load.
"""
function node_shift(D::Discretum{T2}, t=mechanical_table(D)) where {T2}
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

# the traction groups' consistent nodal forces, added into F: each boundary edge (in one element only) whose two
# vertices are in a traction group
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
    node_force(D) -> Vector{SVector{2,T2}}

The force [N/m] on each node of `D` at full load: each group condition's (`mechanical_table`'s `force`) shared equally by the nodes it has
(`node_members`, `node_fixed`'s rule: vertices, and edge and bubble nodes between them), a stated choice for a point
load (the resultant is the group's); for a traction group (`traction`), its traction [Pa] times each boundary edge's
length whose two vertices are in the group, as consistent nodal forces (`t L/6, 4t L/6, t L/6` on a quadratic edge,
`t L/2` at each end of a linear one; exact for a uniform traction), on the current configuration. Equal shares on a
distributed load put q/3 on each corner of a quadratic edge instead of q/6: a column one element wide then settled
2.3–3% too much at its corners (`dump/hydro/oedometer.jl`). Dead loads: their direction is fixed.
"""
function node_force(D::Discretum{T2}, t=mechanical_table(D)) where {T2}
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

# the groups that decide what their nodes hold, as bits: all but a load's (a group holding nothing with a force: its
# nodes keep what the sides or their other groups give them)
function holding(held, force)
    m = typemax(UInt64)
    force === nothing && return m
    for g ∈ eachindex(held)
        (!any(held[g]) && !iszero(force[g])) && (m &= ~(one(UInt64) << (g - 1)))
    end
    return m
end

# the components held by the groups whose bits are set in `m`
function group_pin(m::UInt64, held)
    p = SVector(false, false)
    for g ∈ eachindex(held)
        (m >> (g - 1)) & one(UInt64) == 1 && (p = p .| held[g])
    end
    return p
end

"""
    vertex_pins(D) -> Vector{SVector{2,Bool}}

The components each particle (vertex) of `D` is held in by its groups of nodes, whatever its position.
"""
function vertex_pins(D)
    t = mechanical_table(D)
    return [group_pin(m, t.held) for m ∈ t.member]
end

# each particle's (vertex's) held components: its groups', else its position's (`node_fixed`'s rule)
function vertex_held(D, xv=D.mesh.x)
    t = mechanical_table(D)
    return held_by(t.member, xv, t.held, t.force, side_fixity(D))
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
