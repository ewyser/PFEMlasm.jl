# The body: its mesh, its state at the nodes and the quadrature points, the conditions its groups of nodes give.

export Body, State, vertex_pins, node_shift, node_force

"""
    State{T2,ST}

The history of the material at the quadrature points (`NQ × elements` each): what a step starts from and what an
accepted step writes, mapped point by point through a remesh (`map_state`). Nothing in it is a copy of the problem's
description: the point's constitutive model is its zone's (`skeleton.model`, read through `point_models`), its elastic
law the skeleton's.

# Fields
- `ϵ ::Matrix{ST}`: the elastic strain: logarithmic for Hencky; for the hypoelastic law, which updates the stress, an
  `InfinitesimalStrain` left at zero (nothing reads it).
- `τ ::Matrix{KirchhoffStress{T2}}`: the Kirchhoff stress [Pa].
- `ϵp ::Matrix{T2}`: the equivalent plastic strain.
- `J ::Matrix{T2}`: `det F`, from the initial configuration.
- `ρ₀ ::Matrix{T2}`: the initial density [kg/m³] (grows with the water an unsaturated step gains, `gain_water!`).
- `zone ::Matrix{Int}`: the zone of the material at the point (an index into the space's zones), where it was when the
  body was made; a new point of a remesh takes its old element's. Until 2026-11-17 the body held the model itself at
  each point (`B.cmp`), a copy of the skeleton's.
"""
struct State{T2,ST}
    ϵ    ::Matrix{ST}
    τ    ::Matrix{KirchhoffStress{T2}}
    ϵp   ::Matrix{T2}
    J    ::Matrix{T2}
    ρ₀   ::Matrix{T2}
    zone ::Matrix{Int}
end
# the state at rest of points in the zones `zone` with the initial density `ρ₀`, the strain of the elastic `law`
function State(zone::Matrix{Int}, ρ₀::Matrix{T2}, law) where {T2}
    size(ρ₀) == size(zone) || throw(ArgumentError("State: $(size(ρ₀)) densities for $(size(zone)) points"))
    return State(fill(zero(strain_type(law, T2)), size(zone)), fill(zero(KirchhoffStress{T2}), size(zone)),
                 zeros(T2, size(zone)), ones(T2, size(zone)), ρ₀, zone)
end

"""
    PointModels{CM} <: AbstractMatrix{CM}

The constitutive model at each quadrature point, read, not stored: `m[q, e]` is the model of the point's zone
(`models[zone[q, e]]`). A step builds it once from the physics in force (`point_models`), so the element loops read a
concretely typed model.
"""
struct PointModels{CM} <: AbstractMatrix{CM}
    models ::Vector{CM}
    zone   ::Matrix{Int}
end
Base.size(m::PointModels) = size(m.zone)
Base.IndexStyle(::Type{<:PointModels}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(m::PointModels, i::Int) = m.models[m.zone[i]]
Base.@propagate_inbounds Base.getindex(m::PointModels, q::Int, e::Int) = m.models[m.zone[q, e]]

"""
    Body{T2,M,ST,FX}

A continuum discretized by triangles (`mesh.element`): its state at the nodes and the quadrature points, updated
Lagrangian (each step's configuration the reference of the next), and the history it has gone through. What it is
made of (the material) and what holds and loads it (the conditions) are the physics in force's (`physics`), read
there, not copied.

# Fields
- `mesh ::M`: the current configuration, a `TriMesh` of one element.
- `state ::State{T2,ST}`: the history at the quadrature points (`ϵ`, `τ`, `ϵp`, `J`, `ρ₀`, `zone`).
- `fixed ::Vector{SVector{2,Bool}}`: per node, whether each displacement component is held (at its value at the
  step's start, or moved by a held displacement's increment, `held_increment`): by the groups of the particles it is
  built from, else by its position (`fixity`) (`node_fixed`); derived from those, again after each remesh.
- `u ::Vector{SVector{2,T2}}`: the total displacement of each node [m].
- `v ::Vector{SVector{2,T2}}`: the velocity of each node [m/s] (the dynamic solve's, `step!`/`run!`; zero otherwise).
- `fixity ::FX`: the domain's sides (`Sides`, data): a node's fixed components from its position; applied again after
  a remesh.
- `spacing ::Vector{T2}`: each particle's (vertex's) spacing [m], what the remesh keeps (`remesh!`); NaN until set
  (`Body(D)` sets each zone's element size, or the spacing given with a mesh).
- `member ::Vector{UInt64}`: the groups of nodes each particle (vertex) belongs to, bit `g` for group `g` (a case's
  groups, `case_groups`), kept through every remesh, whatever its position.
- `held ::Vector{SVector{2,Bool}}`: the components each group holds (`member`'s bit `g`: `held[g]`); at most 64 groups.
  A particle's own held components: `vertex_pins`.
- `shift ::Vector{SVector{2,T2}}`: the displacement [m] each group holds its components at, at full load (`load!`
  applies it in proportion to the load; zero but for a case's `displacement` groups): `node_shift`.
- `force ::Vector{SVector{2,T2}}`: the force [N/m, per unit thickness] on each group at full load, shared equally by
  its nodes (zero but for a case's `force` groups): `node_force`.
- `traction ::Vector{Bool}`: per group, whether its `force` is a traction [Pa] on its boundary edges (consistent nodal
  forces, `node_force`) rather than a force shared equally by its nodes.
- `pw ::Vector{T2}`: the pore pressure [Pa] at each vertex (particle), positive in compression, linear in each element
  (saturated hydro-mechanics, a consolidation); zero for a dry body. The particles keep it through a remesh.
- `T ::Vector{T2}`: the temperature [K] at each vertex (particle), linear in each element (`thermal.jl`); it changes
  only in a period it evolves over (`unknowns = (:u, :T)`, `(:T,)`). The particles keep it through a remesh.
- `physics ::Physics`: the physics in force (`Body(D)`: the continuum's; `solve!` sets a period's, which the periods
  read: the material, the conditions, the fields).
- `discretization ::Discretization`: the `Discretization` it was built from: the continuum (its space, its history),
  the periods' time steps.
- `solved ::Int`: how many periods of its continuum's time it has gone through (`solve!`; `extend!` adds periods).
- `t ::Float64`: the time it has reached [s] (the periods solved' durations).
- `gravity ::Float64`: the gravity it stands under [m/s²], and `factor ::Float64` the factor of its groups' forces and
  held displacements (`node_force`, `node_shift`): the load reached, 0 at first. Each step applies the load from there
  (`load!`, `run!`): a later equilibrium starts from the full load, not from zero, and a held displacement is applied
  once, whatever the periods (`held_increment`).
- `interrupted ::Bool`: a period stopped by an error part way (`solve!`): the body has moved past where `solved` and `t`
  say, so no `Problem` takes it any more (until 2026-11-16 a new problem ran that period again from its start on the
  moved body).

Mutable: a remesh (`remesh!`) replaces the mesh and the state. `T2` is the float type, `M` the mesh's type, `ST` the
strain's, `FX` the fixity's (`Sides`).

# Constructors
- `Body(D::Discretization)`: from a discretized continuum (`evaluate.jl`; `Discretization(C, mesh)` on a given mesh),
  the only way to make one (until 2026-11-17 also `Body(mesh, model, ρ₀; law, fixed, groups)`, which kept copies of
  the model, the law and the conditions; the tests now build a continuum, `test/period.jl`'s `body`).
"""
mutable struct Body{T2,M,ST,FX}
    mesh           ::M
    state          ::State{T2,ST}
    fixed          ::Vector{SVector{2,Bool}}
    u              ::Vector{SVector{2,T2}}
    v              ::Vector{SVector{2,T2}}
    fixity         ::FX
    spacing        ::Vector{T2}
    member         ::Vector{UInt64}
    held           ::Vector{SVector{2,Bool}}
    shift          ::Vector{SVector{2,T2}}
    force          ::Vector{SVector{2,T2}}
    traction       ::Vector{Bool}
    pw             ::Vector{T2}
    T              ::Vector{T2}
    physics        ::Physics
    discretization ::Discretization
    solved         ::Int
    t              ::Float64
    gravity        ::Float64
    factor         ::Float64
    interrupted    ::Bool
end

# a body at rest on `mesh` with the state `state`, of the discretization `D` and its physics in force `P`: the domain's
# sides `fixed` (`Sides`), the particles' `spacing` (one per vertex, or nothing), its `groups` (`body_groups`'s
# `(; member, held, shift, force, traction)`, or nothing); `Body(D)`'s (`continuum_body`)
function new_body(mesh::TriMesh{T2}, state::State{T2}, D, P; fixed::Sides=Sides(), spacing=nothing,
                  groups=nothing) where {T2}
    nG   = isnothing(groups) ? 0 : length(groups.held)
    mb   = isnothing(groups) ? zeros(UInt64, mesh.nv) : UInt64.(groups.member)
    hd   = isnothing(groups) ? SVector{2,Bool}[] : SVector{2,Bool}.(groups.held)
    sh   = isnothing(groups) ? SVector{2,T2}[] : SVector{2,T2}.(groups.shift)
    fg   = isnothing(groups) ? SVector{2,T2}[] : SVector{2,T2}.(groups.force)
    tr   = isnothing(groups) ? Bool[] : collect(Bool, groups.traction)
    (length(sh) == length(fg) == length(tr) == nG) || throw(ArgumentError("Body: one shift, force and traction flag per group"))
    length(mb) == mesh.nv || throw(ArgumentError("Body: one group membership per vertex ($(mesh.nv)), got $(length(mb))"))
    nG ≤ 64 || throw(ArgumentError("Body: at most 64 groups of nodes, got $nG"))
    fx   = node_fixed(mesh, fixed, mb, hd; force=fg)
    nn   = length(mesh.x)
    return Body(mesh, state, fx, zeros(SVector{2,T2}, nn), zeros(SVector{2,T2}, nn), fixed,
                isnothing(spacing) ? fill(T2(NaN), mesh.nv) : T2.(spacing), mb, hd, sh, fg, tr, zeros(T2, mesh.nv),
                zeros(T2, mesh.nv), P, D, 0, 0.0, 0.0, 0.0, false)
end

# the elastic law of the body's skeleton (Hencky without one: a rigid body's state, never read)
function body_law(B::Body)
    sk = B.physics.skeleton
    return sk === nothing ? HenckySolid() : sk.law
end

"""
    point_models(B) -> PointModels

The constitutive model at each quadrature point of `B`: its zone's (`B.state.zone`) of the skeleton's models by zone
in force (`zone_models`).
"""
function point_models(B::Body)
    ms = zone_models(B.physics.skeleton.model, body_space(B).zones)
    return PointModels([m for m ∈ ms], B.state.zone)         # concretely typed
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
    nm = node_members(mesh, member .& holding(held, force))
    return SVector{2,Bool}[nm[n] == 0 ? fixity(x) : group_pin(nm[n], held) for (n, x) ∈ enumerate(mesh.x)]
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
    node_shift(B) -> Vector{SVector{2,T2}}

The displacement [m] each node of `B` is held at, at full load: by its groups (`node_members`, `node_fixed`'s rule),
each held component the value of the last of its groups that holds it (`B.shift`); zero for the others. `load!`
applies it in proportion to the load.
"""
function node_shift(B::Body{T2}) where {T2}
    nm = node_members(B.mesh, B.member)
    function value(m)
        u = zero(SVector{2,T2})
        for g ∈ eachindex(B.held)
            (m >> (g - 1)) & one(UInt64) == 1 || continue
            u = SVector(B.held[g][1] ? B.shift[g][1] : u[1], B.held[g][2] ? B.shift[g][2] : u[2])
        end
        return u
    end
    return [value(m) for m ∈ nm]
end

# the traction groups' consistent nodal forces, added into F: each boundary edge (in one element only) whose two
# vertices are in a traction group
function traction_forces!(F, B::Body{T2}) where {T2}
    e2n = B.mesh.e2n
    NN  = size(e2n, 1)
    cnt = Dict{Tuple{Int,Int},Int}()
    for e ∈ axes(e2n, 2), (i, j) ∈ ((1, 2), (2, 3), (3, 1))
        k = minmax(e2n[i, e], e2n[j, e])
        cnt[k] = get(cnt, k, 0) + 1
    end
    for e ∈ axes(e2n, 2), (k, (i, j)) ∈ enumerate(((1, 2), (2, 3), (3, 1)))
        a, b = e2n[i, e], e2n[j, e]
        cnt[minmax(a, b)] == 1 || continue
        m = B.member[a] & B.member[b]
        m == 0 && continue
        L = norm(B.mesh.x[a] - B.mesh.x[b])
        for g ∈ eachindex(B.force)
            (B.traction[g] && (m >> (g - 1)) & one(UInt64) == 1) || continue
            f = B.force[g] * L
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
    node_force(B) -> Vector{SVector{2,T2}}

The force [N/m] on each node of `B` at full load: each group's (`B.force`) shared equally by the nodes it has
(`node_members`, `node_fixed`'s rule: vertices, and edge and bubble nodes between them), a stated choice for a point
load (the resultant is the group's); for a traction group (`B.traction`), its traction [Pa] times each boundary edge's
length whose two vertices are in the group, as consistent nodal forces (`t L/6, 4t L/6, t L/6` on a quadratic edge,
`t L/2` at each end of a linear one; exact for a uniform traction), on the current configuration. Equal shares on a
distributed load put q/3 on each corner of a quadratic edge instead of q/6: a column one element wide then settled
2.3–3% too much at its corners (`dump/hydro/oedometer.jl`). Dead loads: their direction is fixed.
"""
function node_force(B::Body{T2}) where {T2}
    nm = node_members(B.mesh, B.member)
    F  = zeros(SVector{2,T2}, length(nm))
    any(B.traction) && traction_forces!(F, B)
    for g ∈ eachindex(B.force)
        (iszero(B.force[g]) || B.traction[g]) && continue
        ns = [n for n ∈ eachindex(nm) if (nm[n] >> (g - 1)) & one(UInt64) == 1]
        isempty(ns) && continue
        for n ∈ ns
            F[n] += B.force[g] / length(ns)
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
    vertex_pins(B) -> Vector{SVector{2,Bool}}

The components each particle (vertex) of `B` is held in by its groups of nodes, whatever its position.
"""
function vertex_pins(B)
    return [group_pin(m, B.held) for m ∈ B.member]
end

# each particle's (vertex's) held components: its groups', else its position's (`node_fixed`'s rule)
function vertex_held(B, xv=B.mesh.x)
    hm = holding(B.held, B.force)
    return [m & hm == 0 ? B.fixity(xv[k]) : group_pin(m & hm, B.held) for (k, m) ∈ enumerate(B.member)]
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
