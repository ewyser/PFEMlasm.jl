export Body, relax!, load!, vertex_pins, node_shift, node_force

"""
    Body{T2,M,ST,CM,EL,FX}

A solid discretised by triangles (`mesh.element`), its state stored at the quadrature points, solved quasi-statically in
load steps (updated Lagrangian: each step's configuration is the reference of the next).

# Fields
- `mesh ::M`: the current configuration, a `TriMesh` of one element.
- `ϵ ::Matrix{ST}`: the elastic strain at each quadrature point, `NQ × elements`: logarithmic for Hencky; for the
  hypoelastic law, which updates the stress, an `InfinitesimalStrain` left at zero (nothing reads it).
- `τ ::Matrix{KirchhoffStress{T2}}`: the Kirchhoff stress [Pa].
- `ϵp ::Matrix{T2}`: the equivalent plastic strain.
- `J ::Matrix{T2}`: `det F`, from the initial configuration.
- `ρ₀ ::Matrix{T2}`: the initial density [kg/m³].
- `cmp ::Matrix{CM}`: the constitutive model (moduli, strength).
- `law ::EL`: the elastic law, `HenckySolid()` or `HypoelasticSolid()`.
- `fixed ::Vector{SVector{2,Bool}}`: per node, whether each displacement component is held at zero: by the groups of
  the particles it is built from, else by its position (`fixity`) (`node_fixed`).
- `u ::Vector{SVector{2,T2}}`: the total displacement of each node [m].
- `v ::Vector{SVector{2,T2}}`: the velocity of each node [m/s] (the dynamic solve's, `step!`/`run!`; zero otherwise).
- `fixity ::FX`: the domain's sides (`Sides`, data): a node's fixed components from its position; applied again after
  a remesh.
- `spacing ::Vector{T2}`: each particle's (vertex's) spacing [m], what the remesh keeps (`remesh!`); NaN until set
  (`case_body` sets each zone's element size, `load!(B; h)` one value).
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
  (saturated hydro-mechanics, `consolidate!`); zero for a dry body. The particles keep it through a remesh.
- `T ::Vector{T2}`: the temperature [K] at each vertex (particle), linear in each element (`thermal.jl`); it changes
  only in a thermal solve (`relax!(…; thermal)`, `run!(…; thermal)`, `heat!`). The particles keep it through a remesh.
- `physics`: the description the body was built from (`Physics`, `Body(mesh, P)`), which the stages read (the thermal
  and hydraulic parts, the gravity); `nothing` for a body built from its model and density alone.
- `unknowns ::Unknowns`: the fields a step solves for (`:u`, `:T`, `:pw`; `Unknowns`), the others read as they are;
  `(:u,)` by default. Set per stage (`run_case`), or by hand: `B.unknowns = (:u, :T)`, checked.

Mutable: a remesh (`remesh!`) replaces the mesh and the quadrature-point arrays. `T2` is the float type, `M` the mesh's
type, `ST` the strain's, `CM` the constitutive model's, `EL` the elastic law's, `FX` the fixity's (`Sides`).

# Constructors
- `Body(mesh, model, ρ₀; law=HenckySolid(), fixed=Sides(), spacing=nothing, groups=nothing, unknowns=(:u,))`:
  `model` and `ρ₀` are one value, or one per quadrature point (`NQ × elements` matrices; data, no functions); `fixed`
  the domain's sides (`Sides`); `spacing` the particles' (one per vertex); `groups` a `(; member, held)` (`case_groups`; none: no
  group); `unknowns` the fields solved for (`Unknowns`); the element is the mesh's (`TriMesh(…; element)`).
"""
mutable struct Body{T2,M,ST,CM,EL,FX}
    mesh  ::M
    ϵ     ::Matrix{ST}
    τ     ::Matrix{KirchhoffStress{T2}}
    ϵp    ::Matrix{T2}
    J     ::Matrix{T2}
    ρ₀    ::Matrix{T2}
    cmp   ::Matrix{CM}
    law   ::EL
    fixed ::Vector{SVector{2,Bool}}
    u     ::Vector{SVector{2,T2}}
    v     ::Vector{SVector{2,T2}}
    fixity::FX
    spacing::Vector{T2}
    member ::Vector{UInt64}
    held   ::Vector{SVector{2,Bool}}
    shift  ::Vector{SVector{2,T2}}
    force  ::Vector{SVector{2,T2}}
    traction ::Vector{Bool}
    pw     ::Vector{T2}
    T      ::Vector{T2}
    unknowns ::Unknowns
    physics  ::Any
end

function Body(mesh::TriMesh{T2}, model, ρ₀; law=HenckySolid(), fixed::Sides=Sides(), spacing=nothing,
              groups=nothing, unknowns=(:u,)) where {T2}
    geo  = Geometry(mesh)
    sz   = size(geo.dΩ)
    function at(v, what)                                     # one value for every point, or one per point
        v isa AbstractMatrix || return fill(v, sz)
        size(v) == sz || throw(ArgumentError("Body: $what has $(size(v)) values, the quadrature points are $sz"))
        return v
    end
    cmp  = collect(at(model, "the model"))
    ρ    = T2.(at(ρ₀, "the density"))
    ϵ    = fill(zero(strain_type(law, T2)), sz)
    τ    = fill(zero(KirchhoffStress{T2}), sz)
    mb   = isnothing(groups) ? zeros(UInt64, mesh.nv) : UInt64.(groups.member)
    hd   = isnothing(groups) ? SVector{2,Bool}[] : SVector{2,Bool}.(groups.held)
    sh   = isnothing(groups) || !hasproperty(groups, :shift) ? zeros(SVector{2,T2}, length(hd)) : SVector{2,T2}.(groups.shift)
    length(sh) == length(hd) || throw(ArgumentError("Body: one shift per group ($(length(hd))), got $(length(sh))"))
    fg   = isnothing(groups) || !hasproperty(groups, :force) ? zeros(SVector{2,T2}, length(hd)) : SVector{2,T2}.(groups.force)
    length(fg) == length(hd) || throw(ArgumentError("Body: one force per group ($(length(hd))), got $(length(fg))"))
    tr   = isnothing(groups) || !hasproperty(groups, :traction) ? falses(length(hd)) : collect(Bool, groups.traction)
    length(mb) == mesh.nv || throw(ArgumentError("Body: one group membership per vertex ($(mesh.nv)), got $(length(mb))"))
    length(hd) ≤ 64 || throw(ArgumentError("Body: at most 64 groups of nodes, got $(length(hd))"))
    fx   = node_fixed(mesh, fixed, mb, hd; force=fg)
    return Body{T2,typeof(mesh),eltype(ϵ),eltype(cmp),typeof(law),typeof(fixed)}(mesh, ϵ, τ, zeros(T2, sz), ones(T2, sz), ρ,
                                                                                 cmp, law, fx, zeros(SVector{2,T2}, length(mesh.x)),
                                                                                 zeros(SVector{2,T2}, length(mesh.x)), fixed,
                                                                                 isnothing(spacing) ? fill(T2(NaN), mesh.nv) : T2.(spacing),
                                                                                 mb, hd, sh, fg, tr, zeros(T2, mesh.nv), zeros(T2, mesh.nv),
                                                                                 convert(Unknowns, Tuple(unknowns)), nothing)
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

"""
    Mixed{T2}

The mixed formulation's pressure unknown and what one residual evaluation leaves of it, `NQ × elements` each, in the
law's pressure measure (`law_pressure`: Kirchhoff for Hencky, Cauchy for the hypoelastic law).

# Fields
- `π ::Matrix{T2}`: the element's pressure unknown, linear in each element (P1disc) [Pa].
- `γ ::T2`: the Powell–Hestenes penalty [Pa].
- `pt ::Matrix{T2}`: the elastic law's trial pressure [Pa].
- `ps ::Matrix{T2}`: the trial pressure the return map starts from, `p* = pₙ + Π[(π + (γ/K) pt)/(1 + γ/K) − pₙ]`
  (`mixed_pressure`) [Pa].
- `pn ::Matrix{T2}`: the true pressure at the step's start, kept point by point (Popov et al.'s `pₙ`, Eq 59) [Pa].
"""
struct Mixed{T2}
    π  ::Matrix{T2}
    γ  ::T2
    pt ::Matrix{T2}
    ps ::Matrix{T2}
    pn ::Matrix{T2}
end

"""
    Step(B; g=0, force=nothing, dynamic=nothing, mixed=nothing, plastic=false, geo=Geometry(B.mesh))

One load or time step of the body `B`: what its residual reads besides the iterate, and the trial state it writes.

# Fields
- `geo ::G`: the step's start configuration (`Geometry`), fixed during the iterations.
- `g ::SVector{2,T2}`: gravity [m/s²].
- `force ::F`: nodal forces [N/m] (`node_force`), or `nothing`.
- `dynamic ::DY`: a `Dynamic` (inertia), or `nothing`.
- `mixed ::MX`: a `Mixed` (the mixed formulation's pressure), or `nothing`.
- `plastic ::Bool`: whether the return map runs.
- `ϵ`, `τ`, `ϵp`, `J`: the trial state at the quadrature points, written by `residual!`, copied into `B` when the step
  is accepted (`accept_step!`).
- `inverted ::Base.RefValue{Bool}`: set by `residual!` when an iterate inverts a quadrature point.
- `work ::W`: `residual!`'s buffers (`residual_work`).
"""
struct Step{T2,G,F,DY,MX,ST,W}
    geo      ::G
    g        ::SVector{2,T2}
    force    ::F
    dynamic  ::DY
    mixed    ::MX
    plastic  ::Bool
    ϵ        ::Matrix{ST}
    τ        ::Matrix{KirchhoffStress{T2}}
    ϵp       ::Matrix{T2}
    J        ::Matrix{T2}
    inverted ::Base.RefValue{Bool}
    work     ::W
end
function Step(B::Body{T2}; g=zero(SVector{2,T2}), force=nothing, dynamic=nothing, mixed=nothing, plastic::Bool=false,
              geo=Geometry(B.mesh)) where {T2}
    work = residual_work(geo, size(B.mesh.e2n, 2))
    return Step(geo, SVector{2,T2}(g), force, dynamic, mixed, plastic, copy(B.ϵ), copy(B.τ), copy(B.ϵp), copy(B.J),
                Ref(false), work)
end

"""
    residual!(r, B, S, Δu; pore=nothing, retention=Saturated(), heat=nothing) -> r

The out-of-balance force `r = fᵉˣᵗ − fⁱⁿᵗ` of each node for the displacement increment `Δu` over the step `S` (a
`Step`: its start configuration `geo`, gravity `g`, `force`, `plastic`, `mixed`, `dynamic`; the trial state `ϵ`, `τ`,
`ϵp`, `J` it writes), on the step's start configuration `geo`. At each quadrature point: `ΔF = I + Σₐ Δuₐ ⊗ ∇Nₐ`, the elastic step from the step's
start (`elastic_step`: the Hencky push-forward of the stored strain, or the hypoelastic Jaumann update) and, if
`plastic`, the return map from the step's plastic strain (`plastic_step`), written into `ϵ`, `τ`, `ϵp` and `J`
(`det F`); `fⁱⁿᵗₐ = ∫ σ ∇ₓNₐ dΩ` on the current configuration, with the Cauchy stress `σ = τ/J`, the current
gradient `∇ₓN = ∇N ΔF⁻¹` and volume `dΩ = det ΔF dΩₙ` from the step's start (`geo`, fixed during the iterations);
`fᵉˣᵗₐ = ∫ ρ g Nₐ dΩ` with `ρ = ρ₀/J`, plus `force[a]` if given (nodal forces [N/m], dead loads: a case's `force`
groups, `node_force`). With `pore`, a pore pressure per vertex [Pa] (linear in each element, `p1_weights`): the stress
`τ` is then the effective stress, and `fⁱⁿᵗ` uses the total `σ' − Sw pw I` (Biot coefficient 1, Bishop's `χ = Sw` with
the degree of saturation `Sw` of the `retention` model, `Saturated()` by default; `hydro.jl`, `retention.jl`). (Pulled back to the step's start, the same integral is `∫ P̂ ∇N dΩₙ` with
`P̂ = τ ΔF⁻ᵀ/Jₙ`, as ElastoPlasm's `dr_fint` writes it.) Components held fixed get `r = 0`. If `Δu`
inverts a quadrature point (`det ΔF ≤ 0`, where the Hencky strain has no logarithm), `inverted[]` is set and `r` is
NaN: the increment is too large for the step's start mesh.

With `heat` (`(; th, T, Tn, wp)`: the `ThermalPoints`, the temperature iterate and the step's start temperature per vertex,
and an `NQ × elements` array), the step's thermal strain after the elastic step (`thermal_step`), the model cemented by
the ice (`cemented`) for the return map, and the plastic work of the return map per unit volume of the step's start
(`plastic_work`) written into `wp` (`thermal.jl`).

With `mixed` (a `Mixed`), the mixed formulation in Popov, Berlie & Kaus's trial-pressure scheme (2025, §3.3, after
Duretz et al. 2021): the element's pressure `p*` (`mixed_pressure`) replaces the elastic law's trial pressure before the
return map, which then gives the stress's true pressure (different from `p*` only where the return changes the pressure,
the Drucker–Prager apex). Writes the trial pressures into `mixed.pt` and `mixed.ps`.

With `dynamic` (a `Dynamic`), one implicit time step of Zhang et al.'s θ-scheme (2013, Comput Geotech 54:133, Eqs 6–9):
`r = fᵉˣᵗ/θ₁ − fⁱⁿᵗ(Δu) − ((1 − θ₁)/θ₁) fⁱⁿᵗₙ + M̃ (vₙΔt − Δu)/Δt²`, `M̃ = M/(θ₁θ₂)` with the consistent mass `M`
(`element_mass`) and `fⁱⁿᵗₙ` the internal force at the step's start (`dynamic.fₙ`, used only if `θ₁ < 1`). `work`, if
given, holds the buffers (`residual_work`), so that repeated calls allocate nothing.
"""
function residual!(r::Vector{SVector{2,T2}}, B::Body{T2}, S::Step{T2,<:Geometry{T2,NN,NQ,L}}, Δu; pore=nothing,
                   retention::Retention=Saturated(), heat=nothing) where {T2,NN,NQ,L}
    geo, g, force, dynamic, mixed, plastic = S.geo, S.g, S.force, S.dynamic, S.mixed, S.plastic
    ϵ, τ, ϵp, J = S.ϵ, S.τ, S.ϵp, S.J
    e2n = B.mesh.e2n
    ne  = size(e2n, 2)
    fe, bad = S.work
    fill!(bad, false)
    gθ  = dynamic === nothing ? g : g / dynamic.θ₁             # the dynamic step's body force, b/θ₁
    Threads.@threads for e ∈ 1:ne
        f   = zero(SMatrix{NN,2,T2,L})
        U   = SMatrix{NN,2,T2,L}(ntuple(k -> Δu[e2n[(k - 1) % NN + 1, e]][(k - 1) ÷ NN + 1], Val(L)))
        ΔFs = ntuple(q -> SMatrix{2,2,T2}(I) + U' * geo.∇N[q, e], Val(NQ))
        for q ∈ 1:NQ                                         # the elastic trial state at each point
            ΔF = ΔFs[q]
            if !(det(ΔF) > 0)
                bad[e] = true
                break
            end
            ϵ[q, e], τ[q, e] = elastic_step(B.law, ΔF, B.ϵ[q, e], B.τ[q, e], B.cmp[q, e], B.J[q, e])
            J[q, e] = B.J[q, e] * det(ΔF)
            if heat !== nothing                              # the thermal strain of the step's temperature change
                ϵ[q, e], τ[q, e] = thermal_step(B.law, ϵ[q, e], τ[q, e], B.cmp[q, e],
                                                T2(3) * heat.th.β[q, e] * point_value(heat.T, heat.Tn, e2n, geo, e, q), J[q, e])
            end
        end
        bad[e] && continue
        if mixed !== nothing                                 # the element's pressure replaces the trial pressure
            pf = pore === nothing ? ntuple(q -> zero(T2), Val(NQ)) :      # with a pore pressure, the element's pressure
                 ntuple(q -> pore_law(B.law, pore, e2n, geo, e, q, J[q, e], retention), Val(NQ))   # the total: effective + pore
            pt = ntuple(q -> law_pressure(B.law, τ[q, e], J[q, e]) + pf[q], Val(NQ))
            ps = mixed_pressure(geo, e, ntuple(q -> mixed.π[q, e], Val(NQ)), pt, ntuple(q -> mixed.pn[q, e], Val(NQ)),
                                ntuple(q -> B.cmp[q, e].Kc, Val(NQ)), mixed.γ)
            for q ∈ 1:NQ
                mixed.pt[q, e], mixed.ps[q, e] = pt[q], ps[q]
                τ[q, e] = with_pressure(B.law, τ[q, e], ps[q] - pf[q], J[q, e])   # the effective part, for the return map
            end
        end
        for q ∈ 1:NQ                                         # the return map, then the element's forces
            ϵpq = B.ϵp[q, e]
            if plastic
                cmp = heat === nothing ? B.cmp[q, e] : cemented(heat.th, B.cmp[q, e], e2n, geo, e, q, heat.T)
                τtr = τ[q, e]
                ϵ[q, e], τ[q, e], ϵpq = plastic_step(B.law, ϵ[q, e], τ[q, e], ϵpq, cmp, J[q, e])
                heat === nothing || (heat.wp[q, e] = plastic_work(τtr, τ[q, e], cmp) / B.J[q, e])
            elseif heat !== nothing
                heat.wp[q, e] = zero(T2)
            end
            ϵp[q, e] = ϵpq
            σ   = get_tensor(τ[q, e], Val(2)) / J[q, e]      # the Cauchy stress (effective, with a pore pressure)
            if pore !== nothing                              # the total stress: σ' − Sw pw I (Bishop), pw linear on
                Pw = corners(pore, e2n, e)                   # written out, not point_value (muladd fusion)
                σ -= bishop(retention, dot(p1_weights(Val(NN), T2) * geo.N[q], Pw)) * I
            end
            ∇ₓN = geo.∇N[q, e] * inv(ΔFs[q])                 # ∂Nₐ/∂x on the current configuration
            dΩ  = det(ΔFs[q]) * geo.dΩ[q, e]                  # the current volume of the point
            ρ   = B.ρ₀[q, e] / J[q, e]
            f  += (geo.N[q] * (ρ * gθ)' - ∇ₓN * σ) * dΩ
        end
        if dynamic !== nothing                               # inertia: M̃ (vₙΔt − Δu)/Δt², M̃ = M/(θ₁θ₂)
            V  = SMatrix{NN,2,T2,L}(ntuple(k -> dynamic.v[e2n[(k - 1) % NN + 1, e]][(k - 1) ÷ NN + 1], Val(L)))
            f += element_mass(B, geo, e) * (V * dynamic.Δt - U) / (dynamic.θ₁ * dynamic.θ₂ * dynamic.Δt^2)
        end
        for a ∈ 1:NN
            fe[a, e] = SVector(f[a, 1], f[a, 2])
        end
    end
    S.inverted[] = any(bad)
    if S.inverted[]
        fill!(r, SVector{2,T2}(NaN, NaN))
        return r
    end
    fill!(r, zero(SVector{2,T2}))
    for e ∈ 1:ne, a ∈ 1:NN
        n     = e2n[a, e]
        r[n] += fe[a, e]
    end
    if dynamic !== nothing && dynamic.θ₁ < 1                 # the previous internal force, −((1 − θ₁)/θ₁) fⁱⁿᵗₙ
        c = (one(T2) - dynamic.θ₁) / dynamic.θ₁
        for n ∈ eachindex(r)
            r[n] -= c * dynamic.fₙ[n]
        end
    end
    if force !== nothing                                     # nodal forces, as the body force: /θ₁ in a dynamic step
        θ = dynamic === nothing ? one(T2) : dynamic.θ₁
        for n ∈ eachindex(r)
            r[n] += force[n] / θ
        end
    end
    for n ∈ eachindex(r)
        r[n] = r[n] .* .!B.fixed[n]
    end
    return r
end

# the velocity a step without inertia leaves: Δu/Δt for a step in time, else zero (held components zero)
function quasistatic_velocity!(B::Body{T2}, Δu, Δt) where {T2}
    for n ∈ eachindex(B.v)
        v = Δt === nothing ? zero(SVector{2,T2}) : Δu[n] / T2(Δt)
        B.v[n] = v .* .!B.fixed[n]
    end
    return B
end

# residual!'s buffers, `work`: the element forces and the inverted flags, reused across the calls of one solve
function residual_work(::Geometry{T2,NN}, ne::Int) where {T2,NN}
    return Matrix{SVector{2,T2}}(undef, NN, ne), zeros(Bool, ne)
end

"""
    element_mass(B, geo, e) -> SMatrix{NN,NN,T2}

Element `e`'s consistent mass `∫ ρ NᵀN dΩ` on `geo`, with `ρ = ρ₀/J`: the mass is the same on every configuration
(`ρ dΩ = ρ₀ dΩ₀`), so the step's start geometry gives it for the whole step. Not lumped: row sums give a quadratic
element zero or negative corner masses. For `T6StraightElement`, whose 3-point rule integrates the mass inexactly, the
element's mass times the exact matrix of a straight quadratic triangle (the density's variation within the element
dropped, a stated choice; the mass exact).
"""
function element_mass(B::Body{T2}, geo::Geometry{T2,NN,NQ}, e::Int) where {T2,NN,NQ}
    M = zero(SMatrix{NN,NN,T2,NN * NN})
    for q ∈ 1:NQ
        M += (B.ρ₀[q, e] / B.J[q, e] * geo.dΩ[q, e]) * (geo.N[q] * geo.N[q]')
    end
    return M
end
function element_mass(B::Body{T2,<:TriMesh{T2,T6StraightElement}}, geo::Geometry{T2,6,NQ}, e::Int) where {T2,NQ}
    m = zero(T2)                                             # the element's mass, exact with its 3-point rule
    for q ∈ 1:NQ
        m += B.ρ₀[q, e] / B.J[q, e] * geo.dΩ[q, e]
    end
    return m * p2_unit_mass(T2)
end

# ∫ NᵃNᵇ dΩ / area on a straight quadratic triangle, nodes as FEMTools' (corners 1–3, edge nodes 4 on 1–2, 5 on 2–3, 6
# on 3–1): corner 6, corner–corner −1, corner–opposite edge node −4, corner–adjacent edge node 0, edge node 32, edge–edge
# 16, all over 180 (the 3-point rule cannot: its 3 points give a rank-3 matrix)
function p2_unit_mass(::Type{T2}) where {T2}
    return SMatrix{6,6,T2}(6, -1, -1, 0, -4, 0,
                           -1, 6, -1, 0, 0, -4,
                           -1, -1, 6, -4, 0, 0,
                           0, 0, -4, 32, 16, 16,
                           -4, 0, 0, 16, 32, 16,
                           0, -4, 0, 16, 16, 32) / T2(180)
end

"""
    mixed_pressure(geo, e, π, pt, pn, K, γ) -> NTuple{NQ,T2}

The trial pressure `p*` (positive in compression) at element `e`'s quadrature points in the mixed formulation's inner
solve, as Popov, Berlie & Kaus (2025, GMD 18:7035) write it: the step's start pressure `pₙ`, kept point by point, plus an
increment linear in the element (their Eq 59, `p* = pₙ + N_p Δp*`): `p* = pₙ + Π(s − pₙ)`, `Π` the L2 projection onto
the element's linear functions (P1disc, `project_p1`) and `s = (π + (γ/K) pₜ)/(1 + γ/K)` the Powell–Hestenes pressure
of the inner solve (Duretz et al. 2026, Algorithm 1), written with the elastic law's trial pressure `pₜ` (`−K ln Jₑ`
for Hencky; `pₙ − K tr Δϵ` for the hypoelastic law) and `π` the pressure unknown. At the outer fixed point
`π = p* = pₙ + Π(pₜ − pₙ)` for any `γ`, which is Popov et al.'s continuity equation in weak form (Eq 62: `pₜ − pₙ = −KΔθ`;
their `1/K` weight changes nothing while `K` is constant in an element, as it is here, each element in one zone). The
P2+/P1disc element: Crouzeix & Raviart's stable pair (1973, RAIRO R-3:33). `γ = Inf` gives it in one solve.

Projecting the whole pressure instead (`Π(s)`, until the audit of 2026-11-08) replaced `pₙ` by its linear fit at every
step: the same while `pₙ` is linear in each element, not after a Drucker–Prager return that moves the pressure or after
a remesh.
"""
function mixed_pressure(geo::Geometry{T2,NN,NQ}, e::Int, π::NTuple{NQ,T2}, pt::NTuple{NQ,T2}, pn::NTuple{NQ,T2},
                        K::NTuple{NQ,T2}, γ::T2) where {T2,NN,NQ}
    s  = ntuple(q -> isinf(γ) ? pt[q] : (π[q] + γ / K[q] * pt[q]) / (one(T2) + γ / K[q]), Val(NQ))
    Δp = project_p1(geo, e, ntuple(q -> s[q] - pn[q], Val(NQ)))
    return ntuple(q -> pn[q] + Δp[q], Val(NQ))
end

"""
    p1_fit(geo, e, V) -> (C, xc)

The least-squares fit, weighted by `dΩ`, of the quadrature-point values `V` (`NQ × fields`, a matrix or one column as
an `SVector{NQ}`) of element `e` by linear functions `c₁ + c₂(x − x_c) + c₃(z − z_c)` about the element's centroid
`x_c`: the coefficients `C` (`3 × fields`) and `x_c`. The L2 projection onto P1 (each element's rule integrates the
products exactly where the field is a polynomial of its degree); used by the mixed pressure (`project_p1`) and the remesh's state mapping (`remesh!`).
"""
function p1_fit(geo::Geometry{T2,NN,NQ}, e::Int, V) where {T2,NN,NQ}
    w  = SVector{NQ,T2}(ntuple(q -> geo.dΩ[q, e], Val(NQ)))
    xc = sum(q -> w[q] * geo.xq[q, e], 1:NQ) / sum(w)
    A  = SMatrix{NQ,3,T2}(ntuple(k -> k ≤ NQ ? one(T2) : geo.xq[(k - 1) % NQ + 1, e][(k - 1) ÷ NQ] - xc[(k - 1) ÷ NQ], Val(3NQ)))
    W  = Diagonal(w)
    return (A' * W * A) \ (A' * W * V), xc
end

"""
    project_p1(geo, e, s) -> NTuple{NQ,T2}

The L2 projection of element `e`'s quadrature-point values `s` onto its linear functions (`p1_fit`), evaluated at the
quadrature points.
"""
function project_p1(geo::Geometry{T2,NN,NQ}, e::Int, s::NTuple{NQ,T2}) where {T2,NN,NQ}
    c, xc = p1_fit(geo, e, SVector{NQ,T2}(s))
    return ntuple(q -> c[1] + c[2] * (geo.xq[q, e][1] - xc[1]) + c[3] * (geo.xq[q, e][2] - xc[2]), Val(NQ))
end

"""
    stiffness_estimate(B, geo) -> (dg, rs)

The diagonal `dg` and the absolute row sums `rs` of the small-strain elastic stiffness on `geo`, per node and component
(the element stiffness `Σ_q Bᵀ C B dΩ`, plane strain, with the quadrature points' `K`, `G`; the row sums element by
element, so an upper bound). `dg` is the dynamic relaxation's Jacobi preconditioner, `max(rs/dg)` its Gershgorin bound
on `λmax(M⁻¹K)` (Duretz et al. 2026, Eq 20). The elements are computed in parallel, then assembled. A stated choice: Duretz et al.'s preconditioner is the diagonal of the
current Jacobian, `diag(∂r/∂u)` (Eq 22, by automatic differentiation); this one is the elastic tangent's at rest, built
once per solve, exact for the linear elastic step and not updated as the tangent changes (only λmax is, `solve!`). A component held fixed gets `dg = 1`, `rs = 0`. With a finite `γ`, the bulk modulus is the mixed inner
solve's `Kγ/(K + γ)` (`mixed_pressure`), taken pointwise: the projection only lowers the stiffness, so the row sums
stay a bound. With `dynamic`, the consistent mass `M̃/Δt²` added (`residual!`), which raises the diagonal.
"""
function stiffness_estimate(B::Body{T2}, geo::Geometry{T2,NN,NQ}; γ::Real=Inf, dynamic=nothing) where {T2,NN,NQ}
    e2n = B.mesh.e2n
    nn  = length(B.mesh.x)
    ne  = size(e2n, 2)
    dge = Matrix{SVector{2,T2}}(undef, NN, ne)                # per element, then assembled: the elements in parallel
    rse = Matrix{SVector{2,T2}}(undef, NN, ne)
    Threads.@threads for e ∈ 1:ne
        Ke = zero(SMatrix{2NN,2NN,T2,4NN * NN})              # dofs: u_x of nodes 1–NN, then u_z
        for q ∈ 1:NQ
            c  = B.cmp[q, e]
            K  = isinf(γ) ? c.Kc : c.Kc * T2(γ) / (c.Kc + T2(γ))   # the mixed inner solve's volumetric stiffness
            M, λ, G = K + T2(4.0) / 3 * c.Gc, K - T2(2.0) / 3 * c.Gc, c.Gc
            C  = SMatrix{3,3,T2}(M, λ, 0, λ, M, 0, 0, 0, G)  # (ϵxx, ϵzz, γxz) → (σxx, σzz, σxz)
            ∂x, ∂z = geo.∇N[q, e][:, 1], geo.∇N[q, e][:, 2]
            Bq = vcat(hcat(∂x', zero(∂z')), hcat(zero(∂x'), ∂z'), hcat(∂z', ∂x'))
            Ke += Bq' * C * Bq * geo.dΩ[q, e]
        end
        if dynamic !== nothing                               # the dynamic step's M̃/Δt², on both components
            Me = element_mass(B, geo, e) / (dynamic.θ₁ * dynamic.θ₂ * dynamic.Δt^2)
            Z  = zero(Me)
            Ke += vcat(hcat(Me, Z), hcat(Z, Me))
        end
        for a ∈ 1:NN
            dge[a, e] = SVector(Ke[a, a], Ke[NN + a, NN + a])
            rse[a, e] = SVector(sum(abs, Ke[a, :]), sum(abs, Ke[NN + a, :]))
        end
    end
    dg  = zeros(SVector{2,T2}, nn)
    rs  = zeros(SVector{2,T2}, nn)
    for e ∈ 1:ne, a ∈ 1:NN
        n      = e2n[a, e]
        dg[n] += dge[a, e]
        rs[n] += rse[a, e]
    end
    for n ∈ 1:nn
        fx    = B.fixed[n]
        dg[n] = SVector(fx[1] ? one(T2) : dg[n][1], fx[2] ? one(T2) : dg[n][2])
        rs[n] = rs[n] .* .!fx
    end
    return dg, rs
end

"""
    solve!(Δu, B, geo, g, ϵ, τ, ϵp, J; tol=1e-9, itmax=1_000_000, c_cfl=0.98, c_damp=0.9, ncheck=10, nλ=500,
           λmax_safety=1.2, plastic=false, inverted=Ref(false), diverge=Inf, diverged=Ref(false), mixed=nothing) -> Int

Iterate the load step's displacement increment `Δu` until `‖r‖/‖fᵉˣᵗ‖ < tol` by Duretz et al.'s dynamic relaxation
(`dyrel!`, Eqs 14–21): Jacobi preconditioner `dg` (`stiffness_estimate`), the pseudo-time step from `λmax`, measured
again every `nλ` iterations at the current `Δu`, because the tangent changes with plasticity (Duretz et al. §7.3, who
re-evaluate the Gershgorin bound every 100 iterations). A stated choice: `λmax` is the smaller of the Gershgorin bound
at rest and `λmax_safety` times a power iteration (`power_λmax`, as FEMTools' `measure_λmax`), every 500 iterations by
default. The cap assumes the tangent does not exceed the elastic one at rest: true where plasticity softens it; Hencky's
geometric stiffness under strong compression can exceed it: when the power iteration's own value (a lower bound of
`λmax`) exceeds the bound, the bound is wrong and `λmax_safety` times the measure is used (Juel et al.'s §5.3 column, a
Hencky skeleton at `J ≈ 0.3`: measured 1.5–2.2 times the bound, the relaxation then diverged and inverted an element). `λstart`, a vector of the nodes' length, is the power iteration's start and receives its last vector:
passed from one time step to the next (`run!`), the measure converges in a few residuals instead of ~30 (a warm start, as
within a solve). `Δu` on entry is the starting iterate. Returns the number of iterations; stops early with `inverted[]` set if an iterate inverts a
quadrature point (`residual!`), or with `diverged[]` set if `‖r‖` exceeds `diverge` times the residual of the starting
iterate (checked every `ncheck` iterations): a load step too large makes the material slide, the residual jumping to
~30 times its start and staying there, often without inverting an element (T6straight, `CLAUDE.md`). With `mixed`, the mixed formulation's inner solve at its pressure `mixed.π`. With
`dynamic`, an implicit time step (`residual!`); the residual's scale is then also the out-of-balance at `Δu = 0`, so that
a step with no gravity (a body moving at `vₙ`) has one. Neither gravity nor inertia (a body loaded only by held
components given non-zero values in `Δu`, which DR leaves as they start): the scale is the residual of those values
alone, the rest of `Δu` at zero, a stated choice.
"""
function solve!(Δu::Vector{SVector{2,T2}}, B::Body{T2}, S::Step;
                tol::Real=1.0e-9, itmax::Int=1_000_000, c_cfl::Real=0.98, c_damp::Real=0.9, ncheck::Int=10, nλ::Int=500,
                λmax_safety::Real=1.2, diverge::Real=Inf, diverged::Base.RefValue{Bool}=Ref(false), λstart=nothing) where {T2}
    r      = similar(Δu)
    res!   = (r, x) -> residual!(r, B, S, x)
    dg, nf, λnow, stop = displacement_setup(B, S, Δu, res!, r, external_norm(B, S); λstart, λmax_safety, diverge, diverged)
    fu = Relaxing(Δu, r, dg, λnow(Δu), nf; c_cfl=T2(c_cfl), refresh=Remeasure(λnow, nλ))
    return dyrel!((fu,), F -> res!(r, Δu); tol, itmax, c_cfl, c_damp, ncheck, stop=F -> stop(Δu), name="solve!")
end

# what a displacement solve (`solve!`, with or without other unknowns) relaxes with, given its residual `res!(r, x)` and the load's
# scale `nf`: the Jacobi preconditioner `dg`, the residual's scale (`nf`, the inertia of vₙ at Δu = 0 in a dynamic
# step, else the force the held displacements alone need, else 1), `λnow(x)` (`λmax_estimate` at the iterate) and the
# `stop` test (an inverted element, or the residual `diverge` times its start)
function displacement_setup(B::Body{T2}, S::Step, Δu, res!, r, nf::T2; λstart, λmax_safety, diverge, diverged) where {T2}
    dg, rs = stiffness_estimate(B, S.geo; γ=S.mixed === nothing ? Inf : S.mixed.γ, S.dynamic)
    nn     = length(Δu)
    h      = element_size(S.geo)           # a typical element size, for power_λmax's finite difference
    if S.dynamic !== nothing                                   # the step's own scale: also the inertia of vₙ (no gravity)
        res!(r, zero(Δu))                                    # at Δu = 0, whatever the starting iterate
        nf = max(nf, field_norm(r))
    end
    if iszero(nf)                                            # loaded only by held displacements (the start's values on
        res!(r, [Δu[n] .* B.fixed[n] for n ∈ 1:nn])          # the held components): the scale is the force they need,
        nf = field_norm(r)                 # their values alone against a body otherwise at rest
    end
    iszero(nf) && (nf = one(T2))                             # no load at all: an absolute tolerance (0/0 never passes)
    λg     = maximum(n -> maximum(rs[n] ./ dg[n]), 1:nn)
    rmax   = T2(Inf)
    if isfinite(diverge)
        res!(r, Δu)
        rmax = T2(diverge) * field_norm(r)
    end
    stop   = function (x)
        diverged[] = field_norm(r) > rmax
        return S.inverted[] || diverged[]
    end
    v      = λstart !== nothing && length(λstart) == nn ? λstart : power_start(SVector{2,T2}, nn)
    λnow   = x -> λmax_estimate(λg, power_λmax(x, res!, dg, h; start=v), T2(λmax_safety))
    return dg, nf, λnow, stop
end

# the pseudo-time step's λmax: the Gershgorin bound at rest `λg`, or `safety` times the power iteration's `λp` where that
# is smaller; where the measure exceeds the bound (a power iteration is a lower bound of λmax), the bound is wrong
# (Hencky's tangent under strong compression) and `safety · λp` is used
function λmax_estimate(λg::T2, λp::T2, safety::T2) where {T2}
    return λp > λg ? safety * λp : min(λg, safety * λp)
end

# ‖fᵉˣᵗ‖ over the free components, the residual's scale
function external_norm(B::Body{T2}, S::Step{T2,<:Geometry{T2,NN,NQ}}) where {T2,NN,NQ}
    geo, g, force = S.geo, S.g, S.force
    f = force === nothing ? zeros(SVector{2,T2}, length(B.mesh.x)) : copy(force)
    for e ∈ axes(B.mesh.e2n, 2), q ∈ 1:NQ
        ρ = B.ρ₀[q, e] / B.J[q, e]
        for a ∈ 1:NN
            n     = B.mesh.e2n[a, e]
            f[n] += geo.N[q][a] * ρ * g * geo.dΩ[q, e]
        end
    end
    return sqrt(sum(n -> sum(abs2, f[n] .* .!B.fixed[n]), eachindex(f)))
end

# the Powell–Hestenes loop's continuity error `max|Π(pₜ − π)/K|`, at the pressure unknown `π` before its update (not
# `(pₜ − p*)/K = (pₜ − π)/(K + γ)`, which a large `γ` hides)
function continuity_error(B::Body{T2}, geo::Geometry, mx) where {T2}
    rc = zero(T2)
    NQ = size(mx.π, 1)
    for e ∈ axes(mx.π, 2)
        c  = project_p1(geo, e, ntuple(q -> (mx.pt[q, e] - mx.π[q, e]) / B.cmp[q, e].Kc, Val(NQ)))
        rc = max(rc, maximum(abs, c))
    end
    return rc
end

"""
    relax!(B, g; dynamic, admissible, guess, thermal, fluid, Δt, plastic, force, λstart, diverged, solver=Solver(),
           options...) -> (iterations, accepted, outer)

Solve one load step under gravity `g` (`solve!`) and accept it, solved as `solver` says (`Solver`, its `relax` defaults
in `get_solver_defaults`; `options` set beside it: `relax!(B, g; mixed=true)`): the state at the quadrature points,
the nodes moved by `Δu` (the step's end is the next step's reference; a straight element's edge and bubble nodes put
back on its edges, `straighten!`), `B.u` accumulated. Not accepted, `B` unchanged, if an iterate inverted a quadrature
point (the increment too large for the step's start mesh) or the iteration did not converge within `itmax`.

With `mixed`, the P2+/P1disc mixed formulation (`mixed_pressure`; a `T7Element` or `T7StraightElement` mesh): the
pressure `π`, linear in each element, is an unknown, in Popov et al.'s trial-pressure scheme (the return map starts from
it, so Drucker–Prager as well as von Mises), starting from the step's start; Powell–Hestenes iterations around the DR
solve (Duretz et al. 2026, Algorithm 1; Popov et al. use Newton iterations instead): `solve!` the displacement at `π`,
then `π ← p*`,
until the projected continuity residual `max|Π(pₜ − π)/K| < tol_c` (`continuity_error`) (Popov et al.'s Eq 34 in weak form, Eq 62).
With `dynamic` (a `Dynamic`), one implicit time step (`residual!`), and `B.v` updated (Zhang et al. 2013, Eq 9).
Without it, `B.v` is the step's own rate, `Δu/Δt` (`Δt`, a quasi-static step in time: backward Euler), or zero (no
`Δt`, a load step: an equilibrium at rest); a stated choice, so that no velocity of an earlier dynamic step outlives
the steps without inertia that follow it (it did until the audit of 2026-11-11, F5.1: a dynamic stage after a
quasi-static one started from the velocities of the dynamic stage before).
`guess`, if given, is the iteration's starting `Δu` (only the start: the solution is the same to the tolerance).
`admissible(Δu, geo)`, if given, may refuse the converged increment (`B` unchanged; the dynamic time step's size control).
What is solved is `B.unknowns` (`Unknowns`): the displacement, with the temperature `B.T` (`:T`, thermo-mechanics,
the physics `thermal`, a `ThermalPoints`) or the pore pressure `B.pw` (`:pw`, hydro-mechanics, `fluid`, a `HydraulicPoints`), each
relaxed with the displacement (`Temperature`, `PorePressure`; `solve!(Δu, B, S, x)`) and accepted with it, over the
step's duration (`dynamic`'s, else `Δt`). The physics is given exactly for the unknowns: one missing, or given for a
field not solved, is an `ArgumentError`.
`γ` defaults to `10 G_max`, a stated choice (Duretz et al. take 15 times the mean viscosity, §6.1.1, whose elastic
counterpart would be `15⟨G⟩`). `iterations` sums the inner DR iterations; `outer` counts the Powell–Hestenes
iterations (1 without `mixed`).
"""
function relax!(B::Body{T2}, g::SVector{2,T2}; dynamic=nothing, admissible=nothing, guess=nothing, thermal=nothing,
                fluid=nothing, Δt=nothing, plastic::Bool=false, force=nothing, λstart=nothing,
                diverged::Base.RefValue{Bool}=Ref(false), solver::Solver=Solver(), options...) where {T2}
    o       = solver_options(solver, :relax, options)
    mixed, γ, tol_c, outer_max, itmax = o.mixed, o.γ, o.tol_c, o.outer_max, o.itmax
    geo     = Geometry(B.mesh)
    Δu      = guess === nothing ? zeros(SVector{2,T2}, length(B.mesh.x)) : copy(guess)
    others  = step_unknowns(B, geo, thermal, fluid, dynamic === nothing ? Δt : dynamic.Δt)   # besides the displacement
    dv      = diverged
    kernel  = kernel_options(o, others, diverged, λstart)
    r       = similar(Δu)
    if mixed && !has_pressure(B.mesh.element)
        throw(ArgumentError("relax!: the mixed formulation needs a P2+ element (T7Element, T7StraightElement), not $(B.mesh.element)"))
    end
    mx = nothing
    if mixed
        γm = γ === nothing ? T2(10.0) * maximum(c -> c.Gc, B.cmp) : T2(γ)
        π0 = [law_pressure(B.law, B.τ[i], B.J[i]) for i ∈ CartesianIndices(B.τ)]
        foreach(o -> start_pressure!(π0, o, B, geo), others)   # the total pressure: with a pore pressure, its part
        mx = Mixed(π0, γm, similar(π0), similar(π0), copy(π0))
    end
    S  = Step(B; g, force, dynamic, mixed=mx, plastic, geo)
    it, outer = 0, 0
    while true
        n   = solve!(Δu, B, S, others...; kernel...)
        it += n
        (S.inverted[] || dv[] || n ≥ itmax) && return it, false, outer
        residual!(r, B, S, Δu; couplings(others)...)        # the state of Δu
        outer += 1
        mixed || break
        rc  = continuity_error(B, S.geo, mx)
        copyto!(mx.π, mx.ps)
        rc < tol_c && break
        outer ≥ outer_max && (@warn "relax!: max|r_c| = $rc after $outer_max outer iterations"; break)
    end
    admissible === nothing || admissible(Δu, S.geo) || return it, false, outer
    foreach(o -> accept!(o, B, S), others)
    accept_step!(B, Δu, S, Δt)
    return it, true, outer
end

# the options `solve!` takes, for the unknowns relaxed: the pore pressure's only its tolerance, cap and power start
function kernel_options(o, others::Tuple, diverged, λstart)
    any(x -> x isa PorePressure, others) && return (; o.tol, o.itmax, λstart)
    return (; o.tol, o.itmax, o.c_cfl, o.c_damp, o.ncheck, o.nλ, o.λmax_safety, o.diverge, diverged, λstart)
end

# the unknowns a step solves besides the displacement, from `B.unknowns` and the physics given for them, over `Δt`
function step_unknowns(B::Body, geo, thermal, fluid, Δt)
    U = B.unknowns
    thermal isa Physics && (thermal = thermal_points(thermal, B))
    fluid isa Physics && (fluid = hydraulic_points(fluid, B))
    :u ∈ U || throw(ArgumentError("relax!: a step solves the displacement, $U does not (heat!, darcy!, thermo_flow!)"))
    for (name, physics, what) ∈ ((:T, thermal, "thermal"), (:pw, fluid, "fluid"))
        name ∈ U && physics === nothing && throw(ArgumentError("relax!: $U solves $name, but no $what was given"))
        name ∉ U && physics !== nothing && throw(ArgumentError("relax!: a $what was given, but $U does not solve $name"))
    end
    :T ∈ U && :pw ∈ U && throw(ArgumentError("relax!: $U, the temperature and pore pressure together, is not solved"))
    (:T ∈ U || :pw ∈ U) && Δt === nothing && throw(ArgumentError("relax!: solving $U needs the step's duration Δt"))
    :T ∈ U && return (Temperature(B, thermal, Δt),)
    :pw ∈ U && return (PorePressure(B, geo, fluid, Δt),)
    return ()
end
# what the momentum's residual reads of the other unknowns (`coupling`, one per unknown), as keyword arguments
function couplings(others::Tuple)
    return merge((;), map(coupling, others)...)
end

# a converged step taken: the body's state at the quadrature points, its velocity (with inertia `dynamic`, vₙ₊₁ =
# (Δu/Δt − (1 − θ₂)vₙ)/θ₂, Zhang et al. Eq 9; without, the step's own rate Δu/Δt, or at rest) and the mesh moved by Δu
function accept_step!(B::Body{T2}, Δu, S::Step, Δt) where {T2}
    copyto!(B.ϵ, S.ϵ); copyto!(B.τ, S.τ); copyto!(B.ϵp, S.ϵp); copyto!(B.J, S.J)
    dynamic = S.dynamic
    if dynamic !== nothing
        θ₂, dt = dynamic.θ₂, dynamic.Δt
        for n ∈ eachindex(B.v)
            B.v[n] = ((Δu[n] / dt - (one(T2) - θ₂) * dynamic.v[n]) / θ₂) .* .!B.fixed[n]
        end
    else
        quasistatic_velocity!(B, Δu, Δt)
    end
    B.mesh.x .+= Δu
    straighten!(B.mesh)
    B.u      .+= Δu
    return B
end

"""
    load!(B; G=9.81, solver=Solver(), kwargs...) -> Vector{Int}

The options (`lstps`, `split`, `stall`, `itmax`, `diverge`, `soften`, `remesh_angle`, `α`, `h`, `smooth`, `after`,
`verbose`, `progress`, and the step's) are `solver`'s (`Solver`, its `load` defaults in `get_solver_defaults`), or
given as keywords beside it; the other keywords (`plastic`, …) are passed on to `relax!`.

Self-weight in `lstps` uniform load steps, `g = (k/lstps)·G` downwards along z, as ElastoPlasm's
`elastoquasistatic!`; the iterations of each accepted step (`relax!`, `kwargs` passed on). The displacements held by
groups (`node_shift`: a case's `displacement` groups) are applied with the load, the same fraction of their full value
per step, each step's share given to `relax!` as the start (`guess`), which DR keeps on the held components; with
`G = 0` they are the only load (Duretz et al.'s pure shear, `test/case/duretz/`). The groups' forces (`node_force`: a
case's `force` groups) likewise, `f` times their full value at load fraction `f` (Coombs & Augarde's cantilever,
`test/case/cantilever/`). Before each step, PFEM's
remesh (`remesh!`, with `α`, `smooth` and the particles' spacing: `B.spacing`, or `h` if given, which sets it) when the smallest element angle is below
`remesh_angle` degrees (ESPFEM2D's criterion, 20° there; 0 = never, 90 = every step). A step that `relax!` does not
accept (an iterate inverted an element, or no convergence within `itmax`) is discarded and the load increment halved;
after an accepted step it doubles again, up to the nominal `G/lstps` (it used to jump back to the next target at once,
which near a limit load retried a step too large, stalled, and crept on for minutes). Once the increment falls below
the nominal one over `2^split`, an `ErrorException`: no static equilibrium is found beyond the gravity reached, a limit
load (the slope fails; its collapse is a dynamic analysis, `run!`, `analysis = "dynamic"`). `B` stays at the last
accepted step. Before that, a warning (once) when the secant stiffness, the gravity gained over the largest
displacement gained, falls below `soften` (0.3) times the first step's: the body is yielding towards a limit load, and
each step costs more (the static plastic slump: 30% at g ≈ 3.4 m/s², where its steps went from ~3,000 to ~13,000
iterations, `dump/limit/`). A stated choice, after Bergan et al.'s current stiffness parameter, not transcribed. Near the collapse load a small load increment can slide material by more than an element within one
step on the step's start mesh. `mixed`, `γ`, `tol_c` (the mixed formulation) and the
solver's options pass through `kwargs` to `relax!`. `after(B, (; step, g, load))`, if given (`load`: the fraction of the full load reached), is called on the initial state
(`step = 0`) and after each accepted step, `g` the gravity reached: `plot_steps` gives one that plots. A progress bar
shows the load reached, the step, its DR iterations (`iteration: relax`) and time (`progress`, `show_progress()` by default). With `verbose`, also
a line per accepted step (its gravity, iterations, time, whether it was remeshed).

A step that does not converge runs to its iteration cap before it is split. Without `itmax`, the cap is `stall` times
the most iterations an accepted step has taken so far (1e6 before the first is accepted): a step too large often stalls
rather than inverts an element (T6straight, `CLAUDE.md`), and at 200k iterations such stalls took 3/4 of the §4.3
block's run. A stated choice, not from a reference. A given `itmax` is a fixed cap, as before. A step is also refused
once its residual exceeds `diverge` times its initial one (`solve!`; `Inf` turns it off): on the §4.3 block an accepted
step's residual stays below its start, a refused one's jumps to ~30 times it after ~3,000 iterations. Also a stated
choice.
"""
function load!(B::Body{T2}; G::Real=9.81, solver::Solver=Solver(), kwargs...) where {T2}
    options, rest = split_options(kwargs)
    s = isempty(options) ? solver : with(solver; options...)
    o = solver_options(s, :load)
    lstps, split, stall, itmax, diverge, soften = o.lstps, o.split, o.stall, o.itmax, o.diverge, o.soften
    remesh_angle, α, h, smooth, after, verbose, progress = o.remesh_angle, o.α, o.h, o.smooth, o.after, o.verbose, o.progress
    h > 0 && fill!(B.spacing, T2(h))
    remesh_angle > 0 && !all(isfinite, B.spacing) &&
        throw(ArgumentError("load!: remeshing needs the particles' spacing: h, or a body from case_body"))
    targets = collect(T2, (1:lstps) ./ lstps)
    its     = Int[]
    Δ       = one(T2) / lstps                                # the nominal increment (a fraction of G)
    inc     = Δ                                              # the increment tried
    done    = zero(T2)
    umax()  = maximum(u -> sqrt(sum(abs2, u)), B.u; init=zero(T2))
    u0, k1, warned = umax(), T2(NaN), false                   # the secant stiffness: its first step's, warned once
    isnothing(after) || after(B, (; step=0, g=zero(T2), load=zero(T2)))
    at(f) = iszero(G) ? "$(round(100f, sigdigits=4))% of the load" : "g = $(round(f * G, sigdigits=4))"   # for the messages
    bar     = progress_bar("load!", progress)
    while !isempty(targets)
        f  = done + inc ≥ first(targets) - T2(1.0e-9) ? first(targets) : done + inc
        rm = min_angle(B.mesh) < remesh_angle
        rm && remesh!(B; α, smooth)
        cap = if itmax !== nothing
            itmax
        elseif isempty(its)
            1_000_000
        else
            ceil(Int, stall * maximum(its))
        end
        dv = Ref(false)
        U  = node_shift(B)                                   # the held displacements' share of this step, as the start
        guess = any(!iszero, U) ? (f - done) .* U : nothing
        F  = node_force(B)                                   # the groups' forces at this load
        force = any(!iszero, F) ? f .* F : nothing
        t  = @elapsed (it, ok) = relax!(B, SVector(zero(T2), -T2(G * f)); solver=with(s; itmax=cap, diverge), diverged=dv, guess,
                                        force, rest...)
        if ok
            push!(its, it)
            f == first(targets) && popfirst!(targets)
            verbose && @info "load!: step $(length(its)) to $(at(f)): $it iterations, $(round(t, digits=1)) s" *
                             (rm ? ", remeshed" : "")
            u1 = umax()
            k  = u1 > u0 ? (f - done) / (u1 - u0) : T2(Inf)
            isnan(k1) && (k1 = k)
            if !warned && isfinite(k1) && k < T2(soften) * k1
                warned = true
                @warn "load!: at g = $(round(f * G, sigdigits=4)) m/s² the stiffness is $(round(Int, 100k / k1))% of the " *
                      "first step's: the body is yielding towards a limit load; the next steps take longer and may fail. " *
                      "Its collapse is a dynamic analysis (run!, or the case's analysis = \"dynamic\")."
            end
            done, inc, u0 = f, min(Δ, 2inc), u1
            progress!(bar, f, ["iteration" => "relax $it", "step" => length(its), "load" => at(f),
                               "time" => "$(round(t, digits=1)) s"])
            isnothing(after) || after(B, (; step=length(its), g=T2(f * G), load=f))
        else
            why = if dv[]
                "the residual grew $(diverge) times after $it iterations"
            elseif it ≥ cap
                "not converged in $it iterations"
            else
                "an element inverted after $it iterations"
            end
            inc /= 2
            if inc < Δ / 2^split
                error("load!: no static equilibrium found beyond $(at(done)) (the step to $(at(f)): $why; the load " *
                      "increment fell below 1/2^$split of the step's). " *
                      "A limit load: the body fails there, and its collapse is a dynamic analysis (run!, or the case's " *
                      "analysis = \"dynamic\"). The body stays at $(at(done)).")
            end
            @info "load!: step to $(at(f)) not accepted ($why); $(round(100inc, sigdigits=3))% of the load more next"
        end
    end
    progress_done!(bar)
    return its
end
