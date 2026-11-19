# One step solved by dynamic relaxation: the displacement solve (`solve!`), its preconditioner and scales, and
# `relax!`, which solves a step and accepts it.

"""
    stiffness_estimate(D, geo) -> (dg, rs)

The diagonal `dg` and the absolute row sums `rs` of the small-strain elastic stiffness on `geo`, per node and component
(the element stiffness `Σ_q Bᵀ C B dΩ`, plane strain, with the quadrature points' `K`, `G`; the row sums element by
element, so an upper bound). `dg` is the dynamic relaxation's Jacobi preconditioner, `max(rs/dg)` its Gershgorin bound
on `λmax(M⁻¹K)` (Duretz et al. 2026, Eq 20). The elements are computed in parallel, then assembled. A stated choice: Duretz et al.'s preconditioner is the diagonal of the
current Jacobian, `diag(∂r/∂u)` (Eq 22, by automatic differentiation); this one is the elastic tangent's at rest, built
once per solve, exact for the linear elastic step and not updated as the tangent changes (only λmax is, `solve!`). A component held fixed gets `dg = 1`, `rs = 0`. With a finite `γ`, the bulk modulus is the mixed inner
solve's `Kγ/(K + γ)` (`mixed_pressure`), taken pointwise: the projection only lowers the stiffness, so the row sums
stay a bound. With `dynamic`, the consistent mass `M̃/Δt²` added (`residual!`), which raises the diagonal.
"""
function stiffness_estimate(D::Discretum{T2}, geo::FiniteElements{T2,NN,NQ}; γ::Real=Inf, dynamic=nothing,
                            models=point_models(D), fixed=node_fixed(D),
                            ρ₀=dynamic === nothing ? nothing : reference_density(D)) where {T2,NN,NQ}
    e2n = D.mesh.e2n
    nn  = length(D.mesh.x)
    ne  = size(e2n, 2)
    dge = Matrix{SVector{2,T2}}(undef, NN, ne)                # per element, then assembled: the elements in parallel
    rse = Matrix{SVector{2,T2}}(undef, NN, ne)
    Threads.@threads for e ∈ 1:ne
        Ke = zero(SMatrix{2NN,2NN,T2,4NN * NN})              # dofs: u_x of nodes 1–NN, then u_z
        for q ∈ 1:NQ
            c  = models[q, e]
            K  = isinf(γ) ? c.Kc : c.Kc * T2(γ) / (c.Kc + T2(γ))   # the mixed inner solve's volumetric stiffness
            M, λ, G = K + T2(4.0) / 3 * c.Gc, K - T2(2.0) / 3 * c.Gc, c.Gc
            C  = SMatrix{3,3,T2}(M, λ, 0, λ, M, 0, 0, 0, G)  # (ϵxx, ϵzz, γxz) → (σxx, σzz, σxz)
            ∂x, ∂z = geo.∇N[q, e][:, 1], geo.∇N[q, e][:, 2]
            Bq = vcat(hcat(∂x', zero(∂z')), hcat(zero(∂x'), ∂z'), hcat(∂z', ∂x'))
            Ke += Bq' * C * Bq * geo.dΩ[q, e]
        end
        if dynamic !== nothing                               # the dynamic step's M̃/Δt², on both components
            Me = element_mass(D, geo, e, ρ₀) / (dynamic.θ₁ * dynamic.θ₂ * dynamic.Δt^2)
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
        fx    = fixed[n]
        dg[n] = SVector(fx[1] ? one(T2) : dg[n][1], fx[2] ? one(T2) : dg[n][2])
        rs[n] = rs[n] .* .!fx
    end
    return dg, rs
end

"""
    solve!(Δu, D, S; tol, itmax, c_cfl, c_damp, ncheck, nλ, λmax_safety, diverge, diverged=Ref(false),
           λstart=nothing) -> Int

Iterate the step's displacement increment `Δu` (the step's data in `S`, a `Step`: its gravity, forces, inertia, mixed
pressure, plastic flag and trial state) until `‖r‖/‖fᵉˣᵗ‖ < tol` by Duretz et al.'s dynamic relaxation
(`dyrel!`, Eqs 14–21; the options `relax!` passes, `get_solver_defaults`' the only defaults): Jacobi preconditioner `dg` (`stiffness_estimate`), the pseudo-time step from `λmax`, measured
again every `nλ` iterations at the current `Δu`, because the tangent changes with plasticity (Duretz et al. §7.3, who
re-evaluate the Gershgorin bound every 100 iterations). A stated choice: `λmax` is the smaller of the Gershgorin bound
at rest and `λmax_safety` times a power iteration (`power_λmax`, as FEMTools' `measure_λmax`), every 500 iterations by
default. The cap assumes the tangent does not exceed the elastic one at rest: true where plasticity softens it; Hencky's
geometric stiffness under strong compression can exceed it: when the power iteration's own value (a lower bound of
`λmax`) exceeds the bound, the bound is wrong and `λmax_safety` times the measure is used (Juel et al.'s §5.3 column, a
Hencky skeleton at `J ≈ 0.3`: measured 1.5–2.2 times the bound, the relaxation then diverged and inverted an element). `λstart`, a vector of the nodes' length, is the power iteration's start and receives its last vector:
passed from one time step to the next (`run!`), the measure converges in a few residuals instead of ~30 (a warm start, as
within a solve). `Δu` on entry is the starting iterate. Returns the number of iterations; stops early with `inverted[]` set if an iterate inverts a
quadrature point (`S.inverted[]`, `residual!`), or with `diverged[]` set if `‖r‖` exceeds `diverge` times the residual of the starting
iterate (checked every `ncheck` iterations): a load step too large makes the material slide, the residual jumping to
~30 times its start and staying there, often without inverting an element (T6straight, `CLAUDE.md`). With `S.mixed`, the mixed formulation's inner solve at its pressure `mixed.π`. With
`S.dynamic`, an implicit time step (`residual!`); the residual's scale is then also the out-of-balance at `Δu = 0`, so that
a step with no gravity (a discretum moving at `vₙ`) has one. Neither gravity nor inertia (a discretum loaded only by held
components given non-zero values in `Δu`, which DR leaves as they start): the scale is the residual of those values
alone, the rest of `Δu` at zero, a stated choice.
"""
function solve!(Δu::Vector{SVector{2,T2}}, D::Discretum{T2}, S::Step; tol::Real, itmax::Int, c_cfl::Real, c_damp::Real,
                ncheck::Int, nλ::Int, λmax_safety::Real, diverge::Real, diverged::Base.RefValue{Bool}=Ref(false),
                λstart=nothing) where {T2}
    r      = similar(Δu)
    res!   = (r, x) -> residual!(r, D, S, x)
    dg, nf, λnow, stop = displacement_setup(D, S, Δu, res!, r, external_norm(D, S); λstart, λmax_safety, diverge, diverged)
    fu = Relaxing(Δu, r, dg, λnow(Δu), nf; c_cfl=T2(c_cfl), refresh=Remeasure(λnow, nλ))
    return dyrel!((fu,), F -> res!(r, Δu); tol, itmax, c_cfl, c_damp, ncheck, stop=F -> stop(Δu), name="solve!")
end

# what a displacement solve (`solve!`, with or without other unknowns) relaxes with, given its residual `res!(r, x)` and the load's
# scale `nf`: the Jacobi preconditioner `dg`, the residual's scale (`nf`, the inertia of vₙ at Δu = 0 in a dynamic
# step, else the force the held displacements alone need or the discretum's stresses exert, else 1), `λnow(x)` (`λmax_estimate` at the iterate) and the
# `stop` test (an inverted element, or the residual `diverge` times its start)
function displacement_setup(D::Discretum{T2}, S::Step, Δu, res!, r, nf::T2; λstart, λmax_safety, diverge, diverged) where {T2}
    dg, rs = stiffness_estimate(D, S.geo; γ=S.mixed === nothing ? Inf : S.mixed.γ, S.dynamic, S.models, S.fixed, S.ρ₀)
    nn     = length(Δu)
    h      = element_size(S.geo)           # a typical element size, for power_λmax's finite difference
    if S.dynamic !== nothing                                   # the step's own scale: also the inertia of vₙ (no gravity)
        res!(r, zero(Δu))                                    # at Δu = 0, whatever the starting iterate
        nf = max(nf, field_norm(r))
    end
    if iszero(nf)                                            # loaded only by held displacements (the start's values on
        res!(r, [Δu[n] .* S.fixed[n] for n ∈ 1:nn])          # the held components): the scale is the force they need,
        nf = field_norm(r)                 # their values alone against a discretum otherwise at rest; at least the force
        rs0 = residual!(similar(r), D, S, zero(Δu); masked=false)   # the discretum's stresses exert, reactions included (a
        nf = max(nf, field_norm(rs0))      # later equilibrium at the load reached: else round-off, never reached)
    end
    iszero(nf) && (nf = one(T2))                             # no load at all: an absolute tolerance (0/0 never passes)
    k = findfirst(n -> any(iszero.(dg[n]) .& .!S.fixed[n]), 1:nn)
    k === nothing || error("solve!: node $k is free but in no element (a zero stiffness): the mesh holds a node no " *
                           "element uses (remesh! drops such particles)")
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
function external_norm(D::Discretum{T2}, S::Step{T2,<:FiniteElements{T2,NN,NQ}}) where {T2,NN,NQ}
    geo, g, force = S.geo, S.g, S.force
    f = force === nothing ? zeros(SVector{2,T2}, length(D.mesh.x)) : copy(force)
    for e ∈ axes(D.mesh.e2n, 2), q ∈ 1:NQ
        ρ = S.ρ₀[q, e] / D.state.J[q, e]
        for a ∈ 1:NN
            n     = D.mesh.e2n[a, e]
            f[n] += geo.N[q][a] * ρ * g * geo.dΩ[q, e]
        end
    end
    return sqrt(sum(n -> sum(abs2, f[n] .* .!S.fixed[n]), eachindex(f)))
end

# the law's pressure at each quadrature point (`law_pressure`)
function law_pressures(law, τ, J)
    return [law_pressure(law, τ[i], J[i]) for i ∈ CartesianIndices(τ)]
end

# the Powell–Hestenes loop's continuity error `max|Π(pₜ − π)/K|`, at the pressure unknown `π` before its update (not
# `(pₜ − p*)/K = (pₜ − π)/(K + γ)`, which a large `γ` hides)
function continuity_error(models, geo::FiniteElements{T2}, mx) where {T2}
    rc = zero(T2)
    NQ = size(mx.π, 1)
    for e ∈ axes(mx.π, 2)
        c  = project_p1(geo, e, ntuple(q -> (mx.pt[q, e] - mx.π[q, e]) / models[q, e].Kc, Val(NQ)))
        rc = max(rc, maximum(abs, c))
    end
    return rc
end

"""
    relax!(D, g; dynamic, admissible, guess, thermal, fluid, Δt, plastic, force, λstart, mixed=false,
           solver=Solver(), options=solver_options(solver, :relax), geo) -> (iterations, status, outer)

One step: solve it under gravity `g` (`solve!`) and accept it, solved as `solver` says (`Solver`, its `relax` defaults
in `get_solver_defaults`), or with `options` already resolved (what `load!` and `run!` pass: their period's options,
resolved once), on the step's start configuration `geo` (`FiniteElements(D.mesh)`, given when the caller has it), in the mixed formulation with `mixed` (the discretization's: `relax!(D, g; mixed=true)`). What every load or time step of the
displacement calls (`load!`, `run!`); called directly, a unit of the tests. `status` says how it ended (`step_status`):
`:converged`, the step accepted: the state at the quadrature points,
the nodes moved by `Δu` (the step's end is the next step's reference; a straight element's edge and bubble nodes put
back on its edges, `straighten!`), `D.unknowns.u.u` accumulated. Otherwise `D` unchanged: `:inverted`, an iterate inverted a quadrature
point (the increment too large for the step's start mesh); `:diverged`, the residual grew `diverge` times its start;
`:capped`, no convergence within `itmax` (the DR iterations summed over the outer iterations, as `iterations` counts
them); `:inadmissible`, converged but refused by `admissible`.

With `mixed`, the P2+/P1disc mixed formulation (`mixed_pressure`; a `T7Element` or `T7StraightElement` mesh): the
pressure `π`, linear in each element, is an unknown, in Popov et al.'s trial-pressure scheme (the return map starts from
it, so Drucker–Prager as well as von Mises), starting from the step's start; Powell–Hestenes iterations around the DR
solve (Duretz et al. 2026, Algorithm 1; Popov et al. use Newton iterations instead): `solve!` the displacement at `π`,
then `π ← p*`,
until the projected continuity residual `max|Π(pₜ − π)/K| < tol_c` (`continuity_error`) (Popov et al.'s Eq 34 in weak form, Eq 62).
With `dynamic` (a `Dynamic`), one implicit time step (`residual!`), and `D.unknowns.u.v` updated (Zhang et al. 2013, Eq 9).
Without it, `D.unknowns.u.v` is the step's own rate, `Δu/Δt` (`Δt`, a quasi-static step in time: backward Euler), or zero (no
`Δt`, a load step: an equilibrium at rest); a stated choice, so that no velocity of an earlier dynamic step outlives
the steps without inertia that follow it (it did until the audit of 2026-11-11, F5.1: a dynamic period after a
quasi-static one started from the velocities of the dynamic period before).
`guess`, if given, is the iteration's starting `Δu` (only the start: the solution is the same to the tolerance).
`admissible(Δu, geo)`, if given, may refuse the converged increment (`D` unchanged; the dynamic time step's size control).
What is solved is the displacement, with the temperature `D.unknowns.T.T` when its physics `thermal` is given (thermo-mechanics,
a `ThermalPoints`, or `true`: the discretum's material under `conditions`, `thermal_points(D, conditions)`) or the pore pressure `D.unknowns.pw.pw`
when `fluid` is (hydro-mechanics, a `HydraulicPoints`, or `true`, `hydraulic_points(D, conditions)`), each relaxed with the displacement (`Temperature`, `PorePressure`; `solve!(Δu, D, S, x)`) and accepted
with it, over the step's duration (`dynamic`'s, else `Δt`): the fields that evolve over the period decide which is given (`run!`). Both,
or one without a duration, is an `ArgumentError`.
`γ` defaults to `10 G_max`, a stated choice (Duretz et al. take 15 times the mean viscosity, §6.1.1, whose elastic
counterpart would be `15⟨G⟩`). `iterations` sums the inner DR iterations; `outer` counts the Powell–Hestenes
iterations (1 without `mixed`).
"""
function relax!(D::Discretum{T2}, g::SVector{2,T2}; conditions::Conditions=standing(D), dynamic=nothing, admissible=nothing,
                guess=nothing, thermal=nothing, fluid=nothing, Δt=nothing, plastic::Bool=false, force=nothing, λstart=nothing, mixed::Bool=false,
                solver::Solver=Solver(), options=solver_options(solver, :relax), geo=FiniteElements(D.mesh)) where {T2}
    o       = options
    γ, tol_c, outer_max, itmax = o.γ, o.tol_c, o.outer_max, o.itmax
    Δu      = guess === nothing ? zeros(SVector{2,T2}, length(D.mesh.x)) : copy(guess)
    others  = step_unknowns(D, geo, thermal, fluid, dynamic === nothing ? Δt : dynamic.Δt, conditions)   # besides u
    dv      = Ref(false)                                     # set by the solve's `stop` when the residual diverges
    kernel  = kernel_options(o, dv, λstart)
    r       = similar(Δu)
    check_mixed(D.mesh.element, mixed; who="relax!")
    mx = nothing
    if mixed
        γm = γ === nothing ? T2(10.0) * maximum(c -> c.Gc, point_models(D)) : T2(γ)
        π0 = law_pressures(elastic_law(D), D.state.τ, D.state.J)
        foreach(o -> start_pressure!(π0, o, D, geo), others)   # the total pressure: with a pore pressure, its part
        mx = Mixed(π0, γm, similar(π0), similar(π0), copy(π0))
    end
    S  = Step(D; conditions, g, force, dynamic, mixed=mx, plastic, geo)
    it, outer = 0, 0
    while true                                               # `itmax` the step's, over its outer iterations: each
        n   = solve!(Δu, D, S, others...; merge(kernel, (; itmax=itmax - it))...)   # solve the rest (until 2026-11-16
        it += n                                              # `itmax` each, so ~`outer_max` times looser mixed)
        status = step_status(S.inverted[], dv[], it ≥ itmax)
        status === :converged || return it, status, outer
        residual!(r, D, S, Δu; couplings(others)...)        # the state of Δu
        outer += 1
        mixed || break
        rc  = continuity_error(S.models, S.geo, mx)
        copyto!(mx.π, mx.ps)
        rc < tol_c && break
        outer ≥ outer_max && return it, :outer, outer      # refused, as every other non-convergence (until
                                                             # 2026-11-17 accepted, with a warning)
    end
    admissible === nothing || admissible(Δu, S.geo) || return it, :inadmissible, outer
    foreach(o -> accept!(o, D, S), others)
    accept_step!(D, Δu, S, Δt)
    return it, :converged, outer
end

"""
    step_status(inverted, diverged, capped) -> Symbol

How a step's iteration ended: `:inverted` (an iterate inverted a quadrature point), `:diverged` (the residual grew
`diverge` times its start), `:capped` (the iteration cap reached), else `:converged`, in that order. What `relax!`
and the steps in time (`advance!`) return, with `:outer` (the mixed pressure not converged in `outer_max` outer
iterations) and `:inadmissible` (`admissible` refused the increment); `load!` and `run!` refuse every status but
`:converged` and say which.
"""
function step_status(inverted::Bool, diverged::Bool, capped::Bool)
    inverted && return :inverted
    diverged && return :diverged
    capped && return :capped
    return :converged
end

# what a refused step's status means, for the drivers' messages
function status_text(status::Symbol, it::Int, diverge)
    status === :inverted && return "an element inverted after $it iterations"
    status === :diverged && return "the residual grew $(diverge) times after $it iterations"
    status === :capped && return "not converged in $it iterations"
    status === :outer && return "the mixed pressure not converged in the outer iterations ($it iterations)"
    status === :inadmissible && return "its increment exceeded the step-size limit"
    return "converged in $it iterations"
end

# the options every `solve!` takes, whatever the unknowns relaxed with the displacement
function kernel_options(o, diverged, λstart)
    return (; o.tol, o.itmax, o.c_cfl, o.c_damp, o.ncheck, o.nλ, o.λmax_safety, o.diverge, diverged, λstart)
end

# the unknowns a step solves besides the displacement, from the points given for them (`true`: evaluated under the
# conditions `c`), over `Δt`
function step_unknowns(D::Discretum, geo, thermal, fluid, Δt, c::Conditions)
    thermal !== nothing && fluid !== nothing &&
        throw(ArgumentError("relax!: the temperature and the pore pressure together are not solved"))
    (thermal !== nothing || fluid !== nothing) && Δt === nothing &&
        throw(ArgumentError("relax!: the temperature or the pore pressure needs the step's duration Δt"))
    thermal !== nothing && !has_field(D, :T) &&
        throw(ArgumentError("relax!: the discretum has no temperature (not among its problem's fields)"))
    fluid !== nothing && !has_field(D, :pw) &&
        throw(ArgumentError("relax!: the discretum has no pore pressure (not among its problem's fields)"))
    thermal === true && (thermal = thermal_points(D, c))   # the discretum's material under the conditions: its
    fluid === true && (fluid = hydraulic_points(D, c))      # only one (until 2026-11-17 a `Continuum` given here was
    thermal === false && (thermal = nothing)                 # evaluated instead, with its own material)
    fluid === false && (fluid = nothing)
    thermal isa Union{Nothing,ThermalPoints} ||
        throw(ArgumentError("relax!: thermal is true (the discretum's material) or a ThermalPoints, not a $(typeof(thermal))"))
    fluid isa Union{Nothing,HydraulicPoints} ||
        throw(ArgumentError("relax!: fluid is true (the discretum's material) or a HydraulicPoints, not a $(typeof(fluid))"))
    thermal !== nothing && return (Temperature(D, thermal, Δt),)
    fluid !== nothing && return (PorePressure(D, geo, fluid, Δt),)
    return ()
end
# what the momentum's residual reads of the other unknowns (`coupling`, one per unknown), as keyword arguments
function couplings(others::Tuple)
    return merge((;), map(coupling, others)...)
end

# a converged step taken: the discretum's state at the quadrature points, its velocity (with inertia `dynamic`, vₙ₊₁ =
# (Δu/Δt − (1 − θ₂)vₙ)/θ₂, Zhang et al. Eq 9; without, the step's own rate Δu/Δt, or at rest) and the mesh moved by Δu
function accept_step!(D::Discretum{T2}, Δu, S::Step, Δt) where {T2}
    copyto!(D.state.ϵ, S.ϵ); copyto!(D.state.τ, S.τ); copyto!(D.state.ϵp, S.ϵp); copyto!(D.state.J, S.J)
    dynamic = S.dynamic
    if dynamic !== nothing
        θ₂, dt = dynamic.θ₂, dynamic.Δt
        for n ∈ eachindex(D.unknowns.u.v)
            D.unknowns.u.v[n] = ((Δu[n] / dt - (one(T2) - θ₂) * dynamic.v[n]) / θ₂) .* .!S.fixed[n]
        end
    else
        quasistatic_velocity!(D, Δu, Δt, S.fixed)
    end
    D.mesh.x .+= Δu
    straighten!(D.mesh)
    D.unknowns.u.u      .+= Δu
    return D
end

# the velocity a step without inertia leaves: Δu/Δt for a step in time, else zero (held components zero)
function quasistatic_velocity!(D::Discretum{T2}, Δu, Δt, fixed) where {T2}
    for n ∈ eachindex(D.unknowns.u.v)
        v = Δt === nothing ? zero(SVector{2,T2}) : Δu[n] / T2(Δt)
        D.unknowns.u.v[n] = v .* .!fixed[n]
    end
    return D
end
