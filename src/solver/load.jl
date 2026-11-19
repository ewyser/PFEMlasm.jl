# An equilibrium: the load applied in load steps (`load!`).

"""
    load!(D, r; after=nothing) -> Vector{Int}

An equilibrium period (`solve!` calls it for a `Period` without a duration), `r` a `PeriodRun`: its `n` load steps
the discretization's (`LoadSteps`), the options (`split`, `stall`, `itmax`, `diverge`, `soften`, `remesh`,
`remesh_angle`, `α`, `smooth`, `verbose`, `progress`, and the step's) the period's solver's (`Solver`, its `load`
defaults in `get_solver_defaults`), the mixed formulation the discretization's; the gravity `G` the period's conditions',
plastic as the period says; the displacement solved, the temperature and the pore pressure held (and not read by the
step: the skeleton's equilibrium at its strength without the temperature's softening, a dry or drained skeleton).

The load in `n` uniform steps from the load the discretum has reached (`D.progress.load`; none at first) to the full
load: the first equilibrium applies the self-weight as ElastoPlasm's `elastoquasistatic!`, `g = (k/n)·G` downwards
along z; a later one, at full load already, only brings the discretum to equilibrium under what changed (a period's conditions,
its gravity). The iterations of each accepted step (`relax!`). The groups' forces and held displacements follow the
same fraction (`step_load`): the forces (`node_force`: a case's `force` groups) at that fraction of their full value
(Coombs & Augarde's cantilever, `test/case/cantilever/`), the held displacements (`node_shift`: a case's
`displacement` groups) by their increment from the discretum's (`held_increment`), given to `relax!` as the start, which DR
keeps on the held components; with `G = 0` they are the only load (Duretz et al.'s pure shear, `test/case/duretz/`). Before each step, PFEM's
remesh (`remesh!`, with `α`, `smooth` and the particles' spacing `D.particles.spacing`, the discretization's) when the smallest element angle is below
`remesh_angle` degrees, with `remesh` (ESPFEM2D's criterion, 20°; 90 = every step). A step that `relax!` does not
accept (an iterate inverted an element, or no convergence within `itmax`) is discarded and the load increment halved;
after an accepted step it doubles again, up to the nominal `G/n` (it used to jump back to the next target at once,
which near a limit load retried a step too large, stalled, and crept on for minutes). Once the increment falls below
the nominal one over `2^split`, an `ErrorException`: no static equilibrium is found beyond the gravity reached, a limit
load (the slope fails; its collapse is a dynamic analysis, `run!`, `analysis = "dynamic"`). `D` stays at the last
accepted step. Before that, a warning (once) when the secant stiffness, the gravity gained over the largest
displacement gained, falls below `soften` (0.3) times the first step's: the discretum is yielding towards a limit load, and
each step costs more (the static plastic slump: 30% at g ≈ 3.4 m/s², where its steps went from ~3,000 to ~13,000
iterations, `dump/limit/`). A stated choice, after Bergan et al.'s current stiffness parameter, not transcribed. Near the collapse load a small load increment can slide material by more than an element within one
step on the step's start mesh. `mixed` (the discretization's), `γ`, `tol_c` and the
solver's options pass on to `relax!`. `after(D, LoadStepReached(k))`, if given, is called on the initial state
(`k = 0`) and after each accepted step, the load reached the discretum's (`D.progress.load`: its gravity, its factor;
`record_frames` gives one that records). A progress bar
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
function load!(D::Discretum{T2}, r::PeriodRun; after=nothing) where {T2}
    c, plastic = r.conditions, r.period.plastic
    G = c.G
    g0, f0 = D.progress.load.gravity, D.progress.load.factor   # the load reached: the steps go from there to the full load
    c0     = D.progress.load.conditions                      # and the conditions it was reached under
    gravity(f) = g0 + (G - g0) * f                           # at the fraction `f` of the way
    factor(f)  = f0 + (1 - f0) * f
    o = run_options(r, :load)
    n, split, stall, itmax, diverge, soften = o.load_steps, o.split, o.stall, o.itmax, o.diverge, o.soften
    verbose, progress = o.verbose, o.progress
    can_remesh(D, o, "load!")
    targets = collect(T2, (1:n) ./ n)
    its     = Int[]
    Δ       = one(T2) / n                             # the nominal increment (a fraction of G)
    inc     = Δ                                              # the increment tried
    done    = zero(T2)
    umax()  = maximum(u -> sqrt(sum(abs2, u)), D.unknowns.u.u; init=zero(T2))
    u0, k1, warned = umax(), T2(NaN), false                   # the secant stiffness: its first step's, warned once
    isnothing(after) || after(D, LoadStepReached(0))         # the load it stands under (g = 0 until 2026-11-16, at a
                                                             # later equilibrium too)
    at(f) = iszero(G) ? "$(round(100f, sigdigits=4))% of the load" : "g = $(round(gravity(f), sigdigits=4))"   # for the messages
    bar     = progress_bar("load!", progress)
    while !isempty(targets)
        f  = done + inc ≥ first(targets) - T2(1.0e-9) ? first(targets) : done + inc
        rm  = maybe_remesh!(D, o, c)
        cap = iteration_cap(itmax, its, stall)
        ld = step_load(D, c, gravity(f), factor(f))
        held = load_held(D, c, c0, f0, done, f)
        t  = @elapsed (it, status) = relax!(D, ld.g; conditions=c, options=merge(o, (; itmax=cap)), mixed=r.mixed,
                                            guess=held, ld.force, plastic)
        if status === :converged
            reached!(D, c, gravity(f), factor(f))
            push!(its, it)
            f == first(targets) && popfirst!(targets)
            verbose && @info "load!: step $(length(its)) to $(at(f)): $it iterations, $(round(t, digits=1)) s" *
                             (rm ? ", remeshed" : "")
            u1 = umax()
            k  = u1 > u0 ? (f - done) / (u1 - u0) : T2(Inf)
            isnan(k1) && (k1 = k)
            if !warned && isfinite(k1) && k < T2(soften) * k1
                warned = true
                @warn "load!: at g = $(round(gravity(f), sigdigits=4)) m/s² the stiffness is $(round(Int, 100k / k1))% of the " *
                      "first step's: the discretum is yielding towards a limit load; the next steps take longer and may fail. " *
                      "Its collapse is a dynamic analysis (run!, or the case's analysis = \"dynamic\")."
            end
            done, inc, u0 = f, min(Δ, 2inc), u1
            progress!(bar, f, ["iteration" => "relax $it", "step" => length(its), "load" => at(f),
                               "time" => "$(round(t, digits=1)) s"])
            isnothing(after) || after(D, LoadStepReached(length(its)))
        else
            why = status_text(status, it, diverge)
            inc /= 2
            if inc < Δ / 2^split
                error("load!: no static equilibrium found beyond $(at(done)) (the step to $(at(f)): $why; the load " *
                      "increment fell below 1/2^$split of the step's). " *
                      "A limit load: the discretum fails there, and its collapse is a dynamic analysis (run!, or the case's " *
                      "analysis = \"dynamic\"). The discretum stays at $(at(done)).")
            end
            @info "load!: step to $(at(f)) not accepted ($why); $(round(100inc, sigdigits=3))% of the load more next"
        end
    end
    progress_done!(bar)
    return its
end

# a step's iteration cap (`load!`, `run!`): `itmax` when given, else `stall` times the most iterations an accepted
# step took so far (`its`), at least `least`; the kernel's `itmax` before the first is accepted (stated choices, in
# their docstrings)
function iteration_cap(itmax, its, stall; least::Int=0)
    itmax === nothing || return itmax
    isempty(its) && return get_solver_defaults().relax.itmax
    return max(least, ceil(Int, stall * maximum(its)))
end

# remesh the discretum before a step (`remesh!`, under the conditions `c` in force) when the options `o` ask for it
# (`remesh`) and its smallest element angle is below `remesh_angle`; whether it did
function maybe_remesh!(D::Discretum, o, c::Conditions)
    (o.remesh && min_angle(D.mesh) < o.remesh_angle) || return false
    remesh!(D; conditions=c, o.α, o.smooth)
    return true
end

# a discretum the options would remesh has the particles' spacing (`who` the driver, for the message)
function can_remesh(D::Discretum, o, who::String)
    o.remesh && !all(isfinite, D.particles.spacing) &&
        throw(ArgumentError("$who: remeshing needs the particles' spacing: a discretum from discretize (the zones' element sizes, or a spacing given with the mesh)"))
    return nothing
end
