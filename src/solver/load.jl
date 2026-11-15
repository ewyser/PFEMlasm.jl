# An equilibrium: the load applied in load steps (`load!`).

"""
    load!(B, r; after=nothing) -> Vector{Int}

An equilibrium period (`solve!` calls it for a `Period` without a duration), `r` a `PeriodRun`: its `n` load steps
the discretization's (`LoadSteps`), the options (`split`, `stall`, `itmax`, `diverge`, `soften`,
`remesh_angle`, `α`, `smooth`, `verbose`, `progress`, and the step's) the period's solver's (`Solver`, its `load`
defaults in `get_solver_defaults`), the mixed formulation the discretization's; the gravity `G` the body's physics',
plastic as the period says; the displacement solved, the temperature and the pore pressure held (and not read by the
step: the skeleton's equilibrium at its strength without the temperature's softening, a dry or drained skeleton).

Self-weight in `n` uniform load steps, `g = (k/n)·G` downwards along z, as ElastoPlasm's
`elastoquasistatic!`; the iterations of each accepted step (`relax!`). The displacements held by
groups (`node_shift`: a case's `displacement` groups) are applied with the load, the same fraction of their full value
per step, each step's share given to `relax!` as the start (`guess`), which DR keeps on the held components; with
`G = 0` they are the only load (Duretz et al.'s pure shear, `test/case/duretz/`). The groups' forces (`node_force`: a
case's `force` groups) likewise, `f` times their full value at load fraction `f` (Coombs & Augarde's cantilever,
`test/case/cantilever/`). Before each step, PFEM's
remesh (`remesh!`, with `α`, `smooth` and the particles' spacing `B.spacing`, the discretization's) when the smallest element angle is below
`remesh_angle` degrees (ESPFEM2D's criterion, 20° there; 0 = never, 90 = every step). A step that `relax!` does not
accept (an iterate inverted an element, or no convergence within `itmax`) is discarded and the load increment halved;
after an accepted step it doubles again, up to the nominal `G/n` (it used to jump back to the next target at once,
which near a limit load retried a step too large, stalled, and crept on for minutes). Once the increment falls below
the nominal one over `2^split`, an `ErrorException`: no static equilibrium is found beyond the gravity reached, a limit
load (the slope fails; its collapse is a dynamic analysis, `run!`, `analysis = "dynamic"`). `B` stays at the last
accepted step. Before that, a warning (once) when the secant stiffness, the gravity gained over the largest
displacement gained, falls below `soften` (0.3) times the first step's: the body is yielding towards a limit load, and
each step costs more (the static plastic slump: 30% at g ≈ 3.4 m/s², where its steps went from ~3,000 to ~13,000
iterations, `dump/limit/`). A stated choice, after Bergan et al.'s current stiffness parameter, not transcribed. Near the collapse load a small load increment can slide material by more than an element within one
step on the step's start mesh. `mixed` (the discretization's), `γ`, `tol_c` and the
solver's options pass on to `relax!`. `after(B, (; step, g, load))`, if given (`load`: the fraction of the full load reached), is called on the initial state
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
function load!(B::Body{T2}, r::PeriodRun; after=nothing) where {T2}
    G, plastic, s = B.physics.G, r.period.plastic, r.solver
    o = run_options(r, :load)
    n, split, stall, itmax, diverge, soften = o.load_steps, o.split, o.stall, o.itmax, o.diverge, o.soften
    remesh_angle, α, smooth, verbose, progress = o.remesh_angle, o.α, o.smooth, o.verbose, o.progress
    remesh_angle > 0 && !all(isfinite, B.spacing) &&
        throw(ArgumentError("load!: remeshing needs the particles' spacing: a body from a Discretization (Body(D)), or spacing given"))
    targets = collect(T2, (1:n) ./ n)
    its     = Int[]
    Δ       = one(T2) / n                             # the nominal increment (a fraction of G)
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
        t  = @elapsed (it, ok) = relax!(B, SVector(zero(T2), -T2(G * f)); solver=with(s; itmax=cap, diverge), mixed=o.mixed, diverged=dv, guess,
                                        force, plastic)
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
