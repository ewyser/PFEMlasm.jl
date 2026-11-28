# An equilibrium: the load applied in load steps (`load!`).

"""
    load!(D, r; after=nothing, verbose=false, progress=false) -> Vector{Int}

Solves an equilibrium period (a `Period` without a duration; `solve!` calls it) on the discretum `D` and returns the DR
iterations of each accepted load step. `r` is the `PeriodRun`: its conditions give the gravity `G`, its options the
number of load steps `n` and the controls below (defaults: `get_solver_defaults().load`). Only the displacement is
solved. The temperature and the pore pressure are held and not read: the skeleton without the temperature's softening,
dry or drained.

The load goes from the load reached (`D.progress.load`; none at first) to the full load in `n` equal steps, each solved
by `relax!`. The first equilibrium applies the self-weight, `g = (k/n) G` downwards, as ElastoPlasm's
`elastoquasistatic!`; a later one brings the discretum to equilibrium under what changed. The forces and held
displacements of the conditions follow the same fraction (`step_load`). Coombs & Augarde's cantilever
(`test/case/cantilever/`) is loaded by forces alone, Duretz et al.'s pure shear (`test/case/duretz/`) by held
displacements alone. Before each step the particles are remeshed if the options ask for it (`maybe_remesh!`;
`remesh_angle` 20°, ESPFEM2D's criterion).

A step that `relax!` does not accept is discarded and the increment halved. After an accepted step the increment
doubles again, up to `G/n`, so that near a limit load a step too large is not retried at once. Once the increment falls
below the nominal one over `2^split`, `load!` throws an `ErrorException`: a limit load, whose collapse is a dynamic
analysis (`run!`). `D` stays at the last accepted step. Before that, a warning (once) says a limit load nears, when the
secant stiffness (the gravity gained over the largest displacement gained) falls below `soften` (0.3) times the first
step's. On the static plastic slump that is at g ≈ 3.4 m/s², where the steps went from ~3,000 to ~13,000 iterations
(`dump/limit/`). A stated choice, after Bergan et al.'s current stiffness parameter, not transcribed.

Without `itmax`, a step's iteration cap is `stall` times the most iterations an accepted step has taken
(`iteration_cap`). A step too large often stalls rather than inverts an element (T6straight, `CLAUDE.md`), and with a
cap of 200k such stalls took 3/4 of the run of Sutcliffe et al.'s §4.3 block (`block_case`). A stated choice, not from
a reference. A step is also refused once its residual exceeds `diverge` times its initial one (`iterate_step!`;
`Inf`: never). On that block an accepted step's residual stays below its start, a refused one's jumps to ~30 times it
after ~3,000 iterations. Also a stated choice.

`after(D, LoadStepReached(k))`, if given, is called on the initial state (`k = 0`) and after each accepted step.
`progress` shows a progress bar, `verbose` logs a line per accepted step.
"""
function load!(D::Discretum{T2}, r::PeriodRun; after=nothing, verbose::Bool=false, progress::Bool=false) where {T2}
    c, plastic = r.conditions, r.period.plastic
    G = c.G
    g0, f0 = D.progress.load.gravity, D.progress.load.factor   # the load reached: the steps start there
    c0     = D.progress.load.conditions                      # and the conditions it was reached under
    gravity(f) = g0 + (G - g0) * f                           # at the fraction `f` of the way
    factor(f)  = f0 + (1 - f0) * f
    o = r.options
    n, split, stall, itmax, diverge, soften = o.load_steps, o.split, o.stall, o.itmax, o.diverge, o.soften
    targets = collect(T2, (1:n) ./ n)
    its     = Int[]
    Δ       = one(T2) / n                                    # the nominal increment (a fraction of the way)
    inc     = Δ                                              # the increment tried
    done    = zero(T2)
    umax()  = maximum(u -> sqrt(sum(abs2, u)), D.unknowns.u.u; init=zero(T2))
    u0, k1, warned = umax(), T2(NaN), false                  # the secant stiffness: its first step's, warned once
    isnothing(after) || after(D, LoadStepReached(0))         # the initial state, under the load it stands under
    # the load at the fraction `f`, for the messages
    at(f) = iszero(G) ? "$(round(100f, sigdigits=4))% of the load" : "g = $(round(gravity(f), sigdigits=4))"
    bar     = progress_bar("load!", progress)
    while !isempty(targets)
        f  = done + inc ≥ first(targets) - T2(1.0e-9) ? first(targets) : done + inc   # 1e-9: round-off, a stated choice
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

# a step's iteration cap (`load!`, `run!`): `itmax` when given, else `stall` times the most iterations an accepted step
# took so far (`its`), at least `least`, and `relax`'s default `itmax` before a step that iterated is accepted (stated
# choices, in the drivers' docstrings). A step accepted in 0 iterations (a body already in balance, as at a second
# equilibrium under the same load) says nothing of the next one's cost: counted, it would cap every later step at 0.
function iteration_cap(itmax, its, stall; least::Int=0)
    itmax === nothing || return itmax
    most = maximum(its; init=0)
    most == 0 && return get_solver_defaults().relax.itmax
    return max(least, ceil(Int, stall * most))
end

# remeshes the discretum before a step (`remesh!`, under the conditions `c` in force) when the options `o` ask for it
# (`remesh`) and its smallest element angle is below `remesh_angle`; returns whether it did
function maybe_remesh!(D::Discretum, o, c::Conditions)
    (o.remesh && min_angle(D.mesh) < o.remesh_angle) || return false
    remesh!(D; conditions=c, o.α, o.smooth)
    return true
end

