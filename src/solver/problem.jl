export Problem, solve!

"""
    Problem(body, stages; after=nothing)

What is solved and how: a body (the continuum it discretizes, and its state) and the stages it goes
through, each with the fields it solves and its solver. `solve!(problem)` runs them in order on the body, time carried
from one stage in time to the next; `after(B, (; step, t, …))` is called on the initial state and after each step
(`record_frames`).

# Fields
- `body ::Body`: the body, a discretized continuum (`Body(D)`, or `Body(mesh, C)` on a given mesh).
- `stages ::Vector{Stage}`: the stages, in order.
- `after`: what is called after each step, or `nothing`.

# Throws
- `ArgumentError`: a stage solving a field the physics in force has no part for (the body's, or the last stage's
  `physics` given), a stage's physics adding or removing the mechanics, or a combination of fields and analysis no
  driver solves (`get_stage_solvers`).
"""
struct Problem{B<:Body}
    body   ::B
    stages ::Vector{Stage}
    after  ::Any
end
function Problem(body::Body, stages; after=nothing)
    C = body.continuum
    C isa Continuum || throw(ArgumentError("Problem: the body has no continuum (build it with Body(D), Body(mesh, C::Continuum))"))
    P = C.physics
    for (k, st) ∈ enumerate(stages)
        if st.physics !== nothing                           # the physics in force from this stage on
            st.physics isa Physics || throw(ArgumentError("Problem: stage $k's physics is not a Physics"))
            (st.physics.mechanics === nothing) == (P.mechanics === nothing) ||
                throw(ArgumentError("Problem: stage $k's physics adds or removes the mechanics the body was built from"))
            Continuum(C.space, st.physics)                    # checked against the body's space
            P = st.physics
        end
        parts = Dict(:u => P.mechanics, :T => P.thermal, :pw => P.hydraulic)
        for n ∈ st.unknowns.names
            parts[n] === nothing && throw(ArgumentError("Problem: stage $k solves $n, but the physics has no part for it"))
        end
        haskey(get_stage_solvers(), (st.unknowns.names, st.solver.analysis)) ||
            throw(ArgumentError("Problem: stage $k, a $(st.solver.analysis) analysis of a $(physics_name(st.unknowns.names)) problem: not yet"))
    end
    return Problem(body, collect(Stage, stages), after)
end

"""
    get_stage_solvers() -> Dict

What solves a stage, by the fields it solves (`Unknowns`' names) and its solver's analysis: `load!` (static, load
steps) or `run!` (in time; the kind of step from the fields, `time_kind`). A pair not listed cannot run yet: the
thermo-hydro-mechanical coupling, load steps with pore water, a static stage of heat or flow alone (no time, nothing
evolves).
"""
function get_stage_solvers()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return Dict((M, "static") => load!, (M, "quasi-static") => run!, (M, "dynamic") => run!,
                (MT, "static") => load!, (MT, "quasi-static") => run!, (MT, "dynamic") => run!,
                (T, "quasi-static") => run!,
                (MH, "quasi-static") => run!, (MH, "dynamic") => run!,
                (H, "quasi-static") => run!, (TH, "quasi-static") => run!)
end

"""
    physics_name(unknowns) -> String

The problem's physics in words, from the fields it solves: `"M (mechanical)"`, `"M + T (mechanical, thermal)"`,
`"T + H (thermal, hydraulic)"`, …, `"THM (thermo-hydro-mechanical)"`; the letters M, T and H, and their sums.
"""
function physics_name(U)
    isempty(U) && return "no physics"
    letters = Dict(:u => "M", :T => "T", :pw => "H")
    words   = Dict(:u => "mechanical", :T => "thermal", :pw => "hydraulic")
    length(U) == 3 && return "THM (thermo-hydro-mechanical)"
    return join([letters[n] for n ∈ U], " + ") * " (" * join([words[n] for n ∈ U], ", ") * ")"
end

"""
    solve!(problem) -> Vector{Any}

Each stage of `problem` in order on its body (`get_stage_solvers`: `load!` or `run!`), from the state the previous one
left, time running on across the stages in time (`run!`'s `t0`; each stage's steps, ramp and load on its own time);
each stage's result (`load!`'s DR iterations per load step, `run!`'s time series).
"""
function solve!(P::Problem)
    B, results, t = P.body, Any[], 0.0
    for (k, st) ∈ enumerate(P.stages)
        @info "solve!: stage $k of $(length(P.stages)), $(st.solver.analysis) ($(physics_name(st.unknowns.names)))"
        st.physics === nothing || (B.continuum = Continuum(B.continuum.space, B.continuum.time, st.physics))   # the physics in force from now on
        driver = get_stage_solvers()[(st.unknowns.names, st.solver.analysis)]
        if driver === load!
            push!(results, load!(B, st; after=P.after))
        else
            push!(results, run!(B, st; t0=t, after=P.after))
            t += stage_span(st)
        end
    end
    return results
end

# a stage's duration (its solver's `t_end`)
function stage_span(st::Stage)
    st.solver.t_end === nothing && throw(ArgumentError("a stage in time needs its duration, the solver's t_end"))
    return Float64(st.solver.t_end)
end
