export Stage, Problem, solve!

"""
    Stage(unknowns, solver; plastic=false, ramp=0.0)

One stage of a `Problem`: the fields it solves (`unknowns`, a subset of what the body's physics can solve; the others
read as they are), how (`solver`, its `analysis` and options; `t_end` the stage's duration), and what of the physics
changes when it starts (`plastic`: the return map on or off; `ramp`: a consolidation's load ramped over it [s]).

# Fields
- `unknowns ::Unknowns`: the fields solved.
- `solver ::Solver`: how, its `analysis` set.
- `plastic ::Bool`: whether the material yields in this stage.
- `ramp ::Float64`: the time over which a consolidation applies its load [s] (0: at once).
"""
struct Stage
    unknowns ::Unknowns
    solver   ::Solver
    plastic  ::Bool
    ramp     ::Float64
end
function Stage(unknowns, solver::Solver; plastic::Bool=false, ramp::Real=0.0)
    solver.analysis ∈ ("static", "quasi-static", "dynamic") ||
        throw(ArgumentError("Stage: the solver's analysis is static, quasi-static or dynamic, not $(repr(solver.analysis))"))
    return Stage(convert(Unknowns, Tuple(unknowns)), solver, plastic, Float64(ramp))
end

"""
    Problem(body, stages; after=nothing)

What is solved and how: a body (its physics, the description it was built from, and its state) and the stages it goes
through, each with the fields it solves and its solver. `solve!(problem)` runs them in order on the body, time carried
from one stage in time to the next; `after(B, (; step, t, …))` is called on the initial state and after each step
(`record_frames`).

# Fields
- `body ::Body`: the body, built from its physics (`Body(mesh, P)`).
- `stages ::Vector{Stage}`: the stages, in order.
- `after`: what is called after each step, or `nothing`.

# Throws
- `ArgumentError`: a stage solving a field the body's physics has no part for, or a combination of fields and
  analysis no driver solves (`get_stage_solvers`).
"""
struct Problem{B<:Body}
    body   ::B
    stages ::Vector{Stage}
    after  ::Any
end
function Problem(body::Body, stages; after=nothing)
    P = body.physics
    P isa Physics || throw(ArgumentError("Problem: the body has no physics (build it with Body(mesh, P::Physics))"))
    parts = Dict(:u => P.mechanics, :T => P.thermal, :pw => P.hydraulic)
    for (k, st) ∈ enumerate(stages)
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

What solves a stage, by the fields it solves (`Unknowns`' names) and its solver's analysis: a function `(B, stage, t,
after) -> (result, t)` advancing the body from time `t`. A pair not listed cannot run yet: the thermo-hydro-mechanical
coupling, load steps with pore water, a static stage of heat or flow alone (no time, nothing evolves).
"""
function get_stage_solvers()
    M, MT, T, MH, H, TH = (:u,), (:u, :T), (:T,), (:u, :pw), (:pw,), (:T, :pw)
    return Dict((M, "static") => stage_load, (M, "quasi-static") => stage_time, (M, "dynamic") => stage_time,
                (MT, "static") => stage_load, (MT, "quasi-static") => stage_time, (MT, "dynamic") => stage_time,
                (T, "quasi-static") => stage_heat,
                (MH, "quasi-static") => stage_consolidation, (MH, "dynamic") => stage_consolidation,
                (H, "quasi-static") => stage_flow, (TH, "quasi-static") => stage_thermo_flow)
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

Each stage of `problem` in order on its body (`get_stage_solvers`), from the state the previous one left, time
running on across the stages in time; each stage's result (DR iterations per step, or `run!`'s time series).
"""
function solve!(P::Problem)
    B, results, t = P.body, Any[], 0.0
    for (k, st) ∈ enumerate(P.stages)
        @info "solve!: stage $k of $(length(P.stages)), $(st.solver.analysis) ($(physics_name(st.unknowns.names)))"
        B.unknowns = st.unknowns
        res, t = get_stage_solvers()[(st.unknowns.names, st.solver.analysis)](B, st, t, P.after)
        push!(results, res)
    end
    return results
end

# a driver's `after` for a stage starting at `t`: its own times shifted by `t`
function shifted(after, t)
    isnothing(after) && return nothing
    return (B, s) -> after(B, haskey(s, :t) ? merge(s, (; t=s.t + t)) : s)
end
# a stage's duration (its solver's `t_end`)
function stage_span(st::Stage)
    st.solver.t_end === nothing && throw(ArgumentError("a stage in time needs its duration, the solver's t_end"))
    return Float64(st.solver.t_end)
end

# static: the self-weight in load steps (load!)
function stage_load(B, st, t, after)
    return load!(B; G=B.physics.G, plastic=st.plastic, solver=with(st.solver; after)), t
end
# in time, the mechanics (run!): with inertia when dynamic, thermo-mechanical with the temperature
function stage_time(B, st, t, after)
    te  = stage_span(st)
    out = run!(B; G=B.physics.G, plastic=st.plastic, thermal=:T ∈ st.unknowns ? B.physics : nothing,
               solver=with(st.solver; t, t_end=t + te, after, inertia=st.solver.analysis == "dynamic"))
    return out, t + te
end
# in time, heat through the rigid body (heat!)
function stage_heat(B, st, t, after)
    a = shifted(after, t)
    isnothing(a) || a(B, (; step=0, t=0.0))
    its = heat!(B.T, B.mesh, thermal_points(B.physics, B);
                solver=with(st.solver; after=isnothing(a) ? nothing : (T, s) -> a(B, s)))
    return its, t + stage_span(st)
end
# in time, pore water through the rigid body (darcy!)
function stage_flow(B, st, t, after)
    a = shifted(after, t)
    isnothing(a) || a(B, (; step=0, t=0.0))
    its = darcy!(B.pw, B.mesh, hydraulic_points(B.physics, B); g=SVector(0.0, -B.physics.G),
                 solver=with(st.solver; after=isnothing(a) ? nothing : (pw, s) -> a(B, s)))
    return its, t + stage_span(st)
end
# in time, heat and water through the rigid body together (thermo_flow!)
function stage_thermo_flow(B, st, t, after)
    a = shifted(after, t)
    isnothing(a) || a(B, (; step=0, t=0.0))
    Ω = something(B.physics.thermohydraulic, ThermoHydraulic()).impedance
    its = thermo_flow!(B.T, B.pw, B.mesh, thermal_points(B.physics, B), hydraulic_points(B.physics, B); impedance=Ω,
                       g=SVector(0.0, -B.physics.G),
                       solver=with(st.solver; after=isnothing(a) ? nothing : (T, pw, s) -> a(B, s)))
    return its, t + stage_span(st)
end
# in time, the saturated body's consolidation (consolidate!), with the mixture's inertia when dynamic: the load
# (gravity, the groups' forces and tractions) from rest, ramped over the stage's `ramp`
function stage_consolidation(B, st, t, after)
    its = consolidate!(B, B.physics; G=B.physics.G, ramp=st.ramp, plastic=st.plastic,
                       solver=with(st.solver; after=shifted(after, t), inertia=st.solver.analysis == "dynamic"))
    return its, t + stage_span(st)
end
