# The tests' and the validation scripts' shorthands for a problem of one stage, through the one way to solve
# (`solve!(Problem(body, stages))`).

# a body of one material, described as data (`Physics`), so that a `Problem` takes it: the model and density, the
# sides and mechanical groups, the gravity `G`, and the other parts if given
function body(mesh, model, ρ; G=10.0, sides=Sides(), groups=Group[], law=HenckySolid(), spacing=nothing, L=Float64[],
              thermal=nothing, hydraulic=nothing, thermomechanics=nothing, thermohydraulic=nothing)
    mechanics = Mechanics(; model, ρ, law, sides, groups)
    physics   = Physics(; L, G, mechanics, thermal, hydraulic, thermomechanics, thermohydraulic)
    return Body(mesh, physics; spacing)
end

# one stage solved on `B` (`solve!(Problem(B, [Stage(…)]))`): the fields `U`, the analysis and the solver's options;
# its result
function solve_stage!(B, U, analysis; plastic=false, ramp=0.0, load=nothing, physics=nothing, after=nothing, options...)
    stage = Stage(U, Solver(; analysis, options...); plastic, ramp, load, physics)
    return only(solve!(Problem(B, [stage]; after)))
end
