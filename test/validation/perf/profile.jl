# inclusive sample shares by function name, 1 thread, per case
include(joinpath(@__DIR__, "common.jl"))
using Profile
const KEYS = ["residual!", "elastic_step", "_trial_elastic_strain", "_symmetric_eigen", "plastic_step", "pore_law", "mixed_pressure",
              "thermal_step", "cemented", "power_λmax", "dyrel!", "update!", "damping_rate", "refresh!", "field_norm",
              "FiniteElements", "geometry", "stiffness_estimate", "external_norm", "displacement_setup", "step_unknowns",
              "thermal_points", "hydraulic_points", "Temperature", "PorePressure", "remesh!", "record_frames", "continuity_error",
              "accept_step!", "accept!", "straighten!", "kinetic_energy", "node_force", "node_shift", "min_angle", "start_pressure!",
              "jacobi_bound!", "solve!", "relax!", "load!", "run!"]
function inclusive(data)
    cnt = Dict{String,Int}(); total = 0
    cache = Dict{UInt64,Vector{String}}()
    names_of(ip) = get!(cache, UInt64(ip)) do
        [string(f.func) for f in Profile.lookup(ip)]
    end
    stack = UInt64[]
    function flush_stack()
        isempty(stack) && return
        total += 1
        seen = Set{String}()
        for ip in stack, n in names_of(ip)
            n in KEYS && push!(seen, n)
        end
        for n in seen; cnt[n] = get(cnt, n, 0) + 1; end
        empty!(stack)
    end
    for ip in data
        if ip == 0; flush_stack(); else push!(stack, ip); end
    end
    return cnt, total
end
for n in ARGS
    c0 = perf_case(n; coarsen=10.0); try run_case(c0) catch; end
    case = perf_case(n)
    Profile.clear(); Profile.init(n=10^7, delay=0.002)
    t = @elapsed (Profile.@profile run_case(case))
    data = Profile.fetch(include_meta=false)
    cnt, total = inclusive(data)
    println("== $n  wall=$(round(t,digits=2)) s, samples=$total")
    for (k,v) in sort(collect(cnt), by=x->-x[2])
        @printf("   %-24s %6.1f %%\n", k, 100v/total)
    end
    flush(stdout)
end
