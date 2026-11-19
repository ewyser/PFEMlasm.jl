# profile by source file and leaf, 1 thread; explains samples outside run!/load!
include(joinpath(@__DIR__, "common.jl"))
using Profile
function analyse(n)
    c0 = perf_case(n; coarsen=10.0); try run_case(c0) catch; end
    case = perf_case(n)
    Profile.clear(); Profile.init(n=10^7, delay=0.002)
    t = @elapsed (Profile.@profile run_case(case))
    data = Profile.fetch(include_meta=false)
    cache = Dict{UInt64,Vector{Tuple{String,String}}}()
    fr(ip) = get!(cache, UInt64(ip)) do
        [(string(f.func), basename(string(f.file))) for f in Profile.lookup(ip)]
    end
    files = Dict{String,Int}(); outside = Dict{Tuple{String,String},Int}(); inside_leaf = Dict{String,Int}()
    total = 0; nout = 0; stack = UInt64[]
    function flush_stack()
        isempty(stack) && return
        total += 1
        fs = Set{String}(); inrun = false; leaf = nothing
        for ip in stack
            for (f, file) in fr(ip)
                leaf === nothing && (leaf = (f, file))
                file in ("static.jl","hydro.jl","thermal.jl","thermohydro.jl","dynamic.jl","dyrel.jl","elasticity.jl","retention.jl","material.jl","remesh.jl","geometry.jl","constitutive.jl","p1.jl") && push!(fs, file)
                f in ("run!", "load!") && (inrun = true)
            end
        end
        for f in fs; files[f] = get(files, f, 0) + 1; end
        if !inrun; nout += 1; outside[leaf] = get(outside, leaf, 0) + 1; end
        empty!(stack)
    end
    for ip in data; ip == 0 ? flush_stack() : push!(stack, ip); end
    println("== $n wall=$(round(t,digits=2)) s samples=$total; outside run!/load!: $(round(100nout/total,digits=1))%")
    println("  inclusive by source file:"); for (k,v) in sort(collect(files), by=x->-x[2]); @printf("    %-18s %5.1f%%\n", k, 100v/total); end
    println("  leaf of samples outside run!/load!:"); for (k,v) in first(sort(collect(outside), by=x->-x[2]), 8); @printf("    %-40s %5.1f%%\n", k, 100v/total); end
    flush(stdout)
end
foreach(analyse, ARGS)
