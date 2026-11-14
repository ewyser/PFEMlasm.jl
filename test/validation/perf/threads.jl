include(joinpath(@__DIR__, "common.jl"))
for n in ARGS
    m = measure(n); print("threads=$(Threads.nthreads()) "); report(m); flush(stdout)
end
