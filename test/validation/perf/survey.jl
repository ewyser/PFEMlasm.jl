include(joinpath(@__DIR__, "common.jl"))
names = ARGS
for n in names
    m = try measure(n) catch e; println(n, " FAILED: ", first(sprint(showerror, e), 200)); continue end
    report(m); flush(stdout)
    open(joinpath(@__DIR__, "survey_$(Threads.nthreads())t.log"), "a") do io; report_io = IOContext(io); println(io, m); end
end
