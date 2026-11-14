# A validation script's key numbers, for check.jl: `record_result(@__DIR__, "terzaghi"; isochrone_max=e, …)` adds them
# to `<folder>/out/<key>.toml` (each call merges into the file; check.jl removes it before a run).
using TOML

function record_result(dir::AbstractString, key::AbstractString; values...)
    file = joinpath(dir, "out", key * ".toml")
    mkpath(dirname(file))
    d = isfile(file) ? TOML.parsefile(file) : Dict{String,Any}()
    for (k, v) ∈ values
        d[string(k)] = Float64(v)
    end
    open(io -> TOML.print(io, d), file, "w")
    return nothing
end
