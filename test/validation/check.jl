# Reruns validation scripts and checks their key numbers against expected.toml, so that a change that moves a
# published comparison shows up without reading the figures:
#
#     julia --project=test/validation test/validation/check.jl            # every entry
#     julia --project=test/validation test/validation/check.jl terzaghi   # some, by name
#
# Each script records its numbers with `record_result` (common/results.jl) into <folder>/out/<name>.toml; its output
# goes to <folder>/out/<name>.log. An expectation is `max` (an error that must stay below it) or `value` with `rtol`
# (a result that must stay put); a number recorded without one is listed, to be added. Exits with 1 on any failure.
using TOML, Printf

function check_entry(name, entry, root)
    script = joinpath(root, entry["script"])
    out    = joinpath(dirname(script), "out")
    mkpath(out)
    file   = joinpath(out, name * ".toml")
    rm(file; force=true)
    cmd = `$(Base.julia_cmd()) -t 4 --project=$root $script $(get(entry, "args", String[]))`
    t   = @elapsed ran = success(pipeline(cmd; stdout=joinpath(out, name * ".log"), stderr=joinpath(out, name * ".log"), append=false))
    got = isfile(file) ? TOML.parsefile(file) : Dict{String,Any}()
    rows = []
    ran || push!(rows, (name, "(script failed: see out/$name.log)", NaN, "", false))
    for (q, spec) ∈ sort(collect(get(entry, "values", Dict{String,Any}())); by=first)
        v = get(got, q, NaN)
        if haskey(spec, "max")
            push!(rows, (name, q, v, @sprintf("≤ %.3g", spec["max"]), v ≤ spec["max"]))
        else
            ref, rtol = spec["value"], spec["rtol"]
            push!(rows, (name, q, v, @sprintf("%.5g ± %.0g", ref, rtol), abs(v - ref) ≤ rtol * abs(ref)))
        end
    end
    for q ∈ sort(collect(setdiff(keys(got), keys(get(entry, "values", Dict())))))
        push!(rows, (name, q, got[q], "(no expectation)", true))
    end
    return rows, t
end

function main(args)
    root     = @__DIR__
    expected = TOML.parsefile(joinpath(root, "expected.toml"))
    names    = isempty(args) ? sort(collect(keys(expected))) : args
    unknown  = setdiff(names, keys(expected))
    isempty(unknown) || error("not in expected.toml: $(join(unknown, ", ")); the entries: $(join(sort(collect(keys(expected))), ", "))")
    failed = 0
    for name ∈ names
        rows, t = check_entry(name, expected[name], root)
        @printf("%-12s %s  (%.0f s)\n", name, expected[name]["script"], t)
        for (_, q, v, e, ok) ∈ rows
            @printf("  %-4s %-22s %-12.4g %s\n", ok ? "ok" : "FAIL", q, v, e)
            failed += !ok
        end
        flush(stdout)
    end
    println(failed == 0 ? "all checks passed" : "$failed check(s) failed")
    return failed
end

exit(main(ARGS) == 0 ? 0 : 1)
