# Runs the validation case files, coarser than validated, recording their frames into out/<name>/ (cases.jl).
# julia -t 4 --project=test/validation test/validation/cases/run.jl [names…]      (all by default)
include(joinpath(@__DIR__, "cases.jl"))
specs = get_validation_cases()
names = isempty(ARGS) ? [s.name for s ∈ specs] : ARGS
for spec ∈ specs
    spec.name ∈ names || continue
    case = coarse_case(spec)
    mkpath(case.layout.folder)
    println("== $(spec.name): $(size(case_discretum(case).mesh.e2n, 2)) elements"); flush(stdout)
    t0 = time()
    status = try
        run_case(case)
        "done"
    catch err
        "failed: " * first(sprint(showerror, err), 300)
    end
    line = "$(spec.name): $status, $(round(time() - t0, digits=1)) s"
    println(line); flush(stdout)
    open(io -> println(io, line), joinpath(OUT, "runs.log"), "a")
end
