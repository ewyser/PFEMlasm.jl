# The data model's docstrings in step with the code: every field of every type described under `# Fields`, and no
# description of a field that does not exist (docs/datamodel/reflect.jl, which also draws the diagrams).
include(joinpath(@__DIR__, "..", "..", "docs", "datamodel", "reflect.jl"))
using .DataModel: model_types, typeinfo, in_step

@testset "docstrings describe the fields" begin
    for T ∈ model_types()
        i = typeinfo(T)
        ok = in_step(i)
        ok || @info "$(nameof(T)): " * join(filter(!isempty, [
            i.hasdoc ? "" : "no # Fields section",
            isempty(i.undocumented) ? "" : "not described: " * join(i.undocumented, ", "),
            isempty(i.stale) ? "" : "described, not a field: " * join(i.stale, ", ")]), "; ")
        @test ok
    end
end
