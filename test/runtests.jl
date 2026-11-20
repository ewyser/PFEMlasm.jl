# PFEMlasm's tests: unit tests and short functional runs against exact solutions, one file per area in testset/.
# Every area by default; some by name (`julia --project test/runtests.jl hydro thermal`,
# `Pkg.test(test_args=["hydro"])`). With PFEMLASM_TEST_FIGURES=1 each testset also draws what it checks into
# test/figures/ (figures.jl). The longer comparisons with published results are in validation/, run by hand.

using Test, LinearAlgebra, StaticArrays, PFEMlasm
using PFEMlasm: Fixed, Inside   # named: with the figures (figures.jl), Makie exports a Fixed and an Inside too
const P = PFEMlasm
haskey(ENV, "PFEMLASM_PROGRESS") || (ENV["PFEMLASM_PROGRESS"] = "0")   # no progress bars in the test log
include("figures.jl")
include("period.jl")
include("common.jl")

const AREAS = ["mesh", "mechanics", "dynamics", "hydro", "thermal", "cases", "docs"]
areas = isempty(ARGS) ? AREAS : ARGS
for a ∈ areas
    a ∈ AREAS || error("no test area $a; the areas: $(join(AREAS, ", "))")
end

@testset "PFEMlasm" begin
    for a ∈ areas
        include(joinpath(@__DIR__, "testset", a * ".jl"))
    end
end
write_figure_index()
