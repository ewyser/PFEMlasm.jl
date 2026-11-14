# What a testset checks, drawn: with PFEMLASM_TEST_FIGURES=1 each `test_figure` saves its figure into test/figures/ and
# `write_figure_index` lists them in test/figures/index.html; without it they do nothing (a plain `Pkg.test()` stays as
# fast, and needs no plotting package). CairoMakie is not a test dependency: run in an environment that has it,
#
#     PFEMLASM_TEST_FIGURES=1 julia --project=test/validation test/runtests.jl

const FIGURES = get(ENV, "PFEMLASM_TEST_FIGURES", "") == "1"
const FIGURE_DIR = joinpath(@__DIR__, "figures")
const FIGURE_LIST = Tuple{String,String,String}[]          # (testset, file, caption)

if FIGURES
    isnothing(Base.find_package("CairoMakie")) &&
        error("PFEMLASM_TEST_FIGURES=1 needs CairoMakie: julia --project=test/validation test/runtests.jl")
    @eval using CairoMakie
    rm(FIGURE_DIR; force=true, recursive=true)
    mkpath(FIGURE_DIR)
end

"""
    test_figure(f, name, caption)

With figures on, `f()` builds a Makie figure, saved as `test/figures/<name>.png` and listed in the index under the
enclosing testset with `caption` (what is compared with what). A figure that fails is reported, not a test failure.
"""
function test_figure(f, name::AbstractString, caption::AbstractString)
    FIGURES || return nothing
    file = name * ".png"
    try
        save(joinpath(FIGURE_DIR, file), f())
        push!(FIGURE_LIST, (Test.get_testset().description, file, caption))
    catch err
        @warn "test figure $name failed" exception = (err, catch_backtrace())
    end
    return nothing
end

"""
    mesh_lines!(ax, x, e2n; kwargs...)

The straight edges of the triangles `e2n[1:3, :]` over the points `x`.
"""
function mesh_lines!(ax, x, e2n; color=(:black, 0.3), linewidth=0.5)
    seg = Point2f[]
    for e ∈ axes(e2n, 2)
        for (a, b) ∈ ((1, 2), (2, 3), (3, 1))
            push!(seg, Point2f(x[e2n[a, e]]), Point2f(x[e2n[b, e]]))
        end
    end
    return linesegments!(ax, seg; color, linewidth)
end

"""
    vertex_field!(ax, x, v; kwargs...)

A field given at the vertices `x`, as coloured points.
"""
function vertex_field!(ax, x, v; markersize=6, colormap=:viridis, kwargs...)
    return scatter!(ax, Point2f.(x), color=v; markersize, colormap, kwargs...)
end

"""
    write_figure_index()

`test/figures/index.html`: every figure saved, under its testset, with its caption.
"""
function write_figure_index()
    FIGURES || return nothing
    io = IOBuffer()
    println(io, "<!doctype html><meta charset=\"utf-8\"><title>PFEMlasm test figures</title>")
    println(io, "<style>body{font-family:sans-serif;max-width:1100px;margin:auto;padding:0 16px}",
            "img{max-width:100%;border:1px solid #ccc}h2{margin-top:2em}figcaption{color:#444}</style>")
    println(io, "<h1>PFEMlasm: what the tests check</h1><p>", length(FIGURE_LIST), " figures, written by <code>test/runtests.jl</code>.</p>")
    last = ""
    for (set, file, caption) ∈ FIGURE_LIST
        set == last || println(io, "<h2>", set, "</h2>")
        last = set
        println(io, "<figure><img src=\"", file, "\"><figcaption>", caption, "</figcaption></figure>")
    end
    write(joinpath(FIGURE_DIR, "index.html"), take!(io))
    println("test figures: ", joinpath(FIGURE_DIR, "index.html"))
    return nothing
end
