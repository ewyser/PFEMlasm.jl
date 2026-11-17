# shared harness: load the validation cases module, build a coarse case without frame recording
const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
include(joinpath(REPO, "test/validation/cases/cases.jl"))
using Statistics, Printf

function perf_case(name; coarsen=nothing, folder=joinpath(@__DIR__, "out"))
    spec = first(s for s in get_validation_cases() if s.name == name)
    coarsen === nothing || (spec = merge(spec, (; coarsen)))
    c = coarse_case(spec)
    c.settings.options["plot"] = Dict{String,Any}("status" => "off")
    l = c.layout
    return Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups=l.groups, folder=joinpath(folder, name)), c.settings)
end

# iterations per step / total from run_case's results
function summarize(results)
    its = Int[]; ts = Float64[]
    for r in results
        if r isa AbstractVector
            append!(its, r)
        elseif hasproperty(r, :iterations)
            append!(its, r.iterations)
        end
    end
    return its
end

function measure(name; coarsen=nothing, compile=true)
    case = perf_case(name; coarsen)
    ne = size(case_discretum(case).mesh.e2n, 2); nv = case_discretum(case).mesh.nv
    compile && (c0 = perf_case(name; coarsen=10.0); try run_case(c0) catch e; end)  # warm compile on a tiny mesh
    GC.gc()
    stats = @timed run_case(case)
    B, results = stats.value
    its = summarize(results)
    nst = length(results)
    ne_end = size(B.mesh.e2n, 2)
    (; name, ne, nv, ne_end, wall=stats.time, gc=stats.gctime, alloc=stats.bytes, steps=length(its), total=sum(its),
       mean=isempty(its) ? 0.0 : mean(its), max=isempty(its) ? 0 : maximum(its),
       us_per_it_el=1e6 * stats.time / (max(sum(its),1) * ne), nperiods=nst)
end

function report(m)
    @printf("%-18s ne=%5d nv=%5d wall=%8.2fs gc=%5.2fs alloc=%8.3fGB steps=%5d iters=%9d mean=%8.1f max=%8d  us/(it*el)=%7.3f\n",
            m.name, m.ne, m.nv, m.wall, m.gc, m.alloc/1e9, m.steps, m.total, m.mean, m.max, m.us_per_it_el)
end
