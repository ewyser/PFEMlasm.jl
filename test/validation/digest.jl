# Whole-run digests: a few case files run coarse (as test/validation/cases/), every recorded frame's arrays hashed bit
# for bit, compared with digest_reference.txt. The check that a refactor leaves results unchanged: the test suite does
# not see a round-off change (moving an interpolation into a helper moved Terzaghi by 1e-11 and every test passed).
#
#   julia -t 4 --project=test/validation test/validation/digest.jl              # compare with the reference
#   julia -t 4 --project=test/validation test/validation/digest.jl save         # write the reference (a deliberate change)
#   julia -t 4 --project=test/validation test/validation/digest.jl terzaghi     # some cases only
#
# The cases cover every kind of period: static (load!: oedometer), in time (run!) with the pore pressure alone
# (darcy_hydrostatic), consolidation (terzaghi), static then dynamic with remeshing (slump), the temperature alone
# (th2_case1, rock), the mechanics with the temperature (thaw_slump).
# A digest depends on the Julia version; the runs are deterministic at any thread count.
using Serialization, StaticArrays
include(joinpath(@__DIR__, "cases", "cases.jl"))

function digest_cases()
    return ["oedometer", "darcy_hydrostatic", "terzaghi", "slump", "th2_case1", "rock", "thaw_slump"]
end

# what is hashed of a frame: the arrays a frame held until 2026-11-19 (`Frame(mesh, u, τ, J, ϵp, T, pw, step, t, g)`),
# rebuilt from the frame as it is now (its state and the body's unknowns): zeros for a field the body has not, the time
# `NaN` at a load step, as they were recorded; so the references saved before hold (to be simplified, and the
# references saved again, in a commit of its own)
function frame_tuple(f)
    nn, nv = length(f.mesh.x), f.mesh.nv
    u  = haskey(f.unknowns, :u) ? f.unknowns.u.u : zeros(SVector{2,Float64}, nn)
    T  = haskey(f.unknowns, :T) ? f.unknowns.T.T : zeros(Float64, nv)
    pw = haskey(f.unknowns, :pw) ? f.unknowns.pw.pw : zeros(Float64, nv)
    t  = f.step isa TimeStepReached ? f.progress.t : NaN
    return (f.mesh.x, f.mesh.e2n, u, f.state.τ, f.state.J, f.state.ϵp, T, pw, f.step.step, t)
end

# a case run coarse into dump/digest/<name>, and the hash of its frames
function run_digest(spec)
    c   = coarse_case(spec)
    l   = c.layout
    dir = joinpath(@__DIR__, "..", "..", "dump", "digest", spec.name)
    rm(dir; force=true, recursive=true)
    mkpath(dir)
    case = Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups=l.groups, folder=dir), c.settings)
    run_case(case)
    frames = load_frames(joinpath(dir, "frames.jld2"))
    io = IOBuffer()
    for f ∈ frames
        serialize(io, frame_tuple(f))
    end
    return string(hash(take!(io)); base=16), length(frames)
end

function digest_main(args)
    file  = joinpath(@__DIR__, "digest_reference.txt")
    save  = "save" ∈ args
    names = filter(!=("save"), args)
    isempty(names) && (names = digest_cases())
    ref   = isfile(file) ? Dict(first(split(l)) => split(l)[2] for l ∈ eachline(file) if !isempty(strip(l))) : Dict()
    got   = Dict{String,String}()
    for spec ∈ get_validation_cases()
        spec.name ∈ names || continue
        t0 = time()
        d, n = run_digest(spec)
        got[spec.name] = d
        same = get(ref, spec.name, "") == d ? "same" : "DIFFERENT (reference $(get(ref, spec.name, "none")))"
        println(rpad(spec.name, 20), rpad(d, 18), lpad(n, 4), " frames  ", lpad(round(time() - t0, digits=1), 6), " s  ", same)
        flush(stdout)
    end
    if save
        merge!(ref, got)
        open(file, "w") do io
            foreach(k -> println(io, k, " ", ref[k]), sort(collect(keys(ref))))
        end
        println("written: $file")
    end
    return all(k -> get(ref, k, "") == got[k], keys(got))
end

ENV["PFEMLASM_PROGRESS"] = "0"
digest_main(ARGS) || exit(1)
