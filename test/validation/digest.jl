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
using Serialization
include(joinpath(@__DIR__, "cases", "cases.jl"))

function digest_cases()
    return ["oedometer", "darcy_hydrostatic", "terzaghi", "slump", "th2_case1", "rock", "thaw_slump"]
end

# what is hashed of a frame: its arrays as they are, plain values only (no struct but the stress and strain types, so
# renaming a type's field does not move a digest): the mesh's positions and connectivity, every array of the state
# and of each unknown the body has (by name: `u`, `v`, `T`, `pw`), the kind of step and its number, the time and the
# load reached (gravity, factor). The conditions in force are not hashed (structs; they follow from the case file).
# Before 2026-11-20 the tuple was that of the frame until 2026-11-19 (zeros for a field the body had not, `NaN` for a
# load step's time); the references were saved again then, from the same runs.
function frame_tuple(f)
    arrays(x) = x isa AbstractArray ? (x,) : Tuple(getfield(x, k) for k ∈ fieldnames(typeof(x)))   # a field one array, or a struct of them
    unknowns = Tuple((k, arrays(f.unknowns[k])) for k ∈ keys(f.unknowns))
    return (f.mesh.x, f.mesh.e2n, arrays(f.state), unknowns, nameof(typeof(f.step)), f.step.step, f.t, f.gravity,
            f.factor)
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
