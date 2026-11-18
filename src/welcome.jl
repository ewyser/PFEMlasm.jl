export welcome_log

"""
    welcome_log(; io=stdout) -> Nothing

The greeting `using PFEMlasm` prints, as ElastoPlasm's: the slump, the whole way from its case to its video. With GLMakie
loaded, `draw_case` opens its window in another Julia process (GLMakie and Qt share macOS's event loop). Not printed in
that process (`PFEMLASM_QUIET=1`). Without the drawing window, `run_case(slump_case())` runs the case as written, into `./run`.
"""
function welcome_log(; io::IO=stdout)
    bar(c) = printstyled(io, c; color=:green, bold=true)
    bar("┌ Welcome to PFEMlasm v$(pkgversion(@__MODULE__))\n")
    lines = ["New comer ? Try slumping out",
             "  case = draw_case(slump_case())    # look, edit; Create… picks a folder (plastic: static, then dynamic)",
             "  D, r = run_case(case)             # its frames recorded there, frames.jld2",
             "  using GLMakie                     # the video window's",
             "  video_window(joinpath(case.layout.folder, \"frames.jld2\"))   # fields, ranges, extent; Save video"]
    for (k, l) ∈ enumerate(lines)
        bar(k == length(lines) ? "└" : "│")
        println(io, " ", l)
    end
    return nothing
end

function __init__()
    get(ENV, "PFEMLASM_QUIET", "") == "1" || welcome_log()
    return nothing
end
