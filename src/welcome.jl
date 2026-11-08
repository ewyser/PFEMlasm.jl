export welcome_log

"""
    welcome_log(; io=stdout) -> Nothing

The greeting `using PFEMlasm` prints, as ElastoPlasm's: the slump, the whole way from its case to its video. The drawing
window (`draw_case`) comes before `using GLMakie`: with GLMakie loaded first it hangs (both drive macOS's event loop;
seen with the window's screenshots), while GLMakie loaded after it opens the video window (`video_window`) in the same
session. Without the drawing window, `run_case(slump_case())` runs the case as written, into `./run`.
"""
function welcome_log(; io::IO=stdout)
    bar(c) = printstyled(io, c; color=:green, bold=true)
    bar("┌ Welcome to PFEMlasm v$(pkgversion(@__MODULE__))\n")
    lines = ["New comer ? Try slumping out",
             "  case = draw_case(slump_case())    # look, edit; Create: analysis → dynamic, Create… picks a folder",
             "  B, r = run_case(case)             # its frames recorded there, frames.jld2",
             "  using GLMakie                     # after the drawing window: loaded before, it hangs",
             "  video_window(joinpath(case.layout.folder, \"frames.jld2\"))   # fields, ranges, extent; Save video"]
    for (k, l) ∈ enumerate(lines)
        bar(k == length(lines) ? "└" : "│")
        println(io, " ", l)
    end
    return nothing
end

function __init__()
    welcome_log()
    return nothing
end
