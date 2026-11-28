# A case is PFEMDraw's `Case`, a layout and its settings: drawn in PFEMDraw's window, written in code, or read from a
# TOML case file (`load_case`). PFEMlasm gives the settings their meaning (`get_catalog`) and builds from them the
# continuum, its evolution, the discretum and the sequence, which `run_case` solves.
export Layout, Settings, Case, save_case, load_case
export case_option, set_option!, case_discretum, case_sequence, run_case, check_case, draw_case, block_case, slump_case

for f ∈ ["catalog.jl", "read.jl", "run.jl", "check.jl", "window.jl", "examples.jl"]
    include(joinpath(@__DIR__, f))
end
