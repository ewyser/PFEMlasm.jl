# A case for PFEMlasm: PFEMDraw's `Case` (a layout, its zones, and its settings), drawn in PFEMDraw's window or written
# in code. PFEMlasm gives the settings their meaning (the catalog, `get_catalog`), meshes the zones, and builds the body
# and the run from them.
export Layout, Settings, Case, Zone, Polygon, Block, Ball, Spot, save_case, load_case
export get_catalog, get_stage_solvers, case_option, case_continuum, case_space, case_discretization, case_periods, case_stages, period_option, stage_option, case_mesh, case_groups, case_body, case_unknowns, run_case, check_case, mesh_preview, element_preview, boundary_preview, draw_case, block_case, slump_case

for f ∈ ["catalog.jl", "read.jl", "run.jl", "check.jl", "window.jl", "examples.jl"]
    include(joinpath(@__DIR__, f))
end
