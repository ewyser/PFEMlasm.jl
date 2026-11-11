# Copied from EasyDraw.jl @ 7cca3ad : src/EasyDraw.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
"""
    PFEMDraw

Draw the zones of a 2D (x–z) model in a window, or write them in code, and get them back as data for a solver: the
zone or a property at any coordinates, for finite differences and particles, or disjoint regions written as a Gmsh
script, for finite elements.

- Shapes and zones: [`Polygon`](@ref), [`Block`](@ref), [`Ball`](@ref), [`Region`](@ref), [`Zone`](@ref); a point
  belongs to the last zone that contains it.
- The geometry, [`Layout`](@ref), and what a program asks for besides, [`Settings`](@ref) (zone values, boundary
  kinds, options, run settings): [`save_layout`](@ref), [`load_layout`](@ref), [`save_settings`](@ref),
  [`load_settings`](@ref); the two together, what a program is given to solve, [`Case`](@ref): [`save_case`](@ref),
  [`load_case`](@ref).
- The window: [`draw`](@ref) a layout or a case, [`assign`](@ref) a case's values, with what its host's
  [`Catalog`](@ref) lists.
- On a grid: [`zone_at`](@ref), [`zone_index`](@ref), [`property`](@ref), [`points`](@ref).
- For a mesher: [`partition`](@ref), [`write_geo`](@ref).
"""
module PFEMDraw

using TOML

export AbstractShape, Polygon, Block, Ball, Region, Spot, Zone, inside, inpolygon, polygon_rings
export Layout, Settings, save_layout, load_layout, save_settings, load_settings, Case, save_case, load_case
export Field, Catalog, read_catalog, write_catalog, draw, assign
export zone_at, zone_index, property, points, group_members, boundary_vertices, Partition, partition, zone_areas, write_geo
export MeshPage, BoundariesPage, WorkflowPage                # PFEM

include("shapes.jl")
include("layout.jl")
include("case.jl")
include("catalog.jl")
include("cut.jl")
include("sample.jl")
include("partition.jl")
include("editor/helpers.jl")
include("editor/geometry.jl")
include("editor/values.jl")
include("pages/page.jl")
include("editor/editor.jl")
include("editor/view.jl")
include("pages/layout/layout.jl")
include("pages/physics/physics.jl")
include("pages/options/options.jl")
include("pages/create/create.jl")
include("pages/mesh/mesh.jl")                                # PFEM: the Mesh page
include("pages/boundaries/boundaries.jl")                    # PFEM: the Boundaries page
include("pages/workflow/workflow.jl")                        # PFEM: the Workflow page
include("window/window.jl")
include("draw.jl")

end
