"""
    PFEMlasm

The particle finite element method for geomaterials, solved quasi-statically by dynamic relaxation. Its constitutive
layer (`src/constitutive/`) is copied from SPHlasm.jl (itself copied from ElastoPlasm.jl) and its reference elements
(`src/fem/elements.jl`, `shape_functions.jl`, `integration_points.jl`) from FEMTools.jl; each copied file names its
source and commit, and nothing is shared at run time.
"""
module PFEMlasm

using LinearAlgebra, StaticArrays
import Adapt.@adapt_structure as @adapt_struct
import DelaunayTriangulation: triangulate, refine!, get_points, each_solid_triangle, triangle_vertices, num_solid_vertices
import PFEMDraw
import PFEMDraw: Layout, Settings, Case, Zone, Polygon, Block, Ball, Spot, save_case, load_case
import Random
import JLD2: jldopen
import ProgressMeter

# constitutive layer, in dependency order
for f ∈ ["models.jl", "tensor.jl", "elasticity.jl", "laws.jl", "drucker_prager.jl", "capped_drucker_prager.jl", "von_mises.jl", "steps.jl"]
    include(joinpath(@__DIR__, "constitutive", f))
end
export drucker_prager, von_mises

# finite elements: FEMTools' reference elements, then the mesh and its geometry
for f ∈ ["elements.jl", "shape_functions.jl", "integration_points.jl", "triangles.jl", "mesh.jl", "finite_elements.jl", "p1.jl"]
    include(joinpath(@__DIR__, "fem", f))
end
export LinearElement, QuadraticElement, ReferenceElement, ShapeFunctions, IntegrationPoints

# the domain's sides, as data (a body's fixity)
include(joinpath(@__DIR__, "physics", "sides.jl"))

# solver
for f ∈ ["progress.jl", "solver.jl", "dyrel.jl", "retention.jl", "unknowns.jl", "stage.jl", "body.jl", "step.jl", "relax.jl", "load.jl", "dynamic.jl", "hydro.jl", "thermal.jl", "thermohydro.jl"]
    include(joinpath(@__DIR__, "solver", f))
end

# the physics, described as data (parts by field, couplings), evaluated on a body's mesh
include(joinpath(@__DIR__, "physics", "physics.jl"))
include(joinpath(@__DIR__, "physics", "discretization.jl"))   # how a body is meshed, as data
include(joinpath(@__DIR__, "solver", "problem.jl"))           # a body and its stages, solved

# PFEM: the particles remeshed
include(joinpath(@__DIR__, "pfem", "remesh.jl"))
include(joinpath(@__DIR__, "post", "record.jl"))                # a run's frames, before the plots that read them
include(joinpath(@__DIR__, "post", "field.jl"))

# cases: drawn in PFEMDraw's window (lib/PFEMDraw, a copy of EasyDraw) or written; meshed, built and run
include(joinpath(@__DIR__, "case", "case.jl"))

# the greeting, as ElastoPlasm's
include(joinpath(@__DIR__, "welcome.jl"))

# the window's first use compiled ahead (PrecompileTools)
using PrecompileTools: @setup_workload, @compile_workload
include(joinpath(@__DIR__, "precompile.jl"))

end
