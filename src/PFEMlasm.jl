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
import PFEMDraw: Layout, Settings, Case, Zone, Polygon, Block, Ball, Spot, Region, save_case, load_case
import Random
import JLD2: jldopen
import ProgressMeter

# constitutive layer, in dependency order
for f ∈ ["models.jl", "tensor.jl", "elasticity.jl", "laws.jl", "drucker_prager.jl", "capped_drucker_prager.jl", "von_mises.jl", "steps.jl"]
    include(joinpath(@__DIR__, "constitutive", f))
end
export drucker_prager, von_mises

# the descriptions, as data and agnostic of the numerics (no mesh, no discretum): the body (the continuum: its space,
# its material and the laws of its parts, its fields) and how it evolves (the evolution: its periods, their conditions)
for f ∈ ["space.jl", "conditions.jl", "freezing.jl", "retention.jl", "material.jl", "fields.jl", "evolution.jl", "continuum.jl"]
    include(joinpath(@__DIR__, "continuum", f))
end

# finite elements: FEMTools' reference elements, the mesh and its elements' quadrature data, the discretization
for f ∈ ["elements.jl", "shape_functions.jl", "integration_points.jl", "triangles.jl", "mesh.jl", "finite_elements.jl", "p1.jl",
         "discretization.jl"]
    include(joinpath(@__DIR__, "fem", f))
end
export LinearElement, QuadraticElement, ReferenceElement, ShapeFunctions, IntegrationPoints

# solver: the discretum, an evolution made numerical and run on it (sequence.jl), the steps, the continuum evaluated on
# a mesh (evaluate.jl), a continuum discretized (discretize.jl)
for f ∈ ["progress.jl", "solver.jl", "dyrel.jl", "sides.jl", "discretum.jl", "sequence.jl", "step.jl", "relax.jl", "load.jl",
         "dynamic.jl", "hydro.jl", "thermal.jl", "thermohydro.jl", "evaluate.jl", "discretize.jl"]
    include(joinpath(@__DIR__, "solver", f))
end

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
