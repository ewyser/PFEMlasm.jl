# The report's worked example (§ "A worked example: the block in code"): Sutcliffe et al.'s §4.3 block (2026), an
# 8 × 8 m von Mises block on a smooth base, written once as a case (`block_case`, solved by `run_case`) and once in code
# with the objects `run_case` builds (Space, Material, Fields, Continuum, Evolution, discretize, sequence, solve!). Both
# runs must give the same body; the figure is the plastic strain on the final mesh.
# Usage, from the repository root: julia -t 4 --project=test/validation docs/report/pfem/example/block.jl
using PFEMlasm, CairoMakie

# --- 1. in code ----------------------------------------------------------------------------------------------------
space  = Space(; L=[20.0, 10.0], zones=[Zone("block", Block([0.0, 0.0], [8.0, 8.0]))], tol=2.0e-8)   # where (tol: 1e-9 of the size, as a case)
K, G   = get_elastic_moduli(1.0e6, 0.3)                                     # E = 1 MPa, ν = 0.3
vm     = VonMises{Float64,2}(G, K, 0.0, 2.0e4, 2.0e4)                       # c₀ = cᵣ = 20 kPa, no hardening
sides  = Dict("left" => Roller(), "bottom" => Roller())
M      = Material(; skeleton=Skeleton(; ρs=[1000.0], mechanical=MechanicalSkeleton(; model=[vm])))           # what it is made of
C      = Continuum(; space, material=M, fields=Fields(; u=0))                # what is modelled: its fields, at rest
E      = Evolution([Period(; plastic=true, conditions=Conditions(; G=10.0, sides))])   # how it evolves: one equilibrium,
                                                                             # plastic, under what holds and loads it
B      = discretize(C; element=T7Element(), h=0.5)                          # 2·64/h² elements: the mesh, its unknowns,
                                                                             # its state
S      = sequence(E; steps=[LoadSteps(10)])                                 # 10 load steps
t_code = @elapsed its = only(solve!(B, S))                  # the displacement solved

# --- 2. as a case ----------------------------------------------------------------------------------------------------
case = block_case(; h=0.5)
case.settings.options["mesh"]["remesh"] = "off"  # no remeshing, as above: remeshed (the default, below 20°), this
                                                 # static run inverts a T7 element near g = 6 m/s² (an open bug)
t_case = @elapsed Bc, _ = run_case(case)

# --- results ---------------------------------------------------------------------------------------------------------
nv(B)      = B.mesh.nv
runout(B)  = maximum(x[1] for x ∈ B.mesh.x[1:nv(B)] if abs(x[2]) < 1.0e-6)  # the toe: the farthest base vertex
height(B)  = maximum(x[2] for x ∈ B.mesh.x[1:nv(B)])
same       = B.mesh.x == Bc.mesh.x && B.state.τ == Bc.state.τ && B.state.ϵp == Bc.state.ϵp
println("in code: $(sum(its)) DR iterations over $(length(its)) load steps, $(round(t_code, digits=1)) s")
println("as a case: $(round(t_case, digits=1)) s; same body (positions, stresses, plastic strain): $same")
println("toe at $(round(runout(B), digits=3)) m (8 m at rest): run-out $(round(runout(B) - 8, digits=3)) m; height $(round(height(B), digits=3)) m, ",
        "max plastic strain $(round(maximum(B.state.ϵp), digits=3))")

fig = Figure(; size=(1000, 520))
ax  = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]",
           title="§4.3 block under full gravity: equivalent plastic strain")
lines!(ax, [0, 8, 8, 0, 0], [0, 0, 8, 8, 0]; color=:black, linestyle=:dash, label="at rest")
pl  = plot_field!(ax, B, :ϵp; edges=false)
Colorbar(fig[1, 2], pl; label="ϵp [-]")
axislegend(ax; position=:rt)
colsize!(fig.layout, 1, Aspect(1, 15 / 8.5))
resize_to_layout!(fig)
limits!(ax, 0, 15, 0, 8.5)
out = joinpath(@__DIR__, "..", "fig", "example_block.png")
save(out, fig)
println("figure: ", normpath(out))
