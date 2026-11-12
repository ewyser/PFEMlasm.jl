# The shear layer (O'Hare et al. 2026 §4.1) against their Figs 5–6: the shear stress against the top displacement, and
# the hardening variable χ across the layer, micropolar and classical, on the three meshes (shear_layer.jl's out/ files).
# Their Fig 5 plots a reaction force in kN: its elastic slope and plateau are our stress times 0.01 m² (μ = 4 GPa:
# 400 kN/mm; the yield k/√3 = 57.7 MPa ↔ 577 kN), so it is shown beside ours, not converted.
# julia --project=test/validation test/validation/mechanics/micropolar/shear_layer_plot.jl
using CairoMakie, DelimitedFiles
d = joinpath(@__DIR__, "out")
fig = Figure(size=(1500, 560))
ax  = Axis(fig[1, 1]; xlabel="top displacement [mm]", ylabel="shear stress σxz [MPa]", title="PFEMlasm",
           limits=(0, 20, 0, 62))
ax2 = Axis(fig[1, 2]; xlabel="χ (hardening variable)", ylabel="height [mm]", title="χ across the layer, end of the run",
           xscale=log10, limits=(1e-3, 100, 0, 100))
styles = Dict("coarse" => :solid, "medium" => :dash, "fine" => :dot)
for kind ∈ ("micropolar", "classical"), mesh ∈ ("coarse", "medium", "fine")
    f = joinpath(d, "shear_layer_$(kind)_$(mesh)_curve.csv")
    isfile(f) || continue
    c = readdlm(f, ',')
    col = kind == "micropolar" ? :firebrick : :dodgerblue
    lines!(ax, 1e3 .* c[:, 1], c[:, 2] ./ 1e6; color=col, linestyle=styles[mesh], label="$kind, $mesh")
    p = readdlm(joinpath(d, "shear_layer_$(kind)_$(mesh)_points.csv"), ',')
    scatter!(ax2, max.(p[:, 3], 1e-3), 1e3 .* p[:, 2]; color=col, marker=(mesh == "coarse" ? :circle : mesh == "medium" ? :rect : :utriangle),
             markersize=4, label="$kind, $mesh")
end
axislegend(ax; position=:rb, labelsize=11)
axislegend(ax2; position=:rt, labelsize=11, unique=true)
img = CairoMakie.FileIO.load(joinpath(@__DIR__, "ref", "ohare2026_fig5.png"))
axi = Axis(fig[1, 3]; aspect=DataAspect(), title="O'Hare et al. (2026) Fig 5 (force [kN] = our stress × 0.01 m²)")
image!(axi, rotr90(img)); hidedecorations!(axi); hidespines!(axi)
colsize!(fig.layout, 3, Relative(0.36))
save(joinpath(d, "shear_layer_compare.png"), fig)
println("saved shear_layer_compare.png")
