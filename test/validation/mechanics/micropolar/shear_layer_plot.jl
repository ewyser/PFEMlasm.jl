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
# ours drawn on their Fig 5, in its units (force [kN] = our stress [MPa] × 10, the elastic slope's factor) and on its
# axes, calibrated off its tick labels: u = 0 at pixel column 320, 20.45 px/mm; F = 0 at row 386.5, 0.535 px/kN
img = CairoMakie.FileIO.load(joinpath(@__DIR__, "ref", "ohare2026_fig5.png"))
H   = size(img, 1)
axi = Axis(fig[1, 3]; aspect=DataAspect(), title="ours (black: classical, green: micropolar) on their Fig 5")
image!(axi, rotr90(img)); hidedecorations!(axi); hidespines!(axi)
for kind ∈ ("micropolar", "classical"), mesh ∈ ("coarse", "medium", "fine")
    f = joinpath(d, "shear_layer_$(kind)_$(mesh)_curve.csv")
    isfile(f) || continue
    c = readdlm(f, ',')
    lines!(axi, 320 .+ 20.45e3 .* c[:, 1], H - 386.5 .+ 0.535e-5 .* c[:, 2];
           color=kind == "micropolar" ? :green : :black, linestyle=styles[mesh], linewidth=1.5)
end
colsize!(fig.layout, 3, Relative(0.45))
save(joinpath(d, "shear_layer_compare.png"), fig)
println("saved shear_layer_compare.png")

# their Fig 6's layout: each run's final slice, its points at their current positions coloured by χ (each panel its own
# scale, as theirs), classical above, micropolar below, coarse to fine; their figure beside
fig = Figure(size=(1700, 1000))
for (i, kind) ∈ enumerate(("classical", "micropolar")), (j, mesh) ∈ enumerate(("coarse", "medium", "fine"))
    f = joinpath(d, "shear_layer_$(kind)_$(mesh)_points.csv")
    isfile(f) || continue
    p  = readdlm(f, ',')
    ax = Axis(fig[i, 1][1, 2j - 1]; aspect=DataAspect(), title="$kind, $mesh", xlabel="x [mm]", ylabel=j == 1 ? "z [mm]" : "",
              limits=(-2, 32, 0, 100))
    s  = scatter!(ax, 1e3 .* p[:, 1], 1e3 .* p[:, 2]; color=p[:, 3], colormap=Reverse(:RdYlBu_11),
                  colorrange=(0, max(1e-6, maximum(p[:, 3]))), markersize=mesh == "fine" ? 3 : mesh == "medium" ? 5 : 8)
    Colorbar(fig[i, 1][1, 2j], s; label="χ", width=8)
end
axr = Axis(fig[1:2, 2]; aspect=DataAspect(), title="O'Hare et al. (2026) Fig 6: classical (top), micropolar (bottom)")
image!(axr, rotr90(CairoMakie.FileIO.load(joinpath(@__DIR__, "ref", "ohare2026_fig6.png")))); hidedecorations!(axr); hidespines!(axr)
colsize!(fig.layout, 2, Relative(0.4))
save(joinpath(d, "shear_layer_fields.png"), fig)
println("saved shear_layer_fields.png")
