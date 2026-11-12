# The biaxial test (O'Hare et al. 2026 §4.2) against their Figs 10–11 and 13–14: the macroscopic stress against the axial
# strain, and the final χ fields, for the four meshes (ψ = 10°) and the three dilatancies (h = 2.5 mm) (biaxial.jl's out/).
# julia --project=test/validation test/validation/mechanics/micropolar/biaxial_plot.jl
using CairoMakie, DelimitedFiles, Serialization, PFEMlasm
d = joinpath(@__DIR__, "out")
ref(name) = rotr90(CairoMakie.FileIO.load(joinpath(@__DIR__, "ref", name)))
function figure(tags, labels, refcurve, reffield, file)
    fig = Figure(size=(1700, 1000))
    ax  = Axis(fig[1, 1]; xlabel="axial strain [%]", ylabel="stress [kPa]", title="PFEMlasm", limits=(0, 20, 0, 1200))
    for (k, (tag, lab)) ∈ enumerate(zip(tags, labels))
        f = joinpath(d, "biaxial_$(tag)_curve.csv")
        isfile(f) || continue
        c = readdlm(f, ',')
        lines!(ax, 100 .* c[:, 1], c[:, 2] ./ 1e3; color=Makie.wong_colors()[k], label=lab)
    end
    any(t -> isfile(joinpath(d, "biaxial_$(t)_curve.csv")), tags) && axislegend(ax; position=:rb)
    axr = Axis(fig[1, 2]; aspect=DataAspect(), title="O'Hare et al. (2026)")
    image!(axr, ref(refcurve)); hidedecorations!(axr); hidespines!(axr)
    for (k, (tag, lab)) ∈ enumerate(zip(tags, labels))
        f = joinpath(d, "biaxial_$(tag)_body.jls")
        isfile(f) || continue
        B  = deserialize(f)
        ax = Axis(fig[2, 1][1, 2k - 1]; aspect=DataAspect(), title=lab, xlabel="x [m]", ylabel=k == 1 ? "z [m]" : "")
        m  = plot_field!(ax, B, Matrix(B.ϵp); edges=false, colormap=Reverse(:RdYlBu_11), colorrange=(0, max(1e-6, maximum(B.ϵp))))
        Colorbar(fig[2, 1][1, 2k], m; label="χ", width=8)
    end
    axf = Axis(fig[2, 2]; aspect=DataAspect(), title="their χ fields")
    image!(axf, ref(reffield)); hidedecorations!(axf); hidespines!(axf)
    colsize!(fig.layout, 1, Relative(0.6))
    save(joinpath(d, file), fig)
    println("saved ", file)
end
figure(["h5.0_psi10", "h2.5_psi10", "h1.67_psi10", "h1.25_psi10"], ["h = 5 mm", "h = 2.5 mm", "h = 1.67 mm", "h = 1.25 mm"],
       "ohare2026_fig11.png", "ohare2026_fig10.png", "biaxial_meshes.png")
figure(["h2.5_psi0", "h2.5_psi10", "h2.5_psi20"], ["ψ = 0°", "ψ = 10°", "ψ = 20°"], "ohare2026_fig14.png", "ohare2026_fig13.png",
       "biaxial_dilatancy.png")
