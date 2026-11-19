# Draws each run case (run.jl's frames): its comparison and its fields on the mesh at three times, into
# out/<name>/<name>.png, and the numbers into out/summary.txt. julia --project=test/validation test/validation/cases/plot.jl [names…]
include(joinpath(@__DIR__, "cases.jl"))
using CairoMakie
specs = get_validation_cases()
names = isempty(ARGS) ? [s.name for s ∈ specs] : ARGS
summary = String[]
for spec ∈ specs
    spec.name ∈ names || continue
    file = joinpath(OUT, spec.name, "frames.jld2")
    isfile(file) || (println("$(spec.name): no frames"); continue)
    frames = load_frames(file)
    picks  = unique(round.(Int, range(2, length(frames), 3)))     # three frames over the run (not the initial state)
    nf     = length(spec.fields)
    fig    = Figure(size=(380 * max(length(picks), 2) + 520, 300 * nf + 60))
    ax     = Axis(fig[1:nf, 1]; title=spec.name)
    line   = try
        spec.compare(ax, frames)
    catch err
        "comparison failed: " * first(sprint(showerror, err), 200)
    end
    Legend(fig[nf + 1, 1], ax; labelsize=10, unique=true, nbanks=2, framevisible=false, tellheight=true)
    for (i, v) ∈ enumerate(spec.fields), (j, k) ∈ enumerate(picks)
        F  = frames[k]
        Q  = get_quantities()[v]
        tl = F.step isa LoadStepReached ? "load step $(F.step.step)" : "t = $(round(F.progress.t, sigdigits=3)) s"
        a  = Axis(fig[i, 1 + j][1, 1]; aspect=DataAspect(), title="$(Q.name), $tl", titlesize=12)
        m  = plot_field!(a, F, v; edges=false)
        Colorbar(fig[i, 1 + j][1, 2], m; label="$(Q.unit)", width=8)
    end
    colsize!(fig.layout, 1, CairoMakie.Fixed(460))         # (PFEMlasm exports Fixed too)
    Label(fig[0, :], "$(spec.name): $line"; fontsize=15, font=:bold)
    save(joinpath(OUT, spec.name, "$(spec.name).png"), fig)
    push!(summary, "$(spec.name): $line")
    println(summary[end]); flush(stdout)
end
open(io -> foreach(l -> println(io, l), summary), joinpath(OUT, "summary.txt"), isempty(ARGS) ? "w" : "a")
