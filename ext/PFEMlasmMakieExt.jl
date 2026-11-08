module PFEMlasmMakieExt

using PFEMlasm, Makie

function PFEMlasm.plot_field!(ax, B::PFEMlasm.Body, v; smooth::Bool=true, edges::Bool=true, kwargs...)
    q              = v isa Symbol ? quadrature_field(B, v) : v
    pts, faces, c  = field_triangles(B.mesh, recover(B, q; smooth))
    m              = mesh!(ax, Point2f.(pts), faces; color=c, shading=NoShading, kwargs...)
    if edges                                                 # each element's outline through its edge nodes
        seg  = Point2f[]
        for e ∈ axes(B.mesh.e2n, 2)
            x6 = PFEMlasm.element_points(B.mesh, e)
            for (a, b) ∈ ((1, 4), (4, 2), (2, 5), (5, 3), (3, 6), (6, 1))
                push!(seg, Point2f(x6[a]), Point2f(x6[b]))
            end
        end
        linesegments!(ax, seg; color=(:white, 0.5), linewidth=0.4)
    end
    return m
end

function PFEMlasm.plot_field(B::PFEMlasm.Body, v; title="", label="", size=(700, 600), kwargs...)
    fig = Figure(; size)
    ax  = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title)
    m   = plot_field!(ax, B, v; kwargs...)
    Colorbar(fig[1, 2], m; label)
    return fig
end

end
