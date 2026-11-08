module PFEMlasmMakieExt

using PFEMlasm, Makie

function PFEMlasm.plot_field!(ax, B::PFEMlasm.Body, v; smooth::Bool=true, edges::Bool=true, kwargs...)
    if v isa Symbol                                          # a quantity: shown in its unit, with its colour map
        Q = get_quantities()[v]
        q = Q.data(B) .* Q.scale
        m = max(maximum(abs, q), eps())
        kwargs = Q.centred ? (; colormap=Q.colormap, colorrange=(-m, m), kwargs...) : (; colormap=Q.colormap, kwargs...)
    else
        q = v
    end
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

# a quantity's colour bar label, "name [unit]"
function bar_label(v::Symbol)
    Q = get_quantities()[v]
    return "$(Q.name) [$(Q.unit)]"
end

function PFEMlasm.plot_field(B::PFEMlasm.Body, v; title=v isa Symbol ? get_quantities()[v].name : "",
                             label=v isa Symbol ? bar_label(v) : "", size=(700, 600), kwargs...)
    fig = Figure(; size)
    ax  = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title)
    m   = plot_field!(ax, B, v; kwargs...)
    Colorbar(fig[1, 2], m; label)
    return fig
end

function PFEMlasm.plot_fields(B::PFEMlasm.Body, names; title::AbstractString="", size=nothing)
    x   = B.mesh.x[1:B.mesh.nv]
    W   = maximum(first, x) - minimum(first, x)
    H   = maximum(last, x) - minimum(last, x)
    nc  = length(names) ≤ 3 ? length(names) : 2              # panels per row
    nr  = cld(length(names), nc)
    pw  = 620
    ph  = round(Int, clamp(pw * H / max(W, eps()), 200, 700)) + 90
    fig = Figure(; size=something(size, (nc * (pw + 90), nr * ph + 40)))
    isempty(title) || Label(fig[0, 1:2nc], title; fontsize=18, font=:bold)
    for (k, v) ∈ enumerate(names)
        i, j = fldmod1(k, nc)
        ax = Axis(fig[i, 2j - 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title=get_quantities()[v].name)
        m  = plot_field!(ax, B, v)
        Colorbar(fig[i, 2j], m; label=bar_label(v))
    end
    return fig
end

function PFEMlasm.plot_steps(what=[:p, :ϵp]; folder=nothing, show::Bool=true)
    what = Symbol.(collect(what))
    isnothing(folder) || mkpath(folder)
    function after(B, s)
        if haskey(s, :t)                                      # a time step (`run!`)
            t    = "time step $(s.step), t = $(round(s.t; sigdigits=4)) s"
            file = "time_$(lpad(s.step, 4, '0')).png"
        else                                                  # a load step (`load!`)
            t    = s.step == 0 ? "initial state" : "load step $(s.step), g = $(round(s.g; sigdigits=4)) m/s²"
            file = "step_$(lpad(s.step, 2, '0')).png"
        end
        fig = plot_fields(B, what; title=t)
        show && display(fig)
        isnothing(folder) || save(joinpath(folder, file), fig)
        return nothing
    end
    return after
end

end
