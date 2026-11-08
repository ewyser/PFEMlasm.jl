module PFEMlasmMakieExt

using PFEMlasm, Makie

function PFEMlasm.plot_field!(ax, B::Union{PFEMlasm.Body,PFEMlasm.Frame}, v; smooth::Bool=true, edges::Bool=true, kwargs...)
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

function PFEMlasm.plot_field(B::Union{PFEMlasm.Body,PFEMlasm.Frame}, v; title=v isa Symbol ? get_quantities()[v].name : "",
                             label=v isa Symbol ? bar_label(v) : "", size=(700, 600), kwargs...)
    fig = Figure(; size)
    ax  = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title)
    m   = plot_field!(ax, B, v; kwargs...)
    Colorbar(fig[1, 2], m; label)
    return fig
end

function PFEMlasm.plot_fields(B::Union{PFEMlasm.Body,PFEMlasm.Frame}, names; title::AbstractString="", size=nothing,
                              ranges=Dict{Symbol,Any}(), limits=nothing)
    x0, x1, z0, z1 = something(limits, extent(B))
    W, H = x1 - x0, z1 - z0
    nc  = length(names) ≤ 3 ? length(names) : 2              # panels per row
    nr  = cld(length(names), nc)
    pw  = 620
    ph  = round(Int, clamp(pw * H / max(W, eps()), 200, 700)) + 90
    fig = Figure(; size=something(size, (nc * (pw + 90), nr * ph + 40)))
    return draw_fields!(fig, B, names; title, ranges, limits)
end

# the extent of a body's or a frame's vertices: (x0, x1, z0, z1)
function extent(B)
    x = B.mesh.x[1:B.mesh.nv]
    return (minimum(first, x), maximum(first, x), minimum(last, x), maximum(last, x))
end
# a frame's title: its load step and gravity, or its time
function frame_title(F::PFEMlasm.Frame)
    isnan(F.t) || return "t = $(round(F.t; digits=3)) s"
    return F.step == 0 ? "initial state" : "load step $(F.step), g = $(round(F.g; sigdigits=4)) m/s²"
end

function PFEMlasm.plot_frame(file::AbstractString, k::Integer; what=[:p, :ϵp])
    F = load_frames(file)[k]
    return plot_fields(F, Symbol.(collect(what)); title=frame_title(F))
end

function PFEMlasm.animate_frames(file::AbstractString; what=[:p, :ϵp], out=replace(file, r"\.jld2$" => "") * ".mp4",
                                 framerate::Integer=10, size=nothing, limits=nothing)
    frames = load_frames(file)
    isempty(frames) && throw(ArgumentError("animate_frames: no frame in $file"))
    what   = Symbol.(collect(what))
    ranges = Dict{Symbol,Any}()                              # one colour range per quantity over all frames
    for v ∈ what
        Q = get_quantities()[v]
        lo, hi = extrema(reduce(vcat, [vec(Q.data(F)) for F ∈ frames])) .* Q.scale
        m = max(abs(lo), abs(hi), eps())
        ranges[v] = Q.centred ? (-m, m) : (lo, hi == lo ? lo + eps(abs(lo) + 1) : hi)
    end
    if isnothing(limits)                                     # the axes over all frames, with a margin
        es     = extent.(frames)
        x0, x1 = minimum(e -> e[1], es), maximum(e -> e[2], es)
        z0, z1 = minimum(e -> e[3], es), maximum(e -> e[4], es)
        d      = 0.03 * max(x1 - x0, z1 - z0)
        limits = (x0 - d, x1 + d, z0 - d, z1 + d)
    end
    f1     = plot_fields(frames[1], what; ranges, limits, size)
    fig    = Figure(; size=Makie.size(f1.scene))              # each frame redrawn into one figure of that size
    record(fig, out, eachindex(frames); framerate) do k
        empty!(fig)
        draw_fields!(fig, frames[k], what; title=frame_title(frames[k]), ranges, limits)
    end
    return out
end

# plot_fields' panels drawn into a figure
function draw_fields!(fig, B, names; title="", ranges=Dict{Symbol,Any}(), limits=nothing)
    nc = length(names) ≤ 3 ? length(names) : 2              # panels per row
    isempty(title) || Label(fig[0, 1:2nc], title; fontsize=18, font=:bold)
    for (k, v) ∈ enumerate(names)
        i, j = fldmod1(k, nc)
        ax = Axis(fig[i, 2j - 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title=get_quantities()[v].name)
        m  = haskey(ranges, v) ? plot_field!(ax, B, v; colorrange=ranges[v]) : plot_field!(ax, B, v)
        isnothing(limits) || limits!(ax, limits...)
        Colorbar(fig[i, 2j], m; label=bar_label(v))
    end
    return fig
end

end
