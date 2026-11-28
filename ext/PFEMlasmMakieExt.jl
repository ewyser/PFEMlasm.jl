module PFEMlasmMakieExt

using PFEMlasm, Makie
using PFEMlasm: field_triangles, quadrature_field, recover   # not exported

function PFEMlasm.plot_field!(ax, D::Union{PFEMlasm.Discretum,PFEMlasm.Frame}, v; smooth::Bool=true, mean::Bool=false, edges::Bool=true,
                             log::Bool=false, kwargs...)
    if v isa Symbol                                          # a quantity: shown in its unit, with its colour map
        Q = get_quantities()[v]
        q = quadrature_field(D, v) .* Q.scale
        m = max(maximum(abs, q), eps())
        kwargs = Q.centred && !log ? (; colormap=Q.colormap, colorrange=(-m, m), kwargs...) : (; colormap=Q.colormap, kwargs...)
    else
        q = v
    end
    pts, faces, c  = field_triangles(D.mesh, recover(D, q; smooth, mean))
    if log                                                   # a log scale: the values below its range's lower bound
        lo = haskey(kwargs, :colorrange) ? kwargs.colorrange[1] : log_range(maximum(c))[1]   # (zero, negative) get
        kwargs = (; colorrange=(lo, max(maximum(c), 10lo)), kwargs..., colorscale=log10)    # its lowest colour
        c = max.(c, lo)
    end
    m              = mesh!(ax, Point2f.(pts), faces; color=c, shading=NoShading, kwargs...)
    if edges                                                 # each element's outline through its edge nodes
        seg  = Point2f[]
        for e ∈ axes(D.mesh.e2n, 2)
            x6 = PFEMlasm.element_points(D.mesh, e)
            for (a, b) ∈ ((1, 4), (4, 2), (2, 5), (5, 3), (3, 6), (6, 1))
                push!(seg, Point2f(x6[a]), Point2f(x6[b]))
            end
        end
        linesegments!(ax, seg; color=(:white, 0.5), linewidth=0.4)
    end
    return m
end

# a log scale's default range: the three decades below the largest value
function log_range(hi)
    hi = hi > 0 ? Float64(hi) : 1.0
    return (1.0e-3 * hi, hi)
end
# a quantity's colour bar label, "name [unit]"
function bar_label(v::Symbol)
    Q = get_quantities()[v]
    return "$(Q.name) [$(Q.unit)]"
end

function PFEMlasm.plot_field(D::Union{PFEMlasm.Discretum,PFEMlasm.Frame}, v; title=v isa Symbol ? get_quantities()[v].name : "",
                             label=v isa Symbol ? bar_label(v) : "", size=(700, 600), kwargs...)
    fig = Figure(; size)
    ax  = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title)
    m   = plot_field!(ax, D, v; kwargs...)
    Colorbar(fig[1, 2], m; label)
    return fig
end

function PFEMlasm.plot_fields(D::Union{PFEMlasm.Discretum,PFEMlasm.Frame}, names; title::AbstractString="", size=nothing,
                              ranges=Dict{Symbol,Any}(), limits=nothing, logscale=Symbol[], raw=Symbol[],
                              mean=Symbol[], edges::Bool=true)
    x0, x1, z0, z1 = something(limits, extent(D))
    W, H = x1 - x0, z1 - z0
    nc  = length(names) ≤ 3 ? length(names) : 2              # panels per row
    nr  = cld(length(names), nc)
    pw  = 620
    ph  = round(Int, clamp(pw * H / max(W, eps()), 200, 700)) + 90
    fig = Figure(; size=something(size, (nc * (pw + 90), nr * ph + 40)))
    return draw_fields!(fig, D, names; title, ranges, limits, logscale, raw, mean, edges)
end

# the extent of a discretum's or a frame's vertices: (x0, x1, z0, z1)
function extent(D)
    x = D.mesh.x[1:D.mesh.nv]
    return (minimum(first, x), maximum(first, x), minimum(last, x), maximum(last, x))
end
# a frame's title, by the kind of step it was recorded at: its time, or its load step and gravity
function frame_title(F::PFEMlasm.Frame)
    return frame_title(F.step, F)
end
function frame_title(::PFEMlasm.TimeStepReached, F)
    return "t = $(round(F.t; digits=3)) s"
end
function frame_title(s::PFEMlasm.LoadStepReached, F)
    return s.step == 0 ? "initial state" : "load step $(s.step), g = $(round(F.gravity; sigdigits=4)) m/s²"
end

function PFEMlasm.plot_frame(file::AbstractString, k::Integer; what=[:p, :ϵp])
    F = load_frames(file)[k]
    return plot_fields(F, PFEMlasm.shown_quantities(F, what, "plot_frame"); title=frame_title(F))
end

function PFEMlasm.animate_frames(file::AbstractString; what=[:p, :ϵp], out=replace(file, r"\.jld2$" => "") * ".mp4",
                                 framerate::Integer=10, size=nothing, limits=nothing, ranges=Dict{Symbol,Any}(),
                                 logscale=Symbol[], raw=Symbol[], mean=Symbol[], edges::Bool=true)
    frames = load_frames(file)
    isempty(frames) && throw(ArgumentError("animate_frames: no frame in $file"))
    what   = PFEMlasm.shown_quantities(frames[1], what, "animate_frames")
    logscale = Symbol.(collect(logscale))
    raw    = Symbol.(collect(raw))
    mean   = Symbol.(collect(mean))
    ranges = Dict{Symbol,Any}(v => get(ranges, v, auto_range(frames, v; log=v ∈ logscale)) for v ∈ what)
    limits = something(limits, frames_extent(frames))
    f1     = plot_fields(frames[1], what; ranges, limits, size, logscale, raw, mean, edges)
    fig    = Figure(; size=Makie.size(f1.scene))              # each frame redrawn into one figure of that size
    record(fig, out, eachindex(frames); framerate) do k
        empty!(fig)
        draw_fields!(fig, frames[k], what; title=frame_title(frames[k]), ranges, limits, logscale, raw, mean, edges)
    end
    return out
end

# a quantity's colour range over all frames, in its shown unit (symmetric about zero for a signed one; on a log scale
# the three decades below the largest value)
function auto_range(frames, v::Symbol; log::Bool=false)
    Q = get_quantities()[v]
    lo, hi = extrema(reduce(vcat, [vec(Q.data(F)) for F ∈ frames])) .* Q.scale
    log && return log_range(hi)
    m = max(abs(lo), abs(hi), eps())
    return Q.centred ? (-m, m) : (lo, hi == lo ? lo + eps(abs(lo) + 1) : hi)
end
# the extent of all frames, with a 3% margin: (x0, x1, z0, z1)
function frames_extent(frames)
    es     = extent.(frames)
    x0, x1 = minimum(e -> e[1], es), maximum(e -> e[2], es)
    z0, z1 = minimum(e -> e[3], es), maximum(e -> e[4], es)
    d      = 0.03 * max(x1 - x0, z1 - z0)
    return (x0 - d, x1 + d, z0 - d, z1 + d)
end

# plot_fields' panels drawn into a figure
function draw_fields!(fig, D, names; title="", ranges=Dict{Symbol,Any}(), limits=nothing, logscale=Symbol[], raw=Symbol[],
                      mean=Symbol[], edges::Bool=true)
    nc = length(names) ≤ 3 ? length(names) : 2              # panels per row
    isempty(title) || Label(fig[0, 1:2nc], title; fontsize=18, font=:bold)
    for (k, v) ∈ enumerate(names)
        i, j = fldmod1(k, nc)
        ax = Axis(fig[i, 2j - 1]; aspect=DataAspect(), xlabel="x [m]", ylabel="z [m]", title=get_quantities()[v].name)
        log, smooth, avg = v ∈ logscale, v ∉ raw, v ∈ mean
        m  = haskey(ranges, v) ? plot_field!(ax, D, v; colorrange=ranges[v], log, smooth, mean=avg, edges) :
                                plot_field!(ax, D, v; log, smooth, mean=avg, edges)
        isnothing(limits) || limits!(ax, limits...)
        Colorbar(fig[i, 2j], m; label=bar_label(v))
    end
    return fig
end


# ---- the video window: a recorded run's frames, the fields, their colour ranges and the extent edited, then saved

function PFEMlasm.video_window(file::AbstractString; what=[:p, :ϵp], framerate::Integer=10, show::Bool=true,
                               logscale=Symbol[], raw=Symbol[], mean=Symbol[], edges::Bool=true)
    frames = load_frames(file)
    isempty(frames) && throw(ArgumentError("video_window: no frame in $file"))
    n      = length(frames)
    names  = available_quantities(frames[1])                  # those of the fields the body has
    logs   = Set(Symbol.(collect(logscale)))                  # the quantities on a log scale
    raws   = Set(Symbol.(collect(raw)))                       # the quantities drawn per element (not smoothed)
    means  = Set(Symbol.(collect(mean)))                      # the quantities drawn one colour per element
    outline = Ref(edges)                                      # the elements' edges drawn, in every panel
    autos  = Dict((v, l) => auto_range(frames, v; log=l) for v ∈ names, l ∈ (false, true))
    auto(v) = autos[(v, v ∈ logs)]
    ranges = Dict(v => auto(v) for v ∈ names)                 # the colour ranges, by quantity, in its shown unit
    full   = frames_extent(frames)
    sel    = Observable(PFEMlasm.shown_quantities(frames[1], what, "video_window"))   # those shown, in the table's order
    ext    = Observable(full)                                 # the extent (x0, x1, z0, z1) [m]
    fig    = Figure(; size=(1600, 800))                       # fits a laptop's screen
    title  = Label(fig[1, 1], frame_title(frames[1]); fontsize=18, font=:bold, tellwidth=false)
    plots  = fig[2, 1] = GridLayout()
    ctrl   = fig[1:2, 2] = GridLayout(; valign=:top, tellheight=false)
    colsize!(fig.layout, 2, Makie.Fixed(420))
    axs    = Dict{Symbol,Axis}()
    bars   = Dict{Symbol,Colorbar}()
    k      = Observable(1)

    drawing = Ref(0)                                         # the limits set while drawing are not the user's
    function redraw!()                                       # the frame shown, in each panel, at the extent
        F = frames[k[]]
        drawing[] += 1
        for (v, ax) ∈ axs
            empty!(ax)
            plot_field!(ax, F, v; colorrange=ranges[v], log=v ∈ logs, smooth=v ∉ raws, mean=v ∈ means, edges=outline[])
            limits!(ax, ext[]...)
        end
        drawing[] -= 1
        title.text[] = "$(frame_title(F))   (frame $(k[]) of $n)"
        return nothing
    end
    function build!()                                        # the panels, when the quantities shown change
        drawing[] += 1                                       # (linking the axes copies one's default limits)
        foreach(delete!, values(bars))                       # the bars float beside their panels, outside the grid
        foreach(delete!, copy(contents(plots)))
        trim!(plots)
        empty!(axs); empty!(bars)
        ws = sel[]
        x0, x1, z0, z1 = ext[]
        nc = (x1 - x0) > 1.5 * (z1 - z0) ? 1 : min(max(length(ws), 1), 2)   # a wide extent: one panel per row
        for (i, v) ∈ enumerate(ws)
            r, c = fldmod1(i, nc)
            Q  = get_quantities()[v]
            ax = Axis(plots[r, c]; aspect=DataAspect(), alignmode=Outside(0, 110, 0, 0),   # exactly the extent, room
                      xlabel="x [m]", ylabel="z [m]", title=Q.name)                         # kept right of it for
            beside = lift(a -> Rect2f(a.origin[1] + a.widths[1] + 12, a.origin[2], 16, a.widths[2]), ax.scene.viewport)
            bars[v] = Colorbar(fig; bbox=beside, limits=ranges[v], colormap=Q.colormap, label=bar_label(v),   # its bar
                               scale=v ∈ logs ? log10 : identity)
            axs[v] = ax
            on(ax.targetlimits) do rect                      # zoomed, panned or boxed: the extent follows
                drawing[] > 0 && return
                o, w = rect.origin, rect.widths
                ext.val = (o[1], o[1] + w[1], o[2], o[2] + w[2])
                extlabel.text[] = extent_text(ext.val)
            end
        end
        length(axs) > 1 && linkaxes!(values(axs)...)
        redraw!()
        drawing[] -= 1
        extlabel.text[] = extent_text(ext[])
        return nothing
    end

    # frame: slider, step and play
    Label(ctrl[1, 1:3], "Frame"; font=:bold, halign=:left)
    slider = Slider(ctrl[2, 1:3]; range=1:n, startvalue=1)
    prev, play, next = Button(ctrl[3, 1]; label="◀"), Button(ctrl[3, 2]; label="Play"), Button(ctrl[3, 3]; label="▶")
    playing = Ref(false)
    on(slider.value) do j
        k[] = j
        redraw!()
    end
    on(_ -> set_close_to!(slider, max(k[] - 1, 1)), prev.clicks)
    on(_ -> set_close_to!(slider, min(k[] + 1, n)), next.clicks)
    on(play.clicks) do _
        playing[] = !playing[]
        play.label[] = playing[] ? "Pause" : "Play"
        playing[] && @async while playing[] && (!show || events(fig).window_open[])
            set_close_to!(slider, k[] % n + 1)
            sleep(1 / framerate)
        end
    end

    # quantities: one checkbox each
    Label(ctrl[4, 1:3], "Fields"; font=:bold, halign=:left)
    fields = ctrl[5, 1:3] = GridLayout()
    toggles = map(enumerate(names)) do (i, v)
        r, c = fldmod1(i, 2)
        t = Toggle(fields[r, 2c - 1]; active=v ∈ sel[])
        Label(fields[r, 2c], get_quantities()[v].name; halign=:left, tellwidth=false)
        t
    end
    for t ∈ toggles
        on(t.active) do _
            sel[] = [v for (v, t) ∈ zip(names, toggles) if t.active[]]
            build!()
        end
    end

    # colour ranges: the quantity picked, its min and max typed (shown units), or all frames'
    Label(ctrl[6, 1:3], "Colour range"; font=:bold, halign=:left)
    menu = Menu(ctrl[7, 1:3]; options=[(get_quantities()[v].name, v) for v ∈ names], default=get_quantities()[first(sel[])].name)
    lo   = Textbox(ctrl[8, 1]; placeholder="min", validator=Float64, width=100)
    hi   = Textbox(ctrl[8, 2]; placeholder="max", validator=Float64, width=100)
    reset = Button(ctrl[8, 3]; label="all frames")
    scalebox = ctrl[9, 1:3] = GridLayout()
    Label(scalebox[1, 1], "log scale"; halign=:left)
    logtoggle = Toggle(scalebox[1, 2]; active=first(sel[]) ∈ logs)
    Label(scalebox[1, 3], "(values below the range's minimum: its lowest colour)"; halign=:left, fontsize=11, color=:gray40,
          tellwidth=false)
    drawings = ["smoothed", "per element", "element mean"]
    drawn(v) = v ∈ means ? 3 : v ∈ raws ? 2 : 1            # the quantity's drawing, by its index in `drawings`
    Label(scalebox[2, 1], "drawing"; halign=:left)
    drawmenu = Menu(scalebox[2, 2:3]; options=drawings, default=drawings[drawn(first(sel[]))], width=160, halign=:left)
    Label(scalebox[3, 2:3], "smoothed: averaged at the nodes · per element: each element's fit, not averaged · " *
          "element mean: one colour per element (keeps a band's jump, no overshoot)"; halign=:left, fontsize=11,
          color=:gray40, tellwidth=false, word_wrap=true)
    Label(scalebox[4, 1], "element edges"; halign=:left)
    edgetoggle = Toggle(scalebox[4, 2]; active=edges)
    Label(scalebox[4, 3], "(all panels; off shows narrow features, e.g. shear bands, on a fine mesh)"; halign=:left,
          fontsize=11, color=:gray40, tellwidth=false, word_wrap=true)
    rangelabel = Label(ctrl[10, 1:3], ""; halign=:left, fontsize=12)
    function show_range!()
        v = menu.selection[]
        a, b = ranges[v]
        lo.placeholder[] = "min $(round(a; sigdigits=4))"     # the bounds in force, shown in the empty boxes
        hi.placeholder[] = "max $(round(b; sigdigits=4))"
        rangelabel.text[] = "$(round(a; sigdigits=4)) … $(round(b; sigdigits=4)) $(get_quantities()[v].unit)" *
                            (ranges[v] == auto(v) ? " (all frames)" : "") * (v ∈ logs ? ", log scale" : "") *
                            (drawn(v) == 1 ? "" : ", " * drawings[drawn(v)])
        logtoggle.active[] == (v ∈ logs) || (logtoggle.active[] = v ∈ logs)
        drawmenu.i_selected[] == drawn(v) || (drawmenu.i_selected[] = drawn(v))
    end
    function set_range!(r)
        v = menu.selection[]
        if !(r[1] < r[2])                                    # an inverted range: the bar refuses it, nothing redrew
            rangelabel.text[] = "min must be below max (now $(round(r[1]; sigdigits=4)) … $(round(r[2]; sigdigits=4))): " *
                                "change the other bound first."
            return
        end
        if v ∈ logs && !(0 < r[1])
            rangelabel.text[] = "A log scale needs 0 < min < max."
            return
        end
        ranges[v] = r
        haskey(bars, v) && (bars[v].limits[] = r)
        show_range!(); redraw!()
    end
    on(_ -> show_range!(), menu.selection)
    on(x -> set_range!((parse(Float64, x), ranges[menu.selection[]][2])), lo.stored_string)
    on(x -> set_range!((ranges[menu.selection[]][1], parse(Float64, x))), hi.stored_string)
    on(_ -> set_range!(auto(menu.selection[])), reset.clicks)
    on(logtoggle.active) do on                               # the quantity picked: log or linear, its range all frames'
        v = menu.selection[]
        on == (v ∈ logs) && return
        on ? push!(logs, v) : delete!(logs, v)
        ranges[v] = auto(v)
        build!(); show_range!()
    end
    on(edgetoggle.active) do on
        outline[] = on
        redraw!()
    end
    on(drawmenu.i_selected) do i                             # the quantity picked: how it is drawn
        v = menu.selection[]
        (isnothing(i) || i == drawn(v)) && return
        delete!(raws, v); delete!(means, v)
        i == 2 && push!(raws, v)
        i == 3 && push!(means, v)
        show_range!(); redraw!()
    end

    # extent: drawn on the plot, or typed
    Label(ctrl[11, 1:3], "Extent"; font=:bold, halign=:left)
    extlabel = Label(ctrl[12, 1:3], extent_text(ext[]); halign=:left, fontsize=12)
    Label(ctrl[13, 1:3], "drag a box: zoom · scroll: zoom · right drag: pan"; halign=:left, fontsize=11, color=:gray40)
    box  = ctrl[14, 1:3] = GridLayout()
    typed = [Textbox(box[1, i]; placeholder=p, validator=Float64, width=78) for (i, p) ∈ enumerate(("x₀", "x₁", "z₀", "z₁"))]
    for (i, t) ∈ enumerate(typed)
        on(t.stored_string) do x
            e = collect(ext[]); e[i] = parse(Float64, x)
            e[1] < e[2] && e[3] < e[4] || return
            ext[] = Tuple(e); build!()
        end
    end
    fit = Button(ctrl[15, 1:3]; label="Fit all frames")
    on(fit.clicks) do _
        ext[] = full; build!()
    end

    # the video
    Label(ctrl[16, 1:3], "Video"; font=:bold, halign=:left)
    format = Menu(ctrl[17, 1]; options=["mp4", "gif"], default="mp4")
    fps    = Textbox(ctrl[17, 2]; placeholder="$framerate fps", validator=Int, width=100)
    save   = Button(ctrl[17, 3]; label="Save video")
    status = Label(ctrl[18, 1:3], ""; halign=:left, fontsize=12)
    saving = Ref(false)
    on(save.clicks) do _
        saving[] && return
        isempty(sel[]) && (status.text[] = "Pick a field first."; return)
        out = joinpath(dirname(file), "video.$(format.selection[])")
        status.text[] = "Writing $(basename(out))…"
        r = something(tryparse(Int, something(fps.stored_string[], "")), framerate)
        what, lims, rs, lg, rw = copy(sel[]), ext[], Dict(v => ranges[v] for v ∈ sel[]), collect(logs), collect(raws)
        mn, eg = collect(means), outline[]
        saving[] = true
        @async try                                           # not in the click's callback: GLMakie runs that in its
            animate_frames(file; what, out, framerate=r, limits=lims, ranges=rs, logscale=lg, raw=rw, mean=mn, edges=eg)   # render loop, which an error ends,
            status.text[] = "Saved $(basename(out)) beside the frames"            # closing the window
        catch err
            status.text[] = "Not saved: " * first(sprint(showerror, err), 120)
            @error "video_window: Save video failed" exception = (err, catch_backtrace())
        finally
            saving[] = false
        end
    end

    rowgap!(ctrl, 4)
    rowgap!(fields, 2)
    build!()
    show_range!()
    if show
        GL = Makie.GridLayoutBase
        need = ceil(Int, GL.determinedirsize(ctrl, GL.Row())) + 40     # the controls' height, with the figure's padding
        min_window!(display(fig), 420 + 400, need)
    end
    return fig
end

# keeps a GLMakie window at least (w, h) in size (figure units, which GLMakie's window shares); another backend's
# screen is left as it is
function min_window!(screen, w, h)
    hasfield(typeof(screen), :glscreen) || return screen
    GLFW = parentmodule(typeof(screen)).GLFW
    GLFW.SetWindowSizeLimits(screen.glscreen, round(Int, w), round(Int, h), GLFW.DONT_CARE, GLFW.DONT_CARE)
    return screen
end

function extent_text(e)
    f(x) = round(x; sigdigits=4)
    return "x $(f(e[1])) … $(f(e[2])) m,  z $(f(e[3])) … $(f(e[4])) m"
end

end
