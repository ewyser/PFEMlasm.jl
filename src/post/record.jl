export Frame, record_frames, load_frames, animate_frames, plot_frame, video_window

"""
    Frame{T2,M,S}

A discretum's state at one step of a run, what its plots need: written by `record_frames`, read by `load_frames`, drawn like
a discretum (`plot_fields`, `quadrature_field`, `recover`, `animate_frames`). The mesh is the frame's own: a remesh changes
it.

# Fields
- `mesh ::M`: the mesh (`TriMesh`), its nodes where they are then.
- `u ::Vector{SVector{2,T2}}`: each node's displacement [m].
- `τ ::Matrix{S}`: the Kirchhoff stress at the quadrature points (`NQ × elements`) [Pa].
- `J ::Matrix{T2}`: `det F` at the quadrature points.
- `ϵp ::Matrix{T2}`: the equivalent plastic strain at the quadrature points.
- `T ::Vector{T2}`: the temperature [K] at the vertices (zero unless a thermal solve set it). Frames recorded before it
  was a field do not load.
- `pw ::Vector{T2}`: the pore pressure [Pa] at the vertices (zero for a dry body). Frames recorded before it was a
  field do not load.
- `step ::Int`: the step (0: the initial state of a period).
- `t ::T2`: the time reached [s] (a time step, `run!`), else NaN.
- `g ::T2`: the gravity reached [m/s²] (a load step, `load!`), else NaN.

# Constructors
- `Frame(D, s)`: the discretum `D` after step `s`, the `(; step, t)` or `(; step, g)` that `run!`/`load!` pass to `after`.
"""
struct Frame{T2,M,S}
    mesh ::M
    u    ::Vector{SVector{2,T2}}
    τ    ::Matrix{S}
    J    ::Matrix{T2}
    ϵp   ::Matrix{T2}
    T    ::Vector{T2}
    pw   ::Vector{T2}
    step ::Int
    t    ::T2
    g    ::T2
end
function Frame(D::Discretum{T2}, s) where {T2}
    F = as_frame(D)
    return Frame(deepcopy(F.mesh), copy(F.u), copy(F.τ), copy(F.J), copy(F.ϵp), copy(F.T), copy(F.pw), Int(s.step),
                 T2(get(s, :t, NaN)), T2(get(s, :g, NaN)))
end

# the discretum as a frame (its arrays, not copies), what the quantities read (`get_quantities`); a frame as it is
function as_frame(D::Discretum{T2}) where {T2}
    nn, nv = length(D.mesh.x), D.mesh.nv                    # a field the discretum has not: zero, as a frame stores it
    u  = D.mechanical === nothing ? zeros(SVector{2,T2}, nn) : D.mechanical.u
    T  = D.thermal === nothing ? zeros(T2, nv) : D.thermal.T
    pw = D.hydraulic === nothing ? zeros(T2, nv) : D.hydraulic.pw
    return Frame(D.mesh, u, D.state.τ, D.state.J, D.state.ϵp, T, pw, 0, T2(D.progress.t), T2(D.progress.gravity))
end
function as_frame(F::Frame)
    return F
end

"""
    record_frames(file; every=0, until=Inf) -> Function

What a `Problem`'s `after` (`Problem(D; after)`) is to record the run into `file` (JLD2, written anew), one `Frame` per
call: every load step, and of the time steps the first at or past each multiple of `every` seconds (0: every one) and
the last (`t ≥ until`), so that a video's frames are about evenly spaced in time although the steps are not (they are
not exactly: a frame's time is its step's, up to one step past the mark). A period in time's initial state, the same as
the equilibrium's last, is not recorded twice. Read it back with `load_frames`; make a video with `animate_frames`.

# Examples
```julia
D   = case_discretum(slump_case())                      # its periods: an equilibrium, then 5 s dynamic
rec = record_frames("run/frames.jld2"; every=0.1, until=5.0)
solve!(Problem(D; after=rec))
```
"""
function record_frames(file::AbstractString; every::Real=0, until::Real=Inf)
    isempty(dirname(file)) || mkpath(dirname(file))
    isfile(file) && rm(file)
    n    = Ref(0)
    next = Ref(0.0)
    function after(D, s)
        s.step == 0 && haskey(s, :t) && (next[] = s.t + every)   # a period's start: the next frame one interval on
        s.step == 0 && n[] > 0 && return nothing             # and its state the last period's last frame, already
        if haskey(s, :t)                                     # (until 2026-11-18 recorded again for a load period)
            last = s.t ≥ until - 1.0e-9 * max(abs(until), 1)
            if every > 0 && !last && s.step > 0
                s.t ≥ next[] - 1.0e-9 * every || return nothing
            end
            every > 0 && s.step > 0 && (next[] = (floor(s.t / every + 1.0e-9) + 1) * every)
        end
        n[] += 1
        jldopen(file, "a+") do f
            f["frames/$(lpad(n[], 5, '0'))"] = Frame(D, s)
        end
        return nothing
    end
    return after
end

"""
    load_frames(file) -> Vector{Frame}

The frames `record_frames` wrote into `file`, in order.
"""
function load_frames(file::AbstractString)
    return jldopen(file, "r") do f
        g = f["frames"]
        [g[k] for k ∈ sort(collect(keys(g)))]
    end
end

"""
    animate_frames(file; what=[:p, :ϵp], out=<file>.mp4, framerate=10, size, limits, ranges, logscale=[], raw=[], mean=[], edges=true) -> String

A video of the frames `record_frames` wrote into `file`: the quantities `what` (`get_quantities`) side by side on the
frame's mesh, as `plot_fields` draws them, each with one colour range over all frames (so that a colour means the same
throughout; symmetric about zero for a signed quantity; `ranges` sets some, by quantity, in its shown unit; for one in
`logscale`, a log colour scale, by default the three decades below its largest value, lower values in its lowest
colour; for one in `raw`, drawn per element, not smoothed, and for one in `mean`, one colour per element: `plot_fields`) and the axes fixed to `limits` (`(x0, x1, z0, z1)` [m]; by
default the extent of all frames with a 3% margin), titled with the
step and the gravity or the time. The format follows `out`'s extension (`.mp4`, `.gif`, … what Makie's `record`
writes). Returns `out`. Needs a Makie backend loaded (`using CairoMakie` or `GLMakie`).
"""
function animate_frames end

"""
    plot_frame(file, k; what=[:p, :ϵp]) -> Figure

Frame `k` of a recorded run (`record_frames`) drawn as `plot_fields` draws a discretum. Needs a Makie backend loaded.
"""
function plot_frame end

"""
    video_window(file; what=[:p, :ϵp], framerate=10, show=true, logscale=[], raw=[], mean=[], edges=true) -> Figure

A window to make the video of a recorded run (`record_frames`'s `file`), drawing what the video will show: the frame
(a slider, ◀ ▶, Play), the quantities (a checkbox each, `get_quantities`), each one's colour range (typed in its shown
unit, or over all frames), scale (linear, or log: `logscale` at the start) and drawing (a menu: smoothed across elements;
per element, each element's own fit, `raw` at the start; element mean, one colour per element, `mean` at the start: both
keep a jump such as a shear band's pressure), the elements' edges (on or
off for all panels: `edges` at the start), the extent (drawn on the plot: drag a box to zoom in, scroll to zoom, right-drag to pan,
the panels together; or typed; **Fit all frames**), and **Save video** (`mp4` or `gif`, the frame rate): `animate_frames`
with these, into `video.<format>` beside `file`. Needs an interactive Makie backend (`using GLMakie`); with
`show=false` the figure is only built (to save a picture of it, any backend).

# Examples
```julia
using PFEMlasm, GLMakie
video_window("run/frames.jld2")
```
"""
function video_window end
