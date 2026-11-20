export Frame, record_frames, monitor, Monitor, load_frames, animate_frames, plot_frame, video_window, available_quantities

"""
    Frame{T2,M,ST,U}

A snapshot of a discretum's solution at one step of a run, what its plots need: written by `record_frames`, read by
`load_frames`, drawn as a discretum is (`plot_fields`, `quadrature_field`, `recover`, `animate_frames`). The discretum
without its properties, particles, continuum or settings, made of its own types: a field is added once, and the
quantities read a frame as they read a discretum (`F.state.τ`, `F.unknowns.T.T`), only those of the fields the body
has (`available_quantities`). The mesh is the frame's own: a remesh changes it. `load_frames` refuses files of an
older layout (frames are scratch output, remade by a rerun).

# Fields
- `mesh ::M`: the mesh (`TriMesh`), its nodes where they are then.
- `state ::State{T2,ST}`: the history at the quadrature points (`ϵ`, `τ`, `ϵp`, `J`).
- `unknowns ::U`: the unknowns of the body's fields, by name (`D.unknowns`'s, whole: the velocity and the mixed
  pressure with the displacement, a stated choice, the simplest: one shape; smaller than the state at the points).
- `t ::Float64`: the time the body had reached [s] (`D.progress.t`).
- `gravity ::Float64`: the gravity reached [m/s²] (`D.progress.load.gravity`).
- `factor ::Float64`: the factor of the groups' forces and held displacements reached (`D.progress.load.factor`).
  Of the discretum's progress only these three, plain numbers (a stated choice: what the plots read; no conditions,
  which follow from the case or the script, so a frame holds no closure and depends on no condition's layout).
- `step ::StepReached`: the step (`LoadStepReached` or `TimeStepReached`, its number; 0 the initial state of a period).

# Constructors
- `Frame(D, s)`: the discretum `D` after the step `s`, the one `load!`/`run!` pass to `after`.
"""
struct Frame{T2,M,ST,U}
    mesh     ::M
    state    ::State{T2,ST}
    unknowns ::U
    t        ::Float64
    gravity  ::Float64
    factor   ::Float64
    step     ::StepReached
end
function Frame(D::Discretum{T2}, s::StepReached) where {T2}
    return Frame(deepcopy(D.mesh), deepcopy(D.state), deepcopy(D.unknowns), D.progress.t,
                 D.progress.load.gravity, D.progress.load.factor, s)
end

"""
    record_frames(file; every=0, until=Inf) -> Function

What `solve!`'s `after` (`solve!(D, S; after)`) is to record the run into `file` (JLD2, written anew), one `Frame` per
call: every load step, and of the time steps the first at or past each multiple of `every` seconds (0: every one) and
the last (`t ≥ until`), so that a video's frames are about evenly spaced in time although the steps are not (they are
not exactly: a frame's time is its step's, up to one step past the mark). A period in time's initial state, the same as
the equilibrium's last, is not recorded twice. Read it back with `load_frames`; make a video with `animate_frames`.

# Examples
```julia
case = slump_case()                                     # its periods: an equilibrium, then 5 s dynamic
D   = case_discretum(case)
rec = record_frames("run/frames.jld2"; every=0.1, until=5.0)
solve!(D, case_sequence(case, D); after=rec)
```
"""
function record_frames(file::AbstractString; every::Real=0, until::Real=Inf)
    isempty(dirname(file)) || mkpath(dirname(file))
    isfile(file) && rm(file)
    n    = Ref(0)
    next = Ref(0.0)
    function after(D, s)
        t = D.progress.t                                     # the time reached
        s.step == 0 && s isa TimeStepReached && (next[] = t + every)   # a period's start: the next frame one interval on
        s.step == 0 && n[] > 0 && return nothing             # and its state the last period's last frame, already
        if s isa TimeStepReached                             # (until 2026-11-18 recorded again for a load period)
            last = t ≥ until - 1.0e-9 * max(abs(until), 1)
            if every > 0 && !last && s.step > 0
                t ≥ next[] - 1.0e-9 * every || return nothing
            end
            every > 0 && s.step > 0 && (next[] = (floor(t / every + 1.0e-9) + 1) * every)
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
    Monitor

The displacements followed at some points over a run's steps in time: what `monitor(points)` gives as `after`, filled
as the run goes (`solve!`).

# Fields
- `points ::Vector{SVector{2,Float64}}`: where each is followed from: its nearest vertex at the first step.
- `at ::Vector{SVector{2,Float64}}`: each followed vertex's position at the last step, to find it again after a remesh
  (its nearest vertex then).
- `t ::Vector{Float64}`: the times recorded [s] (the discretum's, `D.progress.t`).
- `u ::Vector{Vector{SVector{2,Float64}}}`: per point, its vertex's displacement [m] at each of those times.
"""
struct Monitor
    points ::Vector{SVector{2,Float64}}
    at     ::Vector{SVector{2,Float64}}
    t      ::Vector{Float64}
    u      ::Vector{Vector{SVector{2,Float64}}}
end

"""
    monitor(points) -> Monitor

An `after` for `solve!` that follows the displacement of the vertex nearest each of `points` at each step in time
(`TimeStepReached`, the initial state included), found again after a remesh as the vertex nearest where it was: a
ready-made `after`, as `record_frames`. A body without the displacement is refused at its first step.

# Examples
```julia
m = monitor([SVector(0.0, 2.0)])
solve!(D, S; after=m)
m.t, m.u[1]                                 # the top's displacement in time
```
"""
function monitor(points)
    p = [SVector{2,Float64}(x) for x ∈ points]
    return Monitor(p, copy(p), Float64[], [SVector{2,Float64}[] for _ ∈ p])
end
function (m::Monitor)(D, s)
    s isa TimeStepReached || return nothing
    has_field(D, :u) || throw(ArgumentError("monitor: the body has no displacement"))
    x = D.mesh.x
    push!(m.t, D.progress.t)
    for k ∈ eachindex(m.at)
        i = argmin([sum(abs2, x[j] - m.at[k]) for j ∈ 1:D.mesh.nv])
        push!(m.u[k], D.unknowns.u.u[i])
        m.at[k] = x[i]
    end
    return nothing
end

"""
    load_frames(file) -> Vector{Frame}

The frames `record_frames` wrote into `file`, in order.

# Throws
- `ArgumentError`: a file whose frames are not `Frame`s (recorded before 2026-11-20, or by another version: JLD2 then
  rebuilds them as other types): rerun the case.
"""
function load_frames(file::AbstractString)
    frames = jldopen(file, "r") do f
        g = f["frames"]
        [g[k] for k ∈ sort(collect(keys(g)))]
    end
    all(F -> F isa Frame, frames) ||
        throw(ArgumentError("load_frames: the frames in $file are not this version's Frame (recorded before " *
                            "2026-11-20, or by another version): rerun to record them again"))
    return frames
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
