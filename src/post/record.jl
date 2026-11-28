export Frame, record_frames, monitor, load_frames, animate_frames, plot_frame, video_window, available_quantities

"""
    Frame{T2,M,ST,U}

A snapshot of a discretum at one step of a run, with what its plots need. `record_frames` writes frames,
`load_frames` reads them back. A frame is the discretum without its properties, particles, continuum and settings,
made of the same types, so the quantities and the plots read it as they read a discretum (`F.state.τ`,
`F.unknowns.T`), and a new field needs no change here. The mesh is the frame's own, since a remesh changes it.

Of the discretum's progress, a frame keeps only `t`, `gravity` and `factor`, as plain numbers (a stated choice): the
plots read nothing else, and without the conditions (they follow from the case or the script) a frame holds no
closure. `load_frames` refuses files of an older layout; frames are scratch output, remade by a rerun.

# Fields
- `mesh ::M`: the mesh (`TriMesh`), its nodes where they were at that step.
- `state ::State{T2,ST}`: the history at the quadrature points (`ϵ`, `τ`, `ϵp`, `J`).
- `unknowns ::U`: a copy of `D.unknowns`, whole, velocity and mixed pressure included (a stated choice, the simplest:
  one shape, and smaller than the state at the points).
- `t ::Float64`: the time reached [s] (`D.progress.t`).
- `gravity ::Float64`: the gravity reached [m/s²] (`D.progress.load.gravity`).
- `factor ::Float64`: the load factor of the forces and held displacements reached (`D.progress.load.factor`).
- `step ::StepReached`: the step, a `LoadStepReached` or a `TimeStepReached` with its number (0: a period's
  initial state).

# Constructors
- `Frame(D, s)`: a copy of the discretum `D` after the step `s` (what `load!` and `run!` pass to `after`).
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

Returns an `after` for `solve!` (`solve!(D, S; after)`) that records the run into `file` (JLD2, written anew), one
`Frame` per step kept. It keeps every load step and, of the time steps, the first at or past each multiple of `every`
seconds (0: every step) and the last (`t ≥ until`). A video's frames are then about evenly spaced in time although the
steps are not; a frame's time is its step's, up to one step past the mark. A period's initial state, the previous
period's last, is not recorded again. Read the file back with `load_frames`, make a video with `animate_frames`.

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
        t = D.progress.t
        s.step == 0 && s isa TimeStepReached && (next[] = t + every)   # a period's start: the next frame one interval on
        s.step == 0 && n[] > 0 && return nothing             # its initial state is the last period's last frame
        if s isa TimeStepReached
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

The displacements at some points over a run's steps in time, filled as the run goes. `monitor(points)` makes one, to
pass to `solve!` as `after`.

# Fields
- `points ::Vector{SVector{2,Float64}}`: the points given, each followed by the vertex nearest it at the first step.
- `at ::Vector{SVector{2,Float64}}`: each followed vertex's position at the last step, to find it again after a remesh
  (as the vertex nearest it then).
- `t ::Vector{Float64}`: the times recorded [s] (`D.progress.t`).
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

Returns an `after` for `solve!` that records, at each step in time (`TimeStepReached`, the initial state included),
the displacement of the vertex nearest each of `points`. After a remesh, the vertex is found again as the one nearest
where it was. A body without displacement is refused at its first step.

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
- `ArgumentError`: a file whose frames are not this version's `Frame`s (recorded before 2026-11-20, or by another
  version, which JLD2 rebuilds as other types): rerun the case.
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

Makes a video of the frames `record_frames` wrote into `file` and returns `out`. Each frame shows the quantities
`what` (`get_quantities`) side by side, as `plot_fields` draws them, titled with the step and the gravity or the time.
The format follows `out`'s extension (`.mp4`, `.gif`, or another that Makie's `record` writes). Needs a Makie backend
loaded (`using CairoMakie` or `GLMakie`).

Each quantity has one colour range over all frames, so that a colour means the same throughout; `ranges` sets some, by
quantity, in its shown unit. On a log scale the default range is the three decades below the largest value.
`logscale`, `raw`, `mean` and `edges` are as in `plot_fields`. The axes are fixed to `limits` (`(x0, x1, z0, z1)`
[m]), by default the extent of all frames with a 3% margin.
"""
function animate_frames end

"""
    plot_frame(file, k; what=[:p, :ϵp]) -> Figure

Draws frame `k` of a recorded run (`record_frames`) as `plot_fields` draws a discretum. Needs a Makie backend loaded.
"""
function plot_frame end

"""
    video_window(file; what=[:p, :ϵp], framerate=10, show=true, logscale=[], raw=[], mean=[], edges=true) -> Figure

Opens a window to make the video of a recorded run (`record_frames`'s `file`), drawing what the video will show. The
keywords set its controls at the start:
- the frame: a slider, ◀ ▶ and Play;
- the quantities shown, a checkbox each;
- each quantity's colour range (typed in its shown unit, or over all frames), scale (linear or log) and drawing
  (smoothed, per element or element mean, as in `plot_fields`);
- the elements' edges, on or off for all panels;
- the extent: drag a box to zoom in, scroll to zoom, right-drag to pan, or type it; **Fit all frames** resets it;
- **Save video** (`mp4` or `gif`, the frame rate): `animate_frames` with these settings, into `video.<format>` beside
  `file`.

Needs an interactive Makie backend (`using GLMakie`). With `show=false` the figure is only built, to save a picture of
it with any backend.

# Examples
```julia
using PFEMlasm, GLMakie
video_window("run/frames.jld2")
```
"""
function video_window end
