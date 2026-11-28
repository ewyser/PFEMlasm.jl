# Every validation case file (test/case/) run through run_case, coarser than validated, its frames recorded, then drawn:
# each case's comparison (a monitored quantity against its reference, or a profile against its exact solution) and its
# fields on the mesh at three times. The table of what each case shows is `get_validation_cases()`; run.jl runs them,
# plot.jl draws them (test/validation/README.md, "Every case file, coarse").
using PFEMlasm, StaticArrays, LinearAlgebra, DelimitedFiles
using PFEMlasm: case_periods, period_option   # not exported

const ROOT = joinpath(@__DIR__, "..", "..", "case")              # the case files
const REFS = joinpath(@__DIR__, "..")                             # the validation areas, their ref/ folders
const OUT  = joinpath(@__DIR__, "out")                            # git-ignored

const KELVIN = 273.15

# a digitized reference: its numeric rows (comment and header lines skipped), columns as asked
function read_ref(path::AbstractString, cols...)
    rows = Vector{Vector{String}}()
    for line ∈ eachline(joinpath(REFS, path))
        f = split(strip(line), ',')
        isempty(strip(line)) && continue
        startswith(strip(line), "#") && continue
        tryparse(Float64, f[cols[end]]) === nothing && continue
        push!(rows, String.(f))
    end
    return Tuple([parse(Float64, r[c]) for r ∈ rows] for c ∈ cols)
end

# rows of a digitized file whose first column is a label (Tang's Fig 19, Liu's Fig 4)
function read_labelled_ref(path::AbstractString, label::AbstractString)
    x, y = Float64[], Float64[]
    for line ∈ eachline(joinpath(REFS, path))
        f = split(strip(line), ',')
        length(f) == 3 && f[1] == label || continue
        push!(x, parse(Float64, f[2])); push!(y, parse(Float64, f[3]))
    end
    return x, y
end

# a frame's nodal displacement: zero for a rigid body (no `u` among its unknowns)
function displacement(F)
    return haskey(F.unknowns, :u) ? F.unknowns.u.u : zero.(F.mesh.x)
end

# a vertex field (T, pw) at a point of the initial configuration, linear on the corners of the element containing it
function at_point(F, v::AbstractVector, p)
    u = displacement(F)
    X = [F.mesh.x[i] - u[i] for i ∈ 1:F.mesh.nv]
    for e ∈ axes(F.mesh.e2n, 2)
        a, b, c = X[F.mesh.e2n[1, e]], X[F.mesh.e2n[2, e]], X[F.mesh.e2n[3, e]]
        ξ = hcat(b - a, c - a) \ (SVector{2}(p) - a)
        λ = SVector(1 - ξ[1] - ξ[2], ξ[1], ξ[2])
        all(λ .≥ -1.0e-9) && return sum(λ[k] * v[F.mesh.e2n[k, e]] for k ∈ 1:3)
    end
    return NaN
end

# the vertex nearest a point of the initial configuration
function nearest_vertex(F, p)
    u = displacement(F)
    return argmin([norm(F.mesh.x[i] - u[i] - SVector{2}(p)) for i ∈ 1:F.mesh.nv])
end

# the quadrature points' initial heights (each point's position less its interpolated displacement)
function initial_heights(F)
    geo = FiniteElements(F.mesh)
    u   = displacement(F)
    U   = [sum(geo.N[q][a] * u[F.mesh.e2n[a, e]] for a ∈ axes(F.mesh.e2n, 1)) for q ∈ axes(geo.dΩ, 1), e ∈ axes(geo.dΩ, 2)]
    return [(geo.xq[i] - U[i])[2] for i ∈ CartesianIndices(geo.dΩ)]
end

# a time series of one value per frame
function series(frames, f)
    return [F.t for F ∈ frames], [f(F) for F ∈ frames]
end

"""
    get_validation_cases() -> Vector{NamedTuple}

What each validation case file shows, in the order run.jl runs them: `name` (the case file `test/case/<dir>/<name>_case.toml`),
`dir`, `coarsen` (element size times this; `elements` sizing: the zones' counts divided by its square), `fields` (the
quantities drawn on the mesh, `get_quantities()`), and `compare(ax, frames)`, which draws the comparison into an axis
and returns a one-line summary of its numbers (title of the figure).
"""
function get_validation_cases()
    month = 365.25 / 12 * 86400
    return [
        (; name="column", dir="column", coarsen=2.0, fields=[:σzz, :uz], compare=compare_column),
        (; name="column_groups", dir="column", coarsen=2.0, fields=[:σzz, :uz], compare=compare_column),
        (; name="oedometer", dir="oedometer", coarsen=2.0, fields=[:σzz, :uz], compare=compare_oedometer),
        (; name="cantilever", dir="cantilever", coarsen=1.5, fields=[:u, :σxx], compare=compare_cantilever),
        (; name="darcy_hydrostatic", dir="darcy", coarsen=2.0, fields=[:pw], compare=compare_hydrostatic),
        (; name="terzaghi", dir="terzaghi", coarsen=2.0, fields=[:pw, :uz], compare=compare_terzaghi),
        (; name="tang_strip", dir="tang", coarsen=2.0, fields=[:pw, :u], compare=compare_tang_strip),
        (; name="tang_selfweight", dir="tang", coarsen=2.0, fields=[:pw, :p, :u], compare=compare_tang_selfweight),
        (; name="duretz", dir="duretz", coarsen=2.0, fields=[:ϵp, :p], compare=compare_duretz),
        (; name="slump", dir="slump", coarsen=2.0, fields=[:u, :ϵp, :p], compare=compare_motion),
        (; name="footing_heat", dir="footing", coarsen=2.0, fields=[:T],
         compare=(ax, fr) -> compare_points(ax, fr, [(0.0, 3.0), (0.0, 1.6)], ["A", "B"],
                                            [read_ref("thermal/no_flow/ref/nag_fig24e_digitized.csv", 1, 2),
                                             read_ref("thermal/no_flow/ref/nag_fig24e_digitized.csv", 1, 3)];
                                            tscale=month, tunit="months")),
        (; name="rock", dir="rock", coarsen=2.0, fields=[:T],
         compare=(ax, fr) -> compare_points(ax, fr, [(0.033, 0.0), (0.063, 0.0)], ["A", "B"],
                                            [read_ref("thermal/no_flow/ref/nag_fig17a_mpm_digitized.csv", 1, 2),
                                             read_ref("thermal/no_flow/ref/nag_fig17b_mpm_digitized.csv", 1, 2)];
                                            exp=[read_ref("thermal/no_flow/ref/nag_fig17a_exp_digitized.csv", 1, 2),
                                                 read_ref("thermal/no_flow/ref/nag_fig17b_exp_digitized.csv", 1, 2)])),
        (; name="th2_case1", dir="th2", coarsen=2.0, fields=[:T], compare=(ax, fr) -> compare_tmin(ax, fr, 0.00)),
        (; name="th2_case2", dir="th2", coarsen=2.0, fields=[:T, :pw], compare=(ax, fr) -> compare_tmin(ax, fr, 0.03)),
        (; name="th2_case3", dir="th2", coarsen=2.0, fields=[:T, :pw], compare=(ax, fr) -> compare_tmin(ax, fr, 0.09)),
        (; name="th3_case1", dir="th3", coarsen=2.0, fields=[:T],
         compare=(ax, fr) -> compare_points(ax, fr, [(0.5, 0.5)], ["A"], [nothing])),
        (; name="th3_case2", dir="th3", coarsen=2.0, fields=[:T, :pw],
         compare=(ax, fr) -> compare_points(ax, fr, [(0.5, 0.5)], ["A"], [read_ref("thermal/flow/ref/nag_fig11a_digitized.csv", 1, 3)])),
        (; name="th3_case3", dir="th3", coarsen=2.0, fields=[:T, :pw],
         compare=(ax, fr) -> compare_points(ax, fr, [(0.5, 0.5)], ["A"], [read_ref("thermal/flow/ref/nag_fig11a_digitized.csv", 1, 2)])),
        (; name="thaw_slump", dir="thaw_slump", coarsen=2.0, fields=[:T, :u, :ϵp], compare=compare_motion),
    ]
end

"""
    coarse_case(spec) -> Case

The case file of `spec`, coarser by `spec.coarsen`, recording its frames (`plot.status = on`, about 120 over its time)
into `out/<name>/`.
"""
function coarse_case(spec)
    c = load_case(joinpath(ROOT, spec.dir, "$(spec.name)_case.toml"))
    s = c.settings
    if case_option(c, "discretization.sizing") == "h"
        set_option!(c, "discretization.h", case_option(c, "discretization.h") * spec.coarsen)
    else
        for (k, z) ∈ enumerate(c.layout.zones)
            zv = get!(s.zones, z.name, Dict{String,Any}())
            zv["discretization.elements"] = max(1, round(Int, PFEMlasm.zone_value(c, k, "discretization.elements") / spec.coarsen^2))
        end
    end
    timed = sum((Float64(period_option(c, p, "evolution.duration")) for p ∈ case_periods(c) if period_option(c, p, "evolution.analysis") != "static"); init=0.0)
    set_option!(c, "output.status", "on")
    set_option!(c, "output.every", timed > 0 ? timed / 120 : 0.0)
    l = c.layout
    folder = joinpath(OUT, spec.name)
    return Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups=l.groups, folder), s)
end

# --- the comparisons: each draws into `ax` and returns its numbers as a line of text ---------------------------------

function compare_column(ax, frames)
    F   = frames[end]
    σ   = get_quantities().σzz.data(F) ./ 1e3
    Z   = initial_heights(F)
    H, ρ, g = 50.0, 80.0, 10.0
    ex  = z -> -ρ * g * (H - z) / 1e3
    scatter!(ax, vec(σ), vec(Z); markersize=4, label="PFEMlasm (points)")
    lines!(ax, ex.(0:0.5:H), 0:0.5:H; color=:black, label="−ρ₀g(H − Z)")
    ax.xlabel, ax.ylabel = "σzz [kPa]", "Z [m]"
    err = sqrt(sum(abs2, σ .- ex.(Z)) / sum(abs2, ex.(Z)))
    return "σzz relative L2 error $(round(err, sigdigits=3))"
end

function compare_oedometer(ax, frames)
    F   = frames[end]
    z   = [F.mesh.x[i][2] - F.unknowns.u.u[i][2] for i ∈ 1:F.mesh.nv]
    uz  = [F.unknowns.u.u[i][2] for i ∈ 1:F.mesh.nv]
    q, M, H = 1.0e4, 1.0e7, 10.0
    scatter!(ax, -uz .* 1e3, z; markersize=5, label="PFEMlasm")
    lines!(ax, [0, q * H / M * 1e3], [0, H]; color=:black, label="small strain, qZ/M")
    ax.xlabel, ax.ylabel = "settlement [mm]", "Z [m]"
    return "settlement/(qH/M) = $(round(-minimum(uz) / (q * H / M), digits=5)) (Hencky: 0.99850)"
end

function compare_cantilever(ax, frames)
    i   = nearest_vertex(frames[1], (10.0, 10.5))
    k   = 0:length(frames) - 1
    u   = [-F.unknowns.u.u[i][1] / 10 for F ∈ frames]
    v   = [-F.unknowns.u.u[i][2] / 10 for F ∈ frames]
    lines!(ax, k ./ k[end], u; label="u/l (tip)")
    lines!(ax, k ./ k[end], v; label="v/l (tip)")
    scatter!(ax, [1.0, 1.0], [0.555, 0.811]; color=:black, marker=:star5, markersize=14, label="elastica at fl²/EI = 10")
    ax.xlabel, ax.ylabel = "load fraction", "tip displacement / l"
    return "tip u/l = $(round(u[end], digits=4)), v/l = $(round(v[end], digits=4)) (elastica 0.555, 0.811)"
end

function compare_hydrostatic(ax, frames)
    F   = frames[end]
    z   = [F.mesh.x[i][2] for i ∈ 1:F.mesh.nv]
    scatter!(ax, F.unknowns.pw[1:F.mesh.nv] ./ 1e3, z; markersize=5, label="PFEMlasm")
    lines!(ax, [1000 * 9.81 * 10 / 1e3, 0], [0, 10]; color=:black, label="ρw g (H − z)")
    ax.xlabel, ax.ylabel = "pw [kPa]", "z [m]"
    err = maximum(abs.(F.unknowns.pw[1:F.mesh.nv] .- 1000 * 9.81 .* (10 .- z))) / (1000 * 9.81 * 10)
    return "max |pw − ρw g (H − z)| / ρw g H = $(round(err, sigdigits=3))"
end

function compare_terzaghi(ax, frames)
    H, q, M, n, k, Kw = 10.0, 1.0e4, 1.0e7, 0.3, 1.0e-5, 2.2e9
    cv  = k / (1000 * 9.81) / (n / Kw + 1 / M)
    q0  = q / (1 + n * M / Kw)                                      # the undrained jump (Skempton's B)
    ms  = [π * (2j + 1) / 2 for j ∈ 0:400]
    ex(ζ, T) = sum(2q0 / m * sin(m * ζ / H) * exp(-m^2 * T) for m ∈ ms)
    errs = Tuple{Float64,Float64}[]
    for F ∈ frames[[2, 4, 8, 16, end]]
        T  = F.t * cv / H^2
        Z  = [F.mesh.x[i][2] - F.unknowns.u.u[i][2] for i ∈ 1:F.mesh.nv]
        ζ  = H .- Z                                                  # depth below the drained top
        l  = lines!(ax, [ex(z, T) / 1e3 for z ∈ 0:0.1:H], H .- (0:0.1:H); color=:black, linewidth=1)
        scatter!(ax, F.unknowns.pw[1:F.mesh.nv] ./ 1e3, Z; markersize=5, label="T = $(round(T, digits=3))")
        push!(errs, (T, maximum(abs.(F.unknowns.pw[1:F.mesh.nv] .- ex.(ζ, T))) / q0))
    end
    ax.xlabel, ax.ylabel = "pw [kPa] (lines: series)", "Z [m]"
    return "max |pw − series| / q₀ per isochrone: " * join(["T = $(round(T, digits=2)): $(round(e, sigdigits=2))" for (T, e) ∈ errs], ", ")
end

function compare_tang_strip(ax, frames)
    t, u = series(frames, F -> maximum(norm, F.unknowns.u.u) * 1e3)
    lines!(ax, t, u; label="max |u|")
    hlines!(ax, [6.737]; color=:black, linestyle=:dash, label="Tang et al. (2025), 6.737 mm")
    ax.xlabel, ax.ylabel = "t [s]", "max |u| [mm]"
    return "max |u| at the end $(round(u[end], digits=3)) mm (Tang 6.737)"
end

function compare_tang_selfweight(ax, frames)
    out = String[]
    for (lab, p) ∈ (("P1", (1.0, 0.0)), ("P2", (1.0, 1.0)))
        t, v = series(frames, F -> at_point(F, F.unknowns.pw, p) / 1e3)
        l = lines!(ax, t, v; label="$lab, PFEMlasm")
        x, y = read_labelled_ref("hydro/ref/tang_fig19_digitized.csv", lab)
        scatter!(ax, x, y; color=l.color, marker=:circle, markersize=7, label="$lab, Tang et al. Fig 19")
        push!(out, "$lab $(round(v[end], digits=1)) kPa (theirs $(round(y[end], digits=1)))")
    end
    ax.xlabel, ax.ylabel = "t [s]", "pw [kPa]"
    return join(out, ", ") * " at 0.5 s"
end

function compare_duretz(ax, frames)
    k  = 0:length(frames) - 1
    τ  = [sum(sqrt.(PFEMlasm.get_J2.(F.state.τ) ./ F.state.J .^ 2)) / length(F.state.τ) / 1e6 for F ∈ frames]
    lines!(ax, k, τ; label="mean τII")
    ax.xlabel, ax.ylabel = "load step", "mean τII [MPa]"
    return "mean τII $(round(τ[end], digits=2)) MPa, mean ϵp $(round(sum(frames[end].state.ϵp) / length(frames[end].state.ϵp), sigdigits=3)) at the end"
end

function compare_motion(ax, frames)
    t  = [F.step isa LoadStepReached ? 0.0 : F.t for F ∈ frames]
    u  = [maximum(norm, F.unknowns.u.u) for F ∈ frames]
    lines!(ax, t, u; label="max |u|")
    ax.xlabel, ax.ylabel = "t [s] (load steps at 0)", "max |u| [m]"
    return "max |u| $(round(u[end], digits=3)) m at the end"
end

# temperatures at points of the initial configuration against references [°C] (and measurements, `exp`)
function compare_points(ax, frames, pts, labels, refs; exp=fill(nothing, length(pts)), tscale=1.0, tunit="s")
    out = String[]
    for (p, lab, ref, ex) ∈ zip(pts, labels, refs, exp)
        t, v = series(frames, F -> at_point(F, F.unknowns.T, p) - KELVIN)
        l = lines!(ax, t ./ tscale, v; label="$lab, PFEMlasm")
        ref === nothing || scatter!(ax, ref[1], ref[2]; color=l.color, markersize=4, label="$lab, Yu et al. MPM")
        ex === nothing || scatter!(ax, ex[1], ex[2]; color=l.color, marker=:xcross, markersize=6, label="$lab, experiment")
        push!(out, "T_$lab $(round(v[end], digits=2)) °C" * (ref === nothing ? "" : " (theirs $(round(ref[2][end], digits=2)))"))
    end
    ax.xlabel, ax.ylabel = "t [$tunit]", "T [°C]"
    return join(out, ", ") * " at the end"
end

# the global minimum temperature, against the times Yu et al.'s MPM curve crosses 1 and 2 °C (Fig 10a)
function compare_tmin(ax, frames, gradient)
    t, v = series(frames, F -> minimum(F.unknowns.T[1:F.mesh.nv]) - KELVIN)
    lines!(ax, t, v; label="T_min, PFEMlasm")
    g, t1, t2 = read_ref("thermal/flow/ref/nag_fig10_readings.csv", 1, 2, 3)
    k = findfirst(≈(gradient), g)
    scatter!(ax, [t1[k], t2[k]], [1.0, 2.0]; color=:black, marker=:star5, markersize=12, label="Yu et al.: 1, 2 °C crossed")
    if gradient == 0
        r = read_ref("thermal/no_flow/ref/nag_fig10a_mpm0_digitized.csv", 1, 2)
        scatter!(ax, r[1], r[2]; color=:gray, markersize=3, label="Yu et al. MPM (Fig 10a)")
    end
    ax.xlabel, ax.ylabel = "t [s]", "T_min [°C]"
    i = findfirst(≥(1.0), v)
    return "T_min crosses 1 °C at $(i === nothing ? "—" : round(Int, t[i])) s (theirs $(round(Int, t1[k])))"
end
