# Hidano et al. (2024, IJNAMG 48:2659, refs/ElastoPlasm/fractional_step/, §5.3, Fig 12, Table 6): a sand slope in a
# tank, wetted from behind until it fails. Tank 0.6 m long; the sand 0.30 m high over its first 0.25 m, a 56° face down
# to a 0.07 m toe layer 0.20 m long. Water enters through the lowest 50 mm of the back (left) face from a tank whose
# head rises to 0.62 m over 120 s, then held; the other sides impermeable, rollers; on the free surface no flux while
# unsaturated, pw = 0 once saturated (their Option A/B, Yamaguchi et al.'s switch). Sand: Hencky, Drucker–Prager (the
# plane-strain fit, as their Eqs 34–36), c = 0 (10 kPa in the 0.1 × 0.1 m inflow block, theirs), φ = 35°, ψ = 0,
# E = 3 MPa, ν = 0.3, ρs = 2731, n0 = 0.5, k = 4.21e-5 m/s, van Genuchten α = 0.28 /kPa, n = 12.898, Smin = 0.02,
# Mualem; initially Sw = 0.1 (pw = −4.31 kPa). Real water (Kw = 2.2 GPa; their pore water is incompressible).
# Usage: julia --project=../env -t 8 hidano_slope.jl [h=0.02] [Δt=10] [t_end=2940] [dynamic=1]
using PFEMlasm, StaticArrays, LinearAlgebra, Serialization, Printf
import PFEMDraw

h     = parse(Float64, get(ARGS, 1, "0.02"))
Δt    = parse(Float64, get(ARGS, 2, "10"))
t_end = parse(Float64, get(ARGS, 3, "2940"))
dyn   = get(ARGS, 4, "1") == "1"
itmax = parse(Int, get(ARGS, 6, "1000000"))
ρs, ρw, n0, k, Kw, g = 2731.0, 1000.0, 0.5, 4.21e-5, 2.2e9, 9.8
nvg   = 12.898
ret   = VanGenuchten(; pref=1 / 0.28e-3, λ=1 - 1 / nvg, Smin=0.02, Smax=1.0)
p0    = -4.31e3
Sw0   = saturation(ret, p0)
ρ0    = (1 - n0) * ρs + n0 * Sw0 * ρw                     # the mixture's
tag   = @sprintf("h%.3f_dt%g%s", h, Δt, dyn ? "" : "_qs")

sand  = [[0.0, 0.0], [0.6, 0.0], [0.6, 0.07], [0.4, 0.07], [0.25, 0.30], [0.0, 0.30]]
area(p) = abs(sum(p[i][1] * p[mod1(i + 1, end)][2] - p[mod1(i + 1, end)][1] * p[i][2] for i ∈ eachindex(p))) / 2
vals(A, c) = Dict{String,Any}("mesh.elements" => round(Int, 2A / h^2), "E" => 3.0e6, "nu" => 0.3, "rho0" => ρ0,
                              "c0" => c, "phi" => 35π / 180)
layout   = Layout(; L=[0.6, 0.34], nel=[60, 34], ni=2,
                  zones=[Zone("sand", Polygon(sand)), Zone("inflow", Block([0.0, 0.0], [0.1, 0.1]))])
settings = Settings(; zones=Dict("sand" => vals(area(sand) - 0.01, 0.0), "inflow" => vals(0.01, 1.0e4)),
                      sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller", "top" => "free"),
                      options=Dict("mesh" => Dict("element" => "T7straight"),
                                   "material" => Dict("behaviour" => "plastic", "model" => "DP")))
B  = case_body(Case(layout, settings))
B.unknowns = (:u, :pw)
nv = B.mesh.nv
println("mesh: $nv vertices, $(size(B.mesh.e2n, 2)) elements, Sw0 = $(round(Sw0, digits=4))")
B.pw .= p0

head(t) = 0.62 * min(t / 120, 1.0)
on_side(x) = x[1] < 1e-9 || x[1] > 0.6 - 1e-9 || x[2] < 1e-9
# the fluid at time t: the inflow face held at the tank's head, the free surface a seepage face where saturated
function fluid_at(t)
    return B -> begin
        nv  = B.mesh.nv
        xv  = B.mesh.x[1:nv]
        bnd = falses(nv)
        bnd[PFEMDraw.boundary_vertices(B.mesh.e2n[1:3, :], nv)] .= true
        d   = hydraulic_points(Physics(; hydraulic=Hydraulic(; n=n0, deforming=true, k, Kw, ρw, retention=ret)), B)
        for i ∈ 1:nv
            if xv[i][1] < 1e-9 && xv[i][2] ≤ 0.05 + 1e-9 && head(t) > xv[i][2]
                d.drained[i], d.held[i] = true, ρw * g * (head(t) - xv[i][2])
            elseif bnd[i] && !on_side(xv[i]) && B.pw[i] ≥ 0
                d.drained[i], d.held[i] = true, 0.0
            end
        end
        d
    end
end
# the initial state: gravity ramped over 2 s on the unsaturated sand, every vertex held at p0
held_p0 = Physics(; hydraulic=Hydraulic(; n=n0, k, Kw, ρw, retention=ret,
                                          groups=[Group(Block([-1e3, -1e3], [1e3, 1e3]), "pressure"; p=p0, boundary=false)]))
init = @sprintf("hidano_init_h%.3f.jls", h)                  # cached: ~2 min
state(B) = (B.mesh.x, B.u, B.v, B.pw, B.ϵ, B.τ, B.ϵp, B.J, B.ρ₀)   # the arrays only (a Body holds closures)
if isfile(init)
    foreach(copyto!, state(B), deserialize(init))
else
    w = @elapsed its0 = consolidate!(B, held_p0; t_end=4.0, Δt=1.0, G=g, ramp=2.0, plastic=true)
    println("initial state: DR its $its0, $(round(w, digits=1)) s, max |u| $(round(1e3 * maximum(norm, B.u), sigdigits=3)) mm, ",
            "max ϵp $(round(maximum(B.ϵp), sigdigits=3))")
    serialize(init, state(B))
end
B.u .= Ref(zero(SVector{2,Float64}))
B.v .= Ref(zero(SVector{2,Float64}))

snap(B, t) = (; t, x=copy(B.mesh.x), e2n=copy(B.mesh.e2n), nv=B.mesh.nv, pw=copy(B.pw), ϵp=copy(B.ϵp), u=copy(B.u))
t = parse(Float64, get(ARGS, 5, "0"))                         # a restart from a saved state
t > 0 && foreach(copyto!, state(B), deserialize("hidano_$(tag)_t$(round(Int, t)).jls"))
snaps = [snap(B, t)]
io = open("hidano_$(tag).log", "w")
while t < t_end - 1e-9
    dt = min(Δt, t_end - t)
    wt = @elapsed it = try
        consolidate!(B, fluid_at(t + dt); t_end=dt, Δt=dt, G=g, plastic=true, dynamic=dyn, itmax, outer_max=(itmax < 1000000 ? 2 : 200))[1]
    catch err
        println("t = $(t + dt): ", sprint(showerror, err)); break
    end
    global t += dt
    sw = saturation.(Ref(ret), B.pw[1:B.mesh.nv])
    line = @sprintf("t %7.1f  DR %6d  %6.1f s  max|u| %8.3g mm  max|v| %8.3g mm/s  max ϵp %8.3g  saturated %4d of %d",
                    t, it, wt, 1e3 * maximum(norm, B.u), 1e3 * maximum(norm, B.v), maximum(B.ϵp), count(>(0.999), sw), B.mesh.nv)
    println(line); println(io, line); flush(io)
    (mod(round(Int, t), 60) == 0 || t ≥ t_end - 1e-9) && push!(snaps, snap(B, t))
    mod(round(Int, t), 300) == 0 && (serialize("hidano_$(tag)_t$(round(Int, t)).jls", state(B)); serialize("hidano_$(tag).jls", snaps))
end
close(io)
serialize("hidano_$(tag).jls", snaps)
