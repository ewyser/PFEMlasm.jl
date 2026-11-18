# Hidano et al. (2024, IJNAMG 48:2659, reference/library/articles/mpm/semi_implicit/hidano-etal-2024-semi-implicit-material-point.pdf, §5.3, Fig 12, Table 6): a sand slope in a
# tank, wetted from behind until it fails. Tank 0.6 m long; the sand 0.30 m high over its first 0.25 m, a 56° face down
# to a 0.07 m toe layer 0.20 m long. Water enters through the lowest 50 mm of the back (left) face from a tank whose
# head rises to 0.62 m over 120 s, then held; the other sides impermeable, rollers; on the free surface no flux while
# unsaturated, pw = 0 once saturated (their Option A/B, Yamaguchi et al.'s switch). Sand: Hencky, Drucker–Prager (the
# plane-strain fit, as their Eqs 34–36), c = 0 (10 kPa in the 0.1 × 0.1 m inflow block, theirs), φ = 35°, ψ = 0,
# E = 3 MPa, ν = 0.3, ρs = 2731, n0 = 0.5, k = 4.21e-5 m/s, van Genuchten α = 0.28 /kPa, n = 12.898, Smin = 0.02,
# Mualem; initially Sw = 0.1 (pw = −4.31 kPa). Real water (Kw = 2.2 GPa; their pore water is incompressible).
# Usage: julia --project=../env -t 8 hidano_slope.jl [h=0.02] [Δt=10] [t_end=2940] [dynamic=1]
using PFEMlasm, StaticArrays, LinearAlgebra, Serialization, Printf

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
tag   = @sprintf("h%.3f_dt%g%s", h, Δt, dyn ? "" : "_qs")

sand  = [[0.0, 0.0], [0.6, 0.0], [0.6, 0.07], [0.4, 0.07], [0.25, 0.30], [0.0, 0.30]]
area(p) = abs(sum(p[i][1] * p[mod1(i + 1, end)][2] - p[mod1(i + 1, end)][1] * p[i][2] for i ∈ eachindex(p))) / 2
vals(A, c) = Dict{String,Any}("mesh.elements" => round(Int, 2A / h^2), "E" => 3.0e6, "nu" => 0.3, "rho_s" => ρs, "n0" => n0,
                              "c0" => c, "phi" => 35π / 180)
layout   = Layout(; L=[0.6, 0.34], nel=[60, 34], ni=2,
                  zones=[Zone("sand", Polygon(sand)), Zone("inflow", Block([0.0, 0.0], [0.1, 0.1]))])
settings = Settings(; zones=Dict("sand" => vals(area(sand) - 0.01, 0.0), "inflow" => vals(0.01, 1.0e4)),
                      sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller", "top" => "free"),
                      options=Dict("mesh" => Dict("element" => "T7straight"),
                                   "material" => Dict("behaviour" => "plastic", "model" => "DP")))
case = Case(layout, settings)
Pc   = PFEMlasm.case_continuum(case)                   # the sand's mechanics, by zone; its water described below

# the water, described as data: the inflow face held at the tank's head (its surface rising to 0.62 m over 120 s: a
# `HydrostaticPressure` group, scaled by the period's load), the free surface a seepage face (held at zero where saturated); the other
# sides impermeable. A later group wins: the inflow over the seepage face.
# the skeleton: the case's model and grains, its porosity following the volume (the material is fixed for a run since
# 2026-11-16: the initial state's period kept the porosity fixed until then, `deforming=false`)
sk = Skeleton(; model=Pc.physics.skeleton.model, law=Pc.physics.skeleton.law, ρs, n=n0, deforming=true, k, retention=ret)
water(groups) = Physics(; skeleton=sk, water=Water(; Kw, ρw), fields=(:u, :pw),
                        conditions=Conditions(; G=g, sides=Pc.physics.conditions.sides,
                                              groups=[PFEMlasm.mechanical_groups(Pc.physics.conditions); groups]))
# the water's groups join the case's space: the boundary off the tank's sides, the back face's lowest 50 mm, and every point
space = Space(; L=Pc.space.L, zones=Pc.space.zones, tol=Pc.space.tol,
                groups=[Group("free surface", Block([1e-4, 1e-4], [0.6 - 1e-4, 1.0])), Group("inflow", Block([-1.0, -1.0], [0.0, 0.05])),
                        Group("all", Block([-1e3, -1e3], [1e3, 1e3]); boundary=false)])
# the body: meshed as the case says, no history yet (its periods added below, `extend!`)
C0 = Continuum(space, Time(; initial=Initial(; pw=p0)), water(GroupCondition[]))
B  = discretize(C0, PFEMlasm.case_discretization_plan(case, C0))   # meshed as the case says; ρ₀: Sw(p0)
nv = B.mesh.nv
println("mesh: $nv vertices, $(size(B.mesh.e2n, 2)) elements, Sw0 = $(round(Sw0, digits=4))")
B.hydraulic.pw .= p0
surface = GroupCondition("free surface", Seepage())
inflow  = GroupCondition("inflow", HydrostaticPressure(0.62))
# the initial state: gravity ramped over 2 s on the unsaturated sand, every vertex held at p0
init = @sprintf("hidano_init_h%.3f.jls", h)                  # cached: ~2 min
state(B) = (B.mesh.x, B.mechanical.u, B.mechanical.v, B.hydraulic.pw, B.state.ϵ, B.state.τ, B.state.ϵp, B.state.J, B.state.ρ₀)   # the arrays only
if isfile(init)
    foreach(copyto!, state(B), deserialize(init))
else
    held = water([GroupCondition("all", HeldPressure(p0))])
    extend!(B, [Period(; duration=4.0, ramp=2.0, plastic=true, conditions=held.conditions)]; steps=[TimeSteps(1.0)])
    w = @elapsed its0 = only(solve!(Problem(B))).iterations
    println("initial state: DR its $its0, $(round(w, digits=1)) s, max |u| $(round(1e3 * maximum(norm, B.mechanical.u), sigdigits=3)) mm, ",
            "max ϵp $(round(maximum(B.state.ϵp), sigdigits=3))")
    serialize(init, state(B))
end
B.mechanical.u .= Ref(zero(SVector{2,Float64}))
B.mechanical.v .= Ref(zero(SVector{2,Float64}))

snap(B, t) = (; t, x=copy(B.mesh.x), e2n=copy(B.mesh.e2n), nv=B.mesh.nv, pw=copy(B.hydraulic.pw), ϵp=copy(B.state.ϵp), u=copy(B.mechanical.u))
t0 = parse(Float64, get(ARGS, 5, "0"))                        # a restart from a saved state
t0 > 0 && foreach(copyto!, state(B), deserialize("hidano_$(tag)_t$(round(Int, t0)).jls"))
snaps = [snap(B, t0)]
io = open("hidano_$(tag).log", "w")
wall = Ref(time())
function after(B, s)                                          # each step: a line, a snapshot every minute, a state every 5
    s.step == 0 && return
    t  = s.t
    sw = saturation.(Ref(ret), B.hydraulic.pw[1:B.mesh.nv])
    line = @sprintf("t %7.1f  %6.1f s  max|u| %8.3g mm  max|v| %8.3g mm/s  max ϵp %8.3g  saturated %4d of %d",
                    t, time() - wall[], 1e3 * maximum(norm, B.mechanical.u), 1e3 * maximum(norm, B.mechanical.v), maximum(B.state.ϵp),
                    count(>(0.999), sw), B.mesh.nv)
    wall[] = time()
    println(line); println(io, line); flush(io)
    (mod(round(Int, t), 60) == 0 || t ≥ t_end - 1e-9) && push!(snaps, snap(B, t))
    mod(round(Int, t), 300) == 0 && (serialize("hidano_$(tag)_t$(round(Int, t)).jls", state(B)); serialize("hidano_$(tag).jls", snaps))
end
rise  = LoadHistory([0.0, 120.0] .- t0, [0.0, 1.0])          # the tank's head over the period's time (from t0)
extend!(B, [Period(; duration=t_end - t0, inertia=dyn, plastic=true, load=rise, conditions=water([surface, inflow]).conditions)];
        steps=[TimeSteps(Δt)])
solver = Solver(; itmax, outer_max=(itmax < 1000000 ? 2 : 200))
tb    = B.progress.t                                                   # the body's time so far (the initial state's, if solved)
try
    solve!(Problem(B, solver; after=(B, s) -> after(B, merge(s, (; t=t0 + (s.t - tb))))))
catch err
    println("stopped: ", sprint(showerror, err))
end
close(io)
serialize("hidano_$(tag).jls", snaps)
