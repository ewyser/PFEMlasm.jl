# Hydraulics: Darcy flow, consolidation (quasi-static, dynamic, unsaturated), saturated cases.

@testset "hydro" begin
    @testset "Darcy flow on a rigid skeleton (hydro step 1)" begin
        for el ∈ (T3Element(), T6Element(), T7Element())          # P1 from the element's basis: exact corner functions
            m  = TriMesh(rectangle_triangles((2.0, 1.0), (2, 1))...; element=el)
            ip = P.quadrature_rule(el, Float64)
            W  = p1_weights(Val(size(m.e2n, 1)), Float64)
            @test all(q -> W * FiniteElements(m).N[q] ≈ SVector(1 - ip.ξ[q] - ip.η[q], ip.ξ[q], ip.η[q]), eachindex(ip.ω))
        end
        H, p0, n, k, Kw = 10.0, 1.0e4, 0.3, 1.0e-4, 1.0e7          # diffusion out of a drained top: Terzaghi's series
        c  = k * Kw / (n * 1000.0 * 9.81)
        series(ζ, T) = sum(2p0 / M * sin(M * ζ / H) * exp(-M^2 * T) for M ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        m  = TriMesh(rectangle_triangles((1.0, H), (1, 20))...; element=T6Element())
        top = at_z(H) => Drained()
        Bw = mesh_discretum(m, continuum(Material(; skeleton=Skeleton(; n, hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw)), (:pw,)),
                            Conditions(top; G=0.0))   # rigid
        Bw.unknowns.pw.pw .= p0
        solve_period!(Bw, (:pw,), "quasi-static"; duration=0.2H^2 / c, Δt=0.002H^2 / c)
        pw = Bw.unknowns.pw.pw
        z  = getindex.(m.x[1:m.nv], 2)
        @test maximum(abs.(pw .- series.(H .- z, 0.2))) < 2.0e-3 * p0       # measured 7.5e-4 (Δt's: first order)
        pd = copy(pw)
        Bw = mesh_discretum(m, continuum(Material(; skeleton=Skeleton(; n, hydraulic=HydraulicSkeleton(; k)), water=Water(; Kw=Inf)), (:pw,)),
                            Conditions(top; G=9.81))   # gravity, incompressible:
        solve_period!(Bw, (:pw,), "quasi-static"; duration=1.0, Δt=1.0)                       # hydrostatic
        pw = Bw.unknowns.pw.pw
        @test maximum(abs.(pw .- 1000 * 9.81 .* (H .- z))) < 1.0e-6 * 1000 * 9.81 * H
        test_figure("darcy", "Darcy flow on a rigid column (T6, 20 elements high), left: diffusion out of a drained top at " *
                             "T = 0.2 against Terzaghi's series (within 0.2 % of p₀); right: incompressible water under " *
                             "gravity, hydrostatic to 1e-6.") do
            fig = Figure(size=(900, 420))
            zz  = range(0, H, 200)
            ax  = Axis(fig[1, 1]; xlabel="pw/p₀", ylabel="z [m]", title="diffusion, T = 0.2")
            lines!(ax, series.(H .- zz, 0.2) ./ p0, zz; color=:black, label="series")
            scatter!(ax, pd ./ p0, z; color=:orangered, markersize=6, label="PFEMlasm")
            axislegend(ax; position=:lb)
            ax2 = Axis(fig[1, 2]; xlabel="pw [kPa]", ylabel="z [m]", title="hydrostatic")
            lines!(ax2, 9.81 .* (H .- zz), zz; color=:black)
            scatter!(ax2, pw ./ 1e3, z; color=:orangered, markersize=6)
            fig
        end
    end

    @testset "free water and a seepage face, as groups: a head held below its surface, zero where saturated" begin
        m  = TriMesh(rectangle_triangles((1.0, 1.0), (2, 4))...; element=T3Element())
        sp, hd = at_x(1.0) => Seepage(), at_x(0.0) => HydrostaticPressure(; surface=0.6)
        wet = Material(; skeleton=Skeleton(; n=0.3, hydraulic=HydraulicSkeleton(; k=1e-5)))
        Pw = continuum(wet, (:pw,))
        cw = Conditions(sp, hd; G=10.0)
        x  = m.x[1:m.nv]
        pw = [xi[2] < 0.5 ? 1.0 : -1.0 for xi ∈ x]                     # saturated below 0.5 m
        d  = hydraulic_points(Pw.space, Pw.material, cw, m; pw)
        left, right = findall(xi -> xi[1] < 1e-9, x), findall(xi -> xi[1] > 1 - 1e-9, x)
        @test all(i -> d.held[i] == (x[i][2] < 0.6) && (!d.held[i] || d.value[i] ≈ 1000 * 10.0 * (0.6 - x[i][2])), left)
        @test all(i -> d.held[i] == (x[i][2] < 0.5) && d.value[i] == 0, right)
        @test count(d.held) == count(i -> x[i][2] < 0.6, left) + count(i -> x[i][2] < 0.5, right)
        d2 = hydraulic_points(Pw.space, Pw.material, cw, m; pw, f=0.5)                         # a period's load scales the head: 0.3 m
        @test all(i -> d2.held[i] == (x[i][2] < 0.3), left)
        @test_throws ArgumentError hydraulic_points(Pw.space, Pw.material, cw, m)         # a seepage face needs the pore pressure
        @test_throws ArgumentError HydrostaticPressure()                           # and free water its surface
        @test_throws ArgumentError P.check_conditions(Space(), (:pw,), Conditions(:top => Drained()))   # no top: L infinite
        @test_throws ArgumentError P.check_conditions(Space(), (:u,), Conditions(:left => Drained()))   # no pore pressure
    end

    @testset "overlapping conditions: a later group of one physics wins, over its sides; the physics independent" begin
        m  = TriMesh(rectangle_triangles((1.0, 1.0), (2, 4))...; element=T3Element())
        x  = m.x[1:m.nv]
        right = findall(xi -> xi[1] > 1 - 1e-9, x)
        pw = [xi[2] < 0.5 ? 1.0 : -1.0 for xi ∈ x]                     # saturated below 0.5 m
        sp = at_x(1.0) => Seepage()                       # a seepage face on a drained side: it frees
        wet = Material(; skeleton=Skeleton(; n=0.3, hydraulic=HydraulicSkeleton(; k=1e-5)))
        Pw = continuum(wet, (:pw,); L=[1.0, 1.0])          # the unsaturated vertices (held until 2026-11-16)
        d  = hydraulic_points(Pw.space, wet, Conditions(:right => Drained(), sp; G=10.0), m; pw)
        @test all(i -> d.held[i] == (x[i][2] < 0.5), right)
        dr, hd = at_x(1.0) => Drained(), at_x(1.0) => HydrostaticPressure(; surface=0.6)   # a head after a drain
        Ph = continuum(wet, (:pw,))
        ch = Conditions(dr, hd; G=10.0)
        @test all(i -> hydraulic_points(Ph.space, wet, ch, m).held[i] == (x[i][2] < 0.6), right)   # free above its surface
        fx = at_x(1.0) => Fixed()                          # held mechanically, still drained
        Bf = discretum(m, vm, 2000.0; G=10.0, L=[1.0, 1.0], on=[fx], skeleton=(; n=0.3, k=1e-5), fields=(:u, :pw), drained=[:right])
        fixed_Bf = PFEMlasm.node_fixed(Bf)
        @test all(i -> fixed_Bf[i] == SVector(true, true) && P.hydraulic_points(Bf).held[i], right)
        b = findfirst(isequal(:right), Bf.particles.places)  # every field reads its places through the particles' bits
        Bf.particles.member[right[1]] &= ~(one(UInt64) << (b - 1))   # (until 2026-11-20 the thermal and hydraulic
        hb = P.hydraulic_points(Bf).held                     # ones picked anew at x − u): a particle out of the place
        @test !hb[right[1]] && all(i -> hb[i], right[2:end]) # is not held, wherever it is
        top, cv =at_z(1.0) => HeldTemperature(; T=280.0), at_x(1.0) => Convection(; h=10.0, Ta=270.0)
        corner  = findfirst(xi -> xi[1] > 1 - 1e-9 && xi[2] > 1 - 1e-9, x)
        for (groups, held) ∈ (([top, cv], false), ([cv, top], true))    # the corner: the later group's condition only
            tc = continuum(Material(; skeleton=Skeleton(; ρs=1.0, thermal=ThermalSkeleton(; cs=2e6, κs=2.0))), (:T,))
            th = thermal_points(tc.space, tc.material, Conditions(groups...), m)
            @test th.held[corner] == held && any(e -> corner ∈ e, th.edges) == !held   # held and convective until 2026-11-16
        end
        Bt  = discretum(m, vm, 2000.0; L=[1.0, 1.0], on=[top], skeleton=(; cs=2e6, κs=2.0), fields=(:u, :T))
        itop = findall(xi -> xi[2] > 1 - 1e-9, x)            # the temperature's places through the bits too
        @test findall(P.thermal_points(Bt).held) == itop && Bt.particles.places == [first(top)]
        Bt.particles.member[itop[1]] = 0
        @test findall(P.thermal_points(Bt).held) == itop[2:end]
    end

    @testset "consolidation: Terzaghi, undrained then draining (hydro step 2)" begin
        H, q, n, k = 10.0, 1.0e4, 0.3, 1.0e-5                       # E = 10 MPa, ν = 0: M = E; incompressible fluid
        Kt, Gt = get_elastic_moduli(1.0e7, 0.0)
        M  = Kt + 4Gt / 3
        cv = k / (1000 * 9.81) * M
        series(ζ, T) = sum(2q / m * sin(m * ζ / H) * exp(-m^2 * T) for m ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        mesh = TriMesh(rectangle_triangles((1.0, H), (1, 10))...; element=T7Element())
        model = VonMises{Float64,2}(Gt, Kt, 0.0, 1e12, 1e12)
        drain, load = at_z(H) => Drained(), at_z(H) => Traction(; tz=-q)
        terzaghi(mesh) = discretum(mesh, model, 2000.0; G=0.0, rollers(1.0)..., on=[load, drain], skeleton=(; n, k), water=Water(; Kw=Inf), fields=(:u, :pw))   # q on the top edge
        Bt = terzaghi(mesh)
        z  = getindex.(Bt.mesh.x[1:Bt.mesh.nv], 2)
        @test_throws ArgumentError solve_period!(terzaghi(TriMesh(rectangle_triangles((1.0, H), (1, 2))...; element=T6Element())),
                                                (:u, :pw), "quasi-static"; duration=1.0, Δt=1.0)   # no total pressure
        solve_period!(Bt, (:u, :pw), "quasi-static"; duration=1e-4 * H^2 / cv, Δt=1e-4 * H^2 / cv)
        pw = Bt.unknowns.pw.pw
        @test isapprox(pw[argmin(z)], q; rtol=1e-3)                   # undrained: the water takes the load (B = 1)
        pu = copy(pw)
        solve_period!(Bt, (:u, :pw), "quasi-static"; duration=0.2 * H^2 / cv, Δt=0.02 * H^2 / cv)
        @test maximum(abs.(pw .- series.(H .- z, 0.2 + 1e-4))) < 0.02q   # coarse in space and time; ~0.15% at 20 elements, ΔT = 0.002
        pl = copy(pw)                                                 # the load removed in one undrained step: with no
        solve_period!(Bt, (:u, :pw), "quasi-static"; duration=1e-4 * H^2 / cv, Δt=1e-4 * H^2 / cv, itmax=50_000,
                     loading=History([0.0], [0.0]))                  # load, the pore pressure's force is the step's scale
        low = z .≤ H / 2                                              # below the drained top's boundary layer, the
        @test maximum(abs.(pw[low] .- (pl[low] .- q))) < 0.01q        # water gives the load back (B = 1)
        test_figure("terzaghi", "Terzaghi's consolidation (T7, 10 elements, ΔT = 0.02): undrained loading, the water takes " *
                                "the load q; then at T = 0.2 against the series (within 2 % of q on this coarse mesh).") do
            fig = Figure(size=(560, 440))
            zz  = range(0, H, 200)
            ax  = Axis(fig[1, 1]; xlabel="pw/q", ylabel="z [m]")
            lines!(ax, series.(H .- zz, 0.2 + 1e-4) ./ q, zz; color=:black, label="series, T = 0.2")
            scatter!(ax, pu ./ q, z; color=:dodgerblue, markersize=6, label="undrained")
            scatter!(ax, pl ./ q, z; color=:orangered, markersize=6, label="PFEMlasm, T = 0.2")
            axislegend(ax; position=:lb)
            fig
        end
    end

    @testset "consolidation: a step whose iterate inverts an element is refused, the body unchanged" begin
        Kc, Gc = get_elastic_moduli(1.0e7, 0.0)                      # a panic until 2026-11-16 (no `stop` in the
        Bc = discretum(TriMesh(rectangle_triangles((1.0, 2.0), (1, 2))...; element=T7Element()),   # consolidation's solve)
                  VonMises{Float64,2}(Gc, Kc, 0.0, 1e12, 1e12), 2000.0; G=10.0, L=[1.0, 2.0],
                  sides=[:left => Roller(), :right => Roller(), :bottom => Roller()],
                  skeleton=(; n=0.3, k=1.0e-5), water=Water(; Kw=Inf), fields=(:u, :pw), drained=[:top])
        state = deepcopy((Bc.mesh.x, Bc.unknowns.u.u, Bc.unknowns.pw.pw, Bc.state.τ, Bc.state.J))
        flip  = [SVector(0.0, -2x[2]) for x ∈ Bc.mesh.x]             # every element turned upside down
        it, ok, _ = P.relax!(Bc, SVector(0.0, -10.0); fluid=P.hydraulic_points(Bc), Δt=1.0, mixed=true, guess=flip)
        @test ok === :inverted
        @test (Bc.mesh.x, Bc.unknowns.u.u, Bc.unknowns.pw.pw, Bc.state.τ, Bc.state.J) == state
    end

    @testset "consolidation driven by a held displacement: Mandel's plate, undrained" begin
        a, h, q, ν = 1.0, 0.5, 1.0e4, 0.1                           # test/validation/hydro/mandel.jl's quarter, coarse
        Km, Gm = get_elastic_moduli(1.0e7, ν)
        εu = -q / (4Gm)                                              # the plate's strain at t = 0⁺ (Verruijt 2015, §3.2)
        Bm = discretum(TriMesh(rectangle_triangles((a, h), (8, 4))...; element=T7Element()),
                  VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 2000.0; G=0.0, L=[a, h],
                  sides=[:left => Roller(), :bottom => Roller()],
                  on=[at_z(h) => Displacement(; uz=h * εu)],
                  skeleton=(; n=0.3, k=1.0e-5), water=Water(; Kw=Inf), fields=(:u, :pw), drained=[:right])
        x   = getindex.(Bm.mesh.x[1:Bm.mesh.nv], 1)
        top = findall(y -> y[2] ≈ h, Bm.mesh.x)
        dt  = 1.0                                                    # 0.01 a²/c: drained near x = a only
        solve_period!(Bm, (:u, :pw), "quasi-static"; duration=dt, Δt=dt, loading=History([0.0, dt], [0.0, 1.0]))
        @test all(u -> isapprox(u[2], h * εu; rtol=1e-6), Bm.unknowns.u.u[top])   # the plate followed its load
        @test maximum(abs.(Bm.unknowns.pw.pw[x .≤ 0.4a] ./ (q / 2) .- 1)) < 0.005   # p0 = q/2 inside (Mandel's undrained value)
    end

    @testset "dynamic consolidation: Liu et al. (2024) §4.1 (hydro step 4)" begin
        E, ν, n, q = 1.0e7, 0.2, 0.35, 1.0e3                         # dump/hydro/liu_dynamic.jl, to 0.1 s
        Kl, Gl = get_elastic_moduli(E, ν)
        Bl = discretum(TriMesh(rectangle_triangles((2.0, 10.0), (2, 10))...; element=T7Element()),
                  VonMises{Float64,2}(Gl, Kl, 0.0, 1e12, 1e12), 2540.0; G=0.0,   # (1 − n)·2540 + n·1000, computed
                  L=[2.0, Inf], sides=[:left => Roller(), :right => Roller(), :bottom => Fixed()],
                  on=[at_z(10.0) => Traction(; tz=-q), at_z(10.0) => Drained()],   # q on the top
                  skeleton=(; n, k=1.0e-2), water=Water(; Kw=2.2e9), fields=(:u, :pw))
        iA = argmin([norm(x - SVector(1.0, 10.0)) for x ∈ Bl.mesh.x[1:Bl.mesh.nv]])
        ts = 0:1.0e-4:0.1                                             # ramped, then cyclic: the load as data, sampled
        f1 = History(ts, [t ≤ 0.02 ? t / 0.02 : 1 + 0.25 * sin(20π * (t - 0.02)) for t ∈ ts])
        hist = Tuple{Float64,Float64}[]
        solve_period!(Bl, (:u, :pw), "dynamic"; duration=0.1, Δt=0.002, loading=f1, after=(B, s) -> push!(hist, (B.progress.t, B.unknowns.u.u[iA][2])))
        @test isapprox(1e3 * Bl.unknowns.u.u[iA][2], -0.098; rtol=0.03)          # their Fig 4a at 0.1 s (PFEMlasm: −0.0983 mm)
        test_figure("liu_dynamic", "Dynamic consolidation, Liu et al. (2024) §4.1, to 0.1 s: the top's displacement under " *
                                   "the ramped, then oscillating load, and their Fig 4a's value at 0.1 s (within 3 %; the full " *
                                   "comparison is in test/validation/hydro).") do
            fig = Figure(size=(560, 400))
            ax  = Axis(fig[1, 1]; xlabel="t [s]", ylabel="u_z at the top [mm]")
            lines!(ax, first.(hist), 1e3 .* last.(hist); color=:orangered, label="PFEMlasm")
            scatter!(ax, [0.1], [-0.098]; color=:black, marker=:xcross, markersize=12, label="Liu et al. Fig 4a")
            axislegend(ax; position=:rt)
            fig
        end
    end

    @testset "saturated cases (hydro step 3): tractions, drained groups, remeshing, the Terzaghi case" begin
        cases = joinpath(@__DIR__, "..", "case")
        tz = load_case(joinpath(cases, "terzaghi", "terzaghi_case.toml"))
        @test isempty(check_case(tz).errors)
        Bz = case_discretum(tz)
        Fz = PFEMlasm.node_force(Bz)                                        # a traction: consistent forces, the resultant t·width
        @test sum(Fz) ≈ SVector(0.0, -1.0e4) && all(n -> iszero(Fz[n]) || Bz.mesh.x[n][2] ≈ 10.0, eachindex(Fz))
        @test PFEMlasm.reference_density(Bz)[1] ≈ 0.7 * 2650 + 0.3 * 1000                    # the mixture's density, rho0 the grains'
        bad = deepcopy(tz); set_option!(bad, "discretization.element", "T6")
        @test any(occursin("P2+ element", e) for e ∈ check_case(bad).errors)
        mp = mesh_preview(tz)                                       # the Boundaries page: the top drained and loaded
        bp = boundary_preview(tz, mp)
        top = [v[2] > 10 - 1e-9 for v ∈ mp.vertices]
        @test all(k -> ("drained" ∈ bp.kinds[k]) == top[k] && ("traction" ∈ bp.kinds[k]) == top[k], eachindex(top))
        @test [f["key"] for f ∈ get_catalog()["options"] if get(f, "page", "options") == "boundaries"] == ["evolution.drained", "evolution.G"]
        @test PFEMlasm.physics_combinations() == [["hydraulic"], ["hydraulic", "mechanical"], ["hydraulic", "thermal"], ["mechanical"], ["mechanical", "thermal"], ["thermal"]]
        bad = deepcopy(tz); bad.settings.options["hydraulic"] = Dict{String,Any}("status" => "on")   # a key before 2026-11-20:
        @test any(occursin("before 2026-11-20 (hydraulic)", e) for e ∈ check_case(bad).errors)          # refused, named
        bad = deepcopy(tz); bad.settings.sequence[1]["evolution"]["analysis"] = "static"            # load steps with pore water: not yet
        @test any(occursin("static analysis of M + H (mechanical, hydraulic)", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); pushfirst!(bad.settings.sequence, Dict{String,Any}("evolution" => Dict{String,Any}("analysis" => "dynamic")))
        @test isempty(check_case(bad).errors)                                         # a consolidation after another period
        bad = deepcopy(tz); set_option!(bad, "fields.T", "on")                    # no THM coupling yet
        @test any(occursin("THM (thermo-hydro-mechanical)", e) && occursin("not yet", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); bad.settings.run["analysis"] = "consolidation"           # the old form: refused, not ignored
        @test any(occursin("run.analysis", e) for e ∈ check_case(bad).errors)
        Bd = discretum(TriMesh(rectangle_triangles((1.0, 10.0), (1, 4))...; element=T7Element()), vm, 1000.0;   # a dry
                  domain(; bottom=Roller())...)
        @test !haskey(Bd.unknowns, :pw) && !haskey(Bd.unknowns, :T)                       # no pore pressure, nor temperature
        dz = deepcopy(tz)                                           # a drained group: no member, the sides untouched
        push!(dz.layout.groups, Zone("drain", Block([-0.1, -0.1], [1.1, 0.1])))
        dz.settings.groups["drain"] = "drained"
        Bg, gz = case_discretum(dz), case_groups(dz, Bz.mesh.x[1:Bz.mesh.nv], Bz.mesh.e2n[1:3, :])
        g0 = case_groups(tz, Bz.mesh.x[1:Bz.mesh.nv], Bz.mesh.e2n[1:3, :])
        @test PFEMlasm.node_fixed(Bg) == PFEMlasm.node_fixed(Bz) && gz.member == g0.member && gz.held == g0.held   # not a mechanical group
        fl = hydraulic_points(Bg)
        @test all(i -> fl.held[i] == (Bg.mesh.x[i][2] > 10 - 1e-9 || Bg.mesh.x[i][2] < 1e-9), 1:Bg.mesh.nv)
        Br = case_discretum(tz)                                          # the remesh keeps each particle's pore pressure
        Br.unknowns.pw.pw .= [1.0e3 * x[2] for x ∈ Br.mesh.x[1:Br.mesh.nv]]
        remesh!(Br; smooth=0.0)
        @test maximum(abs(Br.unknowns.pw.pw[i] - 1.0e3 * Br.mesh.x[i][2]) for i ∈ 1:Br.mesh.nv) < 1e-9
        tz.settings.sequence[1]["evolution"]["duration"], tz.settings.sequence[1]["sequence"]["dt"] = 982.0, 98.2   # T = 0.1 in 10 steps, against the series
        set_option!(tz, "output.status", "off")
        Bt, r = run_case(tz)
        its = only(r).iterations
        cv = 1.0e-5 / 9810 / (0.3 / 2.2e9 + 1 / 1.0e7)
        p0 = 1.0e4 * 1.0e-7 / (0.3 / 2.2e9 + 1.0e-7)
        se(ζ) = sum(2p0 / m * sin(m * ζ / 10) * exp(-m^2 * 982 * cv / 100) for m ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        Z  = [Bt.mesh.x[i][2] - Bt.unknowns.u.u[i][2] for i ∈ 1:Bt.mesh.nv]
        @test length(its) == 10 && maximum(abs.(Bt.unknowns.pw.pw .- se.(10 .- Z))) < 0.02 * 1.0e4   # ΔT = 0.01 (backward Euler)
        test_figure("terzaghi_case", "The Terzaghi case file (test/case/terzaghi) through run_case, to T = 0.1 in 10 steps: " *
                                     "the pore pressure against the series with a compressible fluid (within 2 % of q).") do
            fig = Figure(size=(560, 440))
            zz  = range(0, 10, 200)
            ax  = Axis(fig[1, 1]; xlabel="pw [kPa]", ylabel="z [m]")
            lines!(ax, se.(10 .- zz) ./ 1e3, zz; color=:black, label="series")
            scatter!(ax, Bt.unknowns.pw.pw ./ 1e3, Z; color=:orangered, markersize=5, label="PFEMlasm")
            axislegend(ax; position=:lb)
            fig
        end
    end

    @testset "unsaturated: retention models and Liakopoulos's drainage (Liu et al. 2024, §4.3)" begin
        @test saturation(Saturated(), -1e4) == 1 && relative_conductivity(Saturated(), 0.5) == 1
        m = Liakopoulos()                                    # Eq 60, s in Pa
        @test saturation(m, -1e4) ≈ 1 - 1.9722e-11 * 1e4^2.4279
        @test relative_conductivity(m, 0.95) ≈ 1 - 2.207 * 0.05^1.0121
        @test saturation(m, 100.0) == 1
        vg = VanGenuchten(; pref=5e4, λ=0.09)                # at s = pref: Se = 2^−λ
        @test saturation(vg, -5e4) ≈ 2^-0.09 && relative_conductivity(vg, 1.0) ≈ 1
        lin = LinearRetention(; av=1e-5, Smin=0.2, krs=1e-3) # Eqs 24, 26: krs at the residual suction (0.8/av)
        @test saturation(lin, -1e4) ≈ 0.9 && saturation(lin, -1e6) == 0.2
        @test relative_conductivity(lin, 0.2) ≈ 1e-3 && relative_conductivity(lin, 0.6) ≈ 1e-3^0.5
        @test PFEMlasm.moisture_capacity(m, -1e4) ≈ 1.9722e-11 * 2.4279 * 1e4^1.4279 rtol=1e-6
        # the column drains through its base: the top desaturates and settles, the water leaves the mixture
        E, ν, ρs, ρw, n0, k = 1.3e6, 0.4, 2000.0, 1000.0, 0.2975, 4.5e-6
        Ku, Gu = get_elastic_moduli(E, ν)
        mesh = TriMesh(rectangle_triangles((0.1, 1.0), (2, 5))...; element=T7Element())
        all_, base_ = Inside(everywhere()) => Drained(), at_z(0.0) => Drained()
        column(g) = discretum(mesh, VonMises{Float64,2}(Gu, Ku, 0.0, 1e12, 1e12), ρs; G=9.81, water=Water(; ρw),
                         L=[0.1, Inf], sides=[:left => Roller(), :right => Roller(), :bottom => Fixed()],
                         on=[g], skeleton=(; n=n0, k, retention=m), fields=(:u, :pw))
        B  = column(all_)                                            # drained everywhere: the weight on the skeleton
        nv = B.mesh.nv
        solve_period!(B, (:u, :pw), "quasi-static"; duration=1.0, Δt=1.0)
        @test maximum(abs, B.unknowns.pw.pw) == 0
        mass = body_mass(B)
        base = column(base_).progress.conditions           # then through its base only: the period's conditions
        solve_period!(B, (:u, :pw), "quasi-static"; duration=600.0, Δt=120.0, conditions=base)
        @test B.progress.conditions === base && B.progress.load.conditions == base   # in force, and the load reached under them
        top = argmax(i -> B.mesh.x[i][2], 1:nv)
        @test -6e3 < B.unknowns.pw.pw[top] < -2e3                        # the 1D reference: −4.2 kPa at 5 min, −5.3 at 10
        @test saturation(m, B.unknowns.pw.pw[top]) < 1 && B.unknowns.u.u[top][2] < 0
        @test body_mass(B) < mass
        test_figure("unsaturated", "Retention: saturation and relative conductivity of the three models against suction " *
                                   "(Liakopoulos: Liu et al. Eq 60); and Liakopoulos's column after 10 minutes of drainage " *
                                   "through its base, the suction at the top within the 1D reference's range (−4.2 … −5.3 kPa).") do
            fig = Figure(size=(1100, 400))
            s   = 10 .^ range(2, 6, 200)
            ax  = Axis(fig[1, 1]; xscale=log10, xlabel="suction s [Pa]", ylabel="S")
            ax2 = Axis(fig[1, 2]; xlabel="S", ylabel="k_r", yscale=log10)
            for (mod, name) ∈ ((m, "Liakopoulos"), (vg, "van Genuchten"), (lin, "linear"))
                S = saturation.(Ref(mod), -s)
                lines!(ax, s, S; label=name)
                Sr = range(max(minimum(S), 0.2), 1, 100)
                lines!(ax2, Sr, max.(relative_conductivity.(Ref(mod), Sr), 1e-6))
            end
            ylims!(ax, 0, 1.02)                                     # Liakopoulos's fit goes negative past its range
            axislegend(ax; position=:lb)
            ax3 = Axis(fig[1, 3]; xlabel="pw [kPa]", ylabel="z [m]", title="column after 10 min")
            scatter!(ax3, B.unknowns.pw.pw ./ 1e3, getindex.(B.mesh.x[1:nv], 2); markersize=6)
            fig
        end
    end
    @testset "held pore pressures follow the period's ramp, as every load" begin
        # they were held in full from the start of a ramped period (until 2026-11-17)
        xv, tri = rectangle_triangles((1.0, 1.0), (2, 2))
        top = at_z(1.0) => HeldPressure(; p=1.0e4)
        B   = discretum(TriMesh(xv, tri; element=T6Element()), vm, 2000.0; G=0.0, fields=(:pw,),
                        skeleton=(; n=0.3, k=1e-6), on=[top])
        itop = [i for i ∈ 1:B.mesh.nv if B.mesh.x[i][2] > 1 - 1e-9]
        seen = Dict{Float64,Float64}()
        after(D, s) = (seen[round(D.progress.t; digits=6)] = D.unknowns.pw.pw[itop[1]])
        solve_period!(B, (:pw,), "quasi-static"; duration=3.0, Δt=1.0, loading=Ramp(2.0), after, adaptive=false)
        @test seen[1.0] ≈ 5.0e3 && seen[2.0] ≈ 1.0e4 && seen[3.0] ≈ 1.0e4
    end
    @testset "a per-point conductivity: two layers in series" begin
        # k varying point by point (set_properties!): a column of k₁ below, k₂ above, held at p = 0 at its base and q at
        # its top, no gravity; steady, the pressure at the interface is the series' q (H/2)/k₁ / ((H/2)/k₁ + (H/2)/k₂)
        xv, tri = rectangle_triangles((1.0, 2.0), (1, 8))
        top = at_z(2.0) => HeldPressure(; p=1.0e4)
        bot = at_z(0.0) => HeldPressure(; p=0.0)
        B   = discretum(TriMesh(xv, tri; element=T6Element()), vm, 2000.0; G=0.0, fields=(:pw,),
                        skeleton=(; n=0.3, k=1e-5), on=[top, bot])
        k1, k2 = 1.0e-5, 4.0e-5
        set_properties!(B; k=map(x -> x[2] < 1 ? k1 : k2, property_points(B)))
        solve_period!(B, (:pw,), "quasi-static"; duration=200.0, Δt=20.0, adaptive=false)
        mid = findfirst(i -> abs(B.mesh.x[i][2] - 1.0) < 1e-9, 1:B.mesh.nv)
        @test B.unknowns.pw.pw[mid] ≈ 1.0e4 * (1 / k1) / (1 / k1 + 1 / k2) rtol=1e-3
    end
end
