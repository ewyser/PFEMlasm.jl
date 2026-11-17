# Heat, thermo-mechanics and thermo-hydraulics.

@testset "thermal" begin
    @testset "a refused rigid-body step (heat, Darcy, thermo-flow) leaves the body as it was" begin
        m   = TriMesh(rectangle_triangles((0.1, 1.0), (1, 4))...; element=T6Element())
        top = target("top", at_z(1.0), HeldTemperature(; T=1.0))
        dr  = target("drain", at_z(1.0), Drained())
        th  = [top.condition]
        hy  = [dr.condition]
        dry, wet = Skeleton(; ρs=1.0, cs=2.0e6, κs=2.0), Skeleton(; ρs=1.0, cs=2.0e6, κs=2.0, n=0.3, k=1.0e-4)
        water = Water(; Kw=1.0e7)
        for (U, physics, groups) ∈ (((:T,), Physics(; skeleton=dry, unknowns=(:T,), conditions=Conditions(; groups=th)), [top]),
                                    ((:pw,), Physics(; skeleton=wet, water, unknowns=(:pw,), conditions=Conditions(; G=0.0, groups=hy)), [dr]),
                                    ((:T, :pw), Physics(; skeleton=wet, water, unknowns=(:T, :pw),
                                                        conditions=Conditions(; G=0.0, groups=[th; hy])), [top, dr]))
            Bq = mesh_discretum(m, continuum(physics; groups))
            Bq.hydraulic === nothing || (Bq.hydraulic.pw .= 1.0e4)
            fields(B) = (B.thermal === nothing ? nothing : copy(B.thermal.T), B.hydraulic === nothing ? nothing : copy(B.hydraulic.pw))
            start = Ref{Any}(nothing)                                # the period's initial state (Darcy's held values set)
            after = (B, s) -> s.step == 0 && (start[] = fields(B))
            @test_throws "not converged" solve_period!(Bq, U, "quasi-static"; duration=1.0e3, Δt=1.0e3, itmax=1, after)
            @test fields(Bq) == start[] && (Bq.thermal === nothing) == (:T ∉ U) && (Bq.hydraulic === nothing) == (:pw ∉ U)                           # capped: refused, an error at a fixed step (until
                                                                     # 2026-11-16 the unconverged iterate was left in the body)
            @test Bq.progress.interrupted && Bq.progress.solved == 0                   # left part way: no problem takes it again (one
            @test_throws ArgumentError Problem(Bq)                   # would have rerun the period on the moved body)
        end
    end

    @testset "heat transfer with freezing on a rigid body (thermal step 1, dump/thermal/heat_check.jl)" begin
        H, κ, C = 1.0, 2.0, 2.0e6                                   # conduction from a held top: the series solution
        D  = κ / C
        series(ζ, τ) = sum(2 / M * sin(M * ζ / H) * exp(-M^2 * τ) for M ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        m  = TriMesh(rectangle_triangles((0.1, H), (1, 10))...; element=T6Element())
        top = target("top", at_z(H), HeldTemperature(; T=1.0))
        Br = mesh_discretum(m, continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ), unknowns=(:T,), conditions=Conditions(; groups=[top.condition])); groups=[top]))   # rigid
        solve_period!(Br, (:T,), "quasi-static"; duration=0.1H^2 / D, Δt=0.002H^2 / D)
        T  = Br.thermal.T
        z  = getindex.(m.x[1:m.nv], 2)
        @test maximum(abs.(T .- (1 .- series.(H .- z, 0.1)))) < 6.0e-3              # measured 3.5e-3 (Δt's: first order)
        Tc = copy(T)
        base, conv = target("base", at_z(0.0), HeldTemperature(; T=0.0)), target("top", at_z(H), Convection(; h=10.0, Ta=1.0))
        th = continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=C, κs=κ), unknowns=(:T,), conditions=Conditions(; groups=[base.condition, conv.condition])); groups=[base, conv])
        Br = mesh_discretum(m, th)                                           # steady state, a convective top: linear, exact
        solve_period!(Br, (:T,), "quasi-static"; duration=1.0e12, Δt=1.0e12)
        T  = Br.thermal.T
        @test maximum(abs.(T .- 10 .* z ./ 12)) < 1.0e-6
        test_figure("heat_conduction", "Heat on a rigid column (T6, 10 elements), left: conduction from a held top at " *
                                       "τ = 0.1 against the series (within 6e-3, first order in Δt); right: steady state under " *
                                       "a convective top (h = 10, Tₐ = 1), linear, exact to 1e-6.") do
            fig = Figure(size=(900, 420))
            zz  = range(0, H, 200)
            ax  = Axis(fig[1, 1]; xlabel="T", ylabel="z [m]", title="conduction, τ = 0.1")
            lines!(ax, 1 .- series.(H .- zz, 0.1), zz; color=:black, label="series")
            scatter!(ax, Tc, z; color=:orangered, markersize=6, label="PFEMlasm")
            axislegend(ax; position=:lt)
            ax2 = Axis(fig[1, 2]; xlabel="T", ylabel="z [m]", title="steady, convective top")
            lines!(ax2, 10 .* zz ./ 12, zz; color=:black)
            scatter!(ax2, T, z; color=:orangered, markersize=6)
            fig
        end
        mb  = TriMesh(rectangle_triangles((1.0, 1.0), (4, 4))...; element=T6Element())   # energy, with latent heat
        all_ = target("all", everywhere(), Convection(; h=50.0, Ta=278.15))
        Pb  = continuum(Physics(; skeleton=Skeleton(; n=0.37, ρs=2650.0, cs=835.0, κs=9.0, freezing=ExponentialSFCC()),
                                unknowns=(:T,), conditions=Conditions(; groups=[all_.condition])); groups=[all_])
        th  = thermal_points(Pb, mb)
        geo = FiniteElements(mb)
        Bb  = mesh_discretum(mb, Pb)
        Bb.thermal.T .= 268.15; Tn = copy(Bb.thermal.T)
        solve_period!(Bb, (:T,), "quasi-static"; duration=2.0e4, Δt=2.0e4)
        T   = Bb.thermal.T
        E   = heat_content(mb, geo, th, T, Tn)
        Q   = 2.0e4 * sum(th.h[k] * norm(mb.x[a] - mb.x[b]) * (th.Ta[k] - (T[a] + T[b]) / 2) for (k, (a, b)) ∈ enumerate(th.edges))
        @test abs(E / Q - 1) < 1.0e-8 && minimum(T) < 273.15           # still partly frozen
        vg = Physics(; skeleton=Skeleton(; freezing=VanGenuchtenSFCC())).skeleton.freezing   # bound to the ice and water
        @test liquid_saturation(vg, 274.15) == 1 && 0 < liquid_saturation(vg, 272.15) < 1
        @test_throws ArgumentError liquid_saturation(VanGenuchtenSFCC(), 272.15)    # not bound: no ρc, Lf of its own
        sf = with_ice(VanGenuchtenSFCC(; λ=0.4), Ice(), Water())      # the slope against a difference quotient
        @test isapprox(saturation_slope(sf, 272.85), (liquid_saturation(sf, 272.85 + 1e-6) - liquid_saturation(sf, 272.85 - 1e-6)) / 2e-6; rtol=1e-5)
    end

    @testset "thermo-mechanics, monolithic (thermal step 2, dump/thermal/tm_check.jl)" begin
        withT = (; unknowns=(:u, :T), skeleton=(; cs=2.0e6, κs=2.0))   # a body with a temperature among its fields
        β, b = 1.0e-4, 1.0e-4 * 50                                   # free heating, rollers on the left and the base
        mesh() = TriMesh(rectangle_triangles((1.0, 1.0), (2, 2))...; element=T6Element())   # one per body: relax! moves it
        m  = mesh()
        B  = discretum(m, VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0; withT..., domain(; left=Roller(), bottom=Roller())...)
        all_ = target("all", everywhere(), HeldTemperature(; T=50.0); boundary=false)
        th = continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=2.0e6, κs=2.0, β), unknowns=(:T,), conditions=Conditions(; groups=[all_.condition]));
                       groups=[all_])
        _, ok, _ = P.relax!(B, SVector(0.0, 0.0); thermal=th, Δt=1.0)
        ν  = (3K - 2G) / (2(3K + G))
        @test ok === :converged && isapprox(maximum(n -> n[1], B.mechanical.u), exp((1 + ν) * b) - 1; rtol=1e-7) && all(==(50.0), B.thermal.T)
        @test isapprox(sum(t -> get_tensor(t)[3, 3], B.state.τ) / length(B.state.τ), -2G * (1 + ν) * b; rtol=1e-7)
        B2 = discretum(mesh(), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0; withT...,    # all sides rollers: p = 3KβΔT, at rest
                  domain((1, 1); left=Roller(), right=Roller(), bottom=Roller(), top=Roller())...)
        _, ok, _ = P.relax!(B2, SVector(0.0, 0.0); thermal=th, Δt=1.0)
        @test ok === :converged && all(t -> isapprox(t.p, 3K * b; rtol=1e-10), B2.state.τ)
        m4 = mesh()
        B4 = discretum(m4, vm, 1000.0; withT..., domain((Inf, 1); left=Roller(), bottom=Roller())...,                # adiabatic shear heating,
                  groups=[target("top", at_z(1.0), Roller())])                                        # pressed by its top's particles
        th4 = continuum(Physics(; skeleton=Skeleton(; ρs=1.0, cs=2.0e6, κs=0.0, χ=1.0), unknowns=(:T,)))
        heating = Tuple{Float64,Float64}[]                            # (measured, expected) ΔT of each step
        for k ∈ 1:15
            Hn, Tn, Jn = 1 - (k - 1) * 0.002, copy(B4.thermal.T), sum(B4.state.J) / length(B4.state.J)
            _, ok, _ = P.relax!(B4, SVector(0.0, 0.0); thermal=th4, Δt=1.0, plastic=true,
                              guess=[SVector(0.0, x[2] > Hn - 1e-9 ? -0.002 : 0.0) for x ∈ B4.mesh.x])
            @test ok === :converged
            τz = sum(t -> get_tensor(t)[2, 2], B4.state.τ) / length(B4.state.τ)
            push!(heating, (sum(B4.thermal.T .- Tn) / length(Tn), abs(τz) * log(Hn / (Hn - 0.002)) / Jn / 2.0e6))
            if k == 15                                                # flowing: C ΔT = |τzz| Δln λ/Jₙ, uniform
                @test isapprox(heating[end][1], heating[end][2]; rtol=1e-4)
                # measured 5e-6 here, 5e-10 by step 30 (the flow settling)
            end
        end
        test_figure("shear_heating", "Adiabatic shear heating of a block compressed 0.2 % per step (von Mises, χ = 1): the " *
                                     "mean temperature rise of each step against C ΔT = |τzz| Δln λ/Jₙ, the plastic work once " *
                                     "the block flows (tested at step 15, within 1e-4); elastic steps heat nothing.") do
            fig = Figure(size=(560, 400))
            ax  = Axis(fig[1, 1]; xlabel="step", ylabel="ΔT per step [K]")
            scatterlines!(ax, first.(heating); color=:orangered, label="PFEMlasm")
            lines!(ax, last.(heating); color=:black, linestyle=:dash, label="|τzz| Δln λ/(Jₙ C)")
            axislegend(ax; position=:lt)
            fig
        end
        @test plastic_work(KirchhoffStress(1.0, zero(SVector{6,Float64})), KirchhoffStress(1.0, zero(SVector{6,Float64})), vm) == 0
    end

    @testset "thermal cases: a frozen inclusion, its edge at the mean heat, heat analysis through run_case" begin
        lay  = Layout(; L=[1.0, 0.5], nel=[10, 5], ni=1,
                        zones=[Zone("soil", Block([0.0, 0.0], [1.0, 0.5])), Zone("ice", Block([0.4, 0.15], [0.6, 0.35]))],
                        groups=[Zone("left", Block([-0.01, -0.01], [0.01, 0.51]))])
        pr   = Dict("n0" => 0.37, "kappa_s" => 9.0)
        case = Case(lay, Settings(; zones=Dict("soil" => merge(pr, Dict("T0" => 278.15)), "ice" => merge(pr, Dict("T0" => 268.15))),
                                    groups=Dict("left" => "temperature"), group_values=Dict("left" => Dict("T" => 278.15)),
                                    options=Dict("mesh" => Dict("sizing" => "h", "h" => 0.05, "element" => "T3"),
                                                 "thermal" => Dict("status" => "on", "sfcc" => "exponential"), "plot" => Dict("status" => "off"),
                                                 "mechanical" => Dict("status" => "off")),   # thermal alone: heat through the rigid body
                                    sequence=[Dict("analysis" => "quasi-static", "duration" => 2000.0, "steps" => Dict("dt" => 500.0))]))
        @test isempty(check_case(case).errors)
        B = case_discretum(case)
        Te = sort(unique(B.thermal.T))                                       # the inclusion's edge at the mean heat content:
        @test length(Te) == 3 && Te[[1, 3]] == [268.15, 278.15] && 272.15 < Te[2] < 273.15   # in the freezing range
        @test isempty(case_groups(case, B.mesh.x[1:B.mesh.nv], B.mesh.e2n[1:3, :]).held)   # no mechanical group
        B, r = run_case(case)
        its = only(r).iterations
        @test length(its) == 4 && 268.15 < minimum(B.thermal.T) < 273.15 && maximum(B.thermal.T) ≤ 278.15 + 1e-9
        test_figure("frozen_inclusion", "A frozen inclusion (268.15 K) in soil at 278.15 K, heated from the left, after 2000 s " *
                                        "through run_case: the temperature at the vertices, between 268.15 and 278.15 K.") do
            fig = Figure(size=(800, 420))
            ax  = Axis(fig[1, 1]; aspect=DataAspect(), title="T after 2000 s")
            mesh_lines!(ax, B.mesh.x, B.mesh.e2n)
            s   = vertex_field!(ax, B.mesh.x[1:B.mesh.nv], B.thermal.T; colormap=:thermal, colorrange=(268.15, 278.15), markersize=8)
            Colorbar(fig[1, 2], s; label="T [K]")
            fig
        end
        rigid = Dict("mechanical" => Dict("status" => "off"))
        quasi = [Dict("analysis" => "quasi-static")]
        @test any(occursin("no physics", e) for e ∈ check_case(Case(lay, Settings(; options=rigid, sequence=quasi))).errors)
        @test any(occursin("nothing evolves", e)                            # thermal alone: no static period
                  for e ∈ check_case(Case(lay, Settings(; options=merge(rigid, Dict("thermal" => Dict("status" => "on")))))).errors)
    end

    @testset "thermo-hydraulic: heat carried by the water through freezing soil (T + H)" begin
        L, n, Cs, κs, Kh = 1.0, 0.37, 2650 * 835.0, 9.0, 7.11e-4
        m  = TriMesh(rectangle_triangles((L, 0.05), (40, 1))...; element=T3Element())
        ends = [Group("left", at_x(0.0)), Group("right", at_x(L))]
        th = [GroupCondition("left", HeldTemperature(; T=1.0)), GroupCondition("right", HeldTemperature(; T=0.0))]
        sk = Skeleton(; n, ρs=2650.0, cs=835.0, κs, k=Kh)
        rigid(U, hg=GroupCondition[]) = mesh_discretum(m, Continuum(Space(; groups=ends), Time(), Physics(; skeleton=sk, water=Water(; Kw=1e8),
                                                    unknowns=U, conditions=Conditions(; G=0.0, groups=[th; hg]))))   # a horizontal strip
        Ba, Bb = rigid((:T,)), rigid((:T, :pw))   # no flow: the conduction alone, as the heat alone
        solve_period!(Ba, (:T,), "quasi-static"; duration=2e4, Δt=1e3)
        solve_period!(Bb, (:T, :pw), "quasi-static"; duration=2e4, Δt=1e3)
        @test Ba.thermal.T == Bb.thermal.T
        p1 = 80.0                                             # uniform flow: pw linear, the steady advected profile (Pe ≈ 4.2)
        Bf = rigid((:T, :pw), [GroupCondition("right", Drained()), GroupCondition("left", HeldPressure(; p=p1))])
        solve_period!(Bf, (:T, :pw), "quasi-static"; duration=1e12, Δt=1e12)
        T, pw = Bf.thermal.T, Bf.hydraulic.pw
        x  = getindex.(m.x[1:m.nv], 1)
        Pe = 1000 * 4200.0 * Kh * p1 / (1000 * 9.81 * L) * L / ((1 - n) * κs + n * 0.6)
        @test maximum(abs.(pw .- p1 .* (1 .- x ./ L))) < 1e-6 * p1
        @test 4 < Pe < 4.5 && maximum(abs.(T .- (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1))) < 2e-3   # Galerkin, Pe_h ≈ 0.05
        @test ice_conductivity(50.0, 0.37, 0.05) == 1e-6 && ice_conductivity(50.0, 0.37, 1.0) == 1.0 && ice_conductivity(0.0, 0.37, 0.05) == 1.0
        test_figure("thermo_hydraulic", "Heat carried by uniform flow along a 1 m strip (Péclet 4.2): the steady temperature " *
                                        "against (e^Pe − e^(Pe x/L))/(e^Pe − 1) (within 2e-3), the pore pressure linear; and " *
                                        "the ice impedance k_r = max(10^(−nΩ(1−S_l)), 1e-6) for Ω = 50.") do
            fig = Figure(size=(1100, 380))
            xx  = range(0, L, 200)
            ax  = Axis(fig[1, 1]; xlabel="x [m]", ylabel="T", title="steady advection–diffusion")
            lines!(ax, xx, (exp(Pe) .- exp.(Pe .* xx ./ L)) ./ (exp(Pe) - 1); color=:black, label="exact")
            lines!(ax, xx, 1 .- xx ./ L; color=:gray, linestyle=:dash, label="no flow")
            scatter!(ax, x, T; color=:orangered, markersize=5, label="PFEMlasm")
            axislegend(ax; position=:lb)
            ax2 = Axis(fig[1, 2]; xlabel="x [m]", ylabel="pw [Pa]", title="pore pressure")
            lines!(ax2, [0, L], [p1, 0]; color=:black)
            scatter!(ax2, x, pw; color=:orangered, markersize=5)
            ax3 = Axis(fig[1, 3]; xlabel="S_l", ylabel="k_r", yscale=log10, title="ice impedance, n = 0.37")
            Sl  = range(0, 1, 200)
            lines!(ax3, Sl, ice_conductivity.(50.0, 0.37, Sl))
            fig
        end
    end
    @testset "a field a later period brings starts from its initial value" begin
        # a temperature brought by period 2 started at 0 K, and no initial value could be given (until 2026-11-17)
        vm1   = VonMises{Float64,2}(5e6, 1e7, 0.0, 1e12, 1e12)
        space = Space(; L=[1.0, 1.0], zones=[Zone("s", Block([0.0, 0.0], [1.0, 1.0]))])
        sk    = Skeleton(; model=vm1, ρs=2000.0, cs=1000.0, κs=2.0)
        cnd   = Conditions(; sides=["bottom" => Fixed()])
        P1, P2 = Physics(; skeleton=sk, unknowns=(:u,), conditions=cnd), Physics(; skeleton=sk, unknowns=(:u, :T), conditions=cnd)
        steps = [LoadSteps(1), TimeSteps(1.0)]
        D = discretize(Continuum(space, Time(; initial=Initial(; T=280.0), periods=[Period(), Period(; duration=1.0, physics=P2)]), P1);
                       h=0.5, steps)
        @test all(==(280.0), D.thermal.T)
        @test_throws ArgumentError Continuum(space, Time(; periods=[Period(), Period(; duration=1.0, physics=P2)]), P1)
        D = discretize(Continuum(space, Time(; periods=[Period()]), P1); h=0.5, steps=[LoadSteps(1)])   # through extend!
        @test_throws ArgumentError extend!(D, [Period(; duration=1.0, physics=P2)]; steps=[TimeSteps(1.0)])
        @test D.thermal === nothing && length(D.steps) == 1                       # a refused extension changes nothing
        extend!(D, [Period(; duration=1.0, physics=P2)]; steps=[TimeSteps(1.0)], initial=Initial(; T=275.0))
        @test all(==(275.0), D.thermal.T)
        @test_throws ArgumentError extend!(D, [Period(; duration=1.0)]; steps=[TimeSteps(1.0)], initial=Initial(; T=1.0))
    end
end
