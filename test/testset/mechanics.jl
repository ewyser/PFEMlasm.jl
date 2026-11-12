# Mechanics: elastic columns against exact solutions and convergence rates, the mixed formulation, plasticity with a cap, failed relaxations.

@testset "mechanics" begin
    @testset "hypoelastic law: column, displacement and mixed" begin
        for mixed ∈ (false, true)
            xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))
            B  = Body(TriMesh(xv, tri), vm, 1000.0; law=HypoelasticSolid(), fixed=roll(1.0))
            Z  = vec(getindex.(Geometry(B.mesh).xq, 2))
            it, ok, outer = relax!(B, SVector(0.0, -10.0); mixed)
            ex = -1.0e4 .* (8.0 .- Z)
            @test ok && eltype(B.ϵ) <: InfinitesimalStrain
            @test norm(vec(quadrature_field(B, :σzz)) .- ex) / norm(ex) < 2e-5
            test_figure("hypoelastic_column_" * (mixed ? "mixed" : "displacement"),
                        "The hypoelastic law on the self-weight column ($(mixed ? "mixed T7/P1disc" : "displacement") " *
                        "formulation): σzz − σzz exact at the quadrature points, relative to ρ₀gH; within 2e-5 overall.") do
                fig = Figure(size=(500, 420))
                ax  = Axis(fig[1, 1]; xlabel="(σzz − σzz,exact)/ρ₀gH", ylabel="Z [m]", title=mixed ? "mixed" : "displacement")
                scatter!(ax, (vec(quadrature_field(B, :σzz)) .- ex) ./ 8e4, Z; markersize=5)
                fig
            end
        end
    end

    @testset "self-weight column, uniaxial strain: σzz = −ρ₀g(H − Z) exactly" begin
        W, H, ρ, g = 1.0, 8.0, 1000.0, 10.0
        xv, tri = rectangle_triangles((W, H), (1, 8))
        B   = Body(TriMesh(xv, tri), vm, ρ; fixed=roll(W))
        Z   = vec(getindex.(Geometry(B.mesh).xq, 2))
        its = load!(B; G=g, lstps=1)
        σzz = [get_tensor(B.τ[i], Val(2))[2, 2] / B.J[i] for i ∈ eachindex(B.τ)]
        @test norm(σzz .+ ρ * g .* (H .- Z)) / norm(ρ * g .* (H .- Z)) < 2e-5   # 1.2e-5 measured
        test_figure("selfweight_column", "Self-weight column, T7, uniaxial strain: the Cauchy σzz (τzz/J) against −ρ₀g(H − Z), " *
                                         "and the error relative to ρ₀gH (2e-5 overall).") do
            fig = Figure(size=(900, 420))
            ax  = Axis(fig[1, 1]; xlabel="σzz [kPa]", ylabel="Z [m]")
            lines!(ax, [-ρ * g * H / 1e3, 0.0], [0.0, H]; color=:black, label="exact")
            scatter!(ax, σzz ./ 1e3, Z; color=:orangered, markersize=5, label="PFEMlasm")
            axislegend(ax; position=:lt)
            ax2 = Axis(fig[1, 2]; xlabel="(σzz − σzz,exact)/ρ₀gH", ylabel="Z [m]")
            scatter!(ax2, (σzz .+ ρ * g .* (H .- Z)) ./ (ρ * g * H), Z; markersize=5)
            fig
        end
        # the cap of a step: `stall` times the most an accepted step took. Elastic steps all take about as many
        # iterations, so a cap of half of that refuses every later step and its splits; a fixed `itmax` overrides it.
        Bc = Body(TriMesh(xv, tri), vm, ρ; fixed=roll(W))
        @test length(load!(Bc; G=g, lstps=2, verbose=false)) == 2
        Bc = Body(TriMesh(xv, tri), vm, ρ; fixed=roll(W))
        @test_throws ErrorException redirect_stderr(devnull) do
            load!(Bc; G=g, lstps=2, stall=0.5, split=2, verbose=false)
        end
        Bc = Body(TriMesh(xv, tri), vm, ρ; fixed=roll(W))
        @test length(load!(Bc; G=g, lstps=2, stall=0.5, itmax=1_000_000, verbose=false)) == 2
    end

    @testset "Coombs et al. (2018) §4.1 elastic column: convergence rates" begin
        # 50 × 2 m, E = 1 MPa, ν = 0, ρ₀ = 80, g = 10 in 50 steps; error Eq 44. Measured (dump/column/coombs.jl):
        # T3 0.0688 → 0.0336 (rate 1.03; Coombs' Q4 ≈ 0.071 → 0.035), T6 2.54e-4 → 6.18e-5 (rate 2.04)
        W, l0, ρ = 2.0, 50.0, 80.0
        Kc, Gc = get_elastic_moduli(1.0e6, 0.0)
        el_model = VonMises{Float64,2}(Gc, Kc, 0.0, 1.0e12, 1.0e12)
        # held by its sides, or by three roller groups picked on the case (walls and base, the domain's sides free): the
        # rollers' directions from their nodes, the corners held by two groups, the diagonals' middle nodes between the
        # two walls' groups left free; then the same nodes held and the same stresses, bit for bit
        e = 1.0e-6
        rollers = Case(Layout(; L=[W, l0], nel=[1, 8], zones=[Zone("column", Block([0, 0], [W, l0]))],
                              groups=[Zone("left", Block([-e, -e], [e, l0 + e])), Zone("right", Block([W - e, -e], [W + e, l0 + e])),
                                      Zone("base", Block([-e, -e], [W + e, e]))]),
                       Settings(; groups=Dict("left" => "roller", "right" => "roller", "base" => "roller")))
        function coombs_column(el, nz; groups=false)
            xv, tri = rectangle_triangles((W, l0), (1, nz))
            mesh = TriMesh(xv, tri; element=el)
            B   = groups ? Body(mesh, el_model, ρ; groups=case_groups(rollers, xv, tri)) : Body(mesh, el_model, ρ; fixed=roll(W))
            geo = Geometry(B.mesh)
            Z, V = vec(getindex.(geo.xq, 2)), vec(geo.dΩ)
            load!(B; G=10.0, lstps=50, verbose=false)
            σzz = [get_tensor(B.τ[i], Val(2))[2, 2] / B.J[i] for i ∈ eachindex(B.τ)]
            return B, sum(abs.(σzz .+ ρ * 10.0 .* (l0 .- Z)) .* V) / (ρ * 10.0 * l0 * W * l0)
        end
        errors = []                                                      # (element, [e4, e8]) for the figure
        for (el, rate, e8) ∈ ((T3Element(), 1.03, 0.0336), (T6Element(), 2.04, 6.18e-5))
            (_, e4), (Bs, e) = coombs_column(el, 4), coombs_column(el, 8)
            @test log2(e4 / e) ≈ rate atol=0.05
            @test e ≈ e8 rtol=0.02
            Bg, eg = coombs_column(el, 8; groups=true)
            @test Bg.fixed == Bs.fixed && Bg.τ == Bs.τ && eg == e
            push!(errors, (el, [e4, e]))
        end
        test_figure("coombs_convergence", "Coombs et al. (2018) §4.1 elastic column, 4 and 8 elements high: the stress error " *
                                          "(their Eq 44) against the element height. T3 converges at h¹, T6 at h²; the dashed " *
                                          "lines are those slopes.") do
            fig = Figure(size=(520, 420))
            ax  = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="element height h [m]", ylabel="error (Eq 44)")
            h   = [l0 / 4, l0 / 8]
            for (el, e) ∈ errors
                scatterlines!(ax, h, e; label=string(nameof(typeof(el))))
                o = el isa T3Element ? 1 : 2
                lines!(ax, h, e[2] .* (h ./ h[2]) .^ o; color=:gray, linestyle=:dash)
            end
            axislegend(ax; position=:rb)
            fig
        end
        Bg, eg = coombs_column(T7Element(), 8; groups=true)                              # bubble nodes too
        @test Bg.fixed == coombs_column(T7Element(), 8)[1].fixed
    end

    @testset "loaded by held displacements only: pure shear of a box, free slip" begin
        xv, tri = rectangle_triangles((2.0, 1.0), (6, 3))
        box(x) = SVector(x[1] < 1e-9 || x[1] > 2.0 - 1e-9, x[2] < 1e-9 || x[2] > 1.0 - 1e-9)
        Bp = Body(TriMesh(xv, tri), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0; fixed=box)
        ε  = 1.0e-4                                                    # held components only; the inside starts at 0
        Δu = [SVector(-ε * (x[1] - 1.0), ε * (x[2] - 0.5)) .* Bp.fixed[n] for (n, x) ∈ enumerate(Bp.mesh.x)]
        it, ok = relax!(Bp, SVector(0.0, 0.0); guess=Δu)
        @test ok && it > 0
        @test maximum(n -> norm(Bp.u[n] - SVector(-ε * (xv[n][1] - 1.0), ε * (xv[n][2] - 0.5))), eachindex(xv)) < 1e-6 * ε
        @test all(t -> isapprox(get_τII(t), 2G * ε; rtol=1e-3), Bp.τ)  # Hencky: log(1 ± ε) ≈ ±ε to 1e-4
        test_figure("pure_shear", "Pure shear of a box by held displacements only (the inside starts at rest): the " *
                                  "displacement (arrows, exaggerated) and the stress τII/2Gε, uniform at 1 (to 1e-3).") do
            fig = Figure(size=(900, 380))
            ax  = Axis(fig[1, 1]; aspect=DataAspect(), title="displacement")
            mesh_lines!(ax, Bp.mesh.x, Bp.mesh.e2n)
            arrows2d!(ax, Point2f.(xv), Vec2f.(Bp.u[1:length(xv)] ./ ε .* 0.1))
            ax2 = Axis(fig[1, 2]; aspect=DataAspect(), title="τII / 2Gε")
            m   = plot_field!(ax2, Bp, [get_τII(t) / (2G * ε) for t ∈ Bp.τ]; colorrange=(0.99, 1.01))
            Colorbar(fig[1, 3], m)
            fig
        end
    end

    @testset "mixed T7/P1disc: column at ν = 0.4999, and P1 projection" begin
        Km, Gm = get_elastic_moduli(1.0e7, 0.4999)
        xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))
        Bm = Body(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 1000.0; fixed=roll(1.0))
        Z  = vec(getindex.(Geometry(Bm.mesh).xq, 2))
        it, ok, outer = relax!(Bm, SVector(0.0, -10.0); mixed=true)
        σzz = [get_tensor(Bm.τ[i], Val(2))[2, 2] / Bm.J[i] for i ∈ eachindex(Bm.τ)]
        ex  = -1.0e4 .* (8.0 .- Z)
        @test ok && 1 < outer < 20
        @test norm(σzz .- ex) / norm(ex) < 1e-6
        test_figure("mixed_column", "Nearly incompressible column (ν = 0.4999), mixed T7/P1disc: σzz against −ρ₀g(H − Z), " *
                                    "no locking (within 1e-6).") do
            fig = Figure(size=(500, 420))
            ax  = Axis(fig[1, 1]; xlabel="σzz [kPa]", ylabel="Z [m]")
            lines!(ax, ex ./ 1e3, Z; color=:black, label="exact")
            scatter!(ax, σzz ./ 1e3, Z; color=:orangered, markersize=5, label="PFEMlasm")
            axislegend(ax; position=:lt)
            fig
        end
        geo = Geometry(Bm.mesh)                      # a linear field projects onto itself
        lin = ntuple(q -> 2.0 + 3geo.xq[q, 5][1] - geo.xq[q, 5][2], Val(7))
        @test maximum(abs.(P.project_p1(geo, 5, lin) .- lin)) < 1e-12
        # only the increment is projected (Popov et al. Eq 59): a step-start pressure that is not linear in the element
        # stays where the trial pressure equals it; a linear increment is added to it exactly
        pn  = ntuple(q -> 1.0e4 * geo.xq[q, 5][1]^2, Val(7))
        K7  = ntuple(_ -> Km, Val(7))
        @test all(P.mixed_pressure(geo, 5, pn, pn, pn, K7, Inf) .== pn)
        @test maximum(abs.(P.mixed_pressure(geo, 5, pn, pn .+ lin, pn, K7, Inf) .- (pn .+ lin))) < 1e-9
    end

    @testset "Popov et al. (2025): Drucker–Prager with a tensile cap" begin
        g = cap_geometry(30π / 180, 10π / 180, 1.0e6, -5.0e5)       # their 0D test (Table 1)
        @test first(cap_yield(g, 0.0, -5.0e5)) ≈ 0 atol = 1e-6           # the cap's tip is pT
        @test g.τd ≈ g.Ry / g.a && isapprox(first(cap_yield(g, g.τd, g.pd)), 0; atol=1e-6)
        for t ∈ (0.9, 1.0, 1.1)                                          # continuous across both boundaries
            τ, p = g.py + t * (g.pd - g.py), t * g.τd
            @test cap_yield(g, τ * (1 + 1e-9), p)[1] ≈ cap_yield(g, τ * (1 - 1e-9), p)[1] rtol = 1e-6
            τq, pq = t * g.τd, g.pq + t * (g.pd - g.pq)
            a1, a2 = cap_flow(g, τq * (1 + 1e-9), pq), cap_flow(g, τq * (1 - 1e-9), pq)
            @test isapprox(a1[1], a2[1]; rtol=1e-6) && isapprox(a1[2], a2[2]; rtol=1e-6)
        end
        Gp, Kp = 1.0e10, 2.0e11
        returns = []                                                     # (trial, returned) for the figure
        for (τtr, ptr) ∈ ((3.0e6, 1.0e6), (1.0e6, -2.0e6), (2.0e5, -9.0e5), (0.0, -1.0e6), (5.0e6, -3.0e6))
            r = capped_return(τtr, ptr, Gp, Kp, g)
            push!(returns, ((ptr, τtr), (r.p, r.τII)))
            Aτ, Ap = cap_flow(g, r.τII, r.p)
            @test 0 < r.it ≤ 50 && r.Δλ > 0 && abs(first(cap_yield(g, r.τII, r.p))) < 1e-6 &&
                  isapprox(r.τII, τtr - 2Gp * r.Δλ * Aτ; atol=1e-5) && isapprox(r.p, ptr + Kp * r.Δλ * Ap; atol=1e-5)
        end
        g0 = cap_geometry(30π / 180, 0.0, 1.0e6, -5.0e5)                 # ψ = 0 on the cone: p kept, Δλ = F/G
        r  = capped_return(3.0e6, 1.0e6, Gp, Kp, g0)
        @test r.p ≈ 1.0e6 && r.Δλ ≈ first(cap_yield(g0, 3.0e6, 1.0e6)) / Gp
        @test capped_return(1.0e5, 1.0e6, Gp, Kp, g).it == 0             # elastic: unchanged
        @test_throws ArgumentError CappedDruckerPrager{Float64,2}(G, K, 0.0, 2.0e4, 2.0e4, 20π / 180, 0.0, 1.0)
        @test_throws ArgumentError CappedDruckerPrager{Float64,2}(G, K, 0.0, 2.0e4, 2.0e4, 20π / 180, 0.0, -6.0e4)
        # their Fig 5a: the pressure of a volumetric extension stops at pT
        yr = 365.25 * 24 * 3600
        τ = KirchhoffStress(0.0, zero(SVector{6,Float64}))
        m = CappedDruckerPrager{Float64,2}(Gp, Kp, 0.0, 1.0e6, 1.0e6, 30π / 180, 10π / 180, -5.0e5)
        ext = [(0.0, 0.0, 0.0)]                                          # (t [yr], p, τII) for the figure
        for s ∈ 1:10
            τ = KirchhoffStress(τ.p - Kp * 7.0e-15 * 2yr, τ.dev)
            _, τ, = capped_drucker_prager(τ, P._elastic_strain(τ, m), MVector(0.0, 0.0), m)
            push!(ext, (2s, τ.p, get_τII(τ)))
        end
        @test τ.p ≈ -5.0e5 && get_τII(τ) == 0
        # their Fig 5, the three 0D tests stepped as their §3.6 (test/validation/mechanics/popov_fig5.jl): linear creep
        # A_D, the effective rate ε̇* = ε̇ + τₙ/(2GΔt) (Eq 38), the trial τII = ε̇II*/A_L (Eqs 37, 39), p* = pₙ − KΔtθ̇,
        # the corrector with the creep folded into 1/(2A_LΔt); steps of 2 yr
        function popov0d(ε̇, n)
            local AD, Δt, AL, θv, e, τd, pr, out, es, eII, r   # its own: the testset has an r
            AD, Δt = 5.0e-21, 2yr
            AL, θv  = 1 / (2Gp * Δt) + AD, ε̇[1] + ε̇[2] + ε̇[3]
            e      = SVector(ε̇[1] - θv / 3, ε̇[2] - θv / 3, ε̇[3] - θv / 3, ε̇[4])
            τd, pr = zeros(SVector{4,Float64}), 0.0
            out    = [(0.0, 0.0, 0.0)]                                   # (t [yr], τII, p)
            for k ∈ 1:n
                es  = e + τd / (2Gp * Δt)
                eII = sqrt(0.5 * (es[1]^2 + es[2]^2 + es[3]^2) + es[4]^2)
                r   = capped_return(eII / AL, pr - Kp * Δt * θv, 1 / (2AL * Δt), Kp, g)
                τd  = eII > 0 ? r.τII * es / eII : zero(τd)
                pr  = r.p
                push!(out, (2k, r.τII, r.p))
            end
            return out
        end
        θ̇ = 7.0e-15
        fig5 = (; extension=popov0d((θ̇ / 3, θ̇ / 3, θ̇ / 3, 0.0), 10), shear=popov0d((0.0, 0.0, 0.0, 7.0e-14), 13),
                  mixed=popov0d((θ̇ / 3, θ̇ / 3, θ̇ / 3, 7.0e-14), 8))
        onF(x) = abs(first(cap_yield(g, x[2], x[3]))) < 1e-6
        ex, sh, mx = fig5
        @test all(x -> x[2] == 0, ex) && all(x -> x[3] ≈ -5.0e5, ex[7:end]) && all(x -> x[3] > -5.0e5, ex[1:6])   # (a): pT at 12 yr
        @test all(x -> x[3] == 0, sh[1:11]) && isapprox(sh[11][2], 8.54e5; rtol=1e-3) && all(onF, sh[12:end]) &&
              all(x -> x[3] > 0, sh[12:end])                                   # (b): elastic to 20 yr, then up the cone
        @test isapprox(minimum(x -> x[3], mx), -4.015e5; rtol=1e-3) && all(onF, mx[6:end]) &&
              issorted(getindex.(mx[6:end], 3))                                # (c): onto the cap at 10 yr, then along it
        # a body: the block, capped, under its weight; every point on or inside the surface
        c = block_case(; h=2.0)
        c.settings.options["material"]["model"] = "DPC"
        B = case_body(c)
        @test B.cmp[1] isa CappedDruckerPrager && B.cmp[1].pT == -1.0e4
        load!(B; G=10.0, lstps=10, plastic=true, verbose=false)
        F = [first(cap_yield(cap_geometry(B.cmp[q].ϕ₀, B.cmp[q].ψ₀, B.cmp[q].c₀, B.cmp[q].pT), get_τII(B.τ[q]), B.τ[q].p)) for q ∈ eachindex(B.τ)]
        @test maximum(F) < 1e-6 * 2.0e4 && maximum(B.ϵp) > 0
        test_figure("capped_drucker_prager", "Popov et al. (2025) Fig 5 reproduced: the 0D stress integration tests on " *
                                             "Table 1's capped cone, stepped as their §3.6 in steps of 2 yr. (a) volumetric extension " *
                                             "θ̇ = 7e-15 /s: p stops at pT = −0.5 MPa at 12 yr; (b) deviatoric shear ε̇II = 7e-14 " *
                                             "/s: elastic at p = 0 to the corner, τII = 0.85 MPa at 20 yr, then up the cone; (c) " *
                                             "both: onto the cap at 10 yr (p = −0.40 MPa), then along it; (d) the three stress " *
                                             "paths in the meridional plane, the dashed line the cap's boundary with the cone.") do
            fig = Figure(size=(1000, 860))
            tt  = ("(a)", "(b)", "(c)")
            for (k, run) ∈ enumerate(fig5)
                ax = Axis(fig[(k - 1) ÷ 2 + 1, (k - 1) % 2 + 1]; title=tt[k], titlealign=:left, xlabel="Time [yr]",
                          ylabel="Stress [MPa]", xticks=0:5:30)
                lines!(ax, getindex.(run, 1), getindex.(run, 2) ./ 1e6; color=:dodgerblue, label="τII")
                lines!(ax, getindex.(run, 1), getindex.(run, 3) ./ 1e6; color=:red, label="p")
                axislegend(ax; position=k == 1 ? :lb : :lt, framevisible=true, labelsize=12)
            end
            ax = Axis(fig[2, 2]; title="(d)", titlealign=:left, xlabel="p [MPa]", ylabel="τII [MPa]", xticks=-0.5:0.5:2.0)
            pc = range(g.py - g.Ry, 2.0e6; length=400)
            lines!(ax, pc ./ 1e6, [p ≤ g.pd ? sqrt(max(g.Ry^2 - (p - g.py)^2, 0)) : g.k * p + g.cd for p ∈ pc] ./ 1e6; color=:black)
            lines!(ax, [g.pd, g.py] ./ 1e6, [g.τd, 0] ./ 1e6; color=:black, linestyle=:dash)
            for (run, c, l) ∈ zip(fig5, (:gold, :blue, :red), ("Extension", "Shear", "Mixed strain"))
                scatterlines!(ax, getindex.(run, 3) ./ 1e6, getindex.(run, 2) ./ 1e6; color=c, markersize=7,
                              strokewidth=1, strokecolor=:black, label=l)
            end
            xlims!(ax, -0.55, 2.05); ylims!(ax, -0.03, 1.9)
            axislegend(ax; position=:rb, labelsize=12)
            fig
        end
        test_figure("capped_drucker_prager_returns", "The capped return beyond Fig 5: five trial states (blue) returned onto " *
                                                     "Table 1's surface (red), each on F = 0 to 1e-6 along the flow direction; and " *
                                                     "the §4.3 block, capped (c₀ = 20 kPa, pT = −10 kPa), after 10 load steps: every " *
                                                     "point on or inside its surface (colour: plastic strain).") do
            function meridian!(ax, g, pmax)
                pc = range(g.py - g.Ry, pmax; length=400)
                lines!(ax, pc ./ 1e6, [p ≤ g.pd ? sqrt(max(g.Ry^2 - (p - g.py)^2, 0)) : g.k * p + g.cd for p ∈ pc] ./ 1e6; color=:black)
                lines!(ax, [g.pd, g.py] ./ 1e6, [g.τd, 0] ./ 1e6; color=:black, linestyle=:dash)
            end
            fig = Figure(size=(1100, 460))
            ax  = Axis(fig[1, 1]; xlabel="p [MPa]", ylabel="τII [MPa]", title="returns from trial states", aspect=DataAspect())
            meridian!(ax, g, 5.0e6)
            for ((p0, τ0), (p1, τ1)) ∈ returns
                lines!(ax, [p0, p1] ./ 1e6, [τ0, τ1] ./ 1e6; color=:gray)
                scatter!(ax, [p0 / 1e6], [τ0 / 1e6]; color=:dodgerblue, markersize=9)
                scatter!(ax, [p1 / 1e6], [τ1 / 1e6]; color=:orangered, markersize=9)
            end
            gb  = cap_geometry(B.cmp[1].ϕ₀, B.cmp[1].ψ₀, B.cmp[1].c₀, B.cmp[1].pT)
            pq  = vec([B.τ[q].p for q ∈ eachindex(B.τ)]) ./ 1e6
            ax  = Axis(fig[1, 2]; xlabel="p [MPa]", ylabel="τII [MPa]", title="the capped block's points, after loading")
            meridian!(ax, gb, 1.05 * maximum(pq) * 1e6)
            s   = scatter!(ax, pq, vec([get_τII(B.τ[q]) for q ∈ eachindex(B.τ)]) ./ 1e6; color=vec(B.ϵp), colormap=:inferno, markersize=4)
            Colorbar(fig[1, 3], s; label="ϵp")
            fig
        end
    end

    @testset "micropolar point routine (O'Hare et al. 2026): objectivity, return, Appendix B's Jacobian" begin
        m  = MicropolarDruckerPrager{Float64}(; E=2.0e7, ν=0.25, κ=8.0e5, ℓ=2.0e-3, c=1.0e5, φ=30π / 180, ψ=10π / 180)
        Z  = zero(SMatrix{3,3,Float64})
        Q  = microrotation(0.3)                                       # a rigid rotation: no stress, no couple stress
        τ, ν = P.micropolar_stress(m, Q, Q' * Q, Z, Q)
        @test norm(τ) < 1e-6 && norm(ν) == 0
        F  = SMatrix{3,3}(1.0, 0, 0, 0.08, 1.0, 0, 0, 0, 1.0)         # simple shear, a wryness: plastic
        Qθ = microrotation(-0.02)
        Γ  = SMatrix{3,3}(0, 0, 3.0, 0, 0, -1.0, 0, 0, 0)
        r  = micropolar_return(m, F, Qθ, F, Γ, 0.0)
        v  = P.micropolar_invariants(m, r.τ, r.ν, r.χ)
        @test r.it > 0 && r.Δγ > 0 && r.χ ≈ r.Δγ && abs(v.f) < 1e-9 * m.k                       # on the surface
        @test norm(P.micropolar_residual(m, P.pack(Qθ' * r.Fᵉ, r.Γᵉ, r.χ, r.Δγ), F, Qθ, F, Γ, 0.0)[1:19]) < 1e-9
        R  = microrotation(0.7)                                       # objectivity: a superposed rotation rotates
        rR = micropolar_return(m, R * F, R * Qθ, R * F, Γ, 0.0)       # τ and ν, and leaves the material state
        @test rR.τ ≈ R * r.τ * R' && rR.ν ≈ R * r.ν * R' && rR.Γᵉ ≈ r.Γᵉ && rR.Δγ ≈ r.Δγ
        x  = P.pack(Qθ' * r.Fᵉ * 1.0001, r.Γᵉ .* 0.9 .+ 0.1, r.χ + 0.01, 1.1r.Δγ)   # Appendix B against finite differences
        C  = P.micropolar_jacobian(m, x, F, Qθ, F, Γ)
        Cf = similar(C)
        for j ∈ 1:20
            h = 1e-7 * max(1, abs(x[j])); e = zeros(20); e[j] = h
            Cf[:, j] = (P.micropolar_residual(m, x + e, F, Qθ, F, Γ, 0.0) - P.micropolar_residual(m, x - e, F, Qθ, F, Γ, 0.0)) / 2h
        end
        @test maximum(abs.(C - Cf)) < 1e-7 * maximum(abs.(Cf))
        vm = MicropolarDruckerPrager{Float64}(; E=2.0e7, ν=0.25, κ=8.0e5, ℓ=2.0e-3, c=1.0e5, φ=0.0, ψ=0.0)   # von Mises:
        rv = micropolar_return(vm, F, Qθ, F, Z, 0.0)                  # isochoric flow, det Uᵉ = det(QᵀFᵉtr)
        @test rv.Δγ > 0 && det(rv.Fᵉ) ≈ det(F)
        cl = MicropolarDruckerPrager{Float64}(; E=2.0e7, ν=0.25, κ=8.0e5, ℓ=0.0, c=1.0e5, φ=30π / 180, ψ=10π / 180)
        Qc = P.polar_rotation(F)                                      # the classical counterpart (ℓ = 0): Q = R of F = RU,
        rc = micropolar_return(cl, F, Qc, F, Z, 0.0)                  # τ symmetric, no couple stress, the return keeping
        Uc = Qc' * rc.Fᵉ                                              # Fᵉ's rotation (Uᵉ symmetric)
        @test rc.it > 0 && norm(rc.τ - rc.τ') < 1e-9 * norm(rc.τ) && norm(rc.ν) == 0 && norm(Uc - Uc') < 1e-12
        Ft = SMatrix{3,3}(1.04, 0.01, 0, 0.03, 1.05, 0, 0, 0, 1.0)    # in-plane tension beyond the cone's apex (no cone
        Γt = SMatrix{3,3}(0, 0, 2.0, 0, 0, -1.0, 0, 0, 0)            # point to return to): the apex, sym τ = (k/α_DP) I,
        ra = micropolar_return(m, Ft, Qθ, Ft, Γt, 0.0)                # no couple stress, the skew stress left elastic
        va = P.micropolar_invariants(m, ra.τ, ra.ν, ra.χ)
        @test ra.it > 0 && ra.Δγ > 0 && ra.χ ≈ ra.Δγ && va.q < 1e-9 * m.k && isapprox(va.p, m.k / m.αdp; rtol=1e-12) &&
              norm(ra.ν) == 0 && abs(ra.τ[1, 2] - ra.τ[2, 1]) > 1e-3 * m.k
        rR = micropolar_return(m, R * Ft, R * Qθ, R * Ft, Γt, 0.0)
        @test rR.τ ≈ R * ra.τ * R' && rR.Δγ ≈ ra.Δγ
    end

    @testset "micropolar body: patch test, elastic Cosserat shear layer against its closed form" begin
        # a finite homogeneous deformation held on the boundary: inside, u = Hx, θ the polar rotation of F, the Biot
        # law's stress, no couple stress
        me  = MicropolarDruckerPrager{Float64}(; E=1.0e7, ν=0.25, κ=4.0e5, ℓ=0.05, c=1.0e9, φ=0.0, ψ=0.0)
        bnd(x) = x[1] < 1e-9 || x[1] > 1 - 1e-9 || x[2] < 1e-9 || x[2] > 1 - 1e-9
        B   = Body(TriMesh(rectangle_triangles((1.0, 1.0), (4, 4))...; element=T6Element()), me, 1000.0; fixed=x -> SVector(bnd(x), bnd(x)))
        Hm  = SMatrix{2,2}(0.02, 0.05, -0.03, -0.01)
        X0  = copy(B.mesh.x)
        _, ok = relax!(B, SVector(0.0, 0.0); guess=[bnd(x) ? Hm * x : SVector(0.0, 0.0) for x ∈ X0])
        Fh  = SMatrix{2,2}(I) + Hm
        θR  = atan(Fh[2, 1] - Fh[1, 2], Fh[1, 1] + Fh[2, 2])
        U3  = P.embed3(Fh); QR = microrotation(θR)
        τex, _ = P.micropolar_stress(me, QR, QR' * U3, zero(SMatrix{3,3,Float64}), U3)
        @test ok && maximum(norm(B.u[i] - Hm * X0[i]) for i ∈ eachindex(X0)) < 1e-8 && maximum(abs.(B.mp.θ .- θR)) < 1e-8
        @test maximum(t -> norm(t - τex), B.mp.τ) < 1e-6 * norm(τex) && maximum(norm, B.mp.ν) < 1e-3
        # an elastic shear layer (H = 1 m, top displaced U, θ held at both faces): from the paper's equations linearised,
        # θ = −t/2μ (1 − cosh λ(z − H/2)/cosh λH/2), λ = n/ℓ, n² = κ/(μ + κ), and the shear t from U; measured 1.6e-4 (θ),
        # t to 3e-5, 3 % stiffer than the classical μU/H
        Hl, U, ℓ = 1.0, 1.0e-5, 0.05
        μ, κ = 4.0e6, 4.0e5
        ml  = MicropolarDruckerPrager{Float64}(; E=1.0e7, ν=0.25, κ, ℓ, c=1.0e12, φ=0.0, ψ=0.0)
        Bl  = Body(TriMesh(rectangle_triangles((0.1, Hl), (2, 20))...; element=T6Element()), ml, 1000.0;
                   fixed=x -> SVector(x[2] < 1e-9 || x[2] > Hl - 1e-9, true))
        Bl.mp.held .= [x[2] < 1e-9 || x[2] > Hl - 1e-9 for x ∈ Bl.mesh.x]
        z   = getindex.(Bl.mesh.x, 2)
        _, ok = relax!(Bl, SVector(0.0, 0.0); guess=[x[2] > Hl - 1e-9 ? SVector(U, 0.0) : SVector(0.0, 0.0) for x ∈ Bl.mesh.x])
        λ   = sqrt(κ / (μ + κ)) / ℓ
        t   = U * (μ + κ) / (Hl + κ / μ * (Hl - 2tanh(λ * Hl / 2) / λ))
        θex = -t / (2μ) .* (1 .- cosh.(λ .* (z .- Hl / 2)) ./ cosh(λ * Hl / 2))
        @test ok && maximum(abs.(Bl.mp.θ .- θex)) < 3e-4 * maximum(abs, θex)
        @test isapprox(sum(s -> s[1, 2], Bl.mp.τ) / length(Bl.mp.τ), t; rtol=1e-4) && t > 1.02μ * U / Hl
        test_figure("micropolar_shear_layer", "An elastic Cosserat shear layer (H = 1 m, ℓ = 5 cm, κ = μ/10, rotations held at " *
                                              "both faces): the microrotation against the closed form from O'Hare et al.'s " *
                                              "equations linearised, a boundary layer of thickness ~ℓ/n at each face.") do
            fig = Figure(size=(560, 420))
            ax  = Axis(fig[1, 1]; xlabel="θ [10⁻⁶ rad]", ylabel="z [m]")
            zz  = range(0, Hl, 300)
            lines!(ax, 1e6 .* (-t / (2μ) .* (1 .- cosh.(λ .* (zz .- Hl / 2)) ./ cosh(λ * Hl / 2))), zz; color=:black, label="closed form")
            scatter!(ax, 1e6 .* Bl.mp.θ, z; color=:orangered, markersize=5, label="PFEMlasm, 20 T6")
            axislegend(ax; position=:rt)
            fig
        end
    end

    @testset "load!: a load it cannot reach stops with a clear message" begin
        Bn = case_body(block_case(; h=2.0))
        err = nothing                                        # each capped attempt warns (three: the step, its two halves)
        @test_logs (:warn, r"no convergence after 5") (:warn, r"no convergence after 5") (:warn, r"no convergence after 5") min_level=Base.CoreLogging.Warn begin
            err = try load!(Bn; G=10.0, lstps=2, itmax=5, split=2, verbose=false); nothing catch e; e end
        end
        @test err isa ErrorException && occursin("no static equilibrium found beyond g = 0.0", err.msg) &&
              occursin("dynamic", err.msg)
    end

    @testset "panic!: a relaxation stops on a residual that is not finite" begin
        dg  = [SVector(1.0, 1.0)]
        nan = (r, x) -> (r[1] = SVector(NaN, 0.0); r)
        @test_throws PanicError PFEMlasm.dyrel!([SVector(0.0, 0.0)], nan, similar(dg), dg, 1.0, 1.0; tol=1e-9, itmax=10,
                                                c_cfl=0.98, c_damp=0.9, ncheck=10)
        @test PFEMlasm.dyrel!([SVector(0.0, 0.0)], nan, similar(dg), dg, 1.0, 1.0; tol=1e-9, itmax=10, c_cfl=0.98,
                              c_damp=0.9, ncheck=10, stop=x -> true) == 0     # a caller's stop recovers instead
        nan2 = (ru, rp, u, p) -> (ru[1] = SVector(NaN, 0.0); rp[1] = 0.0)
        @test_throws PanicError PFEMlasm.dyrel2!([SVector(0.0, 0.0)], [0.0], nan2, similar(dg), [0.0], dg, [1.0], 1.0, 1.0,
                                                 1.0, 1.0; tol=1e-9, itmax=10)
        grow = (ru, rp, u, p) -> (ru[1] = SVector(1.0 + 1e7 * abs(u[1][1]), 0.0); rp[1] = 0.0)   # runs away
        @test_throws PanicError PFEMlasm.dyrel2!([SVector(0.0, 0.0)], [0.0], grow, similar(dg), [0.0], dg, [1.0], 1.0,
                                                 1.0, 1.0, 1.0; tol=1e-9, itmax=100)
    end
end
