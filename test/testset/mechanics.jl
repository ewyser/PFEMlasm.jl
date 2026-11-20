# Mechanics: elastic columns against exact solutions and convergence rates, the mixed formulation, plasticity with a cap, failed relaxations.

@testset "mechanics" begin
    @testset "hypoelastic law: column, displacement and mixed" begin
        for mixed ∈ (false, true)
            xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))
            B  = discretum(TriMesh(xv, tri), vm, 1000.0; law=HypoelasticSolid(), rollers(1.0)...)
            Z  = vec(getindex.(FiniteElements(B.mesh).xq, 2))
            it, ok, outer = P.relax!(B, SVector(0.0, -10.0); mixed)
            ex = -1.0e4 .* (8.0 .- Z)
            @test ok === :converged && eltype(B.state.ϵ) <: InfinitesimalStrain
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
        B   = discretum(TriMesh(xv, tri), vm, ρ; G=g, rollers(W)...)
        Z   = vec(getindex.(FiniteElements(B.mesh).xq, 2))
        its = solve_period!(B, (:u,), "static"; load_steps=1)
        σzz = [get_tensor(B.state.τ[i], Val(2))[2, 2] / B.state.J[i] for i ∈ eachindex(B.state.τ)]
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
        Bc = discretum(TriMesh(xv, tri), vm, ρ; G=g, rollers(W)...)
        @test length(solve_period!(Bc, (:u,), "static"; load_steps=2)) == 2
        Bc = discretum(TriMesh(xv, tri), vm, ρ; G=g, rollers(W)...)
        @test_throws ErrorException redirect_stderr(devnull) do
            solve_period!(Bc, (:u,), "static"; load_steps=2, stall=0.5, split=2)
        end
        Bc = discretum(TriMesh(xv, tri), vm, ρ; G=g, rollers(W)...)
        @test length(solve_period!(Bc, (:u,), "static"; load_steps=2, stall=0.5, itmax=1_000_000)) == 2
    end

    @testset "Coombs et al. (2018) §4.1 elastic column: convergence rates" begin
        # 50 × 2 m, E = 1 MPa, ν = 0, ρ₀ = 80, g = 10 in 50 steps; error Eq 44. Measured (dump/column/coombs.jl):
        # T3 0.0688 → 0.0336 (rate 1.03; Coombs' Q4 ≈ 0.071 → 0.035), T6 2.54e-4 → 6.18e-5 (rate 2.04)
        W, l0, ρ = 2.0, 50.0, 80.0
        Kc, Gc = get_elastic_moduli(1.0e6, 0.0)
        el_model = VonMises{Float64,2}(Gc, Kc, 0.0, 1.0e12, 1.0e12)
        # held by its sides, or by three roller groups (walls and base, the domain's sides free): the rollers' directions
        # from their nodes, the corners held by two groups, the diagonals' middle nodes between the two walls' groups left
        # free; then the same nodes held and the same stresses, bit for bit
        e = 1.0e-6
        walls   = [Block([-e, -e], [e, l0 + e]) => Roller(),
                   Block([W - e, -e], [W + e, l0 + e]) => Roller(),
                   Block([-e, -e], [W + e, e]) => Roller()]
        function coombs_column(el, nz; groups=false)
            xv, tri = rectangle_triangles((W, l0), (1, nz))
            mesh = TriMesh(xv, tri; element=el)
            B   = groups ? discretum(mesh, el_model, ρ; on=walls) : discretum(mesh, el_model, ρ; rollers(W)...)
            geo = FiniteElements(B.mesh)
            Z, V = vec(getindex.(geo.xq, 2)), vec(geo.dΩ)
            solve_period!(B, (:u,), "static"; load_steps=50)
            σzz = [get_tensor(B.state.τ[i], Val(2))[2, 2] / B.state.J[i] for i ∈ eachindex(B.state.τ)]
            return B, sum(abs.(σzz .+ ρ * 10.0 .* (l0 .- Z)) .* V) / (ρ * 10.0 * l0 * W * l0)
        end
        errors = []                                                      # (element, [e4, e8]) for the figure
        for (el, rate, e8) ∈ ((T3Element(), 1.03, 0.0336), (T6Element(), 2.04, 6.18e-5))
            (_, e4), (Bs, e) = coombs_column(el, 4), coombs_column(el, 8)
            @test log2(e4 / e) ≈ rate atol=0.05
            @test e ≈ e8 rtol=0.02
            Bg, eg = coombs_column(el, 8; groups=true)
            @test PFEMlasm.node_fixed(Bg) == PFEMlasm.node_fixed(Bs) && Bg.state.τ == Bs.state.τ && eg == e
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
        @test PFEMlasm.node_fixed(Bg) == PFEMlasm.node_fixed(coombs_column(T7Element(), 8)[1])
    end

    @testset "loaded by held displacements only: pure shear of a box, free slip" begin
        xv, tri = rectangle_triangles((2.0, 1.0), (6, 3))
        box = domain((2.0, 1.0); left=Roller(), right=Roller(), bottom=Roller(), top=Roller())
        Bp = discretum(TriMesh(xv, tri), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0; box...)
        ε  = 1.0e-4                                                    # held components only; the inside starts at 0
        fixed_Bp = PFEMlasm.node_fixed(Bp)
        Δu = [SVector(-ε * (x[1] - 1.0), ε * (x[2] - 0.5)) .* fixed_Bp[n] for (n, x) ∈ enumerate(Bp.mesh.x)]
        it, ok = P.relax!(Bp, SVector(0.0, 0.0); guess=Δu)
        @test ok === :converged && it > 0
        @test maximum(n -> norm(Bp.unknowns.u.u[n] - SVector(-ε * (xv[n][1] - 1.0), ε * (xv[n][2] - 0.5))), eachindex(xv)) < 1e-6 * ε
        @test all(t -> isapprox(get_τII(t), 2G * ε; rtol=1e-3), Bp.state.τ)  # Hencky: log(1 ± ε) ≈ ±ε to 1e-4
        test_figure("pure_shear", "Pure shear of a box by held displacements only (the inside starts at rest): the " *
                                  "displacement (arrows, exaggerated) and the stress τII/2Gε, uniform at 1 (to 1e-3).") do
            fig = Figure(size=(900, 380))
            ax  = Axis(fig[1, 1]; aspect=DataAspect(), title="displacement")
            mesh_lines!(ax, Bp.mesh.x, Bp.mesh.e2n)
            arrows2d!(ax, Point2f.(xv), Vec2f.(Bp.unknowns.u.u[1:length(xv)] ./ ε .* 0.1))
            ax2 = Axis(fig[1, 2]; aspect=DataAspect(), title="τII / 2Gε")
            m   = plot_field!(ax2, Bp, [get_τII(t) / (2G * ε) for t ∈ Bp.state.τ]; colorrange=(0.99, 1.01))
            Colorbar(fig[1, 3], m)
            fig
        end
    end

    @testset "mixed T7/P1disc: column at ν = 0.4999, and P1 projection" begin
        Km, Gm = get_elastic_moduli(1.0e7, 0.4999)
        xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))
        Bm = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 1000.0; rollers(1.0)...)
        Z  = vec(getindex.(FiniteElements(Bm.mesh).xq, 2))
        it, ok, outer = P.relax!(Bm, SVector(0.0, -10.0); mixed=true)
        σzz = [get_tensor(Bm.state.τ[i], Val(2))[2, 2] / Bm.state.J[i] for i ∈ eachindex(Bm.state.τ)]
        ex  = -1.0e4 .* (8.0 .- Z)
        @test ok === :converged && 1 < outer < 20
        @test norm(σzz .- ex) / norm(ex) < 1e-6
        Bc = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 1000.0; rollers(1.0)...)
        ic, okc, _ = P.relax!(Bc, SVector(0.0, -10.0); mixed=true, solver=Solver(; itmax=it - 1))
        @test okc === :capped && ic ≤ it - 1                                    # `itmax` caps the step's iterations, summed over its
                                                                     # outer ones (each solve's until 2026-11-16: accepted)
        test_figure("mixed_column", "Nearly incompressible column (ν = 0.4999), mixed T7/P1disc: σzz against −ρ₀g(H − Z), " *
                                    "no locking (within 1e-6).") do
            fig = Figure(size=(500, 420))
            ax  = Axis(fig[1, 1]; xlabel="σzz [kPa]", ylabel="Z [m]")
            lines!(ax, ex ./ 1e3, Z; color=:black, label="exact")
            scatter!(ax, σzz ./ 1e3, Z; color=:orangered, markersize=5, label="PFEMlasm")
            axislegend(ax; position=:lt)
            fig
        end
        geo = FiniteElements(Bm.mesh)                      # a linear field projects onto itself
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
        set_option!(c, "material.mechanical.model", "DPC")
        B = case_discretum(c)
        @test PFEMlasm.point_models(B)[1] isa CappedDruckerPrager && PFEMlasm.point_models(B)[1].pT == -1.0e4
        solve!(B, plain_sequence(c))                                         # its period: plastic, 10 load steps
        F = [first(cap_yield(cap_geometry(PFEMlasm.point_models(B)[q].ϕ₀, PFEMlasm.point_models(B)[q].ψ₀, PFEMlasm.point_models(B)[q].c₀, PFEMlasm.point_models(B)[q].pT), get_τII(B.state.τ[q]), B.state.τ[q].p)) for q ∈ eachindex(B.state.τ)]
        @test maximum(F) < 1e-6 * 2.0e4 && maximum(B.state.ϵp) > 0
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
            gb  = cap_geometry(PFEMlasm.point_models(B)[1].ϕ₀, PFEMlasm.point_models(B)[1].ψ₀, PFEMlasm.point_models(B)[1].c₀, PFEMlasm.point_models(B)[1].pT)
            pq  = vec([B.state.τ[q].p for q ∈ eachindex(B.state.τ)]) ./ 1e6
            ax  = Axis(fig[1, 2]; xlabel="p [MPa]", ylabel="τII [MPa]", title="the capped block's points, after loading")
            meridian!(ax, gb, 1.05 * maximum(pq) * 1e6)
            s   = scatter!(ax, pq, vec([get_τII(B.state.τ[q]) for q ∈ eachindex(B.state.τ)]) ./ 1e6; color=vec(B.state.ϵp), colormap=:inferno, markersize=4)
            Colorbar(fig[1, 3], s; label="ϵp")
            fig
        end
    end

    @testset "a static period: a load it cannot reach stops with a clear message" begin
        cn = block_case(; h=2.0)
        only(cn.settings.sequence)["sequence"]["load_steps"] = 2; only(cn.settings.sequence)["evolution"]["elastic"] = true   # as before: elastic, two load steps
        Bn = case_discretum(cn)
        err = nothing                                        # the capped attempts (the step, its two halves) are refused,
        @test_logs min_level=Base.CoreLogging.Warn begin     # not warned of (dyrel!'s cap at @debug since 2026-11-16)
            err = try solve!(Bn, plain_sequence(cn; itmax=5, split=2)); nothing catch e; e end
        end
        @test err isa ErrorException && occursin("no static equilibrium found beyond g = 0.0", err.msg) &&
              occursin("dynamic", err.msg) && occursin("not converged in 5 iterations", err.msg)
    end

    @testset "panic!: a relaxation stops on a residual that is not finite" begin
        dg  = [SVector(1.0, 1.0)]
        kern = (; c_cfl=0.98, c_damp=0.9, ncheck=10)
        one(res!) = (PFEMlasm.Relaxing([SVector(0.0, 0.0)], similar(dg), dg, 1.0, 1.0; c_cfl=0.98),)
        nan = F -> (F[1].r[1] = SVector(NaN, 0.0))
        @test_throws PanicError PFEMlasm.dyrel!(one(nan), nan; tol=1e-9, itmax=10, kern...)
        @test PFEMlasm.dyrel!(one(nan), nan; tol=1e-9, itmax=10, kern..., stop=F -> true) == 0   # a caller's stop recovers instead
        two(res!) = (PFEMlasm.Relaxing([SVector(0.0, 0.0)], similar(dg), dg, 1.0, 1.0; c_cfl=0.98),     # two fields together
                     PFEMlasm.Relaxing([0.0], [0.0], [1.0], 1.0, 1.0; c_cfl=0.98))
        nan2 = F -> (F[1].r[1] = SVector(NaN, 0.0); F[2].r[1] = 0.0)
        @test_throws PanicError PFEMlasm.dyrel!(two(nan2), nan2; tol=1e-9, itmax=10, kern...)
        grow = F -> (F[1].r[1] = SVector(1.0 + 1e7 * abs(F[1].x[1][1]), 0.0); F[2].r[1] = 0.0)   # runs away
        @test_throws PanicError PFEMlasm.dyrel!(two(grow), grow; tol=1e-9, itmax=100, kern...)
    end

    @testset "the fields: only the body's, each its unknowns; what a period can evolve" begin
        @test_throws ArgumentError Period(; evolves=(:u, :Temp))      # not a field
        @test_throws ArgumentError Period(; evolves=(:u, :u))         # twice
        @test_throws ArgumentError Period(; evolves=())               # none
        B  = discretum(TriMesh(rectangle_triangles((1.0, 1.0), (1, 1))...), vm, 1000.0; rollers(1.0)...)
        @test keys(B.unknowns) == (:u,) && B.unknowns.u isa MechanicalUnknown && P.lives_at(B.unknowns.u) === :nodes
        @test_throws ArgumentError P.relax!(B, SVector(0.0, -10.0); thermal=true)                # no duration
        @test_throws ArgumentError P.relax!(B, SVector(0.0, -10.0); thermal=true, Δt=1.0, fluid=true)   # THM: not solved
        Bt = discretum(TriMesh(rectangle_triangles((1.0, 1.0), (1, 1))...), vm, 1000.0; rollers(1.0)...,
                  skeleton=(; n=0.3, k=1e-6, cs=2000.0, κs=2.0), fields=(:u, :T, :pw))
        @test keys(Bt.unknowns) == (:u, :T, :pw) && P.lives_at(Bt.unknowns.pw) === :vertices
        @test_throws ArgumentError solve_period!(Bt, nothing, "quasi-static"; duration=1.0, Δt=1.0)   # all three: THM, not yet
        Bt = discretum(TriMesh(rectangle_triangles((1.0, 1.0), (1, 1))...), vm, 1000.0; rollers(1.0)...,
                  skeleton=(; cs=2000.0, κs=2.0), fields=(:u, :T))
        @test_throws ArgumentError solve_period!(Bt, (:T,), "static")                            # no time: nothing evolves
        @test_throws ArgumentError solve_period!(Bt, (:pw,), "quasi-static"; duration=1.0, Δt=1.0)   # a field it has not
        B3 = discretum(TriMesh(rectangle_triangles((1.0, 1.0), (1, 1))...; element=T3Element()), vm, 1000.0; rollers(1.0)...,
                  skeleton=(; n=0.3, k=1e-6), fields=(:u, :pw))
        @test_throws ArgumentError solve_period!(B3, (:u, :pw), "quasi-static"; duration=1.0, Δt=1.0)   # T3: no total pressure
    end

    @testset "the descriptions refuse what nothing would read (audit of 2026-11-16)" begin
        @test_throws ArgumentError P.condition("displacement", Dict("ux" => 0.0, "uy" => 1.0))   # uy: not a value of it
        @test_throws ArgumentError P.condition("fixed", Dict("ux" => 0.0))                       # fixed takes none
        @test_throws ArgumentError Displacement()                                               # a value at least
        @test_throws ArgumentError Conditions(:bottom => Fixed(), :bottom => Roller())   # two walls on one side
        @test_throws ArgumentError Conditions("bottom" => Fixed())                       # a side is a Symbol
        @test_throws ArgumentError Conditions(:bottom => 1.0)                            # what: a condition
        @test_throws ArgumentError Conditions((x -> true) => Fixed())                    # a function: as a Region(f)
        # a function as a place (since 2026-11-20): a Region picks what the shape it stands for picks, the boundary
        # points where it holds, Inside(Region) every point; the same place only with the same function
        mr = TriMesh(rectangle_triangles((1.0, 1.0), (4, 4))...; element=T3Element())
        base, low = Region(x -> x[2] < 1e-9), Region(x -> x[2] < 0.3)
        fixed(on) = P.node_fixed(discretum(mr, vm, 1000.0; L=[1.0, 1.0], on))
        @test fixed([base => Fixed()]) == fixed([Block([0.0, 0.0], [1.0, 0.0]) => Fixed()]) && any(any, fixed([base => Fixed()]))
        held(on) = P.thermal_points(discretum(mr, vm, 1000.0; L=[1.0, 1.0], on, skeleton=(; cs=2e6, κs=2.0), fields=(:u, :T))).held
        @test held([Inside(low) => HeldTemperature(; T=270.0)]) == held([Inside(Block([0.0, 0.0], [1.0, 0.29])) => HeldTemperature(; T=270.0)])
        @test count(held([Inside(low) => HeldTemperature(; T=270.0)])) == 10    # two rows of five, the inner ones too
        @test Conditions(base => Fixed()) == Conditions(base => Fixed()) &&
              Conditions(Region(x -> x[2] < 1e-9) => Fixed()) != Conditions(Region(x -> x[2] < 1e-9) => Fixed())   # two closures
        # walls by the condition's type: on a side Free, Roller, Fixed a wall, any other the material that started on it
        @test [P.is_wall(p) for p ∈ Conditions(:bottom => Fixed(), :bottom => HeldTemperature(1.0), :top => Displacement(; uz=0.0),
                                                  Block([0.0, 0.0], [1.0, 0.0]) => Roller()).on] == [true, false, false, false]
        @test_throws ArgumentError P.check_conditions(Space(), (:u,),   # a condition
                                                      Conditions(Spot([0.0, 0.0]) => Drained()))     # for a field the body has not
        @test P.condition("hydrostatic", Dict("surface" => 1.0)) == HydrostaticPressure(1.0)
        soil = Space(; L=[1.0, 2.0], zones=[Zone("soil", Block([0, 0], [1, 2]))])
        sand = Skeleton(; ρs=1.0, mechanical=MechanicalSkeleton(; model=Dict("sand" => vm)))
        body(space, sk, F) = Continuum(; space, material=Material(; skeleton=sk), fields=F)
        @test_throws ArgumentError body(soil, sand, Fields(; u=0))
        @test_throws ArgumentError body(Space(), sand, Fields(; u=0))
        @test_throws ArgumentError body(soil, Skeleton(; ρs=1.0), Fields(; u=0))                     # no mechanical part
        @test_throws ArgumentError body(soil, Skeleton(; ρs=1.0), Fields(; T=273.15))               # no thermal part
        @test_throws ArgumentError body(soil, Skeleton(; n=0.3), Fields(; pw=0.0))                  # no hydraulic part
        th = ThermalSkeleton(; cs=1.0, κs=2.0)
        @test_throws ArgumentError body(soil, Skeleton(; thermal=th), Fields(; T=273.15))           # no ρs: ρs·cs
        @test body(soil, Skeleton(; ρs=1.0, thermal=th), Fields(; T=273.15)) isa Continuum         # rigid: no mechanical part
        @test_throws UndefKeywordError ThermalSkeleton(; κs=2.0)                                   # a part's values required
        @test_throws ArgumentError Skeleton(; thermal=HydraulicSkeleton(; k=1.0))                  # a part in its place
        @test_throws ArgumentError body(soil, Skeleton(; hydraulic=HydraulicSkeleton(; k=Dict("sand" => 1.0))), Fields(; pw=0.0))   # a part's zones
        @test_throws ArgumentError Continuum(; space=soil, fields=Fields(; u=0))                    # no skeleton at all
        @test_throws ArgumentError body(soil, Skeleton(; ρs=1.0, mechanical=MechanicalSkeleton(; model=vm)), Fields(; u=0, pw=Dict("sand" => 1.0)))   # no such zone
        Cm = body(soil, Skeleton(; ρs=1.0, mechanical=MechanicalSkeleton(; model=vm)), Fields(; u=0))
        @test P.discretization_plan(Cm; h=0.5).meshing isa P.Meshing
        @test_throws ArgumentError discretize(Cm; h=-0.5)
        @test_throws ArgumentError discretize(Cm; h=0.5, min_angle=70.0)
        Cinf = body(Space(; zones=soil.zones), Skeleton(; ρs=1.0, mechanical=MechanicalSkeleton(; model=vm)), Fields(; u=0))
        @test_throws ArgumentError discretize(Cinf; h=0.5)                                       # L unbounded
        @test_throws ArgumentError discretize(Continuum(; space=Space(; L=[1.0, 2.0]), Cm.material, Cm.fields); h=0.5)   # no zone
        @test_throws ArgumentError discretize(Cm, TriMesh(rectangle_triangles((1.0, 2.0), (1, 2))...); spacing=[0.5, 0.5])
        @test_throws ArgumentError TimeSteps(1.0; θ₁=1.5)
        gs = Float64[]                                               # a second equilibrium starts at full gravity: its
        Bg = discretum(TriMesh(rectangle_triangles((1.0, 1.0), (1, 2))...), vm, 1000.0; G=10.0, rollers(1.0)...)   # initial
        solve_period!(Bg, (:u,), "static"; load_steps=1)                                        # frame says so (g = 0
        solve_period!(Bg, (:u,), "static"; load_steps=1, after=(B, s) -> s.step == 0 && push!(gs, B.progress.load.gravity))   # until 2026-11-16)
        @test gs == [10.0]
    end

    @testset "a sequence: a body and its evolution, the periods solved in order; going on, another call" begin
        c0  = Conditions(rollers(1.0).sides...; G=10.0)
        mat = Material(; skeleton=Skeleton(; ρs=1000.0, mechanical=MechanicalSkeleton(; model=vm), thermal=ThermalSkeleton(; cs=2000.0, κs=2.0)))
        mk(F=Fields(; u=0)) = discretize(continuum(mat, F; L=[1.0, Inf]), TriMesh(rectangle_triangles((1.0, 2.0), (2, 4))...))
        seq(periods, steps=[TimeSteps(1.0)]; options...) = sequence(Evolution(periods); steps, options...)
        @test_throws ArgumentError P.period_plan(mk(), seq([Period(; duration=1.0, conditions=c0, evolves=(:u, :T))]))   # no temperature
        @test_throws ArgumentError solve!(mk(), seq([Period(; duration=1.0)]))                  # no conditions at all
        @test_throws ArgumentError seq([Period(; duration=1.0)]; tol=[1.0e-6, 1.0e-6])         # one per period
        @test_throws ArgumentError Solver(; analysis="static")                                   # the period's now
        @test_throws ArgumentError Period(; duration=1.0, conditions=mat.skeleton)               # not a Conditions
        @test_throws ArgumentError Solver(; lstep=2)                                              # not an option
        @test_throws ArgumentError Skeleton(; ρs="heavy", mechanical=MechanicalSkeleton(; model=vm))                               # by zone: numbers
        @test_throws ArgumentError Skeleton(; thermal=ThermalSkeleton(; cs=Dict("soil" => "a lot"), κs=1.0))
        soil = Space(; L=[1.0, 2.0], zones=[Zone("soil", Block([0, 0], [1, 2]))])                # the continuum's checks:
        @test_throws ArgumentError Continuum(; space=soil, material=Material(; skeleton=Skeleton(; ρs=Dict("sand" => 1.0), mechanical=MechanicalSkeleton(; model=vm))), fields=Fields(; u=0))   # no such zone
        @test_throws ArgumentError Continuum(; space=soil, material=Material(; skeleton=Skeleton(; ρs=[1.0, 2.0], mechanical=MechanicalSkeleton(; model=vm))), fields=Fields(; u=0))            # one per zone
        @test_throws ArgumentError Conditions(:north => Fixed())                                             # no such side
        @test_throws ArgumentError Space(; zones=[Zone("a", Block([0, 0], [1, 1])), Zone("a", Block([0, 0], [1, 1]))])  # names twice
        @test P.period_unknowns(Period(; duration=1.0), (:u, :T)) == (:u, :T) && P.period_unknowns(Period(), (:u, :T)) == (:u,)
        @test P.period_unknowns(Period(), (:u, :pw)) == (:u, :pw)                                # pore water: not separated
        Dt = mk(Fields(; u=0, T=273.15))                                                       # with the temperature:
        @test only(P.period_plan(Dt, seq([Period(; duration=1.0, conditions=c0)]))).run.unknowns == (:u, :T)   # u and T
        @test_throws ArgumentError P.period_plan(Dt, seq([Period(; conditions=c0, evolves=(:u, :T))], [LoadSteps()]))   # (u, T) static: none
        wet = Material(; skeleton=Skeleton(; ρs=1000.0, n=0.3, mechanical=MechanicalSkeleton(; model=vm), hydraulic=HydraulicSkeleton(; k=1e-6)))
        Dw  = discretize(continuum(wet, (:u, :pw); L=[1.0, Inf]), TriMesh(rectangle_triangles((1.0, 2.0), (2, 4))...))
        @test_throws ArgumentError P.period_plan(Dw, seq([Period(; conditions=c0)], [LoadSteps()]))   # its equilibrium: no driver
        @test length(P.period_plan(Dw, seq([Period(; duration=1.0, conditions=c0, evolves=(:u,)), Period(; duration=1.0)],
                                           [TimeSteps(1.0), TimeSteps(1.0)]))) == 2                # a consolidation second
        held  = Conditions(:left => Roller(); G=10.0)                                # a period's conditions:
        @test only(P.period_plan(mk(), seq([Period(; duration=1.0, conditions=held)]))).run.conditions === held   # read, not copied
        @test_throws ArgumentError P.period_plan(mk(), seq([Period(; duration=1.0, conditions=Conditions(:left => Drained()))]))
                                                                                               # for a field it has
        @test_throws ArgumentError TimeSteps(1.0; Δt_max=0.5)                                    # the step beyond its bounds
        @test TimeSteps(1.0).Δt_min == 1.0 / 1024 && TimeSteps(1.0).Δt_max == 1.0               # the bounds resolved there
        @test P.step_theta(TimeSteps(1.0), :consolidate) == (; θ₁=0.6, θ₂=0.6) && P.step_theta(TimeSteps(1.0), :heat).θ₁ === nothing
        Cg = continuum(mat, (:u,); L=[1.0, Inf])
        Dm = P.discretization_plan(Cg, TriMesh(rectangle_triangles((1.0, 2.0), (2, 4))...))
        @test Dm.meshing isa P.GivenMesh && Dm.meshing.spacing === nothing
        @test_throws ArgumentError P.zone_sizes(Cg.space, Dm.meshing)                             # no element count asked
        B1 = mk()
        S1 = seq([Period(; conditions=c0), Period(; duration=0.2)], [LoadSteps(2), TimeSteps(0.1)]; tol=[nothing, 1.0e-6])
        r  = solve!(B1, S1)
        @test length(r[1]) == 2 && r[2].t ≈ [0.0, 0.1, 0.2] && maximum(norm, B1.unknowns.u.u) > 0
        @test B1.progress.t ≈ 0.2 && B1.progress.conditions === c0 && B1.progress.load.conditions == c0   # what it stands under
        S2 = seq([Period(; duration=0.1)], [TimeSteps(0.1)])                                    # going on: another sequence,
        @test only(solve!(B1, S2)).t ≈ [0.2, 0.3]                                               # under the conditions it stands under
        @test only(solve!(B1, S2)).t ≈ [0.3, 0.4]                                               # the same again, from where it is
        @test only(solve!(B1, S1; from=2)).t ≈ [0.4, 0.5, 0.6]                                  # a sequence from a later period
        @test_throws ArgumentError solve!(B1, S1; from=3)
        ramp = seq([Period(; duration=0.1, conditions=c0, loading=Ramp(0.1))], [TimeSteps(0.1)])   # a ramp: on a body
        @test_throws ArgumentError solve!(B1, ramp)                                             # moved, refused (it would
        @test !B1.progress.interrupted && B1.progress.t ≈ 0.6                                   # unload it), before a step
        @test only(solve!(mk(), ramp)).t ≈ [0.0, 0.1]                                           # on one at rest, solved
        B2 = mk()                                                                               # two equilibria: the second
        r2 = solve!(B2, seq([Period(; conditions=c0), Period()], [LoadSteps(2), LoadSteps(2)]))   # in balance at once (its
        @test r2[2] == [0, 0] && !B2.progress.interrupted                                      # steps not capped at 0)
        nospace = seq([Period(; conditions=c0), Period(; duration=0.1)], [LoadSteps(2), TimeSteps(0.1)];
                      remesh=[nothing, true])                                 # options it cannot run
        B3 = mk()                                                                               # with: refused before the
        @test_throws ArgumentError solve!(B3, nospace)                                          # first period runs
        @test !P.has_moved(B3) && !B3.progress.interrupted
        @test_throws ArgumentError Sequence(Evolution([Period(), Period()]), [Solver(; steps=LoadSteps())])   # checked however
        @test_throws ArgumentError Sequence(Evolution([Period()]), [Solver(; steps=TimeSteps(1.0))])          # made
        s = Solver(; tol=1.0e-8, remesh=true, split=3)                                          # flat, each in its group
        @test s.relaxation.tol == 1.0e-8 && s.remeshing.on && s.control.split == 3 && s.steps === nothing
        @test P.with(s; tol=nothing).relaxation.tol === nothing && P.with(s; tol=nothing).control.split == 3   # back to the default
        @test_throws ArgumentError Relaxation(; remesh=true)                                     # not its group's
        @test_throws ArgumentError Remeshing(; angle=0.0)
        g0 = Conditions(; G=10.0)                                                                # one sequence, two bodies:
        S0 = seq([Period(; duration=1.0, conditions=g0)])                                        # its defaults resolved by
        rigid = discretize(continuum(mat, Fields(; T=270.0); L=[1.0, Inf]), TriMesh(rectangle_triangles((1.0, 2.0), (2, 4))...))
        @test only(P.period_plan(mk(), S0)).run.options.tol == 1.0e-6                            # each one's kind of step:
        @test only(P.period_plan(rigid, S0)).run.options.tol == 1.0e-9                           # run, heat
        @test only(P.period_plan(mk(), S0)).run.kind === :run && only(P.period_plan(rigid, S0)).run.kind === :heat
        m  = monitor([SVector(0.5, 2.0)])                                                        # a displacement followed:
        Bm = mk()                                                                                # a ready-made `after`
        solve!(Bm, seq([Period(; conditions=c0), Period(; duration=0.2)], [LoadSteps(2), TimeSteps(0.1)]); after=m)
        @test m.t ≈ [0.0, 0.1, 0.2] && length(only(m.u)) == 3 && only(m.u)[end][2] < 0           # in time only
        @test_throws ArgumentError stand_under!(mk(), Conditions(:top => Fixed()))   # no top: L = [1, Inf]
        @test_throws ArgumentError stand_under!(mk(), Conditions(:left => Drained()))   # no pore water
        @test_throws ArgumentError P.condition("traction", Dict("tz" => "x"))                  # a value not a number
        Bt  = mk(Fields(; u=0, T=270.0))                                                        # a field held:
        @test only(solve!(Bt, seq([Period(; duration=0.1, conditions=c0, evolves=(:u,))], [TimeSteps(0.1)]))).t ≈ [0.0, 0.1] &&
              all(==(270.0), Bt.unknowns.T.T)                                                   # the temperature as it was
        h = History([0.0, 1.0, 2.0], [0.0, 2.0, 2.0])                                      # data: linear, then held
        @test h(-1.0) == 0.0 && h(0.5) == 1.0 && h(3.0) == 2.0
        @test_throws ArgumentError History([1.0, 0.0], [0.0, 1.0])
        press = at_z(2.0) => Displacement(; uz=-0.01)                             # a held displacement
        mkd   = () -> discretum(TriMesh(rectangle_triangles((1.0, 2.0), (1, 2))...), vm, 1000.0; G=0.0, rollers(1.0)..., on=[press])
        Bd    = mkd()
        itop  = findall(x -> x[2] > 2.0 - 1e-9, Bd.mesh.x)
        solve_period!(Bd, (:u,), "quasi-static"; duration=1.0, Δt=0.25, loading=History([0.0, 1.0], [0.0, 0.5]))
        @test all(i -> Bd.unknowns.u.u[i][2] ≈ -0.005, itop)                                                # follows the load: half
        Bd    = mkd()
        solve_period!(Bd, (:u,), "quasi-static"; duration=1.0, Δt=0.5)                           # at once: at the first step
        @test all(i -> Bd.unknowns.u.u[i][2] ≈ -0.01, itop) && Bd.progress.load.factor == 1.0
        Bd    = mkd()
        solve_period!(Bd, (:u,), "static"; load_steps=2)                                         # applied once, whatever
        solve_period!(Bd, (:u,), "static"; load_steps=2)                                         # the periods (each added
        @test all(i -> Bd.unknowns.u.u[i][2] ≈ -0.01, itop)                                                 # it again before)
        solve_period!(Bd, (:u,), "quasi-static"; duration=1.0, Δt=0.5)
        @test all(i -> Bd.unknowns.u.u[i][2] ≈ -0.01, itop)
        @test_throws ArgumentError solve_period!(mkd(), (:u,), "dynamic"; duration=1.0, Δt=0.5)   # dynamic: held as they start
        top = at_z(1.0) => HeldTemperature(; T=1.0)
        rigid() = mesh_discretum(TriMesh(rectangle_triangles((1.0, 1.0), (2, 2))...),          # rigid: no mechanics
                                 continuum(Material(; skeleton=Skeleton(; ρs=1000.0, thermal=ThermalSkeleton(; cs=2000.0, κs=2.0))), (:T,)),
                                 Conditions(top))
        @test_throws ArgumentError solve_period!(rigid(), nothing, "static")                    # an equilibrium: u alone
        Br = rigid()
        solve_period!(Br, (:T,), "quasi-static"; duration=1.0e12, Δt=1.0e12)                        # one step: the steady state
        @test all(T -> isapprox(T, 1.0; atol=1e-6), Br.unknowns.T.T) && !haskey(Br.unknowns, :u)                   # heated through, still
    end

    @testset "a period changes the conditions: the body reads those in force" begin
        # a column under a traction q on its top, then 2q: the same as 2q at once (Hencky, hyperelastic), and a side
        # freed by the second period's conditions releases its nodes
        q, msh = 1.0e4, () -> TriMesh(rectangle_triangles((1.0, 2.0), (1, 4))...; element=T6Element())
        load(tz) = at_z(2.0) => Traction(; tz)
        Bq = discretum(msh(), vm, 1000.0; G=0.0, rollers(1.0)..., on=[load(-q)])
        itop = findall(x -> x[2] > 2.0 - 1e-9, Bq.mesh.x)                       # before it moves
        c2 = Conditions(rollers(1.0).sides..., load(-2q); G=0.0)
        solve!(Bq, sequence(Evolution([Period(), Period(; conditions=c2)]); steps=[LoadSteps(2), LoadSteps(2)]))
        B2 = discretum(msh(), vm, 1000.0; G=0.0, rollers(1.0)..., on=[load(-2q)])
        solve_period!(B2, (:u,), "static"; load_steps=2)
        @test all(i -> isapprox(Bq.unknowns.u.u[i], B2.unknowns.u.u[i]; rtol=1e-6), itop) && B2.unknowns.u.u[itop[1]][2] < -1e-3
        cf = Conditions(:bottom => Roller(), load(-2q); G=0.0)   # the walls freed:
        @test !any(f -> f[1], PFEMlasm.node_fixed(Bq, cf)) && any(f -> f[2], PFEMlasm.node_fixed(Bq, cf))   # their nodes too
    end
    @testset "a later period's held displacements: changed or added, applied" begin
        # a held displacement changed by a later period was ignored once the load was in full (until 2026-11-17)
        vm1   = VonMises{Float64,2}(5e6, 1e7, 0.0, 1e12, 1e12)
        space = Space(; L=[1.0, 1.0], zones=[Zone("s", Block([0.0, 0.0], [1.0, 1.0]))])
        sk    = Skeleton(; ρs=2000.0, mechanical=MechanicalSkeleton(; model=vm1))
        cond(uz; extra=[]) = Conditions(:bottom => Fixed(), :left => Roller(), Block([0.0, 1.0], [1.0, 1.0]) => Displacement(; uz),
                                        extra...; G=0.0)
        initial(D, k) = [i for i ∈ eachindex(D.mesh.x) if D.mesh.x[i][k] - D.unknowns.u.u[i][k] > 1 - 1e-9]
        for (c2, ux) ∈ ((cond(-0.02), nothing), (cond(-0.02; extra=[Block([1.0, 0.0], [1.0, 1.0]) => Displacement(; ux=0.01)]), 0.01))
            D = discretize(Continuum(; space, material=Material(; skeleton=sk), fields=Fields(; u=0)); h=0.25, element=T6Element())
            E = Evolution([Period(; conditions=cond(-0.01)), Period(; conditions=c2)])
            solve!(D, sequence(E; steps=[LoadSteps(2), LoadSteps(2)]); verbose=false, progress=false)
            @test all(i -> D.unknowns.u.u[i][2] ≈ -0.02, initial(D, 2))           # the top at period 2's value
            if ux !== nothing                                                       # the added group: moved by its
                right = initial(D, 1)                                               # value from where it stood
                @test minimum(i -> D.unknowns.u.u[i][1], right) ≈ 0.01 && maximum(i -> D.unknowns.u.u[i][1], right) > 0.01
            end
        end
        mk() = discretize(Continuum(; space, material=Material(; skeleton=sk), fields=Fields(; u=0)); h=0.25, element=T6Element())
        D  = mk()                                                                   # the same conditions, built twice:
        @test_throws ArgumentError standing(D)                                      # (none stood under yet)
        E  = Evolution([Period(; conditions=cond(-0.01)), Period(; conditions=cond(-0.01))])
        solve!(D, sequence(E; steps=[LoadSteps(2), LoadSteps(2)]); verbose=false, progress=false)
        @test cond(-0.01) !== cond(-0.01) && D.progress.load.conditions == cond(-0.01)   # equal by value, so the held
        @test all(i -> D.unknowns.u.u[i][2] ≈ -0.01, initial(D, 2))                # displacement applied once, not twice
        @test_throws ArgumentError stand_under!(D, cond(-0.01))                     # moved: its conditions its periods'
    end
    @testset "a mixed step not converged in its outer iterations is refused" begin
        # it was accepted with a warning at max|r_c| = 8e-4 against tol_c = 1e-9 (until 2026-11-17)
        Km, Gm = get_elastic_moduli(1.0e6, 0.3)
        xv, tri = rectangle_triangles((4.0, 2.0), (8, 4))
        B  = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 2000.0;
                       domain((4.0, Inf); left=Roller(), bottom=Roller())..., mixed=true)
        u0 = copy(B.unknowns.u.u)
        it, status, outer = P.relax!(B, SVector(0.0, -10.0); mixed=true, solver=Solver(; outer_max=2))
        @test status === :outer && outer == 2 && B.unknowns.u.u == u0              # refused: nothing moved
        @test P.relax!(B, SVector(0.0, -10.0); mixed=true)[2] === :converged
    end
    @testset "material values in their physical ranges" begin
        # none was checked: ν = 0.6 or n₀ = 1.5 ran, then stopped on a "limit load" (until 2026-11-17)
        Km, Gm = get_elastic_moduli(1.0e6, 0.6)
        @test_throws ArgumentError Skeleton(; ρs=2000.0, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(Gm, Km, 0.0, 1e4, 1e4)))   # K < 0
        @test_throws ArgumentError Skeleton(; ρs=2000.0, mechanical=MechanicalSkeleton(; model=DruckerPrager{Float64,2}(5e6, 1e7, 0.0, 1e4, 1e4, 2.0)))
        @test_throws ArgumentError Skeleton(; ρs=2000.0, n=1.5)
        @test_throws ArgumentError Skeleton(; ρs=Dict("a" => 2000.0, "b" => 0.0))
        @test_throws ArgumentError Water(; Kw=0.0)
        @test_throws ArgumentError VanGenuchtenSFCC(; λ=1.0)
        @test_throws ArgumentError ExponentialSFCC(; Sres=1.5)
        @test_throws ArgumentError Fields(; T=-5.0)
        @test Skeleton(; ρs=2000.0, thermal=ThermalSkeleton(; cs=1000.0, κs=0.0)) isa Skeleton                           # adiabatic: allowed
        space = Space(; L=[1.0, 1.0], zones=[Zone("s", Block([0.0, 0.0], [1.0, 1.0]))])      # a dry body's pores empty:
        sk = Skeleton(; ρs=2000.0, n=0.2, mechanical=MechanicalSkeleton(; model=VonMises{Float64,2}(5e6, 1e7, 0.0, 1e4, 1e4)), thermal=ThermalSkeleton(; cs=800.0, κs=2.0))
        dry = discretize(Continuum(; space, material=Material(; skeleton=sk), fields=Fields(; u=0)); h=0.5)
        wet = discretize(Continuum(; space, material=Material(; skeleton=sk), fields=Fields(; u=0, T=280.0)); h=0.5)
        @test all(≈(1600.0), PFEMlasm.reference_density(dry)) && all(≈(1800.0), PFEMlasm.reference_density(wet))   # (1 − n)ρs; with water, + nρw (1800 until
        c = block_case(; h=2.0, element="T3", plastic=false)                                  # 2026-11-17 for both)
        c.settings.zones[c.layout.zones[1].name]["material.mechanical.nu"] = 0.6
        @test any(e -> occursin("ν < 0.5", e), check_case(c).errors)
    end
    @testset "the descriptions' checks hold however they are made" begin
        # the positional constructors bypassed every check (until 2026-11-18)
        @test_throws ArgumentError Conditions(9.81, [:nope => Fixed()])
        @test_throws ArgumentError Period(-1.0, true, false, nothing, nothing, nothing)
        @test_throws ArgumentError Fields(1.0, nothing, nothing)
        @test_throws ArgumentError TimeSteps(-1.0, 2.0, 0.5, 7.0, nothing)
        z = Zone("a", Block([0.0, 0.0], [1.0, 1.0]))
        @test_throws ArgumentError Space([1.0, 1.0], [z, z], 1e-9)
        sk = Skeleton(; ρs=2000.0, n=0.3, thermal=ThermalSkeleton(; cs=800.0, κs=2.0), freezing=Freezing(; curve=VanGenuchtenSFCC()))
        @test_throws ArgumentError P.with_fields(sk; n=P.ByZone{Float64}(1.5))
        Mp = Material(sk, Water(), Ice())                                       # the freezing curve bound, positional too
        @test isfinite(Mp.skeleton.freezing.curve.a)
    end
    @testset "Drucker–Prager and von Mises solved: every point on or inside its surface" begin
        # DP was only loaded and VM checked only through the shear heating (the 2026-11-17 audit's test gaps); DP solved
        # with the displacement and the mixed formulation (Popov's trial pressure), which agree on the block's toe
        toes = Float64[]
        for (model, mixed) ∈ (("DP", false), ("DP", true), ("VM", false))
            c = block_case(; h=2.0)
            set_option!(c, "material.mechanical.model", model)
            mixed && (get!(c.settings.options, "solver", Dict{String,Any}())["formulation"] = "mixed")
            B = case_discretum(c)
            solve!(B, plain_sequence(c))
            m = PFEMlasm.point_models(B)
            F = map(eachindex(B.state.τ)) do q
                τ = B.state.τ[q]
                if model == "VM"
                    first(PFEMlasm.yield_J2(τ.dev, m[q].c₀))                 # ‖dev τ‖ − κ
                else
                    η, _, ξ = PFEMlasm.materialParam(m[q].ϕ₀, 0.0, m[q].c₀, 2)
                    get_τII(τ) - η * τ.p - ξ                                 # τII + η P − ξ, P = −p
                end
            end
            @test maximum(F) < 1e-6 * m[1].c₀ && maximum(B.state.ϵp) > 0
            model == "DP" && push!(toes, maximum(u -> u[1], B.unknowns.u.u))
        end
        @test isapprox(toes[1], toes[2]; rtol=0.02)                          # displacement and mixed: the same toe to
                                                                             # the mesh's error (1.0 % at h = 2 m, 0.334
                                                                             # against 0.338 m; 0.5 % at h = 1 m, CLAUDE.md)
    end

    @testset "check_case: the keys of a case file before 2026-11-20 refused, named, with the converter" begin
        base = block_case(; h=2.0, element="T3", plastic=false)
        z    = base.layout.zones[1].name
        for (edit!, says) ∈ ((c -> c.settings.options["mesh"] = Dict{String,Any}("remesh" => "on"), "(mesh): the keys are by part"),
                             (c -> set_option!(c, "sequence.remesh_angle", 100.0), "above 90°"),
                             (c -> c.settings.options["thermal"] = Dict{String,Any}("rho_l" => 1000.0), "convert the file (test/case/convert.jl)"),
                             (c -> c.settings.zones[z]["rho0"] = 2000.0, "(rho0)"))
            c = deepcopy(base)
            edit!(c)
            @test any(e -> occursin(says, e), check_case(c).errors)
        end
        c = deepcopy(base)                                                   # the head kind: hydrostatic now
        push!(c.layout.groups, Zone("w", Block([0.0, 0.0], [8.0, 0.0])))
        c.settings.groups["w"] = "head"
        @test any(e -> occursin("hydrostatic", e), check_case(c).errors)
    end
    @testset "the material at the points: set_properties!, Sanavia's density" begin
        # a block weaker in its left half (a per-point cohesion, as a random field would give) yields there only
        xv, tri = rectangle_triangles((8.0, 8.0), (4, 4))
        B = discretum(TriMesh(xv, tri; element=T6Element()), VonMises{Float64,2}(5e6, 1e7, 0.0, 2.0e4, 2.0e4), 1000.0;
                      domain((8.0, Inf); left=Roller(), bottom=Roller())...)
        X = property_points(B)
        set_properties!(B; c₀=map(x -> x[1] < 4 ? 2.0e3 : 1.0e6, X))
        @test all(m -> m.cᵣ == m.c₀, PFEMlasm.point_models(B))                  # c₀ alone: cᵣ follows (no softening)
        solve_period!(B, (:u,), "static"; plastic=true, load_steps=2)
        @test any(>(0), B.state.ϵp[X .|> x -> x[1] < 4]) && all(==(0), B.state.ϵp[X .|> x -> x[1] > 4])
        @test_throws ArgumentError set_properties!(B; c₀=1.0)                    # once it has moved: fixed for the run
        Bn = discretum(TriMesh(xv, tri; element=T6Element()), VonMises{Float64,2}(5e6, 1e7, 0.0, 2.0e4, 2.0e4), 1000.0)
        @test_throws ArgumentError set_properties!(Bn; nu=0.3)                   # not a property
        @test_throws ArgumentError set_properties!(Bn; n=1.5)                    # out of its range
        set_properties!(Bn; E=2.0e6)                                             # E converted with the point's ν
        @test PFEMlasm.point_models(Bn)[1].Gc ≈ get_elastic_moduli(2.0e6, 2 / 7)[2]   # ν = (3K − 2G)/2(3K + G) = 2/7
        # ρ₀ = (1 − n₀)ρs + n J Sw ρw, Sanavia et al. (2002) Eq 67 (n J = J − 1 + n₀ deforming): a compressed unsaturated
        # point, and the weight of a saturated one changed by exactly the water its volume change expels
        vg = VanGenuchten(; pref=1.0e4, λ=0.5)
        Bw = discretum(TriMesh(xv, tri; element=T7Element()), VonMises{Float64,2}(5e6, 1e7, 0.0, 2.0e4, 2.0e4), 2000.0;
                       fields=(:u, :pw), skeleton=(; n=0.3, k=1e-6, deforming=true, retention=vg))
        Bw.unknowns.pw.pw .= -5.0e3
        Bw.state.J .= 0.98
        Sw = saturation(vg, -5.0e3)
        @test PFEMlasm.reference_density(Bw)[1] ≈ (1 - 0.3) * 2000 + (0.98 - 1 + 0.3) * Sw * 1000
        Bs = discretum(TriMesh(xv, tri; element=T7Element()), VonMises{Float64,2}(5e6, 1e7, 0.0, 2.0e4, 2.0e4), 2000.0;
                       fields=(:u, :pw), skeleton=(; n=0.3, k=1e-6, deforming=true))
        dΩ₀ = FiniteElements(Bs.mesh).dΩ
        w0  = sum(PFEMlasm.reference_density(Bs) .* dΩ₀)
        Bs.state.J .= 1 .- 0.01 .* reshape(sin.(1:length(Bs.state.J)) .^ 2, size(Bs.state.J))
        @test sum(PFEMlasm.reference_density(Bs) .* dΩ₀) - w0 ≈ 1000 * sum((Bs.state.J .- 1) .* dΩ₀) rtol=1e-12
    end
end
