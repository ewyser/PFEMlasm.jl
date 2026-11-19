# Implicit dynamics and recorded runs.

@testset "dynamics" begin
    @testset "implicit dynamics: mass, static limit, free fall, rigid motion, remesh" begin
        xv, tri = rectangle_triangles((1.0, 2.0), (2, 4))
        for el ∈ (T3Element(), T6Element(), T6StraightElement(), T7Element(), T7StraightElement())   # consistent mass
            Bm  = discretum(TriMesh(xv, tri; element=el), vm, 1000.0)
            geo = FiniteElements(Bm.mesh)
            Ms  = [P.element_mass(Bm, geo, e, P.reference_density(Bm)) for e ∈ axes(Bm.mesh.e2n, 2)]
            @test sum(sum, Ms) ≈ 2000.0 && all(M -> M ≈ M', Ms)
        end
        # T6straight's exact mass equals T6's 6-point (degree 4, exact) one on the same straight mesh
        B6, B6s = (discretum(TriMesh(xv, tri; element=el), vm, 1000.0) for el ∈ (T6Element(), T6StraightElement()))
        g6, g6s = FiniteElements(B6.mesh), FiniteElements(B6s.mesh)
        @test all(P.element_mass(B6, g6, e, P.reference_density(B6)) ≈ P.element_mass(B6s, g6s, e, P.reference_density(B6s)) for e ∈ axes(B6.mesh.e2n, 2))
        # Δt → ∞ with backward Euler: the static step
        Bs = discretum(TriMesh(xv, tri), vm, 1000.0; rollers(1.0)...); Bd = deepcopy(Bs)
        P.relax!(Bs, SVector(0.0, -10.0)); P.step!(Bd, SVector(0.0, -10.0), 1.0e6; θ₁=1, θ₂=1)
        @test maximum(norm.(Bs.unknowns.u.u .- Bd.unknowns.u.u)) < 1e-9 * maximum(norm, Bs.unknowns.u.u)
        # free fall, average acceleration: exact for a constant acceleration (u = ½gt², v = gt), no stress
        Bf = discretum(TriMesh(xv, tri), vm, 1000.0)
        fall = [(0.0, 0.0, 0.0)]                                        # (t, u, v) of a node, for the figure
        for k ∈ 1:4
            P.step!(Bf, SVector(0.0, -10.0), 0.05)
            push!(fall, (0.05k, Bf.unknowns.u.u[1][2], Bf.unknowns.u.v[1][2]))
        end
        test_figure("free_fall", "Free fall with the average-acceleration scheme (θ₁ = θ₂ = ½), 4 steps of 0.05 s: u and v " *
                                 "against ½gt² and gt, exact for a constant acceleration (1e-6), no stress.") do
            fig = Figure(size=(900, 380))
            tt  = range(0, 0.2, 100)
            ax  = Axis(fig[1, 1]; xlabel="t [s]", ylabel="u_z [m]")
            lines!(ax, tt, -5 .* tt .^ 2; color=:black, label="−½gt²")
            scatter!(ax, getindex.(fall, 1), getindex.(fall, 2); color=:orangered, label="PFEMlasm")
            axislegend(ax; position=:lb)
            ax2 = Axis(fig[1, 2]; xlabel="t [s]", ylabel="v_z [m/s]")
            lines!(ax2, tt, -10 .* tt; color=:black)
            scatter!(ax2, getindex.(fall, 1), getindex.(fall, 3); color=:orangered)
            fig
        end
        @test all(u -> isapprox(u, SVector(0.0, -0.5 * 10 * 0.2^2); rtol=1e-6), Bf.unknowns.u.u)
        @test all(v -> isapprox(v, SVector(0.0, -2.0); rtol=1e-6), Bf.unknowns.u.v)
        @test maximum(τ -> abs(τ.p), Bf.state.τ) < 1e-3
        # a rigid translation without gravity keeps its velocity
        Bt = discretum(TriMesh(xv, tri), vm, 1000.0; G=0.0); fill!(Bt.unknowns.u.v, SVector(1.0, 0.5))
        out = solve_period!(Bt, (:u,), "dynamic"; duration=0.3, Δt=0.1, adaptive=false)
        @test all(u -> isapprox(u, SVector(0.3, 0.15); rtol=1e-6), Bt.unknowns.u.u) && out.t[end] ≈ 0.3
        @test out.kinetic[end] ≈ 0.5 * 2000.0 * 1.25 rtol = 1e-6
        # the strain limit does not limit a rigid motion, the displacement limit does
        nsteps = map((:strain, :displacement)) do limit           # 0.1 m per step, elements 0.5 m: β = 0.1 halves Δt
            Bl = discretum(TriMesh(xv, tri), vm, 1000.0; G=0.0); fill!(Bl.unknowns.u.v, SVector(1.0, 0.0))
            length(solve_period!(Bl, (:u,), "dynamic"; duration=0.3, Δt=0.1, limit).Δt)
        end
        @test nsteps == (3, 6)
        @test P.strain_increment(FiniteElements(Bt.mesh), Bt.mesh.e2n, fill(SVector(1.0, 2.0), length(Bt.mesh.x))) < 1e-12
        # the predictor changes the iteration's start, not the step's solution
        Bp = discretum(TriMesh(xv, tri), vm, 1000.0; rollers(1.0)...); Bp.unknowns.u.v .= [SVector(0.0, -1.0) .* .!f for f ∈ PFEMlasm.node_fixed(Bp)]
        Bq = deepcopy(Bp)
        P.step!(Bp, SVector(0.0, -10.0), 0.02; solver=Solver(; predict=true)); P.step!(Bq, SVector(0.0, -10.0), 0.02; solver=Solver(; predict=false))
        @test maximum(norm.(Bp.unknowns.u.u .- Bq.unknowns.u.u)) < 1e-7 * maximum(norm, Bp.unknowns.u.u)
        # a remesh carries a rigid motion's velocity exactly (a linear field), translation and rotation
        for el ∈ (T7Element(), T7StraightElement())
            xr, tr = rectangle_triangles((2.0, 2.0), (4, 4))
            xr[13] += SVector(0.2, 0.0)                         # a vertex off the grid: Delaunay changes the mesh
            Br = discretum(TriMesh(xr, tr; element=el), vm, 1000.0; spacing=fill(0.5, length(xr)))
            rigid(x) = SVector(0.3, -0.1) + 0.7 * SVector(-(x[2] - 1.0), x[1] - 1.0)
            Br.unknowns.u.v .= rigid.(Br.mesh.x)
            remesh!(Br; smooth=0.0)
            @test maximum(norm.(Br.unknowns.u.v .- rigid.(Br.mesh.x))) < 1e-12
        end
    end

    @testset "a run recorded: frames for a video" begin
        c   = block_case(; h=2.0, element="T3", plastic=false)
        empty!(c.settings.sequence)                                                              # its periods, their steps
        push!(c.settings.sequence, Dict{String,Any}("analysis" => "static", "steps" => Dict{String,Any}("load_steps" => 2)),
              Dict{String,Any}("analysis" => "dynamic", "duration" => 0.3, "steps" => Dict{String,Any}("dt" => 0.05)))
        B   = case_discretum(c)
        f   = joinpath(mktempdir(), "rec", "frames.jld2")
        rec = record_frames(f; every=0.1, until=0.3)
        solve!(B, case_sequence(c, B); after=rec)
        F = load_frames(f)
        @test [x.step.step for x ∈ F[1:3]] == [0, 1, 2] && F[3].progress.load.gravity ≈ case_conditions(c).G &&
              all(x -> x.step isa LoadStepReached, F[1:3])                                    # the load steps
        @test [round(x.progress.t; digits=6) for x ∈ F[4:end]] == [0.1, 0.2, 0.3] &&          # every 0.1 s, the start once
              all(x -> x.step isa TimeStepReached, F[4:end])
        @test keys(F[end].unknowns) == (:u,) && available_quantities(F[end]) == [:p, :σxx, :σzz, :σxz, :ϵp, :J, :u, :ux, :uz]   # its fields only
        @test_throws ArgumentError quadrature_field(F[end], :T)
        @test P.shown_quantities(F[end], ["p", :u], "plot_frame") == [:p, :u]                  # what a plot shows: the
        @test_throws "T not a quantity of this body" P.shown_quantities(F[end], [:T], "plot_frame")   # body's, else refused
        old = joinpath(dirname(f), "old.jld2")                                                  # a file of other frames
        P.jldopen(io -> io["frames/1"] = (; u=zeros(2), t=0.0), old, "w")                       # (recorded before): refused
        @test_throws ArgumentError load_frames(old)
        @test quadrature_field(F[end], :p) == quadrature_field(B, :p) && F[end].mesh.x == B.mesh.x   # the last: the body's
        @test size(recover(F[end], quadrature_field(F[end], :ϵp))) == (6, size(B.mesh.e2n, 2))
    end
    @testset "a mixed discretum at rest stays at rest in a dynamic period" begin
        # the step's start force is the stored (converged) stress's: rebuilt by the law from the stored strain, which
        # carries the trial pressure, it set a mixed block at rest moving (vmax 0.081 m/s over 0.2 s, until 2026-11-17)
        Km, Gm = get_elastic_moduli(1.0e6, 0.3)
        xv, tri = rectangle_triangles((4.0, 2.0), (8, 4))
        for mixed ∈ (false, true)
            B = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 2000.0;
                          domain((4.0, Inf); left=Roller(), bottom=Roller())..., mixed)
            solve_period!(B, (:u,), "static"; load_steps=2)
            u0  = copy(B.unknowns.u.u)
            res = solve_period!(B, (:u,), "dynamic"; duration=0.2, Δt=0.01, adaptive=false)
            @test maximum(res.vmax) < 1e-4                    # the static solve's tolerance (2e-5 out of balance)
            @test maximum(norm, B.unknowns.u.u .- u0) < 1e-6
        end
    end
    @testset "a node held from a later dynamic period on starts where it is" begin
        # the predictor vₙΔt was not masked by the step's fixity: a moving top fixed by period 2 moved by vₙΔt in its
        # first step (−4.97e-3 m, until 2026-11-17)
        Km, Gm = get_elastic_moduli(1.0e6, 0.3)
        xv, tri = rectangle_triangles((1.0, 2.0), (2, 4))
        top = target("top", at_z(2.0), Fixed())
        B   = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 2000.0; rollers(1.0)...,
                        groups=[top], active=[])
        solve_period!(B, (:u,), "dynamic"; duration=0.05, Δt=0.01, adaptive=false)
        c0  = B.progress.conditions
        c1  = Conditions(; G=c0.G, sides=c0.sides, groups=[top.condition])
        itop = [i for i ∈ eachindex(B.mesh.x) if abs((B.mesh.x[i] - B.unknowns.u.u[i])[2] - 2.0) < 1e-9]
        u1  = B.unknowns.u.u[itop]
        @test maximum(i -> abs(B.unknowns.u.v[i][2]), itop) > 0.1                 # moving when it is fixed
        solve_period!(B, (:u,), "dynamic"; duration=0.05, Δt=0.01, adaptive=false, conditions=c1)
        @test B.unknowns.u.u[itop] == u1
    end
end
