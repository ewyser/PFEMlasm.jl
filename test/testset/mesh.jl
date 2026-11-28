# The mesh and its elements: geometry, every element's patch test, remeshing, field recovery.

@testset "mesh" begin
    @testset "T7 mesh and geometry" begin
        xv, tri = rectangle_triangles((2.0, 3.0), (4, 6))
        mesh = TriMesh(xv, tri)
        @test mesh.nv == 35 && size(mesh.e2n) == (7, 48)
        @test length(mesh.x) == 35 + (5 * 6 + 4 * 7 + 24) + 48               # vertices, edges (vertical, horizontal, diagonal), bubbles
        geo = FiniteElements(mesh)
        @test sum(geo.dΩ) ≈ 6.0
        @test maximum(m -> maximum(abs, sum(m, dims=1)), geo.∇N) < 1e-12       # Σₐ ∇Nₐ = 0
        X = [mesh.x[mesh.e2n[a, 5]] for a ∈ 1:7]                               # ∇ of x itself is I
        @test sum(X[a] * geo.∇N[3, 5][a, :]' for a ∈ 1:7) ≈ I
        @test min_angle(mesh) ≈ 45.0
        test_figure("t7_mesh", "The 4 × 6 T7 mesh: 35 vertices, the edges' middle nodes and the 48 bubbles, the nodes counted above.") do
            fig = Figure(size=(500, 650))
            ax  = Axis(fig[1, 1]; aspect=DataAspect(), title="T7 mesh, 48 elements")
            mesh_lines!(ax, mesh.x, mesh.e2n)
            ne  = size(mesh.e2n, 2)
            for (r, label, c) ∈ ((1:mesh.nv, "vertices", :black), (mesh.nv+1:length(mesh.x)-ne, "edge nodes", :dodgerblue),
                                 (length(mesh.x)-ne+1:length(mesh.x), "bubbles", :orangered))
                scatter!(ax, Point2f.(mesh.x[r]); color=c, markersize=7, label="$label ($(length(r)))")
            end
            axislegend(ax; position=:rt)
            fig
        end
    end

    @testset "every element: patch test, column, straight edges" begin
        columns = []                                                     # (element, Z, σzz) for the figure
        for (name, el) ∈ pairs(get_elements())
            xv, tri = rectangle_triangles((1.0, 1.0), (3, 3))          # a uniform strain is in equilibrium
            B   = discretum(TriMesh(xv, tri; element=el), vm, 1000.0)
            H   = SMatrix{2,2}(1e-3, 2e-4, -1e-4, -5e-4)
            Δu  = [H * x for x ∈ B.mesh.x]
            r   = zeros(SVector{2,Float64}, length(Δu))
            P.residual!(r, B, P.Step(B), Δu)
            inner = [all(0.01 .< x .< 0.99) for x ∈ B.mesh.x]
            @test maximum(norm, r[inner]) < 1e-6 * K * 1e-3
            @test sum(FiniteElements(B.mesh).dΩ) ≈ 1.0
            xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))         # the column: σzz against −ρ₀g(H − Z)
            B  = discretum(TriMesh(xv, tri; element=el), vm, 1000.0; rollers(1.0)...)
            Z  = vec(getindex.(FiniteElements(B.mesh).xq, 2))
            solve_period!(B, (:u,), "static"; load_steps=1)
            σ  = vec(quadrature_field(B, :σzz))
            ex = -1.0e4 .* (8.0 .- Z)
            @test norm(σ .- ex) / norm(ex) < (name === :T3 ? 0.06 : 2e-5)
            push!(columns, (name, Z, σ))
            if is_straight(el) && nodes_per_element(el) > 3             # nodes back on the straight edges
                @test all(B.mesh.x[B.mesh.e2n[4, e]] ≈ (B.mesh.x[B.mesh.e2n[1, e]] + B.mesh.x[B.mesh.e2n[2, e]]) / 2 for e ∈ axes(B.mesh.e2n, 2))
            end
            has_pressure(el) || @test_throws ArgumentError P.relax!(B, SVector(0.0, -10.0); mixed=true)
        end
        test_figure("elements_column", "Self-weight column (1 × 8 m, 8 × 2 triangles), each element: σzz at the quadrature points " *
                                       "against −ρ₀g(H − Z). T3 is constant per element (tolerance 6 %), the others within 2e-5.") do
            fig = Figure(size=(1100, 420))
            for (k, (name, Z, σ)) ∈ enumerate(columns)
                ax = Axis(fig[1, k]; title=string(name), xlabel="σzz [kPa]", ylabel=k == 1 ? "Z [m]" : "")
                lines!(ax, [-80.0, 0.0], [0.0, 8.0]; color=:black, label="exact")
                scatter!(ax, σ ./ 1e3, Z; color=:orangered, markersize=5, label="PFEMlasm")
                k == 1 && axislegend(ax; position=:lt)
            end
            fig
        end
    end

    @testset "remesh" begin
        xv, tri = rectangle_triangles((2.0, 2.0), (4, 4))
        B  = discretum(TriMesh(xv, tri), vm, 1000.0; rollers(2.0)...)
        solve_period!(B, (:u,), "static"; load_steps=1)
        m0 = body_mass(B)
        τ0 = copy(B.state.τ)
        remesh!(B; h=0.5, smooth=0.0)                                         # Delaunay may flip the diagonals
        @test body_mass(B) ≈ m0 rtol=1e-8                                     # same area; flipped elements fit ρ₀, J (2e-10)
        @test size(B.mesh.e2n, 2) == 32 && B.mesh.nv == 25
        for el ∈ get_elements()                                               # every element: its own quadrature points
            Bk = discretum(TriMesh(xv, tri; element=el), vm, 1000.0; rollers(2.0)...)
            solve_period!(Bk, (:u,), "static"; load_steps=1)
            mk = body_mass(Bk)
            remesh!(Bk; h=0.5, smooth=0.0)
            @test Bk.mesh.element === el && size(Bk.state.τ, 1) == length(P.quadrature_rule(el, Float64).ω)
            @test body_mass(Bk) ≈ mk rtol=(el isa T3Element ? 1e-4 : 1e-8)   # T3: ρ₀, J constant per element (8.5e-6)
        end
        # a stretched base edge under a low particle: the old mesh's flat triangle (circumradius 0.86 > α h) is kept, the
        # edge split before the alpha shape (it cut a notch into the body before)
        xs = [SVector(0.0, 0.0), SVector(0.5, 0.0), SVector(1.44, 0.0), SVector(2.0, 0.0), SVector(0.97, 0.14),
              [SVector(x, z) for z ∈ (0.5, 1.0) for x ∈ 0.0:0.5:2.0]...]
        Bs = discretum(TriMesh(xs, P.alpha_triangles(xs, 10.0, 0.5)), vm, 1000.0)
        a0 = sum(FiniteElements(Bs.mesh).dΩ)
        before = (copy(Bs.mesh.x), copy(Bs.mesh.e2n))
        remesh!(Bs; h=0.5, smooth=0.0)
        @test sum(FiniteElements(Bs.mesh).dΩ) ≈ a0 && Bs.mesh.nv > length(xs)
        Bt = discretum(TriMesh(xs, P.alpha_triangles(xs, 10.0, 0.5)), vm, 1000.0; fields=(:u, :T),   # the temperature
                       skeleton=(; cs=800.0, κs=2.0))                                                 # follows the particles:
        Bt.unknowns.T .= [270.0 + 2x[1] for x ∈ Bt.mesh.x[1:Bt.mesh.nv]]      # a linear field stays linear, an added
        remesh!(Bt; h=0.5, smooth=0.0)                                         # particle its edge's mean (untested before)
        @test Bt.mesh.nv > length(xs) && all(i -> Bt.unknowns.T[i] ≈ 270.0 + 2Bt.mesh.x[i][1], 1:Bt.mesh.nv)
        Bc = discretum(TriMesh(xs, P.alpha_triangles(xs, 10.0, 0.5); element=T6Element()), vm, 1000.0)   # a per-point
        set_properties!(Bc; c₀=map(x -> 1.0e4 + 1.0e3 * x[1] + 5.0e2 * x[2], property_points(Bc)))   # property through a
        c0  = map(m -> m.c₀, PFEMlasm.point_models(Bc))                                               # remesh: no fit,
        remesh!(Bc; h=0.5, smooth=0.0)                                                               # each new value an
        c1  = map(m -> m.c₀, PFEMlasm.point_models(Bc))                                               # old one, the
        sd(v) = sqrt(sum(abs2, v .- sum(v) / length(v)) / length(v))                                  # spread kept
        @test all(∈(Set(c0)), c1) && isapprox(sd(c1), sd(c0); rtol=0.25)
        test_figure("remesh_base_edge", "A stretched base edge under a low particle (red): before and after the remesh. The " *
                                        "edge is split before the alpha shape, so the area is kept (no notch cut into the body).") do
            fig = Figure(size=(900, 330))
            for (k, (x, e2n, t)) ∈ enumerate(((before..., "before"), (Bs.mesh.x, Bs.mesh.e2n, "after the remesh")))
                ax = Axis(fig[1, k]; aspect=DataAspect(), title=t)
                mesh_lines!(ax, x, e2n; color=:black, linewidth=0.8)
                scatter!(ax, Point2f(0.97, 0.14); color=:red, markersize=9)
            end
            fig
        end
        # a rigid motion through a remesh that adds particles: every node's `x − u` stays its initial position (the edge
        # and bubble nodes' `u` was zero after a remesh until 2026-11-16), for every element
        R  = SMatrix{2,2,Float64}(cos(0.3), sin(0.3), -sin(0.3), cos(0.3))
        c  = SVector(1.5, -0.7)
        for el ∈ get_elements()
            Br = discretum(TriMesh(xs, P.alpha_triangles(xs, 10.0, 0.5); element=el), vm, 1000.0)
            X0 = copy(Br.mesh.x)
            Br.mesh.x .= [R * x + c for x ∈ X0]
            Br.unknowns.u.u      .= Br.mesh.x .- X0
            remesh!(Br; h=0.5, smooth=0.0)
            @test Br.mesh.nv > length(xs)
            @test maximum(n -> norm(Br.mesh.x[n] - Br.unknowns.u.u[n] - R' * (Br.mesh.x[n] - c)), eachindex(Br.mesh.x)) < 1e-12
        end
        # a mesh already Delaunay with unique diagonals: an equilateral patch keeps every element's state
        xe = [SVector(i + 0.5 * isodd(k), k * √3 / 2) for k ∈ 0:3 for i ∈ 0:3]
        Be = discretum(TriMesh(xe, P.alpha_triangles(xe, 1.5, 1.0)), vm, 1000.0)
        Be.state.τ .= reshape([KirchhoffStress(1.0e3 * i, zero(SVector{6,Float64})) for i ∈ eachindex(Be.state.τ)], size(Be.state.τ))
        xq = FiniteElements(Be.mesh).xq
        p  = Dict(round.(xq[i], digits=9) => Be.state.τ[i].p for i ∈ eachindex(xq))
        remesh!(Be; h=1.0, smooth=0.0, rmin=0.0, lmax=10.0)
        xq = FiniteElements(Be.mesh).xq
        @test all(p[round.(xq[i], digits=9)] == Be.state.τ[i].p for i ∈ eachindex(xq))
    end

    @testset "field recovery and plot data" begin
        xv, tri = rectangle_triangles((4.0, 2.0), (4, 2))
        Kr, Gr  = get_elastic_moduli(1.0e6, 0.3)
        Bf      = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gr, Kr, 0.0, 1e12, 1e12), 1000.0)
        f(x)    = 1 + 2x[1] - x[2] + 0.5x[1]^2 + x[1] * x[2] - 3x[2]^2   # quadratic: recovered exactly
        v       = f.(FiniteElements(Bf.mesh).xq)
        for smooth ∈ (false, true)
            w6 = recover(Bf, v; smooth)
            @test maximum(abs(w6[k, e] - f(Bf.mesh.x[Bf.mesh.e2n[k, e]])) for k ∈ 1:6, e ∈ axes(w6, 2)) < 1e-10
        end
        wm = recover(Bf, v; mean=true)                          # one value per element, the field's mean over it:
        mid(e) = sum(f((Bf.mesh.x[Bf.mesh.e2n[i, e]] + Bf.mesh.x[Bf.mesh.e2n[mod1(i + 1, 3), e]]) / 2) for i ∈ 1:3) / 3
        @test all(e -> all(==(wm[1, e]), wm[:, e]) && isapprox(wm[1, e], mid(e); atol=1e-10), axes(wm, 2))   # exact for a quadratic
        pts, faces, c = field_triangles(Bf.mesh, recover(Bf, v))
        ne = size(Bf.mesh.e2n, 2)
        @test length(pts) == 6ne && size(faces) == (4ne, 3)
        @test all(P.cross2(pts[faces[j, 2]] - pts[faces[j, 1]], pts[faces[j, 3]] - pts[faces[j, 1]]) > 0 for j ∈ axes(faces, 1))
        @test_throws ArgumentError quadrature_field(Bf, :nope)
        @test all(k -> size(quadrature_field(Bf, k)) == size(Bf.state.τ), available_quantities(Bf))
        @test :T ∉ available_quantities(Bf) && :pw ∉ available_quantities(Bf)            # its fields only (until
        @test_throws ArgumentError quadrature_field(Bf, :T)                               # 2026-11-19 zeros)
        test_figure("field_recovery", "A quadratic field given at the quadrature points, recovered at the element nodes " *
                                      "(continuous) and drawn as plot_field draws it, beside the field itself; recovery is " *
                                      "exact for a quadratic (to 1e-10).") do
            fig = Figure(size=(1000, 330))
            ax  = Axis(fig[1, 1]; aspect=DataAspect(), title="recovered")
            m   = plot_field!(ax, Bf, v)
            Colorbar(fig[1, 2], m)
            ax2 = Axis(fig[1, 3]; aspect=DataAspect(), title="exact f(x, z)")
            g   = [SVector(x, z) for x ∈ range(0, 4, 81), z ∈ range(0, 2, 41)]
            heatmap!(ax2, range(0, 4, 81), range(0, 2, 41), f.(g); colorrange=m.colorrange[])
            fig
        end
        steps = Int[]                                                  # a problem's `after`: the initial state, then each step
        Bs = discretum(TriMesh(xv, tri), VonMises{Float64,2}(Gr, Kr, 0.0, 1e12, 1e12), 1000.0; rollers(4.0)...)
        solve_period!(Bs, (:u,), "static"; load_steps=2, after=(B, s) -> push!(steps, s.step))
        @test steps == [0, 1, 2]
    end
    @testset "a continuum discretized: discretize, checked before meshing, as a case builds it" begin
        sp  = Space(; L=[4.0, 2.0], zones=[Zone("soil", Block([0, 0], [4, 2])), Zone("core", Block([1, 0.5], [2, 1.5]))])
        C   = Continuum(; space=sp, material=Material(; skeleton=Skeleton(; ρs=Dict("soil" => 1800.0, "core" => 2400.0), mechanical=MechanicalSkeleton(; model=vm))),
                          fields=Fields(; u=0))
        @test_throws ArgumentError discretize(C)                                  # neither elements nor h
        @test_throws ArgumentError discretize(C; elements=10, h=0.5)              # both
        @test_throws ArgumentError discretize(C; elements=Dict("soil" => 10))     # a zone without
        Dh = P.discretization_plan(C; h=0.5, element=T6Element())                 # what discretize does, not meshed
        @test Dh.meshing.elements ≈ [2 * 7.0 / 0.25, 2 * 1.0 / 0.25]                        # 2A/h², the core taken out of the soil
        De = P.discretization_plan(C; elements=Dict("soil" => 40, "core" => 12))
        m  = P.mesh_space(C.space, De.meshing)
        @test m.mesh.element === T7Element() && length(m.spacing) == m.mesh.nv && sort(unique(m.zone)) == [1, 2]
        B  = discretize(C; elements=Dict("soil" => 40, "core" => 12))
        @test B.mesh.x == m.mesh.x && B.particles.spacing == m.spacing && extrema(PFEMlasm.reference_density(B)) == (1800.0, 2400.0)
    end
    @testset "an evolution's periods, checked; the fields' initial values, the body's initial state" begin
        @test_throws ArgumentError Period(; inertia=true)                         # inertia in an equilibrium
        @test_throws ArgumentError Period(; loading=Ramp(0.1))                    # a loading in an equilibrium
        @test_throws ArgumentError Period(; duration=0.0)
        @test_throws ArgumentError Ramp(0.0)                                      # none: no loading
        @test_throws ArgumentError Period(; duration=1.0, evolves=(:u, :Temp))    # not a field
        @test Period(; duration=1.0, evolves=(:T, :u)).evolves == (:u, :T)        # in the fields' order
        @test_throws ArgumentError Evolution(Period[])                            # no period
        @test_throws ArgumentError Evolution([Period(), Period(; duration=1.0, loading=Ramp(0.5))])   # a ramp later
        @test_throws ArgumentError Fields(; u=1.0)                                # the displacement starts at rest
        @test_throws ArgumentError Fields(; T=-5.0)                               # not a temperature
        @test_throws ArgumentError Fields(; T=0.0)
        @test_throws ArgumentError Fields(; T=Dict("soil" => 270.0, "core" => -1.0))   # by zone too
        @test_throws ArgumentError Fields(; T=[270.0, -1.0])
        @test_throws ArgumentError Fields(; pw=NaN)                               # values finite
        @test_throws ArgumentError Period(; duration=Inf)
        @test_throws ArgumentError Ramp(Inf)
        @test_throws ArgumentError History([0.0, NaN], [0.0, 1.0])
        @test_throws ArgumentError Hydrostatic(; surface=1.0, g=Inf)
        @test_throws ArgumentError Conditions(; G=NaN)
        a, b = Conditions(; G=0.0), Conditions(; G=-0.0)                          # by value: == as numbers, isequal
        @test a == b && !isequal(a, b) && length(Set([a, b])) == 2                # as hash (a Set's)
        c1() = Conditions(:left => Roller(), Block([0.0, 1.0], [1.0, 1.0]) => Displacement(; uz=-0.01))
        @test c1() == c1() && isequal(c1(), c1()) && hash(c1()) == hash(c1()) && length(Set([c1(), c1()])) == 1
        @test_throws ArgumentError Fields(; T=Hydrostatic(; surface=1.0))
        sp  = Space(; L=[4.0, 2.0], zones=[Zone("soil", Block([0, 0], [4, 2])), Zone("core", Block([1, 0.5], [2, 1.5]))])
        sk  = Skeleton(; ρs=2000.0, n=0.3, mechanical=MechanicalSkeleton(; model=vm), hydraulic=HydraulicSkeleton(; k=1e-8))
        wet(pw) = Continuum(; space=sp, material=Material(; skeleton=sk), fields=Fields(; u=0, pw))
        @test_throws ArgumentError Continuum(; space=sp, material=Material(; skeleton=Skeleton(; ρs=2000.0, mechanical=MechanicalSkeleton(; model=vm))),
                                               fields=Fields(; u=0, T=263.15))   # no thermal part: the temperature reads it
        @test_throws ArgumentError wet(Dict("rock" => 1.0))                                   # no such zone
        C   = wet(Dict("soil" => 10.0, "core" => 30.0))
        B   = discretize(C; h=0.5)
        X   = B.mesh.x[1:B.mesh.nv]
        @test all(B.unknowns.pw[i] == 30.0 for i ∈ eachindex(X) if 1.01 < X[i][1] < 1.99 && 0.51 < X[i][2] < 1.49)  # inside the core
        @test all(B.unknowns.pw[i] == 10.0 for i ∈ eachindex(X) if X[i][1] > 2.01 || X[i][2] > 1.51)             # in the soil only
        Bf  = discretize(wet(x -> 1.0e4 * (2 - x[2])); h=0.5)                                # hydrostatic, a function
        @test Bf.unknowns.pw[1:Bf.mesh.nv] ≈ [1.0e4 * (2 - x[2]) for x ∈ Bf.mesh.x[1:Bf.mesh.nv]]
        Bh  = discretize(wet(Hydrostatic(; surface=2.0, g=10.0)); h=0.5)                     # the same, a typed profile
        @test Bh.unknowns.pw == Bf.unknowns.pw
        Bl  = discretize(wet(Linear(; at=2.0, value=0.0, gradient=-1.0e4)); h=0.5)            # and as a linear one
        @test Bl.unknowns.pw ≈ Bf.unknowns.pw
        @test available_quantities(B) ⊇ [:u, :pw] && :T ∉ available_quantities(B)          # a wet body's quantities
        @test_throws ArgumentError Discretum(B.mesh, B.state, B.properties, (; u=B.unknowns.u), B.particles, B.continuum,
                                             B.mixed, B.progress)                              # its unknowns its fields'
        skt = Skeleton(; ρs=2000.0, mechanical=MechanicalSkeleton(; model=vm), thermal=ThermalSkeleton(; cs=1000.0, κs=2.0))
        hot(T; u=0) = Continuum(; space=sp, material=Material(; skeleton=skt), fields=Fields(; u, T))
        @test available_quantities(discretize(hot(270.0); h=0.5)) ⊇ [:u, :T]                 # thermal; rigid: no u
        @test :T ∈ available_quantities(discretize(hot(270.0; u=nothing); h=0.5)) &&
              :u ∉ available_quantities(discretize(hot(270.0; u=nothing); h=0.5))
        @test_throws ArgumentError discretize(hot(Linear(; at=0.0, value=10.0, gradient=-10.0)); h=0.5)   # −10 K on top
        c   = Conditions(:bottom => Fixed(); G=9.81)                              # a hydrostatic start under
        S   = sequence(Evolution([Period(; duration=1.0, conditions=c)]); steps=[TimeSteps(1.0)])   # another gravity: refused
        @test_throws "hydrostatic under g = 10.0" solve!(Bh, S)
    end
    @testset "a sequence: one entry of steps per period, of its kind; a discretization in space, on a given mesh" begin
        sp = Space(; L=[4.0, 2.0], zones=[Zone("soil", Block([0, 0], [4, 2]))])
        C  = Continuum(; space=sp, material=Material(; skeleton=Skeleton(; ρs=2000.0, mechanical=MechanicalSkeleton(; model=vm))), fields=Fields(; u=0))
        E  = Evolution([Period(), Period(; duration=1.0)])
        @test_throws ArgumentError sequence(E)                                                   # the period in time has no steps
        @test_throws ArgumentError sequence(E; steps=[TimeSteps(0.1)])                           # one entry for two periods
        @test_throws ArgumentError sequence(E; steps=[TimeSteps(0.1), TimeSteps(0.1)])           # an equilibrium in time steps
        @test_throws ArgumentError sequence(E; steps=[LoadSteps(), TimeSteps(0.1)], tol=[1.0e-9])   # one per period
        @test_throws ArgumentError discretize(C; h=0.5, element=T6Element(), mixed=true)        # mixed: a P2+ element
        @test_throws ArgumentError TimeSteps(0.0)
        @test_throws ArgumentError LoadSteps(0)
        S  = sequence(E; steps=[LoadSteps(5), TimeSteps(0.1; Δt_max=0.2)])
        @test S.solvers[1].steps.n == 5 && S.solvers[2].steps.Δt_max == 0.2 && S.evolution === E && length(S.solvers) == 2
        @test sequence(Evolution([Period()])).solvers[1].steps.n == 10                                  # an equilibrium's default
        D  = discretize(C; h=0.5, mixed=true)
        @test D.mixed && D.continuum === C
        mesh = TriMesh(rectangle_triangles((4.0, 2.0), (4, 2))...)
        Bm = discretize(C, mesh)
        @test Bm.mesh === mesh && all(isnan, Bm.particles.spacing)
    end
    @testset "a particle detached from the body is dropped by the remesh" begin
        # a particle the alpha shape leaves in no triangle had a zero stiffness: every later step was refused (λmax
        # 0/0), and the run ended reporting a limit load (until 2026-11-17)
        D  = case_discretum(block_case(; h=1.0, element="T3", plastic=false))
        nv = D.mesh.nv
        k  = argmin([abs(x[1] - 8) + abs(x[2] - 8) for x ∈ D.mesh.x[1:nv]])   # the top corner particle, ejected 5 m
        D.mesh.x[k] += SVector(0.0, 5.0)
        D.unknowns.u.u[k] += SVector(0.0, 5.0)
        @test_logs (:info, r"particle\(s\) in no element dropped") remesh!(D; α=1.2)
        @test all(n -> n ∈ D.mesh.e2n, 1:D.mesh.nv)            # every particle in an element
        @test length(D.particles.spacing) == D.mesh.nv
        @test length(only(solve!(D, case_sequence(block_case(; h=1.0, element="T3", plastic=false), D; remesh=false)))) == 10   # every load step accepted
    end
    @testset "a kept curved edge that inverts an element is made straight" begin
        # a remesh keeps an old edge's curved node; in a thinner new triangle its bulge inverted the element and the
        # run stopped (the block case at g ≈ 9)
        mesh = TriMesh(rectangle_triangles((2.0, 1.0), (2, 1))...)                   # T7: curved elements
        v, n = mesh.e2n[1:3, 1], mesh.e2n[4, 1]                                       # element 1, its edge node 1–2
        mid  = (mesh.x[v[1]] + mesh.x[v[2]]) / 2
        mesh.x[n] = mesh.x[v[3]] + (mesh.x[v[3]] - mid)                               # bulged past the third vertex
        bad  = P.inverted_elements(mesh)
        from = ones(Int, length(mesh.x))                                              # every node kept, say
        P.unbend_inverted!(mesh, from)
        @test bad == [1] && isempty(P.inverted_elements(mesh))
        @test mesh.x[n] ≈ mid && from[n] == 0 && count(iszero, from) == 4               # its 3 edge nodes and bubble
        @test sum(FiniteElements(mesh).dΩ) ≈ 2.0
    end
    @testset "a point's zone after a remesh: one source for its model and its other properties" begin
        # after a remesh a few points took their model from `state.zone` and their conductivity, κs or β from a lookup
        # at x − u, which disagreed (4 of 2226 points here, until 2026-11-17)
        vm1 = VonMises{Float64,2}(5e6, 1e7, 0.0, 2.0e4, 2.0e4)
        vm2 = VonMises{Float64,2}(5e6, 1e7, 0.0, 9.0e4, 9.0e4)
        space = Space(; L=[2.0, 1.0], zones=[Zone("a", Block([0.0, 0.0], [0.5, 1.0])), Zone("b", Block([0.5, 0.0], [1.0, 1.0]))])
        κz, kz = [1.0, 5.0], [1e-5, 1e-3]
        for el ∈ (T7Element(), T3Element())
            sk = Skeleton(; ρs=[2000.0, 1000.0], n=0.3, mechanical=MechanicalSkeleton(; model=[vm1, vm2]), thermal=ThermalSkeleton(; cs=1000.0, κs=κz), hydraulic=HydraulicSkeleton(; k=kz))
            D  = discretize(Continuum(; space, material=Material(; skeleton=sk), fields=rest((:u, :T, :pw))); h=0.1, element=el)
            stand_under!(D, Conditions())
            for i ∈ eachindex(D.mesh.x)                       # a non-affine shear, then a remesh
                u = SVector(0.6 * D.mesh.x[i][2]^2, 0.0)
                D.unknowns.u.u[i] = u
                D.mesh.x[i] += u
            end
            remesh!(D; α=1.2)
            th, hp, pm = thermal_points(D), hydraulic_points(D), PFEMlasm.point_models(D)
            z = map(m -> m === vm1 ? 1 : 2, pm)                     # each point's zone, by its model: the rest agrees
            @test all(m -> m === vm1 || m === vm2, pm) && 1 ∈ z && 2 ∈ z
            @test th.κs == [κz[zi] for zi ∈ z] && hp.k == [kz[zi] for zi ∈ z]
        end
    end
end
