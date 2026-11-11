using Test, LinearAlgebra, StaticArrays, PFEMlasm
const P = PFEMlasm

@testset "PFEMlasm" begin
    K, G = get_elastic_moduli(1.0e7, 0.3)
    vm   = VonMises{Float64,2}(G, K, 0.0, 2.0e4, 2.0e4)
    roll(W) = x -> SVector(x[1] < 1e-9 || x[1] > W - 1e-9, x[2] < 1e-9)

    @testset "T7 mesh and geometry" begin
        xv, tri = rectangle_triangles((2.0, 3.0), (4, 6))
        mesh = TriMesh(xv, tri)
        @test mesh.nv == 35 && size(mesh.e2n) == (7, 48)
        @test length(mesh.x) == 35 + (5 * 6 + 4 * 7 + 24) + 48               # vertices, edges (vertical, horizontal, diagonal), bubbles
        geo = Geometry(mesh)
        @test sum(geo.dΩ) ≈ 6.0
        @test maximum(m -> maximum(abs, sum(m, dims=1)), geo.∇N) < 1e-12       # Σₐ ∇Nₐ = 0
        X = [mesh.x[mesh.e2n[a, 5]] for a ∈ 1:7]                               # ∇ of x itself is I
        @test sum(X[a] * geo.∇N[3, 5][a, :]' for a ∈ 1:7) ≈ I
        @test min_angle(mesh) ≈ 45.0
    end

    @testset "every element: patch test, column, straight edges" begin
        for (name, el) ∈ pairs(get_elements())
            xv, tri = rectangle_triangles((1.0, 1.0), (3, 3))          # a uniform strain is in equilibrium
            B   = Body(TriMesh(xv, tri; element=el), vm, 1000.0)
            H   = SMatrix{2,2}(1e-3, 2e-4, -1e-4, -5e-4)
            Δu  = [H * x for x ∈ B.mesh.x]
            r   = zeros(SVector{2,Float64}, length(Δu))
            P.residual!(r, B, Geometry(B.mesh), Δu, SVector(0.0, 0.0), copy(B.ϵ), copy(B.τ), copy(B.ϵp), copy(B.J))
            inner = [all(0.01 .< x .< 0.99) for x ∈ B.mesh.x]
            @test maximum(norm, r[inner]) < 1e-6 * K * 1e-3
            @test sum(Geometry(B.mesh).dΩ) ≈ 1.0
            xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))         # the column: σzz against −ρ₀g(H − Z)
            B  = Body(TriMesh(xv, tri; element=el), vm, 1000.0; fixed=roll(1.0))
            Z  = vec(getindex.(Geometry(B.mesh).xq, 2))
            load!(B; G=10.0, lstps=1)
            σ  = vec(quadrature_field(B, :σzz))
            ex = -1.0e4 .* (8.0 .- Z)
            @test norm(σ .- ex) / norm(ex) < (name === :T3 ? 0.06 : 2e-5)
            if is_straight(el) && nodes_per_element(el) > 3             # nodes back on the straight edges
                @test all(B.mesh.x[B.mesh.e2n[4, e]] ≈ (B.mesh.x[B.mesh.e2n[1, e]] + B.mesh.x[B.mesh.e2n[2, e]]) / 2 for e ∈ axes(B.mesh.e2n, 2))
            end
            has_pressure(el) || @test_throws ArgumentError relax!(B, SVector(0.0, -10.0); mixed=true)
        end
    end

    @testset "hypoelastic law: column, displacement and mixed" begin
        for mixed ∈ (false, true)
            xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))
            B  = Body(TriMesh(xv, tri), vm, 1000.0; law=HypoelasticSolid(), fixed=roll(1.0))
            Z  = vec(getindex.(Geometry(B.mesh).xq, 2))
            it, ok, outer = relax!(B, SVector(0.0, -10.0); mixed)
            ex = -1.0e4 .* (8.0 .- Z)
            @test ok && eltype(B.ϵ) <: InfinitesimalStrain
            @test norm(vec(quadrature_field(B, :σzz)) .- ex) / norm(ex) < 2e-5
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
        for (el, rate, e8) ∈ ((T3Element(), 1.03, 0.0336), (T6Element(), 2.04, 6.18e-5))
            (_, e4), (Bs, e) = coombs_column(el, 4), coombs_column(el, 8)
            @test log2(e4 / e) ≈ rate atol=0.05
            @test e ≈ e8 rtol=0.02
            Bg, eg = coombs_column(el, 8; groups=true)
            @test Bg.fixed == Bs.fixed && Bg.τ == Bs.τ && eg == e
        end
        Bg, eg = coombs_column(T7Element(), 8; groups=true)                              # bubble nodes too
        @test Bg.fixed == coombs_column(T7Element(), 8)[1].fixed
    end

    @testset "remesh" begin
        xv, tri = rectangle_triangles((2.0, 2.0), (4, 4))
        B  = Body(TriMesh(xv, tri), vm, 1000.0; fixed=roll(2.0))
        load!(B; G=10.0, lstps=1)
        m0 = body_mass(B)
        τ0 = copy(B.τ)
        remesh!(B; h=0.5, smooth=0.0)                                         # Delaunay may flip the diagonals
        @test body_mass(B) ≈ m0 rtol=1e-8                                     # same area; flipped elements fit ρ₀, J (2e-10)
        @test size(B.mesh.e2n, 2) == 32 && B.mesh.nv == 25
        for el ∈ get_elements()                                               # every element: its own quadrature points
            Bk = Body(TriMesh(xv, tri; element=el), vm, 1000.0; fixed=roll(2.0))
            load!(Bk; G=10.0, lstps=1)
            mk = body_mass(Bk)
            remesh!(Bk; h=0.5, smooth=0.0)
            @test Bk.mesh.element === el && size(Bk.τ, 1) == length(P.quadrature_rule(el, Float64).ω)
            @test body_mass(Bk) ≈ mk rtol=(el isa T3Element ? 1e-4 : 1e-8)   # T3: ρ₀, J constant per element (8.5e-6)
        end
        # a stretched base edge under a low particle: the old mesh's flat triangle (circumradius 0.86 > α h) is kept, the
        # edge split before the alpha shape (it cut a notch into the body before)
        xs = [SVector(0.0, 0.0), SVector(0.5, 0.0), SVector(1.44, 0.0), SVector(2.0, 0.0), SVector(0.97, 0.14),
              [SVector(x, z) for z ∈ (0.5, 1.0) for x ∈ 0.0:0.5:2.0]...]
        Bs = Body(TriMesh(xs, P.alpha_triangles(xs, 10.0, 0.5)), vm, 1000.0)
        a0 = sum(Geometry(Bs.mesh).dΩ)
        remesh!(Bs; h=0.5, smooth=0.0)
        @test sum(Geometry(Bs.mesh).dΩ) ≈ a0 && Bs.mesh.nv > length(xs)
        # a mesh already Delaunay with unique diagonals: an equilateral patch keeps every element's state
        xe = [SVector(i + 0.5 * isodd(k), k * √3 / 2) for k ∈ 0:3 for i ∈ 0:3]
        Be = Body(TriMesh(xe, P.alpha_triangles(xe, 1.5, 1.0)), vm, 1000.0)
        Be.τ .= reshape([KirchhoffStress(1.0e3 * i, zero(SVector{6,Float64})) for i ∈ eachindex(Be.τ)], size(Be.τ))
        xq = Geometry(Be.mesh).xq
        p  = Dict(round.(xq[i], digits=9) => Be.τ[i].p for i ∈ eachindex(xq))
        remesh!(Be; h=1.0, smooth=0.0, rmin=0.0, lmax=10.0)
        xq = Geometry(Be.mesh).xq
        @test all(p[round.(xq[i], digits=9)] == Be.τ[i].p for i ∈ eachindex(xq))
    end
    @testset "field recovery and plot data" begin
        xv, tri = rectangle_triangles((4.0, 2.0), (4, 2))
        K, G    = get_elastic_moduli(1.0e6, 0.3)
        Bf      = Body(TriMesh(xv, tri), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0)
        f(x)    = 1 + 2x[1] - x[2] + 0.5x[1]^2 + x[1] * x[2] - 3x[2]^2   # quadratic: recovered exactly
        v       = f.(Geometry(Bf.mesh).xq)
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
        @test all(k -> size(quadrature_field(Bf, k)) == size(Bf.τ), keys(get_quantities()))
        steps = Int[]                                                  # load!'s `after`: the initial state, then each step
        Bs = Body(TriMesh(xv, tri), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0; fixed=roll(4.0))
        load!(Bs; G=10.0, lstps=2, after=(B, s) -> push!(steps, s.step))
        @test steps == [0, 1, 2]
    end
    @testset "Darcy flow on a rigid skeleton (hydro step 1)" begin
        for el ∈ (T3Element(), T6Element(), T7Element())          # P1 from the element's basis: exact corner functions
            m  = TriMesh(rectangle_triangles((2.0, 1.0), (2, 1))...; element=el)
            ip = P.quadrature_rule(el, Float64)
            W  = p1_weights(Val(size(m.e2n, 1)), Float64)
            @test all(q -> W * Geometry(m).N[q] ≈ SVector(1 - ip.ξ[q] - ip.η[q], ip.ξ[q], ip.η[q]), eachindex(ip.ω))
        end
        H, p0, n, k, Kw = 10.0, 1.0e4, 0.3, 1.0e-4, 1.0e7          # diffusion out of a drained top: Terzaghi's series
        c  = k * Kw / (n * 1000.0 * 9.81)
        series(ζ, T) = sum(2p0 / M * sin(M * ζ / H) * exp(-M^2 * T) for M ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        m  = TriMesh(rectangle_triangles((1.0, H), (1, 20))...; element=T6Element())
        top(x) = x[2] > H - 1e-9
        pw = fill(p0, m.nv)
        darcy!(pw, m, Darcy(m; n, k, Kw, drained=top); t_end=0.2H^2 / c, Δt=0.002H^2 / c, g=SVector(0.0, 0.0))
        z  = getindex.(m.x[1:m.nv], 2)
        @test maximum(abs.(pw .- series.(H .- z, 0.2))) < 2.0e-3 * p0       # measured 7.5e-4 (Δt's: first order)
        pw = zeros(m.nv)                                                       # gravity, incompressible: hydrostatic
        darcy!(pw, m, Darcy(m; n, k, Kw=Inf, drained=top); t_end=1.0, Δt=1.0)
        @test maximum(abs.(pw .- 1000 * 9.81 .* (H .- z))) < 1.0e-6 * 1000 * 9.81 * H
    end

    @testset "heat transfer with freezing on a rigid body (thermal step 1, dump/thermal/heat_check.jl)" begin
        H, κ, C = 1.0, 2.0, 2.0e6                                   # conduction from a held top: the series solution
        D  = κ / C
        series(ζ, τ) = sum(2 / M * sin(M * ζ / H) * exp(-M^2 * τ) for M ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        m  = TriMesh(rectangle_triangles((0.1, H), (1, 10))...; element=T6Element())
        T  = zeros(m.nv)
        heat!(T, m, Thermal(m; Cs=C, κs=κ, held=x -> x[2] > H - 1e-9 ? 1.0 : nothing); t_end=0.1H^2 / D, Δt=0.002H^2 / D)
        z  = getindex.(m.x[1:m.nv], 2)
        @test maximum(abs.(T .- (1 .- series.(H .- z, 0.1)))) < 6.0e-3              # measured 3.5e-3 (Δt's: first order)
        th = Thermal(m; Cs=C, κs=κ, held=x -> x[2] < 1e-9 ? 0.0 : nothing, convection=x -> x[2] > H - 1e-9 ? (10.0, 1.0) : nothing)
        T  = zeros(m.nv)                                             # steady state, a convective top: linear, exact
        heat!(T, m, th; t_end=1.0e12, Δt=1.0e12)
        @test maximum(abs.(T .- 10 .* z ./ 12)) < 1.0e-6
        mb  = TriMesh(rectangle_triangles((1.0, 1.0), (4, 4))...; element=T6Element())   # energy, with latent heat
        th  = Thermal(mb; n=0.37, Cs=2650 * 835.0, κs=9.0, sfcc=ExponentialSFCC(), convection=x -> (50.0, 5.0))
        geo = Geometry(mb)
        T   = fill(-5.0, mb.nv); Tn = copy(T)
        heat!(T, mb, th; t_end=2.0e4, Δt=2.0e4)
        E   = heat_content(mb, geo, th, T, Tn)
        Q   = 2.0e4 * sum(th.h[k] * norm(mb.x[a] - mb.x[b]) * (th.Ta[k] - (T[a] + T[b]) / 2) for (k, (a, b)) ∈ enumerate(th.edges))
        @test abs(E / Q - 1) < 1.0e-8 && minimum(T) < 0                # still partly frozen
        @test liquid_saturation(VanGenuchtenSFCC(), 1.0) == 1 && 0 < liquid_saturation(VanGenuchtenSFCC(), -1.0) < 1
        sf = VanGenuchtenSFCC(; λ=0.4)                                # the slope against a difference quotient
        @test isapprox(saturation_slope(sf, -0.3), (liquid_saturation(sf, -0.3 + 1e-6) - liquid_saturation(sf, -0.3 - 1e-6)) / 2e-6; rtol=1e-5)
    end

    @testset "thermo-mechanics, monolithic (thermal step 2, dump/thermal/tm_check.jl)" begin
        β, b = 1.0e-4, 1.0e-4 * 50                                   # free heating, rollers on the left and the base
        mesh() = TriMesh(rectangle_triangles((1.0, 1.0), (2, 2))...; element=T6Element())   # one per body: relax! moves it
        m  = mesh()
        B  = Body(m, VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0; fixed=x -> SVector(x[1] < 1e-9, x[2] < 1e-9))
        th = Thermal(m; Cs=2.0e6, κs=2.0, β, held=x -> 50.0)
        _, ok, _ = relax!(B, SVector(0.0, 0.0); heat=(; th, Δt=1.0))
        ν  = (3K - 2G) / (2(3K + G))
        @test ok && isapprox(maximum(n -> n[1], B.u), exp((1 + ν) * b) - 1; rtol=1e-7) && all(==(50.0), B.T)
        @test isapprox(sum(t -> get_tensor(t)[3, 3], B.τ) / length(B.τ), -2G * (1 + ν) * b; rtol=1e-7)
        B2 = Body(mesh(), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0;    # all sides rollers: p = 3KβΔT, at rest
                  fixed=x -> SVector(x[1] < 1e-9 || x[1] > 1 - 1e-9, x[2] < 1e-9 || x[2] > 1 - 1e-9))
        _, ok, _ = relax!(B2, SVector(0.0, 0.0); heat=(; th, Δt=1.0))
        @test ok && all(t -> isapprox(t.p, 3K * b; rtol=1e-10), B2.τ)
        m4 = mesh()
        B4 = Body(m4, vm, 1000.0; fixed=x -> SVector(x[1] < 1e-9, x[2] < 1e-9 || x[2] > 1 - 1e-9))   # adiabatic shear heating
        th4 = Thermal(m4; Cs=2.0e6, κs=0.0, χ=1.0)
        for k ∈ 1:15
            Hn, Tn, Jn = 1 - (k - 1) * 0.002, copy(B4.T), sum(B4.J) / length(B4.J)
            _, ok, _ = relax!(B4, SVector(0.0, 0.0); heat=(; th=th4, Δt=1.0), plastic=true,
                              guess=[SVector(0.0, x[2] > Hn - 1e-9 ? -0.002 : 0.0) for x ∈ B4.mesh.x])
            @test ok
            if k == 15                                                # flowing: C ΔT = |τzz| Δln λ/Jₙ, uniform
                τz = sum(t -> get_tensor(t)[2, 2], B4.τ) / length(B4.τ)
                @test isapprox(sum(B4.T .- Tn) / length(Tn), abs(τz) * log(Hn / (Hn - 0.002)) / Jn / 2.0e6; rtol=1e-4)
                # measured 5e-6 here, 5e-10 by step 30 (the flow settling)
            end
        end
        @test plastic_work(KirchhoffStress(1.0, zero(SVector{6,Float64})), KirchhoffStress(1.0, zero(SVector{6,Float64})), vm) == 0
    end

    @testset "thermal cases: a frozen inclusion, its edge at the mean heat, heat analysis through run_case" begin
        lay  = Layout(; L=[1.0, 0.5], nel=[10, 5], ni=1,
                        zones=[Zone("soil", Block([0.0, 0.0], [1.0, 0.5])), Zone("ice", Block([0.4, 0.15], [0.6, 0.35]))],
                        groups=[Zone("left", Block([-0.01, -0.01], [0.01, 0.51]))])
        pr   = Dict("n0" => 0.37, "kappa_s" => 9.0)
        case = Case(lay, Settings(; zones=Dict("soil" => merge(pr, Dict("T0" => 5.0)), "ice" => merge(pr, Dict("T0" => -5.0))),
                                    groups=Dict("left" => "temperature"), group_values=Dict("left" => Dict("T" => 5.0)),
                                    options=Dict("mesh" => Dict("sizing" => "h", "h" => 0.05, "element" => "T3"),
                                                 "thermal" => Dict("status" => "on", "sfcc" => "exponential"), "plot" => Dict("status" => "off"),
                                                 "mechanical" => Dict("status" => "off")),   # thermal alone: heat through the rigid body
                                    run=Dict("stage" => [Dict("analysis" => "quasi-static", "t_end" => 2000.0, "dt" => 500.0)])))
        @test isempty(check_case(case).errors)
        B = case_body(case)
        Te = sort(unique(B.T))                                       # the inclusion's edge at the mean heat content:
        @test length(Te) == 3 && Te[[1, 3]] == [-5.0, 5.0] && -1 < Te[2] < 0     # in the freezing range
        @test isempty(case_groups(case, B.mesh.x[1:B.mesh.nv], B.mesh.e2n[1:3, :]).held)   # no mechanical group
        B, r = run_case(case)
        its = only(r)
        @test length(its) == 4 && -5 < minimum(B.T) < 0 && maximum(B.T) ≤ 5 + 1e-9
        rigid = Dict("mechanical" => Dict("status" => "off"))
        quasi = Dict("stage" => [Dict("analysis" => "quasi-static")])
        @test any(occursin("no physics", e) for e ∈ check_case(Case(lay, Settings(; options=rigid, run=quasi))).errors)
        @test any(occursin("nothing evolves", e)                            # thermal alone: no static stage
                  for e ∈ check_case(Case(lay, Settings(; options=merge(rigid, Dict("thermal" => Dict("status" => "on")))))).errors)
    end

    @testset "consolidation: Terzaghi, undrained then draining (hydro step 2)" begin
        H, q, n, k = 10.0, 1.0e4, 0.3, 1.0e-5                       # E = 10 MPa, ν = 0: M = E; incompressible fluid
        Kt, Gt = get_elastic_moduli(1.0e7, 0.0)
        M  = Kt + 4Gt / 3
        cv = k / (1000 * 9.81) * M
        series(ζ, T) = sum(2q / m * sin(m * ζ / H) * exp(-m^2 * T) for m ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        mesh = TriMesh(rectangle_triangles((1.0, H), (1, 10))...; element=T7Element())
        Bt = Body(mesh, VonMises{Float64,2}(Gt, Kt, 0.0, 1e12, 1e12), 2000.0; fixed=x -> SVector(x[1] < 1e-9 || x[1] > 1 - 1e-9, x[2] < 1e-9))
        F  = [x[2] > H - 1e-9 ? SVector(0.0, -q * (i ≤ Bt.mesh.nv ? 1 / 6 : 4 / 6)) : SVector(0.0, 0.0)
              for (i, x) ∈ enumerate(Bt.mesh.x)]                     # q on the top edge, consistent nodal forces
        d  = Darcy(Bt.mesh; n, k, Kw=Inf, drained=x -> x[2] > H - 1e-9)
        pw = zeros(Bt.mesh.nv)
        z  = getindex.(Bt.mesh.x[1:Bt.mesh.nv], 2)
        @test_throws ArgumentError consolidate!(Body(TriMesh(rectangle_triangles((1.0, H), (1, 2))...; element=T6Element()),
                                                     vm, 2000.0), d; t_end=1.0, Δt=1.0)
        consolidate!(Bt, d; t_end=1e-4 * H^2 / cv, Δt=1e-4 * H^2 / cv, force=F)
        pw = Bt.pw
        @test isapprox(pw[argmin(z)], q; rtol=1e-3)                   # undrained: the water takes the load (B = 1)
        consolidate!(Bt, d; t_end=0.2 * H^2 / cv, Δt=0.02 * H^2 / cv, force=F)
        @test maximum(abs.(pw .- series.(H .- z, 0.2 + 1e-4))) < 0.02q   # coarse in space and time; ~0.15% at 20 elements, ΔT = 0.002
    end

    @testset "dynamic consolidation: Liu et al. (2024) §4.1 (hydro step 4)" begin
        E, ν, n, q = 1.0e7, 0.2, 0.35, 1.0e3                         # dump/hydro/liu_dynamic.jl, to 0.1 s
        Kl, Gl = get_elastic_moduli(E, ν)
        Bl = Body(TriMesh(rectangle_triangles((2.0, 10.0), (2, 10))...; element=T7Element()),
                  VonMises{Float64,2}(Gl, Kl, 0.0, 1e12, 1e12), (1 - n) * 2540 + n * 1000;
                  fixed=x -> SVector(x[1] < 1e-9 || x[1] > 2 - 1e-9 || x[2] < 1e-9, x[2] < 1e-9))
        top = [x[2] > 10 - 1e-9 for x ∈ Bl.mesh.x]
        F  = [top[i] ? SVector(0.0, -q * (i ≤ Bl.mesh.nv ? (Bl.mesh.x[i][1] ∈ (0.0, 2.0) ? 1 / 6 : 2 / 6) : 4 / 6)) : SVector(0.0, 0.0)
              for i ∈ eachindex(Bl.mesh.x)]                          # consistent forces, two top edges
        d  = Darcy(Bl.mesh; n, k=1.0e-2, Kw=2.2e9, drained=x -> x[2] > 10 - 1e-9)
        iA = argmin([norm(x - SVector(1.0, 10.0)) for x ∈ Bl.mesh.x[1:Bl.mesh.nv]])
        f1(t) = t ≤ 0.02 ? t / 0.02 : 1 + 0.25 * sin(20π * (t - 0.02))
        consolidate!(Bl, d; t_end=0.1, Δt=0.002, force=F, load=f1, dynamic=true)
        @test isapprox(1e3 * Bl.u[iA][2], -0.098; rtol=0.03)          # their Fig 4a at 0.1 s (PFEMlasm: −0.0983 mm)
    end

    @testset "saturated cases (hydro step 3): tractions, drained groups, remeshing, the Terzaghi case" begin
        cases = joinpath(@__DIR__, "case")
        tz = load_case(joinpath(cases, "terzaghi", "terzaghi_case.toml"))
        @test isempty(check_case(tz).errors)
        Bz = case_body(tz)
        Fz = node_force(Bz)                                        # a traction: consistent forces, the resultant t·width
        @test sum(Fz) ≈ SVector(0.0, -1.0e4) && all(n -> iszero(Fz[n]) || Bz.mesh.x[n][2] ≈ 10.0, eachindex(Fz))
        @test Bz.ρ₀[1] ≈ 0.7 * 2650 + 0.3 * 1000                    # the mixture's density, rho0 the grains'
        bad = deepcopy(tz); bad.settings.options["mesh"]["element"] = "T6"
        @test any(occursin("P2+ element", e) for e ∈ check_case(bad).errors)
        mp = mesh_preview(tz)                                       # the Boundaries page: the top drained and loaded
        bp = boundary_preview(tz, mp)
        top = [v[2] > 10 - 1e-9 for v ∈ mp.vertices]
        @test all(k -> ("drained" ∈ bp.kinds[k]) == top[k] && ("traction" ∈ bp.kinds[k]) == top[k], eachindex(top))
        @test [f["key"] for f ∈ get_catalog()["options"] if get(f, "page", "options") == "boundaries"] == ["hydraulic.drained"]
        @test PFEMlasm.physics_combinations() == [["hydraulic"], ["hydraulic", "mechanical"], ["hydraulic", "thermal"], ["mechanical"], ["mechanical", "thermal"], ["thermal"]]
        bad = deepcopy(tz); bad.settings.options["hydro"] = pop!(bad.settings.options, "hydraulic")   # the old key: refused
        @test any(occursin("options.hydro is now options.hydraulic", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); bad.settings.run["stage"][1]["analysis"] = "static"      # load steps with pore water: not yet
        @test any(occursin("static analysis of a HM problem", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); pushfirst!(bad.settings.run["stage"], Dict{String,Any}("analysis" => "dynamic"))
        @test any(occursin("first stage", e) for e ∈ check_case(bad).errors)          # a consolidation starts from rest
        bad = deepcopy(tz); bad.settings.options["thermal"] = Dict{String,Any}("status" => "on")   # no THM coupling yet
        @test any(occursin("THM problem", e) && occursin("not yet", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); bad.settings.run["analysis"] = "consolidation"           # the old form: refused, not ignored
        @test any(occursin("run.analysis", e) for e ∈ check_case(bad).errors)
        Bd = Body(TriMesh(rectangle_triangles((1.0, 10.0), (1, 4))...; element=T7Element()), vm, 1000.0;   # a dry
                  fixed=x -> SVector(false, x[2] < 1e-9), groups=(; member=zeros(UInt64, 10), held=[SVector(true, true)]))
        @test Bd.pw == zeros(Bd.mesh.nv)
        dz = deepcopy(tz)                                           # a drained group: no member, the sides untouched
        push!(dz.layout.groups, Zone("drain", Block([-0.1, -0.1], [1.1, 0.1])))
        dz.settings.groups["drain"] = "drained"
        Bg, gz = case_body(dz), case_groups(dz, Bz.mesh.x[1:Bz.mesh.nv], Bz.mesh.e2n[1:3, :])
        @test Bg.fixed == Bz.fixed && all(m -> m >> (length(gz.held) - 1) & 1 == 0, gz.member)
        fl = case_fluid(dz)(Bg)
        @test all(i -> fl.drained[i] == (Bg.mesh.x[i][2] > 10 - 1e-9 || Bg.mesh.x[i][2] < 1e-9), 1:Bg.mesh.nv)
        Br = case_body(tz)                                          # the remesh keeps each particle's pore pressure
        Br.pw .= [1.0e3 * x[2] for x ∈ Br.mesh.x[1:Br.mesh.nv]]
        remesh!(Br; smooth=0.0)
        @test maximum(abs(Br.pw[i] - 1.0e3 * Br.mesh.x[i][2]) for i ∈ 1:Br.mesh.nv) < 1e-9
        tz.settings.run["stage"][1]["t_end"], tz.settings.run["stage"][1]["dt"] = 982.0, 98.2   # T = 0.1 in 10 steps, against the series
        tz.settings.options["plot"]["status"] = "off"
        Bt, r = run_case(tz)
        its = only(r)
        cv = 1.0e-5 / 9810 / (0.3 / 2.2e9 + 1 / 1.0e7)
        p0 = 1.0e4 * 1.0e-7 / (0.3 / 2.2e9 + 1.0e-7)
        se(ζ) = sum(2p0 / m * sin(m * ζ / 10) * exp(-m^2 * 982 * cv / 100) for m ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        Z  = [Bt.mesh.x[i][2] - Bt.u[i][2] for i ∈ 1:Bt.mesh.nv]
        @test length(its) == 10 && maximum(abs.(Bt.pw .- se.(10 .- Z))) < 0.02 * 1.0e4   # ΔT = 0.01 (backward Euler)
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

    @testset "cases: mesh, body, checks and the Mesh page (without Qt)" begin
        c = block_case(h=1.0)
        xv, tri, zone = case_mesh(c)
        geo = Geometry(TriMesh(xv, tri))
        @test sum(geo.dΩ) ≈ 64.0                                            # the block's area, 8 × 8 m
        @test all(==(1), zone) && min_angle(TriMesh(xv, tri)) ≥ 25.0 - 1e-9
        B = case_body(c)                                                    # rollers: left fixes x, bottom fixes z
        x = B.mesh.x
        @test all(B.fixed[i][1] == (x[i][1] < 1e-9) && B.fixed[i][2] == (x[i][2] < 1e-9) for i ∈ eachindex(x))
        @test B.mesh.element isa T7Element && B.cmp[1] isa VonMises && B.cmp[1].Gc ≈ get_elastic_moduli(1.0e6, 0.3)[2]
        @test isempty(check_case(c).errors)
        bad = Case(c.layout, Settings(; zones=c.settings.zones, sides=c.settings.sides,
                                        options=Dict("mesh" => Dict("element" => "T6"), "solver" => Dict("formulation" => "mixed"))))
        @test length(check_case(bad).errors) == 1                          # mixed needs a P2+ element
        PD = P.PFEMDraw                                                     # the window's Mesh page, as a user drives it
        e  = PD.Editor(c; pages=[PD.LayoutPage(), PD.PhysicsPage(), PD.MeshPage(), PD.OptionsPage(), PD.CreatePage()],
                       catalog=get_catalog(), check=check_case, mesh=mesh_preview,
                       element=element_preview)
        PD.set_page!(e, :mesh)
        d = PD.page_json(PD.MeshPage(), e)
        @test d.error == "" && length(d.element.nodes) == 7 && length(d.element.points) == 7
        @test length(d.element.pressure) == 3 && !d.element.mixed                                   # T7's pressure, unused (faded)
        PD.set_option!(e.values, "mesh.element", findfirst(==("T7straight"), collect(string.(keys(get_elements())))))
        PD.page_calls(PD.MeshPage()).set_formulation                       # (registered for QML) mixed: its pressure used
        PD.set_option!(e.values, "solver.formulation", 2); PD.type_option!(e.values, "solver.gamma", "30")
        d = PD.page_json(PD.MeshPage(), e)
        @test d.formulation.mixed && d.formulation.gamma == "30.0" && d.formulation.names == ["displacement", "mixed"]
        @test all(r -> r.key ∉ PD.mesh_page_options(), [r for g ∈ PD.page_json(PD.OptionsPage(), e).groups for r ∈ g.rows])   # the Mesh page's
        @test length(d.element.points) == 6 && length(d.element.pressure) == 3 && d.element.mixed
        @test d.choices == [P.element_label(get_elements()[k]) for k ∈ (:T7, :T7straight)]           # mixed: those with a pressure
        PD.set_formulation!(e, 1)                                                                  # displacement: all offered
        @test length(PD.page_json(PD.MeshPage(), e).choices) == length(get_elements())
        PD.set_option!(e.values, "mesh.element", findfirst(==("T6"), collect(string.(keys(get_elements())))))
        @test isempty(P.element_preview(PD.current_case(e)).pressure)                              # T6 has none
        PD.set_formulation!(e, 2)                                                                  # mixed: T6 becomes T7
        @test PD.current(e.values, "mesh.element") == "T7" && occursin("T6", e.status[])
        PD.set_option!(e.values, "mesh.element", findfirst(==("T7straight"), collect(string.(keys(get_elements())))))
        @test P.case_element(PD.current_case(e)) isa T7StraightElement
        @test d.state == "none" && isnothing(PD.page_background(PD.MeshPage(), e, PD.transform(e, 800.0, 600.0)))   # meshed on request only
        PD.page_calls(PD.MeshPage()).generate_mesh                          # (registered for QML)
        PD.start_mesh!(e)                                                  # the window's: on another thread when there is one
        while !isnothing(e.job)
            @test PD.page_json(PD.MeshPage(), e).job.running
            sleep(0.05); PD.poll_mesh!(e)
        end
        @test PD.page_json(PD.MeshPage(), e).state == "ready" && !PD.page_json(PD.MeshPage(), e).job.running
        PD.generate_mesh!(e); @test PD.page_json(PD.MeshPage(), e).state == "ready"
        Bd = case_body(PD.current_case(e))                                # the degrees of freedom reported: the body's
        @test occursin("$(2length(Bd.mesh.x)) displacement degrees of freedom ($(2length(Bd.mesh.x) - sum(count, Bd.fixed)) free)",
                       join(P.mesh_preview(PD.current_case(e)).info, "\n"))
        bg = PD.page_background(PD.MeshPage(), e, PD.transform(e, 800.0, 600.0))
        @test length(bg.vertices) == 2length(xv) && length(bg.bubble) == 2size(tri, 2)
        @test occursin("\"mesh\":{", PD.background_json(e, 800.0, 600.0))
        d = PD.page_json(PD.MeshPage(), e)                                  # each zone's number of elements, set there
        @test length(d.zones) == 1 && d.zones[1].value == "128"
        PD.page_calls(PD.MeshPage()).set_elements                           # (registered for QML)
        PD.set_prop!(e.values, e.geometry.regions[1].id, "mesh.elements", "300")
        @test PD.page_json(PD.MeshPage(), e).state == "stale" && isnothing(PD.page_background(PD.MeshPage(), e, PD.transform(e, 800.0, 600.0)))
        n = size(case_mesh(PD.current_case(e))[2], 2)
        @test 0.9 * 300 ≤ n ≤ 1.15 * 300
        @test all(f -> !startswith(f.key, "mesh."), [PD.field(e.values.catalog.zone, r.key) for r ∈ PD.page_json(PD.PhysicsPage(), e).props])
        # sized by one element size h instead: every zone's count from its area, the typed counts kept for going back
        calls = PD.page_calls(PD.MeshPage()); calls.set_sizing; calls.set_size        # (registered for QML)
        PD.set_option!(e.values, "mesh.sizing", 2); PD.type_option!(e.values, "mesh.h", "0.5")
        d = PD.page_json(PD.MeshPage(), e)
        @test d.sizing.uniform && d.sizing.h == "0.5" && d.zones[1].derived == "≈ 512 elements"   # 2 · 64 m² / 0.5²
        zs = P.zone_sizes(PD.current_case(e))
        @test zs.N ≈ [512.0] && zs.h ≈ [0.5]
        @test all(r -> r.key ∉ ("mesh.sizing", "mesh.h"), [r for g ∈ PD.page_json(PD.OptionsPage(), e).groups for r ∈ g.rows])   # the Mesh page's
        PD.set_option!(e.values, "mesh.sizing", 1)
        @test !PD.page_json(PD.MeshPage(), e).sizing.uniform && P.zone_sizes(PD.current_case(e)).N ≈ [300.0]
        # two zones meshed at different sizes keep them through a remesh (each particle's spacing)
        two = Case(Layout(; L=[8.0, 4.0], nel=[8, 4], ni=1, zones=[Zone("coarse", Block([0.0, 0.0], [4.0, 4.0])),
                                                                     Zone("fine", Block([4.0, 0.0], [8.0, 4.0]))]),
                   Settings(; zones=Dict("coarse" => Dict("mesh.elements" => 32), "fine" => Dict("mesh.elements" => 200)),
                              sides=Dict("bottom" => "fixed")))
        xv, tri, zone, sp = case_mesh(two)
        @test 0.85 * 32 ≤ count(==(1), zone) ≤ 1.15 * 32 && 0.9 * 200 ≤ count(==(2), zone) ≤ 1.15 * 200
        Bt = case_body(two)
        remesh!(Bt; smooth=0.0)
        right = count(x -> x[1] > 4.0 + 1e-9, Bt.mesh.x[1:Bt.mesh.nv])
        @test right > 3 * count(x -> x[1] < 4.0 - 1e-9, Bt.mesh.x[1:Bt.mesh.nv])   # the fine zone keeps more particles
        # a circle centred on the base, drawn over the block (which it cuts): its point at sin(π) lay 4e-16 m above the
        # base, and the refinement never ended (the window froze)
        click!(e, x, z) = (PD.move!(e, x, z); PD.press!(e, x, z); PD.release!(e))
        e = PD.Editor(block_case(); pages=[PD.LayoutPage(), PD.MeshPage()], catalog=get_catalog(), check=check_case, mesh=mesh_preview,
                       element=element_preview)
        PD.new_zone!(e.geometry, :circle); click!(e, 6.0, 0.0); click!(e, 9.0, 0.0)
        xv, tri, zone = case_mesh(PD.current_case(e))
        @test all(x -> x[2] ≥ 0, xv) && count(==(2), zone) > 100
        # ElastoPlasm's slump as a case: two zones, rollers on three sides, ElastoPlasm's solid density
        sl = slump_case(; h=2.0)
        xv, tri, zone = case_mesh(sl)
        Bl = case_body(sl)
        @test sort(unique(zone)) == [1, 2] && all(==(2430.0), Bl.ρ₀)
        @test all(i -> Bl.fixed[i][2] == (Bl.mesh.x[i][2] < 1e-9), eachindex(Bl.mesh.x))
    end

    @testset "case files (test/case): the slump, Coombs' column by its sides and by groups" begin
        cases = joinpath(@__DIR__, "case")
        sl = load_case(joinpath(cases, "slump", "slump_case.toml"))
        Bs = case_body(sl)
        x  = Bs.mesh.x
        @test [z.name for z ∈ sl.layout.zones] == ["slope", "base"] && case_option(sl, "material.behaviour") == "plastic" && case_option(sl, "material.model") == "DP"
        st = case_stages(sl)                                         # plastic, no static equilibrium: loaded elastic, then flowing
        @test st == slump_case().settings.run["stage"] && [stage_option(sl, x, "analysis") for x ∈ st] == ["static", "dynamic"]
        @test stage_option(sl, st[1], "elastic") && stage_option(sl, st[2], "t_end") == 5.0 && stage_option(sl, st[2], "dt") == 0.05
        @test sl.settings.options == slump_case().settings.options                    # the file is slump_case()'s
        @test all(i -> Bs.fixed[i] == SVector(x[i][1] < 1e-9 || x[i][1] > sl.layout.L[1] - 1e-9, x[i][2] < 1e-9), eachindex(x))
        # Coombs' column (2018 §4.1) from its files: the error of Eq 44 (measured 1.74e-6, 128 T6), and the same held nodes
        # and stresses, bit for bit, whether its sides or three roller groups hold it
        function column(file)
            c   = load_case(joinpath(cases, "column", file))
            B   = case_body(c)
            geo = Geometry(B.mesh)
            Z, V = vec(getindex.(geo.xq, 2)), vec(geo.dΩ)
            load!(B; G=case_option(c, "G"), lstps=Int(stage_option(c, only(case_stages(c)), "lstps")), verbose=false)
            σzz = [get_tensor(B.τ[i], Val(2))[2, 2] / B.J[i] for i ∈ eachindex(B.τ)]
            ρg, l0 = case_option(c, "G") * 80.0, c.layout.L[2]
            return B, sum(abs.(σzz .+ ρg .* (l0 .- Z)) .* V) / (ρg * l0 * prod(c.layout.L))
        end
        (B1, e1), (B2, e2) = column("column_case.toml"), column("column_groups_case.toml")
        @test e1 < 2.5e-6 && B1.fixed == B2.fixed && B1.τ == B2.τ && e1 == e2
        # Duretz et al.'s Test 1 (2018) from its file: pure shear by four displacement groups, each side's normal
        # component held at its value, the other free; on a coarse mesh, elastic, in two steps: the sides reach their
        # values, and far from the inclusion the stress is the homogeneous pure shear's, √J₂ = 2Gε
        dz = load_case(joinpath(cases, "duretz", "duretz_case.toml"))
        @test dz.settings.groups == Dict(n => "displacement" for n ∈ ("left", "right", "bottom", "top"))
        dz.settings.zones["matrix"]["mesh.elements"], dz.settings.zones["inclusion"]["mesh.elements"] = 400.0, 40.0
        Bd = case_body(dz)
        Lx, Lz = dz.layout.L
        U, xd = node_shift(Bd), Bd.mesh.x
        side(x) = (x[1] < 1e-6, x[1] > Lx - 1e-6, x[2] < 1e-6, x[2] > Lz - 1e-6)
        @test all(n -> side(xd[n])[1] ? Bd.fixed[n][1] && U[n][1] == 3.5 : true, eachindex(xd))
        @test all(n -> side(xd[n])[4] ? Bd.fixed[n][2] && U[n][2] == 1.75 : true, eachindex(xd))
        @test all(n -> any(side(xd[n])) || Bd.fixed[n] == SVector(false, false), eachindex(xd))
        @test all(n -> side(xd[n])[1] && !side(xd[n])[3] && !side(xd[n])[4] ? !Bd.fixed[n][2] : true, eachindex(xd))   # free slip
        load!(Bd; G=0.0, lstps=2, verbose=false)
        @test all(n -> side(xd[n] - Bd.u[n])[2] ? isapprox(Bd.u[n][1], -3.5; atol=1e-9) : true, 1:Bd.mesh.nv)
        far = [i for i ∈ CartesianIndices(Bd.τ) if norm(Geometry(Bd.mesh).xq[i] - SVector(Lx / 2, Lz / 2)) > 1500]
        Gd  = Bd.cmp[first(far)].Gc
        @test maximum(i -> abs(get_τII(Bd.τ[i]) / Bd.J[i] / (2Gd * 1.75e-3) - 1), far) < 0.02
        # Coombs & Augarde's AMPLE cantilever (2020 §5.2) from its file: the end face a force group (a dead load shared by
        # its nodes, holding nothing), the root a roller side and a fixed node at mid-depth; under 1/100 of its load
        # (linear) on a coarse mesh, the tip deflects as a Timoshenko beam in plane strain: PL³/3EI + PL/κGA
        cb = load_case(joinpath(cases, "cantilever", "cantilever_case.toml"))
        cb.settings.zones["beam"]["mesh.elements"] = 80.0
        cb.settings.group_values["tip"]["fz"] = -1.0e3
        Bc = case_body(cb)
        xc, Fc = Bc.mesh.x, node_force(Bc)
        @test sum(Fc) ≈ SVector(0.0, -1.0e3) && all(n -> iszero(Fc[n]) || (xc[n][1] ≈ 10.0 && !any(Bc.fixed[n])), eachindex(xc))
        @test all(n -> xc[n][1] < 1e-9 ? Bc.fixed[n][1] && Bc.fixed[n][2] == (xc[n] == SVector(0.0, 10.5)) : !any(Bc.fixed[n]), eachindex(xc))
        tipc  = argmin([norm(x - SVector(10.0, 10.5)) for x ∈ xc])  # before the load: the mesh moves with it
        steps = Float64[]
        load!(Bc; G=0.0, lstps=1, verbose=false, after=(B, s) -> push!(steps, s.load))
        Ec, νc = 12.0e6 / (1 - 0.2^2), 0.2 / (1 - 0.2)                 # plane strain: E/(1−ν²), ν/(1−ν)
        δ = 1.0e3 * 10.0^3 / (3Ec / 12) + 1.0e3 * 10.0 / (5 / 6 * Ec / (2(1 + νc)))
        @test steps == [0.0, 1.0] && isapprox(-Bc.u[tipc][2], δ; rtol=0.03)
    end

    @testset "groups of nodes: they follow the particles" begin
        # an edge node is pinned where both its edge's vertices are
        xv, tri = rectangle_triangles((2.0, 2.0), (2, 2))
        at(xs, p) = findfirst(x -> norm(x - SVector(p...)) < 1e-12, xs)
        member = zeros(UInt64, length(xv))
        member[at(xv, (0.0, 2.0))] = member[at(xv, (1.0, 2.0))] = 1
        Bp = Body(TriMesh(xv, tri; element=T6Element()), vm, 1000.0; groups=(; member, held=[SVector(true, true)]))
        @test Bp.fixed[at(Bp.mesh.x, (0.5, 2.0))] == SVector(true, true)          # between two pinned particles
        @test Bp.fixed[at(Bp.mesh.x, (1.5, 2.0))] == SVector(false, false)        # beside a free one
        @test_throws ArgumentError Body(TriMesh(xv, tri), vm, 1000.0; groups=(; member=member[1:3], held=[SVector(true, true)]))
        # the elastic §4.3 block: its top centre particle fixed (a click), a roller along its free face (a box: nodes on a
        # vertical line, so x held) and a roller along part of its top (nodes on a horizontal line, so z held)
        c  = block_case(; h=1.0, plastic=false)
        l, s = c.layout, c.settings
        withgroups(groups, kinds) = Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups),
                                         Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides, options=s.options, run=s.run, groups=kinds))
        gc = withgroups([Zone("top", Spot([4.1, 8.2])), Zone("wall", Block([7.9, 4.9], [8.1, 8.1])), Zone("strip", Block([0.9, 7.9], [2.1, 8.1]))],
                        Dict("top" => "fixed", "wall" => "roller", "strip" => "roller"))
        B  = case_body(gc)
        xs = B.mesh.x[1:B.mesh.nv]
        it, ic, is = at(xs, (4.0, 8.0)), at(xs, (8.0, 8.0)), at(xs, (1.0, 8.0))
        wall = findall(x -> abs(x[1] - 8.0) < 1e-9 && 4.9 ≤ x[2] ≤ 8.1, xs)
        pv = vertex_pins(B)
        @test pv[it] == SVector(true, true) && pv[is] == SVector(false, true) && length(wall) ≥ 4
        @test all(k -> pv[k] == SVector(true, false), wall)
        n0 = count(any, pv)
        load!(B; G=10.0, lstps=2, verbose=false)
        @test B.u[it] == zero(B.u[it]) && B.u[ic][1] == 0 && B.u[ic][2] < 0 && B.u[is][2] == 0   # held; the rollers slide
        remesh!(B; smooth=0.2)                                                     # the pins follow the particles
        xs = B.mesh.x[1:B.mesh.nv]
        pv = vertex_pins(B)
        @test pv[at(xs, B.u[it] + SVector(4.0, 8.0))] == SVector(true, true) && count(any, pv) ≥ n0
        back = case_body(load_case(save_case(joinpath(mktempdir(), "g.toml"), gc)))   # the groups in the case file
        @test back.fixed == case_body(gc).fixed
        @test_throws r"roller needs at least two nodes" case_body(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "roller")))
        @test_throws ArgumentError case_body(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "slider")))
        # the window's checks refuse them too, without meshing
        @test any(e -> occursin("no direction", e), check_case(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "roller"))).errors)
        @test any(e -> occursin("slider", e), check_case(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "slider"))).errors)
        @test isempty(check_case(gc).errors)
        # a remesh that adds and drops particles inside groups: the top of a 4 × 1 strip, x = 0, 1, 2 fixed, x = 3, 4 a
        # roller (z held)
        function strip()
            xv, tri = rectangle_triangles((4.0, 1.0), (4, 1))
            member = zeros(UInt64, length(xv))
            foreach(x -> member[at(xv, (x, 1.0))] |= 1, 0:2)
            foreach(x -> member[at(xv, (x, 1.0))] |= 2, 3:4)
            return Body(TriMesh(xv, tri; element=T3Element()), vm, 1000.0; groups=(; member, held=[SVector(true, true), SVector(false, true)]))
        end
        Ba = strip()                                                               # stretched twice along x: every
        Ba.mesh.x .= [SVector(2x[1], x[2]) for x ∈ Ba.mesh.x]                      # horizontal edge is split
        remesh!(Ba; h=1.0, smooth=0.0)
        xs, pv = Ba.mesh.x[1:Ba.mesh.nv], vertex_pins(Ba)
        @test Ba.mesh.nv == 22
        @test [pv[at(xs, (x, 1.0))] for x ∈ 0:8] == [fill(SVector(true, true), 5); [SVector(false, false)]; fill(SVector(false, true), 3)]
        @test !any(k -> xs[k][2] < 1 && any(pv[k]), eachindex(xs))                # nothing below the top held
        Bd = strip()                                                               # x = 1 moved next to x = 2: one of
        Bd.mesh.x[at(Bd.mesh.x, (1.0, 1.0))] = SVector(1.95, 1.0)                  # them dropped, the edge left from 0
        remesh!(Bd; h=1.0, smooth=0.0)                                             # split again
        xs, pv = Bd.mesh.x[1:Bd.mesh.nv], vertex_pins(Bd)
        @test isnothing(at(xs, (1.95, 1.0))) && [pv[at(xs, (x, 1.0))] for x ∈ 0:4] == [fill(SVector(true, true), 3); fill(SVector(false, true), 2)]
        # a group replaces its nodes' sides: a free group frees part of a fixed base, a roller group lets it slide; groups
        # on one node add up (the corner in the wall's and the base's rollers)
        sides = Dict("left" => "roller", "bottom" => "fixed")
        withsides(groups, kinds) = Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups),
                                        Settings(; zones=s.zones, defaults=s.defaults, sides, options=s.options, run=s.run, groups=kinds))
        fc = withsides([Zone("slip", Block([4.9, -0.1], [6.1, 0.1])), Zone("gap", Block([2.9, -0.1], [4.1, 0.1])),   # the base's
                        Zone("base", Block([-0.1, -0.1], [2.1, 0.1])), Zone("wall", Block([-0.1, -0.1], [0.1, 2.1]))],  # nodes: x = 0,
                                                                                                                      # 2, 3, … 8
                       Dict("slip" => "roller", "gap" => "free", "base" => "roller", "wall" => "roller"))
        Bf = case_body(fc)
        xs = Bf.mesh.x[1:Bf.mesh.nv]
        h(p) = Bf.fixed[at(xs, p)]
        @test h((3.0, 0.0)) == h((4.0, 0.0)) == SVector(false, false)                      # freed
        @test h((5.0, 0.0)) == h((2.0, 0.0)) == SVector(false, true) && h((7.0, 0.0)) == SVector(true, true)   # sliding; the side's
        @test h((0.0, 0.0)) == SVector(true, true) && h((0.0, 1.0)) == SVector(true, false)   # both rollers; the wall's
        mp = mesh_preview(fc)                                                               # what the window draws
        @test boundary_preview(fc, mp).held == [(h[1], h[2]) for h ∈ Bf.fixed[1:Bf.mesh.nv]]
        @test_throws ArgumentError boundary_preview(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "roller")), mp)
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
        for (τtr, ptr) ∈ ((3.0e6, 1.0e6), (1.0e6, -2.0e6), (2.0e5, -9.0e5), (0.0, -1.0e6), (5.0e6, -3.0e6))
            r = capped_return(τtr, ptr, Gp, Kp, g)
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
        for s ∈ 1:10
            τ = KirchhoffStress(τ.p - Kp * 7.0e-15 * 2yr, τ.dev)
            _, τ, = capped_drucker_prager(τ, P._elastic_strain(τ, m), MVector(0.0, 0.0), m)
        end
        @test τ.p ≈ -5.0e5 && get_τII(τ) == 0
        # a body: the block, capped, under its weight; every point on or inside the surface
        c = block_case(; h=2.0)
        c.settings.options["material"]["model"] = "DPC"
        B = case_body(c)
        @test B.cmp[1] isa CappedDruckerPrager && B.cmp[1].pT == -1.0e4
        load!(B; G=10.0, lstps=10, plastic=true, verbose=false)
        F = [first(cap_yield(cap_geometry(B.cmp[q].ϕ₀, B.cmp[q].ψ₀, B.cmp[q].c₀, B.cmp[q].pT), get_τII(B.τ[q]), B.τ[q].p)) for q ∈ eachindex(B.τ)]
        @test maximum(F) < 1e-6 * 2.0e4 && maximum(B.ϵp) > 0
    end

    @testset "load!: a load it cannot reach stops with a clear message" begin
        Bn = case_body(block_case(; h=2.0))
        err = try load!(Bn; G=10.0, lstps=2, itmax=5, split=2, verbose=false); nothing catch e; e end
        @test err isa ErrorException && occursin("no static equilibrium found beyond g = 0.0", err.msg) &&
              occursin("dynamic", err.msg)
    end
    @testset "run_case: stages, each from the state the previous one left" begin
        c = block_case(; h=2.0, element="T3", plastic=false)
        l, s = c.layout, c.settings
        stage(a; kw...) = Dict{String,Any}("analysis" => a, (String(k) => v for (k, v) ∈ kw)...)
        three = merge(s.run, Dict("stage" => [stage("static"; lstps=2), stage("dynamic"; t_end=0.1, dt=0.05),
                                              stage("quasi-static"; t_end=0.1, dt=0.05)]))
        dc = Case(l, Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides,
                                options=merge(s.options, Dict("plot" => Dict("status" => "off"))), run=three))
        B, r = run_case(dc)
        @test length(r) == 3 && length(r[1]) == 2 && r[2].t[end] ≈ 0.1 && all(isfinite, r[2].kinetic)
        @test r[3].t[1] ≈ 0.1 && r[3].t[end] ≈ 0.2 && all(iszero, r[3].kinetic)    # time runs on; no inertia: at rest
        Bm = case_body(dc)                                   # a moving body (audit F5.1): a step without inertia sets
        Bm.v .= [SVector(1.0, 0.0) .* .!Bm.fixed[n] for n ∈ eachindex(Bm.v)]   # its own velocity, keeping none of these
        u0 = copy(Bm.u)
        @test relax!(Bm, SVector(0.0, -10.0); Δt=0.5)[2]                  # accepted
        @test maximum(norm.(Bm.v .- (Bm.u .- u0) ./ 0.5)) < 1e-12           # in time: Δu/Δt
        Bm.v .= [SVector(1.0, 0.0) .* .!Bm.fixed[n] for n ∈ eachindex(Bm.v)]
        relax!(Bm, SVector(0.0, -10.0))
        @test all(iszero, Bm.v)                              # a load step: at rest
        run = merge(s.run, Dict("stage" => [stage("static"; lstps=2)]))
        sc = Case(l, Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides, options=dc.settings.options, run))
        Bs, rs = run_case(sc)
        @test only(rs) isa AbstractVector && length(only(rs)) == 2
        # recorded: the frames only, no video (what is shown is chosen after the run, video_window); the case asks
        # only what must be decided before it
        @test [f["key"] for f ∈ get_catalog()["options"] if startswith(f["key"], "plot.")] == ["plot.status", "plot.every"]
        rc = Case(l, Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides, options=s.options, run))
        dir = mktempdir()
        cd(() -> run_case(rc), dir)
        @test readdir(joinpath(dir, "run")) == ["frames.jld2"] && length(load_frames(joinpath(dir, "run", "frames.jld2"))) == 3
    end

    @testset "the greeting: the slump from its case to its video" begin
        io = IOBuffer(); welcome_log(; io); w = String(take!(io))
        @test all(occursin(w), ("draw_case(slump_case())", "run_case(case)", "using GLMakie", "video_window("))
        @test findfirst("draw_case", w)[1] < findfirst("using GLMakie", w)[1]                 # in the procedure's order
    end

    @testset "a run recorded: frames for a video" begin
        c   = block_case(; h=2.0, element="T3", plastic=false)
        B   = case_body(c)
        f   = joinpath(mktempdir(), "rec", "frames.jld2")
        rec = record_frames(f; every=0.1, t_end=0.3)
        load!(B; G=10.0, lstps=2, after=rec, verbose=false)
        run!(B; t_end=0.3, Δt=0.05, G=10.0, after=rec)
        F = load_frames(f)
        @test [x.step for x ∈ F[1:3]] == [0, 1, 2] && F[3].g ≈ 10.0 && isnan(F[3].t)       # the load steps
        @test [round(x.t; digits=6) for x ∈ F[4:end]] == [0.1, 0.2, 0.3]                     # every 0.1 s, the start once
        @test quadrature_field(F[end], :p) == quadrature_field(B, :p) && F[end].mesh.x == B.mesh.x   # the last: the body's
        @test size(recover(F[end], quadrature_field(F[end], :ϵp))) == (6, size(B.mesh.e2n, 2))
    end

    @testset "implicit dynamics: mass, static limit, free fall, rigid motion, remesh" begin
        xv, tri = rectangle_triangles((1.0, 2.0), (2, 4))
        for el ∈ (T3Element(), T6Element(), T6StraightElement(), T7Element(), T7StraightElement())   # consistent mass
            Bm  = Body(TriMesh(xv, tri; element=el), vm, 1000.0)
            geo = Geometry(Bm.mesh)
            Ms  = [P.element_mass(Bm, geo, e) for e ∈ axes(Bm.mesh.e2n, 2)]
            @test sum(sum, Ms) ≈ 2000.0 && all(M -> M ≈ M', Ms)
        end
        # T6straight's exact mass equals T6's 6-point (degree 4, exact) one on the same straight mesh
        B6, B6s = (Body(TriMesh(xv, tri; element=el), vm, 1000.0) for el ∈ (T6Element(), T6StraightElement()))
        g6, g6s = Geometry(B6.mesh), Geometry(B6s.mesh)
        @test all(P.element_mass(B6, g6, e) ≈ P.element_mass(B6s, g6s, e) for e ∈ axes(B6.mesh.e2n, 2))
        # Δt → ∞ with backward Euler: the static step
        Bs = Body(TriMesh(xv, tri), vm, 1000.0; fixed=roll(1.0)); Bd = deepcopy(Bs)
        relax!(Bs, SVector(0.0, -10.0)); step!(Bd, SVector(0.0, -10.0), 1.0e6; θ₁=1, θ₂=1)
        @test maximum(norm.(Bs.u .- Bd.u)) < 1e-9 * maximum(norm, Bs.u)
        # free fall, average acceleration: exact for a constant acceleration (u = ½gt², v = gt), no stress
        Bf = Body(TriMesh(xv, tri), vm, 1000.0)
        for _ ∈ 1:4
            step!(Bf, SVector(0.0, -10.0), 0.05)
        end
        @test all(u -> isapprox(u, SVector(0.0, -0.5 * 10 * 0.2^2); rtol=1e-6), Bf.u)
        @test all(v -> isapprox(v, SVector(0.0, -2.0); rtol=1e-6), Bf.v)
        @test maximum(τ -> abs(τ.p), Bf.τ) < 1e-3
        # a rigid translation without gravity keeps its velocity
        Bt = Body(TriMesh(xv, tri), vm, 1000.0); fill!(Bt.v, SVector(1.0, 0.5))
        out = run!(Bt; t_end=0.3, Δt=0.1, G=0.0, adaptive=false)
        @test all(u -> isapprox(u, SVector(0.3, 0.15); rtol=1e-6), Bt.u) && out.t[end] ≈ 0.3
        @test out.kinetic[end] ≈ 0.5 * 2000.0 * 1.25 rtol = 1e-6
        # the strain limit does not limit a rigid motion, the displacement limit does
        nsteps = map((:strain, :displacement)) do limit           # 0.1 m per step, elements 0.5 m: β = 0.1 halves Δt
            Bl = Body(TriMesh(xv, tri), vm, 1000.0); fill!(Bl.v, SVector(1.0, 0.0))
            length(run!(Bl; t_end=0.3, Δt=0.1, G=0.0, limit).Δt)
        end
        @test nsteps == (3, 6)
        @test P.strain_increment(Geometry(Bt.mesh), Bt.mesh.e2n, fill(SVector(1.0, 2.0), length(Bt.mesh.x))) < 1e-12
        # the predictor changes the iteration's start, not the step's solution
        Bp = Body(TriMesh(xv, tri), vm, 1000.0; fixed=roll(1.0)); Bp.v .= [SVector(0.0, -1.0) .* .!f for f ∈ Bp.fixed]
        Bq = deepcopy(Bp)
        step!(Bp, SVector(0.0, -10.0), 0.02; predict=true); step!(Bq, SVector(0.0, -10.0), 0.02; predict=false)
        @test maximum(norm.(Bp.u .- Bq.u)) < 1e-7 * maximum(norm, Bp.u)
        # a remesh carries a rigid motion's velocity exactly (a linear field), translation and rotation
        for el ∈ (T7Element(), T7StraightElement())
            xr, tr = rectangle_triangles((2.0, 2.0), (4, 4))
            xr[13] += SVector(0.2, 0.0)                         # a vertex off the grid: Delaunay changes the mesh
            Br = Body(TriMesh(xr, tr; element=el), vm, 1000.0; spacing=fill(0.5, length(xr)))
            rigid(x) = SVector(0.3, -0.1) + 0.7 * SVector(-(x[2] - 1.0), x[1] - 1.0)
            Br.v .= rigid.(Br.mesh.x)
            remesh!(Br; smooth=0.0)
            @test maximum(norm.(Br.v .- rigid.(Br.mesh.x))) < 1e-12
        end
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
        K, G = get_elastic_moduli(E, ν)
        mesh = TriMesh(rectangle_triangles((0.1, 1.0), (2, 5))...; element=T7Element())
        B = Body(mesh, VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), (1 - n0) * ρs + n0 * ρw;
                 fixed=x -> SVector(x[1] < 1e-9 || x[1] > 0.1 - 1e-9 || x[2] < 1e-9, x[2] < 1e-9))
        nv = B.mesh.nv
        fluid(dr) = B -> (d = Darcy(B.mesh; n=n0, k, retention=m); d.drained .= dr; d)
        consolidate!(B, fluid(trues(nv)); t_end=1.0, Δt=1.0, G=9.81)
        @test maximum(abs, B.pw) == 0
        mass = body_mass(B)
        consolidate!(B, fluid([x[2] < 1e-9 for x ∈ B.mesh.x[1:nv]]); t_end=600.0, Δt=120.0, G=9.81)
        top = argmax(i -> B.mesh.x[i][2], 1:nv)
        @test -6e3 < B.pw[top] < -2e3                        # the 1D reference: −4.2 kPa at 5 min, −5.3 at 10
        @test saturation(m, B.pw[top]) < 1 && B.u[top][2] < 0
        @test body_mass(B) < mass
    end

    @testset "thermo-hydraulic: heat carried by the water through freezing soil (thermo_flow!)" begin
        L, n, Cs, κs, K = 1.0, 0.37, 2650 * 835.0, 9.0, 7.11e-4
        m  = TriMesh(rectangle_triangles((L, 0.05), (40, 1))...; element=T3Element())
        th = Thermal(m; n, Cs, κs, cl=4200.0, held=x -> x[1] < 1e-9 ? 1.0 : x[1] > L - 1e-9 ? 0.0 : nothing)
        Ta, Tb = zeros(m.nv), zeros(m.nv)                      # no flow: the conduction alone, as heat!
        heat!(Ta, m, th; t_end=2e4, Δt=1e3)
        thermo_flow!(Tb, zeros(m.nv), m, th, Darcy(m; n, k=K, Kw=1e8); t_end=2e4, Δt=1e3)
        @test Ta == Tb
        p1 = 80.0                                             # uniform flow: pw linear, the steady advected profile (Pe ≈ 4.2)
        dd = Darcy(m; n, k=K, Kw=1e8, drained=x -> x[1] < 1e-9 || x[1] > L - 1e-9, held=x -> x[1] < 1e-9 ? p1 : 0.0)
        T, pw = zeros(m.nv), zeros(m.nv)
        thermo_flow!(T, pw, m, th, dd; t_end=1e12, Δt=1e12)
        x  = getindex.(m.x[1:m.nv], 1)
        Pe = 1000 * 4200.0 * K * p1 / (1000 * 9.81 * L) * L / ((1 - n) * κs + n * 0.6)
        @test maximum(abs.(pw .- p1 .* (1 .- x ./ L))) < 1e-6 * p1
        @test 4 < Pe < 4.5 && maximum(abs.(T .- (exp(Pe) .- exp.(Pe .* x ./ L)) ./ (exp(Pe) - 1))) < 2e-3   # Galerkin, Pe_h ≈ 0.05
        @test ice_conductivity(50.0, 0.37, 0.05) == 1e-6 && ice_conductivity(50.0, 0.37, 1.0) == 1.0 && ice_conductivity(0.0, 0.37, 0.05) == 1.0
    end

    @testset "validation cases: every file in test/case loads, checks, and the TH ones run" begin
        files = [joinpath(d, f) for d ∈ filter(isdir, readdir(joinpath(@__DIR__, "case"); join=true)) for f ∈ readdir(d) if endswith(f, ".toml")]
        @test length(files) ≥ 20
        for f ∈ files
            c = load_case(f)
            @test isempty(check_case(c).errors)
        end
        c = load_case(joinpath(@__DIR__, "case", "th2", "th2_case3_case.toml"))      # TH: two steps on a coarse mesh
        @test case_physics(c) == "TH" && "pressure" ∈ values(c.settings.groups)
        c.settings.options["mesh"]["h"] = 0.04                # cell Péclet ≈ 0.9: plain Galerkin overshoots a little
        c.settings.run["stage"][1]["t_end"], c.settings.run["stage"][1]["dt"] = 400.0, 200.0   # (5.25 °C at h = 0.1 m)
        B, r = run_case(c)
        left = [i for i ∈ 1:B.mesh.nv if B.mesh.x[i][1] < 1e-9]
        @test length(only(r)) == 2 && all(B.pw[left] .== 2648.7) && -5 ≤ minimum(B.T) < 0 && maximum(B.T) ≤ 5.05
        bp = boundary_preview(c, mesh_preview(c))                                     # the inlet drawn
        @test all(i -> "pressure" ∈ bp.kinds[i], [i for (i, v) ∈ enumerate(mesh_preview(c).vertices) if v[1] < 1e-9])
    end
end
