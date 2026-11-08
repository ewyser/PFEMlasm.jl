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
        geo = Geometry(mesh, ReferenceElement(QuadraticElement{2,7,Float64}))
        @test sum(geo.dΩ) ≈ 6.0
        @test maximum(m -> maximum(abs, sum(m, dims=1)), geo.∇N) < 1e-12       # Σₐ ∇Nₐ = 0
        X = [mesh.x[mesh.e2n[a, 5]] for a ∈ 1:7]                               # ∇ of x itself is I
        @test sum(X[a] * geo.∇N[3, 5][a, :]' for a ∈ 1:7) ≈ I
        @test min_angle(mesh) ≈ 45.0
    end

    @testset "patch test: a uniform strain is in equilibrium" begin
        xv, tri = rectangle_triangles((1.0, 1.0), (3, 3))
        B   = Body(TriMesh(xv, tri), vm, 1000.0)
        geo = Geometry(B.mesh, B.ref)
        H   = SMatrix{2,2}(1e-3, 2e-4, -1e-4, -5e-4)
        Δu  = [H * x for x ∈ B.mesh.x]
        r   = zeros(SVector{2,Float64}, length(Δu))
        P.residual!(r, B, geo, Δu, SVector(0.0, 0.0), copy(B.ϵ), copy(B.τ), copy(B.ϵp), copy(B.J))
        inner = [all(0.01 .< x .< 0.99) for x ∈ B.mesh.x]
        @test maximum(norm, r[inner]) < 1e-6 * K * 1e-3                       # interior nodes: no force
    end

    @testset "self-weight column, uniaxial strain: σzz = −ρ₀g(H − Z) exactly" begin
        W, H, ρ, g = 1.0, 8.0, 1000.0, 10.0
        xv, tri = rectangle_triangles((W, H), (1, 8))
        B   = Body(TriMesh(xv, tri), vm, ρ; fixed=roll(W))
        Z   = vec(getindex.(Geometry(B.mesh, B.ref).xq, 2))
        its = load!(B; G=g, lstps=1)
        σzz = [get_tensor(B.τ[i], Val(2))[2, 2] / B.J[i] for i ∈ eachindex(B.τ)]
        @test norm(σzz .+ ρ * g .* (H .- Z)) / norm(ρ * g .* (H .- Z)) < 2e-5   # 1.2e-5 measured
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
        # a mesh already Delaunay with unique diagonals: an equilateral patch keeps every element's state
        xe = [SVector(i + 0.5 * isodd(k), k * √3 / 2) for k ∈ 0:3 for i ∈ 0:3]
        Be = Body(TriMesh(xe, P.alpha_triangles(xe, 1.5, 1.0)), vm, 1000.0)
        Be.τ .= reshape([KirchhoffStress(1.0e3 * i, zero(SVector{6,Float64})) for i ∈ eachindex(Be.τ)], size(Be.τ))
        xq = Geometry(Be.mesh, Be.ref).xq
        p  = Dict(round.(xq[i], digits=9) => Be.τ[i].p for i ∈ eachindex(xq))
        remesh!(Be; h=1.0, smooth=0.0, rmin=0.0, lmax=10.0)
        xq = Geometry(Be.mesh, Be.ref).xq
        @test all(p[round.(xq[i], digits=9)] == Be.τ[i].p for i ∈ eachindex(xq))
    end
    @testset "field recovery and plot data" begin
        xv, tri = rectangle_triangles((4.0, 2.0), (4, 2))
        K, G    = get_elastic_moduli(1.0e6, 0.3)
        Bf      = Body(TriMesh(xv, tri), VonMises{Float64,2}(G, K, 0.0, 1e12, 1e12), 1000.0)
        f(x)    = 1 + 2x[1] - x[2] + 0.5x[1]^2 + x[1] * x[2] - 3x[2]^2   # quadratic: recovered exactly
        v       = f.(Geometry(Bf.mesh, Bf.ref).xq)
        for smooth ∈ (false, true)
            w6 = recover(Bf, v; smooth)
            @test maximum(abs(w6[k, e] - f(Bf.mesh.x[Bf.mesh.e2n[k, e]])) for k ∈ 1:6, e ∈ axes(w6, 2)) < 1e-10
        end
        pts, faces, c = field_triangles(Bf.mesh, recover(Bf, v))
        ne = size(Bf.mesh.e2n, 2)
        @test length(pts) == 6ne && size(faces) == (4ne, 3)
        @test all(P.cross2(pts[faces[j, 2]] - pts[faces[j, 1]], pts[faces[j, 3]] - pts[faces[j, 1]]) > 0 for j ∈ axes(faces, 1))
        @test_throws ArgumentError quadrature_field(Bf, :nope)
    end
    @testset "mixed T7/P1disc: column at ν = 0.4999, and P1 projection" begin
        Km, Gm = get_elastic_moduli(1.0e7, 0.4999)
        xv, tri = rectangle_triangles((1.0, 8.0), (1, 8))
        Bm = Body(TriMesh(xv, tri), VonMises{Float64,2}(Gm, Km, 0.0, 1e12, 1e12), 1000.0; fixed=roll(1.0))
        Z  = vec(getindex.(Geometry(Bm.mesh, Bm.ref).xq, 2))
        it, ok, outer = relax!(Bm, SVector(0.0, -10.0); mixed=true)
        σzz = [get_tensor(Bm.τ[i], Val(2))[2, 2] / Bm.J[i] for i ∈ eachindex(Bm.τ)]
        ex  = -1.0e4 .* (8.0 .- Z)
        @test ok && 1 < outer < 20
        @test norm(σzz .- ex) / norm(ex) < 1e-6
        geo = Geometry(Bm.mesh, Bm.ref)                      # a linear field projects onto itself
        lin = ntuple(q -> 2.0 + 3geo.xq[q, 5][1] - geo.xq[q, 5][2], Val(7))
        @test maximum(abs.(P.project_p1(geo, 5, lin) .- lin)) < 1e-12
    end
end
