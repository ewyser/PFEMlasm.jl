# Hydraulics: Darcy flow, consolidation (quasi-static, dynamic, unsaturated), saturated cases.

@testset "hydro" begin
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
        top = [Group(at_z(H), "drained")]
        pw = fill(p0, m.nv)
        darcy!(pw, m, Physics(; hydraulic=Hydraulic(; n, k, Kw, groups=top)); t_end=0.2H^2 / c, Δt=0.002H^2 / c, g=SVector(0.0, 0.0))
        z  = getindex.(m.x[1:m.nv], 2)
        @test maximum(abs.(pw .- series.(H .- z, 0.2))) < 2.0e-3 * p0       # measured 7.5e-4 (Δt's: first order)
        pd = copy(pw)
        pw = zeros(m.nv)                                                       # gravity, incompressible: hydrostatic
        darcy!(pw, m, Physics(; hydraulic=Hydraulic(; n, k, Kw=Inf, groups=top)); t_end=1.0, Δt=1.0)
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

    @testset "consolidation: Terzaghi, undrained then draining (hydro step 2)" begin
        H, q, n, k = 10.0, 1.0e4, 0.3, 1.0e-5                       # E = 10 MPa, ν = 0: M = E; incompressible fluid
        Kt, Gt = get_elastic_moduli(1.0e7, 0.0)
        M  = Kt + 4Gt / 3
        cv = k / (1000 * 9.81) * M
        series(ζ, T) = sum(2q / m * sin(m * ζ / H) * exp(-m^2 * T) for m ∈ (π * (2j + 1) / 2 for j ∈ 0:400))
        mesh = TriMesh(rectangle_triangles((1.0, H), (1, 10))...; element=T7Element())
        Bt = Body(mesh, VonMises{Float64,2}(Gt, Kt, 0.0, 1e12, 1e12), 2000.0; unknowns=(:u, :pw), fixed=Sides((1, Inf); left="roller", right="roller", bottom="roller"))
        F  = [x[2] > H - 1e-9 ? SVector(0.0, -q * (i ≤ Bt.mesh.nv ? 1 / 6 : 4 / 6)) : SVector(0.0, 0.0)
              for (i, x) ∈ enumerate(Bt.mesh.x)]                     # q on the top edge, consistent nodal forces
        d  = Physics(; hydraulic=Hydraulic(; n, k, Kw=Inf, groups=[Group(at_z(H), "drained")]))
        pw = zeros(Bt.mesh.nv)
        z  = getindex.(Bt.mesh.x[1:Bt.mesh.nv], 2)
        @test_throws ArgumentError consolidate!(Body(TriMesh(rectangle_triangles((1.0, H), (1, 2))...; element=T6Element()),
                                                     vm, 2000.0), d; t_end=1.0, Δt=1.0)
        consolidate!(Bt, d; t_end=1e-4 * H^2 / cv, Δt=1e-4 * H^2 / cv, force=F)
        pw = Bt.pw
        @test isapprox(pw[argmin(z)], q; rtol=1e-3)                   # undrained: the water takes the load (B = 1)
        pu = copy(pw)
        consolidate!(Bt, d; t_end=0.2 * H^2 / cv, Δt=0.02 * H^2 / cv, force=F)
        @test maximum(abs.(pw .- series.(H .- z, 0.2 + 1e-4))) < 0.02q   # coarse in space and time; ~0.15% at 20 elements, ΔT = 0.002
        test_figure("terzaghi", "Terzaghi's consolidation (T7, 10 elements, ΔT = 0.02): undrained loading, the water takes " *
                                "the load q; then at T = 0.2 against the series (within 2 % of q on this coarse mesh).") do
            fig = Figure(size=(560, 440))
            zz  = range(0, H, 200)
            ax  = Axis(fig[1, 1]; xlabel="pw/q", ylabel="z [m]")
            lines!(ax, series.(H .- zz, 0.2 + 1e-4) ./ q, zz; color=:black, label="series, T = 0.2")
            scatter!(ax, pu ./ q, z; color=:dodgerblue, markersize=6, label="undrained")
            scatter!(ax, pw ./ q, z; color=:orangered, markersize=6, label="PFEMlasm, T = 0.2")
            axislegend(ax; position=:lb)
            fig
        end
    end

    @testset "dynamic consolidation: Liu et al. (2024) §4.1 (hydro step 4)" begin
        E, ν, n, q = 1.0e7, 0.2, 0.35, 1.0e3                         # dump/hydro/liu_dynamic.jl, to 0.1 s
        Kl, Gl = get_elastic_moduli(E, ν)
        Bl = Body(TriMesh(rectangle_triangles((2.0, 10.0), (2, 10))...; element=T7Element()),
                  VonMises{Float64,2}(Gl, Kl, 0.0, 1e12, 1e12), (1 - n) * 2540 + n * 1000; unknowns=(:u, :pw),
                  fixed=Sides((2, Inf); left="roller", right="roller", bottom="fixed"))
        top = [x[2] > 10 - 1e-9 for x ∈ Bl.mesh.x]
        F  = [top[i] ? SVector(0.0, -q * (i ≤ Bl.mesh.nv ? (Bl.mesh.x[i][1] ∈ (0.0, 2.0) ? 1 / 6 : 2 / 6) : 4 / 6)) : SVector(0.0, 0.0)
              for i ∈ eachindex(Bl.mesh.x)]                          # consistent forces, two top edges
        d  = Physics(; hydraulic=Hydraulic(; n, k=1.0e-2, Kw=2.2e9, groups=[Group(at_z(10.0), "drained")]))
        iA = argmin([norm(x - SVector(1.0, 10.0)) for x ∈ Bl.mesh.x[1:Bl.mesh.nv]])
        f1(t) = t ≤ 0.02 ? t / 0.02 : 1 + 0.25 * sin(20π * (t - 0.02))
        hist = Tuple{Float64,Float64}[]
        consolidate!(Bl, d; t_end=0.1, Δt=0.002, force=F, load=f1, dynamic=true, after=(B, s) -> push!(hist, (s.t, B.u[iA][2])))
        @test isapprox(1e3 * Bl.u[iA][2], -0.098; rtol=0.03)          # their Fig 4a at 0.1 s (PFEMlasm: −0.0983 mm)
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
        @test any(occursin("static analysis of a M + H (mechanical, hydraulic) problem", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); pushfirst!(bad.settings.run["stage"], Dict{String,Any}("analysis" => "dynamic"))
        @test any(occursin("first stage", e) for e ∈ check_case(bad).errors)          # a consolidation starts from rest
        bad = deepcopy(tz); bad.settings.options["thermal"] = Dict{String,Any}("status" => "on")   # no THM coupling yet
        @test any(occursin("THM (thermo-hydro-mechanical) problem", e) && occursin("not yet", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(tz); bad.settings.run["analysis"] = "consolidation"           # the old form: refused, not ignored
        @test any(occursin("run.analysis", e) for e ∈ check_case(bad).errors)
        Bd = Body(TriMesh(rectangle_triangles((1.0, 10.0), (1, 4))...; element=T7Element()), vm, 1000.0;   # a dry
                  fixed=Sides(; bottom="roller"), groups=(; member=zeros(UInt64, 10), held=[SVector(true, true)]))
        @test Bd.pw == zeros(Bd.mesh.nv)
        dz = deepcopy(tz)                                           # a drained group: no member, the sides untouched
        push!(dz.layout.groups, Zone("drain", Block([-0.1, -0.1], [1.1, 0.1])))
        dz.settings.groups["drain"] = "drained"
        Bg, gz = case_body(dz), case_groups(dz, Bz.mesh.x[1:Bz.mesh.nv], Bz.mesh.e2n[1:3, :])
        g0 = case_groups(tz, Bz.mesh.x[1:Bz.mesh.nv], Bz.mesh.e2n[1:3, :])
        @test Bg.fixed == Bz.fixed && gz.member == g0.member && gz.held == g0.held   # not a mechanical group
        fl = hydraulic_points(case_physics(dz), Bg)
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
        test_figure("terzaghi_case", "The Terzaghi case file (test/case/terzaghi) through run_case, to T = 0.1 in 10 steps: " *
                                     "the pore pressure against the series with a compressible fluid (within 2 % of q).") do
            fig = Figure(size=(560, 440))
            zz  = range(0, 10, 200)
            ax  = Axis(fig[1, 1]; xlabel="pw [kPa]", ylabel="z [m]")
            lines!(ax, se.(10 .- zz) ./ 1e3, zz; color=:black, label="series")
            scatter!(ax, Bt.pw ./ 1e3, Z; color=:orangered, markersize=5, label="PFEMlasm")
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
        B = Body(mesh, VonMises{Float64,2}(Gu, Ku, 0.0, 1e12, 1e12), (1 - n0) * ρs + n0 * ρw; unknowns=(:u, :pw),
                 fixed=Sides((0.1, Inf); left="roller", right="roller", bottom="fixed"))
        nv = B.mesh.nv
        fluid(g) = Physics(; hydraulic=Hydraulic(; n=n0, k, retention=m, groups=[g]))
        consolidate!(B, fluid(Group(everywhere(), "drained"; boundary=false)); t_end=1.0, Δt=1.0, G=9.81)
        @test maximum(abs, B.pw) == 0
        mass = body_mass(B)
        consolidate!(B, fluid(Group(at_z(0.0), "drained")); t_end=600.0, Δt=120.0, G=9.81)
        top = argmax(i -> B.mesh.x[i][2], 1:nv)
        @test -6e3 < B.pw[top] < -2e3                        # the 1D reference: −4.2 kPa at 5 min, −5.3 at 10
        @test saturation(m, B.pw[top]) < 1 && B.u[top][2] < 0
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
            scatter!(ax3, B.pw ./ 1e3, getindex.(B.mesh.x[1:nv], 2); markersize=6)
            fig
        end
    end
end
