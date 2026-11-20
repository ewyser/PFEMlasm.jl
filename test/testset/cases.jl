# Cases: meshes, case files, groups of nodes, periods through run_case, the validation case files, the greeting.

@testset "cases" begin
    @testset "cases: mesh, body, checks and the Mesh page (without Qt)" begin
        c = block_case(h=1.0)
        xv, tri, zone = case_mesh(c)
        geo = FiniteElements(TriMesh(xv, tri))
        @test sum(geo.dΩ) ≈ 64.0                                            # the block's area, 8 × 8 m
        @test all(==(1), zone) && min_angle(TriMesh(xv, tri)) ≥ 25.0 - 1e-9
        B = case_discretum(c)                                                    # rollers: left fixes x, bottom fixes z
        x = B.mesh.x
        fixed_B = PFEMlasm.node_fixed(B)
        @test all(fixed_B[i][1] == (x[i][1] < 1e-9) && fixed_B[i][2] == (x[i][2] < 1e-9) for i ∈ eachindex(x))
        @test B.mesh.element isa T7Element && PFEMlasm.point_models(B)[1] isa VonMises && PFEMlasm.point_models(B)[1].Gc ≈ get_elastic_moduli(1.0e6, 0.3)[2]
        @test isempty(check_case(c).errors)
        bad = Case(c.layout, Settings(; zones=c.settings.zones, sides=c.settings.sides,
                                        options=Dict("discretization.element" => "T6", "discretization.formulation" => "mixed")))
        @test length(check_case(bad).errors) == 1                          # mixed needs a P2+ element
        for (key, value) ∈ (("material.mechanical.model", "MC"), ("discretization.element", "Q4"), ("material.freezing.sfcc", "linear"))
            odd = Case(c.layout, Settings(; zones=c.settings.zones, sides=c.settings.sides,   # a value the catalog does not offer:
                                            options=Dict(key => value)))                     # listed, not read as a default
            @test occursin("$key = $value is not one of", only(check_case(odd).errors))
            @test_throws ArgumentError case_option(odd, key)
        end
        PD = P.PFEMDraw                                                     # the window's Mesh page, as a user drives it
        e  = PD.Editor(c; pages=[PD.LayoutPage(), PD.PhysicsPage(), PD.MeshPage(), PD.OptionsPage(), PD.CreatePage()],
                       catalog=get_catalog(), check=check_case, mesh=mesh_preview,
                       element=element_preview)
        PD.set_page!(e, :mesh)
        d = PD.page_json(PD.MeshPage(), e)
        @test d.error == "" && length(d.element.nodes) == 7 && length(d.element.points) == 7
        @test length(d.element.pressure) == 3 && !d.element.mixed                                   # T7's pressure, unused (faded)
        PD.set_option!(e.values, "discretization.element", findfirst(==("T7straight"), collect(string.(keys(get_elements())))))
        PD.page_calls(PD.MeshPage()).set_formulation                       # (registered for QML) mixed: its pressure used
        PD.set_option!(e.values, "discretization.formulation", 2); PD.type_option!(e.values, "sequence.gamma", "30")
        d = PD.page_json(PD.MeshPage(), e)
        @test d.formulation.mixed && d.formulation.gamma == "30.0" && d.formulation.names == ["displacement", "mixed"]
        @test all(r -> r.key ∉ PD.mesh_page_options(), [r for g ∈ PD.page_json(PD.OptionsPage(), e).groups for r ∈ g.rows])   # the Mesh page's
        @test length(d.element.points) == 6 && length(d.element.pressure) == 3 && d.element.mixed
        @test d.choices == [P.element_label(get_elements()[k]) for k ∈ (:T7, :T7straight)]           # mixed: those with a pressure
        PD.set_formulation!(e, 1)                                                                  # displacement: all offered
        @test length(PD.page_json(PD.MeshPage(), e).choices) == length(get_elements())
        PD.set_option!(e.values, "discretization.element", findfirst(==("T6"), collect(string.(keys(get_elements())))))
        @test isempty(P.element_preview(PD.current_case(e)).pressure)                              # T6 has none
        PD.set_formulation!(e, 2)                                                                  # mixed: T6 becomes T7
        @test PD.current(e.values, "discretization.element") == "T7" && occursin("T6", e.status[])
        PD.set_option!(e.values, "discretization.element", findfirst(==("T7straight"), collect(string.(keys(get_elements())))))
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
        Bd = case_discretum(PD.current_case(e))                                # the degrees of freedom reported: the body's
        @test occursin("$(2length(Bd.mesh.x)) displacement degrees of freedom ($(2length(Bd.mesh.x) - sum(count, PFEMlasm.node_fixed(Bd))) free)",
                       join(P.mesh_preview(PD.current_case(e)).info, "\n"))
        bg = PD.page_background(PD.MeshPage(), e, PD.transform(e, 800.0, 600.0))
        @test length(bg.vertices) == 2length(xv) && length(bg.bubble) == 2size(tri, 2)
        @test occursin("\"mesh\":{", PD.background_json(e, 800.0, 600.0))
        d = PD.page_json(PD.MeshPage(), e)                                  # each zone's number of elements, set there
        @test length(d.zones) == 1 && d.zones[1].value == "128"
        PD.page_calls(PD.MeshPage()).set_elements                           # (registered for QML)
        PD.set_prop!(e.values, e.geometry.regions[1].id, "discretization.elements", "300")
        @test PD.page_json(PD.MeshPage(), e).state == "stale" && isnothing(PD.page_background(PD.MeshPage(), e, PD.transform(e, 800.0, 600.0)))
        n = size(case_mesh(PD.current_case(e))[2], 2)
        @test 0.9 * 300 ≤ n ≤ 1.15 * 300
        @test all(f -> !startswith(f.key, "discretization."), [PD.field(e.values.catalog.zone, r.key) for r ∈ PD.page_json(PD.PhysicsPage(), e).props])
        # sized by one element size h instead: every zone's count from its area, the typed counts kept for going back
        calls = PD.page_calls(PD.MeshPage()); calls.set_sizing; calls.set_size        # (registered for QML)
        PD.set_option!(e.values, "discretization.sizing", 2); PD.type_option!(e.values, "discretization.h", "0.5")
        d = PD.page_json(PD.MeshPage(), e)
        @test d.sizing.uniform && d.sizing.h == "0.5" && d.zones[1].derived == "≈ 512 elements"   # 2 · 64 m² / 0.5²
        zs = P.zone_sizes(PD.current_case(e))
        @test zs.N ≈ [512.0] && zs.h ≈ [0.5]
        @test all(r -> r.key ∉ ("discretization.sizing", "discretization.h"), [r for g ∈ PD.page_json(PD.OptionsPage(), e).groups for r ∈ g.rows])   # the Mesh page's
        PD.set_option!(e.values, "discretization.sizing", 1)
        @test !PD.page_json(PD.MeshPage(), e).sizing.uniform && P.zone_sizes(PD.current_case(e)).N ≈ [300.0]
        # two zones meshed at different sizes keep them through a remesh (each particle's spacing)
        two = Case(Layout(; L=[8.0, 4.0], nel=[8, 4], ni=1, zones=[Zone("coarse", Block([0.0, 0.0], [4.0, 4.0])),
                                                                     Zone("fine", Block([4.0, 0.0], [8.0, 4.0]))]),
                   Settings(; zones=Dict("coarse" => Dict("discretization.elements" => 32), "fine" => Dict("discretization.elements" => 200)),
                              sides=Dict("bottom" => "fixed")))
        xv, tri, zone, sp = case_mesh(two)
        @test 0.85 * 32 ≤ count(==(1), zone) ≤ 1.15 * 32 && 0.9 * 200 ≤ count(==(2), zone) ≤ 1.15 * 200
        Bt = case_discretum(two)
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
        Bl = case_discretum(sl)
        @test sort(unique(zone)) == [1, 2] && all(==(2430.0), PFEMlasm.reference_density(Bl))
        fixed_Bl = PFEMlasm.node_fixed(Bl)
        @test all(i -> fixed_Bl[i][2] == (Bl.mesh.x[i][2] < 1e-9), eachindex(Bl.mesh.x))
        test_figure("case_meshes", "Meshes made from cases: two zones meshed at 32 and 200 elements (the fine one keeps " *
                                   "more particles through a remesh), and ElastoPlasm's slump, its two zones; colour: zone.") do
            fig = Figure(size=(1100, 400))
            for (k, (c, t)) ∈ enumerate(((two, "two zones, 32 and 200 elements"), (sl, "the slump, h = 2 m")))
                xk, tk, zk = case_mesh(c)
                ax = Axis(fig[1, k]; aspect=DataAspect(), title=t)
                poly!(ax, [Point2f.(xk[tk[:, e]]) for e ∈ axes(tk, 2)]; color=zk, colormap=:Set2_3, colorrange=(1, 3),
                      strokecolor=:black, strokewidth=0.4)
            end
            fig
        end
    end

    @testset "case files (test/case): the slump, Coombs' column by its sides and by groups" begin
        cases = joinpath(@__DIR__, "..", "case")
        sl = load_case(joinpath(cases, "slump", "slump_case.toml"))
        Bs = case_discretum(sl)
        x  = Bs.mesh.x
        @test [z.name for z ∈ sl.layout.zones] == ["slope", "base"] && case_option(sl, "material.mechanical.behaviour") == "plastic" && case_option(sl, "material.mechanical.model") == "DP"
        ps = case_periods(sl)                                       # plastic, no static equilibrium: loaded elastic, then flowing
        @test ps == slump_case().settings.sequence && [period_option(sl, x, "evolution.analysis") for x ∈ ps] == ["static", "dynamic"]
        @test period_option(sl, ps[1], "evolution.elastic") && period_option(sl, ps[2], "evolution.duration") == 5.0 && period_option(sl, ps[2], "sequence.dt") == 0.05
        @test period_option(sl, ps[1], "sequence.load_steps") == 10 && period_option(sl, Dict{String,Any}(), "sequence.dt") == 0.05   # a default
        for key ∈ ("stage", "steps")                                # the older formats: refused
            old = deepcopy(sl); old.settings.run[key] = [Dict{String,Any}("lstps" => 10)]
            @test_throws ArgumentError case_periods(old)
            @test any(occursin("before 2026-11-20 (run.$key)", e) for e ∈ check_case(old).errors)
        end
        f = joinpath(mktempdir(), "old.toml"); write(f, "[settings.time]\nperiod = [{analysis = \"static\"}]\n")
        @test_throws ArgumentError P.PFEMDraw.load_settings(f)      # PFEMDraw's own older format
        bad = deepcopy(sl); bad.settings.sequence[2]["sequence"]["dt"] = 0.0   # what the constructors refuse, check_case lists
        @test any(occursin("TimeSteps", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(sl); bad.settings.sequence[2]["evolution"]["ramp"] = 1.0         # a ramp after the first period
        @test any(occursin("ramp", e) for e ∈ check_case(bad).errors)
        bad = deepcopy(sl); bad.settings.sequence[2]["sequence"]["lstps"] = 3     # a key nothing reads: a warning
        @test any(occursin("sequence.lstps not read", w) for w ∈ check_case(bad).warnings)
        bad = deepcopy(sl); bad.settings.sequence[2]["sequence"]["load_steps"] = 3   # the other kind of period's steps
        @test any(occursin("sequence.load_steps not read", w) for w ∈ check_case(bad).warnings)
        bad = deepcopy(sl); bad.settings.sequence[1]["evolution"]["ramp"] = 1.0         # a ramp on an equilibrium: not read
        @test any(occursin("evolution.ramp not read (static)", w) for w ∈ check_case(bad).warnings)
        th = load_case(joinpath(@__DIR__, "..", "case", "th2", "th2_case1_case.toml"))
        zn = first(th.layout.zones).name                                    # a temperature not in K: its zone named
        th.settings.zones[zn]["fields.T0"] = 0.0
        @test_throws "zone \"$zn\": T0 = 0.0 K" case_continuum(th)
        for (k, v) ∈ (("elastic", "yes"), ("duration", "abc"))                          # a value not of its field's type:
            bad = deepcopy(sl); bad.settings.sequence[2]["evolution"][k] = v              # listed, not thrown
            @test any(occursin("period 2: evolution.$k", e) for e ∈ check_case(bad).errors)
        end
        bad = deepcopy(sl); get!(bad.settings.sequence[1], "sequence", Dict{String,Any}())["load_steps"] = 10.5
        @test any(occursin("not an integer", e) for e ∈ check_case(bad).errors)
        @test sl.settings.options == slump_case().settings.options                    # the file is slump_case()'s
        fixed_Bs = PFEMlasm.node_fixed(Bs)
        @test all(i -> fixed_Bs[i] == SVector(x[i][1] < 1e-9 || x[i][1] > sl.layout.L[1] - 1e-9, x[i][2] < 1e-9), eachindex(x))
        # Coombs' column (2018 §4.1) from its files: the error of Eq 44 (measured 1.74e-6, 128 T6), and the same held nodes
        # and stresses, bit for bit, whether its sides or three roller groups hold it
        function column(file)
            c   = load_case(joinpath(cases, "column", file))
            B   = case_discretum(c)
            geo = FiniteElements(B.mesh)
            Z, V = vec(getindex.(geo.xq, 2)), vec(geo.dΩ)
            solve!(B, plain_sequence(c))                                        # the case's one period: G, its load steps
            σzz = [get_tensor(B.state.τ[i], Val(2))[2, 2] / B.state.J[i] for i ∈ eachindex(B.state.τ)]
            ρg, l0 = case_option(c, "evolution.G") * 80.0, c.layout.L[2]
            return B, sum(abs.(σzz .+ ρg .* (l0 .- Z)) .* V) / (ρg * l0 * prod(c.layout.L))
        end
        (B1, e1), (B2, e2) = column("column_case.toml"), column("column_groups_case.toml")
        @test e1 < 2.5e-6 && PFEMlasm.node_fixed(B1) == PFEMlasm.node_fixed(B2) && B1.state.τ == B2.state.τ && e1 == e2
        # Duretz et al.'s Test 1 (2018) from its file: pure shear by four displacement groups, each side's normal
        # component held at its value, the other free; on a coarse mesh, elastic, in two steps: the sides reach their
        # values, and far from the inclusion the stress is the homogeneous pure shear's, √J₂ = 2Gε
        dz = load_case(joinpath(cases, "duretz", "duretz_case.toml"))
        @test dz.settings.groups == Dict(n => "displacement" for n ∈ ("left", "right", "bottom", "top"))
        dz.settings.zones["matrix"]["discretization.elements"], dz.settings.zones["inclusion"]["discretization.elements"] = 400.0, 40.0
        only(dz.settings.sequence)["sequence"]["load_steps"] = 2; only(dz.settings.sequence)["evolution"]["elastic"] = true   # its period: elastic, two load steps
        Bd = case_discretum(dz)
        Lx, Lz = dz.layout.L
        U, xd = PFEMlasm.node_shift(Bd), Bd.mesh.x
        side(x) = (x[1] < 1e-6, x[1] > Lx - 1e-6, x[2] < 1e-6, x[2] > Lz - 1e-6)
        fixed_Bd = PFEMlasm.node_fixed(Bd)
        @test all(n -> side(xd[n])[1] ? fixed_Bd[n][1] && U[n][1] == 3.5 : true, eachindex(xd))
        @test all(n -> side(xd[n])[4] ? fixed_Bd[n][2] && U[n][2] == 1.75 : true, eachindex(xd))
        @test all(n -> any(side(xd[n])) || fixed_Bd[n] == SVector(false, false), eachindex(xd))
        @test all(n -> side(xd[n])[1] && !side(xd[n])[3] && !side(xd[n])[4] ? !fixed_Bd[n][2] : true, eachindex(xd))   # free slip
        solve!(Bd, plain_sequence(dz))                              # G = 0: the case's
        @test all(n -> side(xd[n] - Bd.unknowns.u.u[n])[2] ? isapprox(Bd.unknowns.u.u[n][1], -3.5; atol=1e-9) : true, 1:Bd.mesh.nv)
        far = [i for i ∈ CartesianIndices(Bd.state.τ) if norm(FiniteElements(Bd.mesh).xq[i] - SVector(Lx / 2, Lz / 2)) > 1500]
        Gd  = PFEMlasm.point_models(Bd)[first(far)].Gc
        @test maximum(i -> abs(get_τII(Bd.state.τ[i]) / Bd.state.J[i] / (2Gd * 1.75e-3) - 1), far) < 0.02
        # Coombs & Augarde's AMPLE cantilever (2020 §5.2) from its file: the end face a force group (a dead load shared by
        # its nodes, holding nothing), the root a roller side and a fixed node at mid-depth; under 1/100 of its load
        # (linear) on a coarse mesh, the tip deflects as a Timoshenko beam in plane strain: PL³/3EI + PL/κGA
        cb = load_case(joinpath(cases, "cantilever", "cantilever_case.toml"))
        cb.settings.zones["beam"]["discretization.elements"] = 80.0
        cb.settings.group_values["tip"]["fz"] = -1.0e3
        only(cb.settings.sequence)["sequence"]["load_steps"] = 1; only(cb.settings.sequence)["evolution"]["elastic"] = true   # its period: elastic, one load step
        Bc = case_discretum(cb)
        xc, Fc = Bc.mesh.x, PFEMlasm.node_force(Bc)
        fixed_Bc = PFEMlasm.node_fixed(Bc)
        @test sum(Fc) ≈ SVector(0.0, -1.0e3) && all(n -> iszero(Fc[n]) || (xc[n][1] ≈ 10.0 && !any(fixed_Bc[n])), eachindex(xc))
        @test all(n -> xc[n][1] < 1e-9 ? fixed_Bc[n][1] && fixed_Bc[n][2] == (xc[n] == SVector(0.0, 10.5)) : !any(fixed_Bc[n]), eachindex(xc))
        tipc  = argmin([norm(x - SVector(10.0, 10.5)) for x ∈ xc])  # before the load: the mesh moves with it
        steps = Float64[]
        solve!(Bc, plain_sequence(cb); after=(B, s) -> push!(steps, B.progress.load.factor))   # G = 0: the case's
        Ec, νc = 12.0e6 / (1 - 0.2^2), 0.2 / (1 - 0.2)                 # plane strain: E/(1−ν²), ν/(1−ν)
        δ = 1.0e3 * 10.0^3 / (3Ec / 12) + 1.0e3 * 10.0 / (5 / 6 * Ec / (2(1 + νc)))
        @test steps == [0.0, 1.0] && isapprox(-Bc.unknowns.u.u[tipc][2], δ; rtol=0.03)
        test_figure("case_files", "Three case files: Coombs' column, σzz against −ρ₀g(l₀ − Z) (error 1.7e-6); Duretz's " *
                                  "Test 1, elastic, τII/2Gε, 1 far from the inclusion (within 2 %); AMPLE's cantilever under " *
                                  "1/100 of its load, deformed (exaggerated, tip shown 0.5 m down), the tip against " *
                                  "Timoshenko's beam (within 3 %).") do
            fig = Figure(size=(1100, 700))
            geo = FiniteElements(case_discretum(load_case(joinpath(cases, "column", "column_case.toml"))).mesh)   # the reference Z
            Z   = vec(getindex.(geo.xq, 2))
            ax  = Axis(fig[1, 1]; xlabel="σzz [kPa]", ylabel="Z, initial [m]", title="Coombs' column")
            lines!(ax, [-0.8 * 50, 0.0], [0.0, 50.0]; color=:black)
            scatter!(ax, vec(quadrature_field(B1, :σzz)) ./ 1e3, Z; color=:orangered, markersize=4)
            ax2 = Axis(fig[1, 2]; aspect=DataAspect(), title="Duretz Test 1: τII/2Gε")
            m   = plot_field!(ax2, Bd, [get_τII(Bd.state.τ[i]) / Bd.state.J[i] / (2Gd * 1.75e-3) for i ∈ CartesianIndices(Bd.state.τ)]; edges=false)
            Colorbar(fig[1, 3], m)
            ax3 = Axis(fig[2, 1:3]; aspect=DataAspect(), title="cantilever, tip $(round(1e3 * -Bc.unknowns.u.u[tipc][2]; digits=2)) mm " *
                                                             "(beam $(round(1e3 * δ; digits=2)))")
            s   = 0.5 / abs(Bc.unknowns.u.u[tipc][2])
            mesh_lines!(ax3, Bc.mesh.x .- Bc.unknowns.u.u, Bc.mesh.e2n; color=(:gray, 0.5))
            mesh_lines!(ax3, Bc.mesh.x .- Bc.unknowns.u.u .+ s .* Bc.unknowns.u.u, Bc.mesh.e2n; color=:orangered)
            fig
        end
    end

    @testset "groups of nodes: they follow the particles" begin
        # an edge node is pinned where both its edge's vertices are
        xv, tri = rectangle_triangles((2.0, 2.0), (2, 2))
        at(xs, p) = findfirst(x -> norm(x - SVector(p...)) < 1e-12, xs)
        Bp = discretum(TriMesh(xv, tri; element=T6Element()), vm, 1000.0; on=[Block([-0.1, 1.9], [1.1, 2.1]) => Fixed()])
        @test PFEMlasm.node_fixed(Bp)[at(Bp.mesh.x, (0.5, 2.0))] == SVector(true, true)          # between two pinned particles
        @test PFEMlasm.node_fixed(Bp)[at(Bp.mesh.x, (1.5, 2.0))] == SVector(false, false)        # beside a free one
        # the elastic §4.3 block: its top centre particle fixed (a click), a roller along its free face (a box: nodes on a
        # vertical line, so x held) and a roller along part of its top (nodes on a horizontal line, so z held)
        c  = block_case(; h=1.0, plastic=false)
        only(c.settings.sequence)["sequence"]["load_steps"] = 2        # its period in two load steps
        l, s = c.layout, c.settings
        withgroups(groups, kinds) = Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups),
                                         Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides, options=s.options, run=s.run, sequence=s.sequence, groups=kinds))
        gc = withgroups([Zone("top", Spot([4.1, 8.2])), Zone("wall", Block([7.9, 4.9], [8.1, 8.1])), Zone("strip", Block([0.9, 7.9], [2.1, 8.1]))],
                        Dict("top" => "fixed", "wall" => "roller", "strip" => "roller"))
        B  = case_discretum(gc)
        xs = B.mesh.x[1:B.mesh.nv]
        it, ic, is = at(xs, (4.0, 8.0)), at(xs, (8.0, 8.0)), at(xs, (1.0, 8.0))
        wall = findall(x -> abs(x[1] - 8.0) < 1e-9 && 4.9 ≤ x[2] ≤ 8.1, xs)
        pv = PFEMlasm.vertex_pins(B)
        @test pv[it] == SVector(true, true) && pv[is] == SVector(false, true) && length(wall) ≥ 4
        @test all(k -> pv[k] == SVector(true, false), wall)
        n0 = count(any, pv)
        solve!(B, plain_sequence(gc))
        @test B.unknowns.u.u[it] == zero(B.unknowns.u.u[it]) && B.unknowns.u.u[ic][1] == 0 && B.unknowns.u.u[ic][2] < 0 && B.unknowns.u.u[is][2] == 0   # held; the rollers slide
        remesh!(B; smooth=0.2)                                                     # the pins follow the particles
        xs = B.mesh.x[1:B.mesh.nv]
        pv = PFEMlasm.vertex_pins(B)
        @test pv[at(xs, B.unknowns.u.u[it] + SVector(4.0, 8.0))] == SVector(true, true) && count(any, pv) ≥ n0
        back = case_discretum(load_case(save_case(joinpath(mktempdir(), "g.toml"), gc)))   # the groups in the case file
        @test PFEMlasm.node_fixed(back) == PFEMlasm.node_fixed(case_discretum(gc))
        @test_throws r"roller needs at least two nodes" case_discretum(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "roller")))
        @test_throws ArgumentError case_discretum(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "slider")))
        # the window's checks refuse them too, without meshing
        @test any(e -> occursin("no direction", e), check_case(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "roller"))).errors)
        @test any(e -> occursin("slider", e), check_case(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "slider"))).errors)
        @test isempty(check_case(gc).errors)
        # a group lacking the values its kind needs (its condition's own check): a traction group without tx or tz
        tr = withgroups([Zone("wall", Block([7.9, 4.9], [8.1, 8.1]))], Dict("wall" => "traction"))
        @test any(e -> occursin("group \"wall\": a traction condition needs a value for tx or tz", e), check_case(tr).errors)
        @test_throws r"traction condition needs" case_discretum(tr)
        # a remesh that adds and drops particles inside groups: the top of a 4 × 1 strip, x = 0, 1, 2 fixed, x = 3, 4 a
        # roller (z held)
        function strip()
            xv, tri = rectangle_triangles((4.0, 1.0), (4, 1))
            return discretum(TriMesh(xv, tri; element=T3Element()), vm, 1000.0;
                        on=[Block([-0.1, 0.9], [2.1, 1.1]) => Fixed(), Block([2.9, 0.9], [4.1, 1.1]) => Roller()])
        end
        Ba = strip()                                                               # stretched twice along x: every
        Ba.mesh.x .= [SVector(2x[1], x[2]) for x ∈ Ba.mesh.x]                      # horizontal edge is split
        remesh!(Ba; h=1.0, smooth=0.0)
        xs, pv = Ba.mesh.x[1:Ba.mesh.nv], PFEMlasm.vertex_pins(Ba)
        @test Ba.mesh.nv == 22
        @test [pv[at(xs, (x, 1.0))] for x ∈ 0:8] == [fill(SVector(true, true), 5); [SVector(false, false)]; fill(SVector(false, true), 3)]
        @test !any(k -> xs[k][2] < 1 && any(pv[k]), eachindex(xs))                # nothing below the top held
        Bd = strip()                                                               # x = 1 moved next to x = 2: one of
        Bd.mesh.x[at(Bd.mesh.x, (1.0, 1.0))] = SVector(1.95, 1.0)                  # them dropped, the edge left from 0
        remesh!(Bd; h=1.0, smooth=0.0)                                             # split again
        xs, pv = Bd.mesh.x[1:Bd.mesh.nv], PFEMlasm.vertex_pins(Bd)
        @test isnothing(at(xs, (1.95, 1.0))) && [pv[at(xs, (x, 1.0))] for x ∈ 0:4] == [fill(SVector(true, true), 3); fill(SVector(false, true), 2)]
        # a group replaces its nodes' sides: a free group frees part of a fixed base, a roller group lets it slide; groups
        # on one node add up (the corner in the wall's and the base's rollers)
        sides = Dict("left" => "roller", "bottom" => "fixed")
        withsides(groups, kinds) = Case(Layout(; L=l.L, nel=l.nel, ni=l.ni, zones=l.zones, groups),
                                        Settings(; zones=s.zones, defaults=s.defaults, sides, options=s.options, run=s.run, sequence=s.sequence, groups=kinds))
        fc = withsides([Zone("slip", Block([4.9, -0.1], [6.1, 0.1])), Zone("gap", Block([2.9, -0.1], [4.1, 0.1])),   # the base's
                        Zone("base", Block([-0.1, -0.1], [2.1, 0.1])), Zone("wall", Block([-0.1, -0.1], [0.1, 2.1]))],  # nodes: x = 0,
                                                                                                                      # 2, 3, … 8
                       Dict("slip" => "roller", "gap" => "free", "base" => "roller", "wall" => "roller"))
        Bf = case_discretum(fc)
        xs = Bf.mesh.x[1:Bf.mesh.nv]
        h(p) = PFEMlasm.node_fixed(Bf)[at(xs, p)]
        @test h((3.0, 0.0)) == h((4.0, 0.0)) == SVector(false, false)                      # freed
        @test h((5.0, 0.0)) == h((2.0, 0.0)) == SVector(false, true) && h((7.0, 0.0)) == SVector(true, true)   # sliding; the side's
        @test h((0.0, 0.0)) == SVector(true, true) && h((0.0, 1.0)) == SVector(true, false)   # both rollers; the wall's
        mp = mesh_preview(fc)                                                               # what the window draws
        fixed_Bf = PFEMlasm.node_fixed(Bf)
        @test boundary_preview(fc, mp).held == [(h[1], h[2]) for h ∈ fixed_Bf[1:Bf.mesh.nv]]
        @test_throws ArgumentError boundary_preview(withgroups([Zone("top", Spot([4.1, 8.2]))], Dict("top" => "roller")), mp)
        test_figure("groups_pins", "Groups of nodes on the §4.3 block after loading and a remesh: what each vertex holds " *
                                   "(both, x only: the wall's roller, z only: the strip's roller and the base); the pins " *
                                   "followed the particles.") do
            fig = Figure(size=(560, 520))
            ax  = Axis(fig[1, 1]; aspect=DataAspect(), title="held after the remesh")
            mesh_lines!(ax, B.mesh.x, B.mesh.e2n)
            pv  = PFEMlasm.vertex_pins(B)
            xs  = B.mesh.x[1:B.mesh.nv]
            for (h, label, c) ∈ ((SVector(true, true), "x and z", :black), (SVector(true, false), "x", :dodgerblue),
                                 (SVector(false, true), "z", :orangered))
                k = findall(==(h), pv)
                isempty(k) || scatter!(ax, Point2f.(xs[k]); color=c, markersize=8, label=label)
            end
            axislegend(ax; position=:rt)
            fig
        end
    end

    @testset "run_case: periods, each from the state the previous one left" begin
        c = block_case(; h=2.0, element="T3", plastic=false)
        l, s = c.layout, c.settings
        period(a; kw...) = Dict{String,Any}("evolution.analysis" => a, ((k ∈ (:load_steps, :dt) ? "sequence.$k" : "evolution.$k") => v
                                                                       for (k, v) ∈ kw)...)
        three = [period("static"; load_steps=2), period("dynamic"; duration=0.1, dt=0.05), period("quasi-static"; duration=0.1, dt=0.05)]
        dc = Case(l, Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides,
                                options=merge(s.options, Dict("output.status" => "off")), run=s.run, sequence=three))
        B, r = run_case(dc)
        @test length(r) == 3 && length(r[1]) == 2 && r[2].t[end] ≈ 0.1 && all(isfinite, r[2].kinetic)
        @test r[3].t[1] ≈ 0.1 && r[3].t[end] ≈ 0.2 && all(iszero, r[3].kinetic)    # time runs on; no inertia: at rest
        test_figure("periods", "Three periods of one case, each from the state the previous left: static (2 load steps), " *
                              "dynamic to 0.1 s, quasi-static to 0.2 s. The kinetic energy over time: zero once there is no inertia.") do
            fig = Figure(size=(560, 400))
            ax  = Axis(fig[1, 1]; xlabel="t [s]", ylabel="kinetic energy [J]")
            scatterlines!(ax, r[2].t, r[2].kinetic; label="dynamic")
            scatterlines!(ax, r[3].t, r[3].kinetic; label="quasi-static")
            axislegend(ax; position=:rt)
            fig
        end
        Bm = case_discretum(dc)                                   # a moving body (audit F5.1): a step without inertia sets
        fixed_Bm = PFEMlasm.node_fixed(Bm)
        Bm.unknowns.u.v .= [SVector(1.0, 0.0) .* .!fixed_Bm[n] for n ∈ eachindex(Bm.unknowns.u.v)]   # its own velocity, keeping none of these
        u0 = copy(Bm.unknowns.u.u)
        @test P.relax!(Bm, SVector(0.0, -10.0); Δt=0.5)[2] === :converged   # accepted
        @test maximum(norm.(Bm.unknowns.u.v .- (Bm.unknowns.u.u .- u0) ./ 0.5)) < 1e-12           # in time: Δu/Δt
        fixed_Bm = PFEMlasm.node_fixed(Bm)
        Bm.unknowns.u.v .= [SVector(1.0, 0.0) .* .!fixed_Bm[n] for n ∈ eachindex(Bm.unknowns.u.v)]
        P.relax!(Bm, SVector(0.0, -10.0))
        @test all(iszero, Bm.unknowns.u.v)                              # a load step: at rest
        one = [period("static"; load_steps=2)]
        sc = Case(l, Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides, options=dc.settings.options, run=s.run, sequence=one))
        Bs, rs = run_case(sc)
        @test only(rs) isa AbstractVector && length(only(rs)) == 2
        # recorded: the frames only, no video (what is shown is chosen after the run, video_window); the case asks
        # only what must be decided before it
        @test [f["key"] for f ∈ get_catalog()["options"] if startswith(f["key"], "output.")] == ["output.status", "output.every"]
        rc = Case(l, Settings(; zones=s.zones, defaults=s.defaults, sides=s.sides, options=s.options, run=s.run, sequence=one))
        dir = mktempdir()
        cd(() -> run_case(rc), dir)
        @test readdir(joinpath(dir, "run")) == ["frames.jld2"] && length(load_frames(joinpath(dir, "run", "frames.jld2"))) == 3
    end

    @testset "the greeting: the slump from its case to its video" begin
        io = IOBuffer(); welcome_log(; io); w = String(take!(io))
        @test all(occursin(w), ("draw_case(slump_case())", "run_case(case)", "using GLMakie", "video_window("))
        @test findfirst("draw_case", w)[1] < findfirst("using GLMakie", w)[1]                 # in the procedure's order
    end

    @testset "validation cases: every file in test/case loads, checks, and the TH ones run" begin
        files = [joinpath(d, f) for d ∈ filter(isdir, readdir(joinpath(@__DIR__, "..", "case"); join=true)) for f ∈ readdir(d) if endswith(f, ".toml")]
        @test length(files) ≥ 19
        for f ∈ files
            c = load_case(f)
            @test isempty(check_case(c).errors)
        end
        c = load_case(joinpath(@__DIR__, "..", "case", "th2", "th2_case3_case.toml"))      # TH: two steps on a coarse mesh
        @test case_unknowns(c) == (:T, :pw) && "pressure" ∈ values(c.settings.groups)
        set_option!(c, "discretization.h", 0.04)              # cell Péclet ≈ 0.9: plain Galerkin overshoots a little
        c.settings.sequence[1]["evolution"]["duration"], c.settings.sequence[1]["sequence"]["dt"] = 400.0, 200.0   # (278.4 K at h = 0.1 m)
        B, r = run_case(c)
        left = [i for i ∈ 1:B.mesh.nv if B.mesh.x[i][1] < 1e-9]
        @test length(only(r).iterations) == 2 && all(B.unknowns.pw.pw[left] .== 2648.7) && 268.15 ≤ minimum(B.unknowns.T.T) < 273.15 && maximum(B.unknowns.T.T) ≤ 278.2
        bp = boundary_preview(c, mesh_preview(c))                                     # the inlet drawn
        @test all(i -> "pressure" ∈ bp.kinds[i], [i for (i, v) ∈ enumerate(mesh_preview(c).vertices) if v[1] < 1e-9])
        test_figure("th2_case3", "Interfrost TH2, ∇h = 9 % (test/case/th2/th2_case3), two steps of 200 s on a coarse mesh " *
                                 "(h = 0.04 m): the temperature and the pore pressure, the inlet held at 2648.7 Pa on the " *
                                 "left. The full run against Yu et al. (2024) Fig 10 is in test/validation/thermal/flow.") do
            fig = Figure(size=(1100, 360))
            xs  = B.mesh.x[1:B.mesh.nv]
            for (k, (v, label, cm)) ∈ enumerate(((B.unknowns.T.T, "T [K]", :thermal), (B.unknowns.pw.pw, "pw [Pa]", :Blues)))
                ax = Axis(fig[1, 2k-1]; aspect=DataAspect())
                mesh_lines!(ax, B.mesh.x, B.mesh.e2n; color=(:black, 0.15))
                s  = vertex_field!(ax, xs, v; colormap=cm, markersize=5)
                Colorbar(fig[1, 2k], s; label)
            end
            fig
        end
    end
    @testset "check_case: the sides' kinds and names" begin
        # a side given a hydraulic kind crashed check_case (a MethodError, until 2026-11-17); a misspelt side was ignored
        c = block_case(; h=2.0, element="T3", plastic=false)
        c.settings.sides["left"] = "drained"
        c.settings.sides["Top"]  = "fixed"
        chk = check_case(c)
        @test any(e -> occursin("side left", e) && occursin("evolution.drained", e), chk.errors)
        @test any(w -> occursin("side \"Top\" not read", w), chk.warnings)
        @test_throws ArgumentError case_conditions(c)
        t = load_case(joinpath(@__DIR__, "..", "case", "terzaghi", "terzaghi_case.toml"))   # remeshing a consolidation:
        set_option!(t, "sequence.remesh", "on")                                              # ignored, now said
        @test any(w -> occursin("consolidation does not remesh", w), check_case(t).warnings)
    end
    @testset "check_case: keys nothing reads, groups of a physics switched off" begin
        # a misspelt option or zone value gave the default silently (until 2026-11-18)
        c = block_case(; h=2.0, element="T3", plastic=false)
        set_option!(c, "sequence.alfa", 1.3)
        c.settings.zones[c.layout.zones[1].name]["material.rho"] = 2000.0
        c.settings.zones["nozone"] = Dict{String,Any}("material.mechanical.E" => 1.0e6)
        push!(c.layout.groups, Zone("wet", Block([0.0, 0.0], [8.0, 0.0])))
        c.settings.groups["wet"] = "drained"
        w = check_case(c).warnings
        @test any(occursin("sequence.alfa not read", x) for x ∈ w) && any(occursin("material.rho not read", x) for x ∈ w)
        @test any(occursin("zone nozone: no such zone", x) for x ∈ w)
        @test any(occursin("hydraulic groups (wet)", x) for x ∈ w)
    end
end
