# Copied from EasyDraw.jl @ 7cca3ad : test/runtests.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# PFEMDraw's tests, run on their own (`] test PFEMDraw` in an environment that has it) and from ElastoPlasm's suite
# (test/testset/test_easydraw.jl): shapes, zones, layouts and catalogs, the editor driven as a user would (everything
# but Qt), then the window itself, offscreen
using Test, PFEMDraw
const ED = PFEMDraw

# a catalog as a host would give one: two zone properties (φ only for a frictional model), two boundary kinds,
# options of every kind on two pages, run settings shown by mode
const CAT = Catalog(; zone=[Field("E"; label="E [MPa]", scale=1e-6, default=1.0e6),
                            Field("phi"; label="φ [°]", scale=180/π, default=0.3, show_if=Dict("model.kind" => ["frictional"]))],
                      boundary=["free", "fixed"], colors=["#cccccc", "#b22222"],
                      options=[Field("model.kind", :menu; values=["frictional", "cohesive"], default="frictional"),
                               Field("model.damping"; values=[0.0, 0.1], default=0.1),
                               Field("grid.lengths"; values=[[1.0, 1.0]], default=[2.5, 2.5]),
                               Field("grid.n", :integer; values=[10, 20], default=10),
                               Field("plot.what", :list; values=["p", "q"], default=["p"], names=["pressure", "deviator"])],
                      run=[Field("mode", :menu; values=["fast", "slow"], default="fast"),
                           Field("dt"; label="dt [s]", default=0.1, min=0, show_if=Dict("mode" => ["fast"])),
                           Field("steps", :integer; default=10, min=1, show_if=Dict("mode" => ["slow"]))])
const PAGES = [ED.LayoutPage(), ED.PhysicsPage(), ED.OptionsPage(), ED.CreatePage()]   # draw(case)'s
editor(l, s=Settings(); kwargs...) = ED.Editor(Case(l, s); pages=PAGES, catalog=CAT, kwargs...)
# a zone's values (all of them) in the window, by its position
values(e, k=1) = ED.zone_values(e.values, e.geometry.regions[k].id)
const L1, L2 = 64.1584, 64.1584/4                            # a 4:1 domain (the slump's)
click!(e, x, z) = (ED.move!(e, x, z); ED.press!(e, x, z); ED.release!(e))
# a plain grey picture, w × h px (BMP: no compression to write)
function write_bmp(file, w, h)
    row = 4*cld(3w, 4)                                       # rows padded to 4 bytes
    open(file, "w") do io
        write(io, b"BM", UInt32(54 + row*h), UInt32(0), UInt32(54))
        write(io, UInt32(40), Int32(w), Int32(h), UInt16(1), UInt16(24), UInt32(0), UInt32(row*h), Int32(2835), Int32(2835), UInt32(0), UInt32(0))
        foreach(_ -> write(io, fill(0xc8, row)), 1:h)
    end
    return file
end

@testset "PFEMDraw" verbose = true begin
    @testset "shapes" begin
        @test inside(Block([0, 0], [1, 1]), [1.0, 0.0]) && !inside(Block([0, 0], [1, 1]), [1.0 + 1e-12, 0.5])   # bounds included
        @test inside(Block([0, 0], [1, 1]), [0.5, 9.0, 1.0])                                    # (x, z) box extruded along y
        @test inside(Block([0, 0, 0], [1, 1, 1]), [0.5, 0.5, 0.5]) && !inside(Block([0, 0, 0], [1, 1, 1]), [0.5, 2.0, 0.5])
        @test inside(Ball([0, 0], 1.0), [0.6, 0.8]) && !inside(Ball([0, 0], 1.0), [0.6, 0.81])
        @test inside(Ball([0, 0, 0], 1.0), [0.0, 0.6, 0.8]) && inside(Ball([0, 0], 1.0), [0.6, 5.0, 0.8])   # sphere; cylinder
        ell = Polygon([[0, 0], [2, 0], [2, 1], [1, 1], [1, 2], [0, 2]])                          # concave
        @test inside(ell, [0.5, 1.5]) && inside(ell, [1.5, 0.5]) && !inside(ell, [1.5, 1.5])
        @test inside(Region(x -> x[1] > x[end]), [2.0, 1.0])
        @test_throws ArgumentError Polygon([[0, 0], [1, 0]])
        donut = Polygon([[[0, 0], [4, 0], [4, 4], [0, 4]], [[1, 1], [3, 1], [3, 3], [1, 3]], [[5, 0], [6, 0], [6, 1]]])   # several outlines:
        @test inside(donut, [0.5, 0.5]) && !inside(donut, [2.0, 2.0]) && inside(donut, [5.8, 0.2])   # a hole, a second part
        @test donut.sizes == [4, 4, 3]
        @test_throws ArgumentError Polygon([[[0, 0], [1, 0], [1, 1]], [[2, 2], [3, 3]]])
        @test_throws ArgumentError Block([1, 0], [0, 1])
    end
    @testset "zones and settings" begin
        z = Zone("z", Block([0, 0], [1, 1]))
        @test z.name == "z" && fieldnames(Zone) == (:name, :shape)                           # geometry only
        @test_throws ArgumentError Zone("z", Block([0, 0], [1, 1]); E=1)                    # values go in the settings
        s = Settings(; zones=Dict("z" => (; E=1, v=(1, -2), note="any")), defaults=Dict(:E => 2), sides=Dict("top" => "free"))
        @test s.zones["z"] == Dict("E" => 1.0, "v" => [1.0, -2.0], "note" => "any") && s.zones["z"]["E"] isa Float64
        @test s.defaults == Dict("E" => 2) && s.sides == Dict("top" => "free")
        @test_throws ArgumentError Settings(; sides=Dict("middle" => "x"))
        @test_throws ArgumentError Layout(; L=[1, 1], nel=[1, 1], zones=[z, Zone("z", Ball([0, 0], 1.0))])   # names: unique
        l = Layout(; L=[1, 1], nel=[1, 1], zones=[z])
        @test_throws ArgumentError ED.check_settings(l, Settings(; zones=Dict("other" => (; E=1))))   # not a zone of it
        @test_throws ArgumentError ED.check_settings(l, Settings(; sides=Dict("front" => "x")))      # y sides: 3D only
        @test isnothing(ED.check_settings(Layout(; L=[1, 1, 1], nel=[1, 1, 1], zones=[z]), Settings(; sides=Dict("front" => "x"))))
    end
    @testset "layouts and their files" begin
        l = Layout(; L=[20, 4, 10], nel=[20, 4, 10], ni=3,
                     zones=[Zone("soil", Polygon([[0, 0], [20, 0], [20, 6], [0, 6]])), Zone("boulder", Ball([10, 4], 1.0)),
                            Zone("lens", Polygon([[[2, 2], [8, 2], [8, 5], [2, 5]], [[4, 3], [5, 3], [5, 4]]])), Zone("rock", Block([0, 0], [20, 2]))])
        s = Settings(; zones=Dict("soil" => (; E=5e7), "boulder" => (; v=[0, -1])), sides=Dict("bottom" => "fixed", "front" => "free"),
                       defaults=Dict("E" => 2e6), options=Dict("model" => Dict("kind" => "cohesive")), run=Dict("steps" => 5))
        same(a, b) = (a.zones, a.defaults, a.sides, a.options, a.run) == (b.zones, b.defaults, b.sides, b.options, b.run)
        f = save_layout(joinpath(mktempdir(), "l.toml"), l, s); back = load_layout(f)    # one model per file
        @test (back.L, back.nel, back.ni) == (l.L, l.nel, l.ni) && back.folder == dirname(f) && same(load_settings(f), s)
        @test [z.name for z ∈ back.zones] == ["soil", "boulder", "lens", "rock"]
        @test back.zones[2].shape.radius == 1.0 && back.zones[3].shape.sizes == [4, 3]
        d = mktempdir()                                                                    # or apart: one geometry, two settings
        g, soft = save_layout(joinpath(d, "g.toml"), l), save_settings(joinpath(d, "soft.toml"), Settings(; zones=Dict("soil" => (; E=1e6))))
        @test [z.name for z ∈ load_layout(g).zones] == [z.name for z ∈ l.zones] && same(load_settings(g), Settings())
        @test load_settings(soft).zones == Dict("soil" => Dict("E" => 1e6)) && same(load_settings(save_settings(joinpath(d, "s.toml"), s)), s)
        @test_throws ArgumentError load_layout(soft)                                       # settings only: no geometry
        @test_throws ArgumentError save_layout(joinpath(d, "x.toml"), l, Settings(; zones=Dict("cliff" => (; E=1))))   # no such zone
        g = joinpath(mktempdir(), "other.toml")                                          # another program's file: what is not read is said
        write(g, "thermal = true\n[domain]\nL = [1.0, 1.0]\nnel = [1, 1]\n[material]\nE = 1.0\n")
        @test_logs (:warn, r"ignored: material, thermal") load_layout(g)
        @test_logs load_layout(f)                                                          # a layout's: nothing to say
        @test_throws ArgumentError Layout(; L=[1, 1, 1, 1], nel=[1, 1, 1, 1])                 # 2D or 3D
        @test_throws ArgumentError Layout(; L=[1, 1], nel=[1, 1, 1])
        older = joinpath(mktempdir(), "older.toml")                                        # the format before Settings
        write(older, "[domain]\nL = [20.0, 10.0]\nnel = [20, 10]\n[sides]\nbottom = \"fixed\"\n[run]\nsteps = 5\n" *
                     "[[zone]]\nname = \"soil\"\nshape = \"block\"\nlo = [0.0, 0.0]\nhi = [20.0, 6.0]\nE = 5.0e7\n")
        @test [z.name for z ∈ load_layout(older).zones] == ["soil"]
        @test load_settings(older).zones == Dict("soil" => Dict("E" => 5e7)) && load_settings(older).sides == Dict("bottom" => "fixed")
        old = joinpath(mktempdir(), "old.toml")                                            # an older file, extruded along y
        write(old, "[domain]\nL = [20.0, 10.0]\nnel = [20, 10]\nwidth = 4.0\nnely = 2\n")
        @test (load_layout(old).L, load_layout(old).nel) == ([20.0, 4.0, 10.0], [20, 2, 10])
        @test_throws ArgumentError save_layout(joinpath(mktempdir(), "r.toml"), Layout(; L=[1, 1], nel=[1, 1], zones=[Zone("r", Region(x -> true))]))
    end
    @testset "cases: a layout with its settings" begin
        l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2])), Zone("lens", Ball([5, 2], 1.0))])
        s = Settings(; zones=Dict("base" => (; rho=2700), "lens" => (; rho=2100)), defaults=Dict("rho" => 1000.0),
                       sides=Dict("bottom" => "fixed"), options=Dict("solver" => Dict("method" => "direct")), run=Dict("nt" => 5))
        c = Case(l, s)
        push!(s.zones["base"], "eta" => 1.0); push!(l.zones, Zone("extra", Block([0, 0], [1, 1])))   # its own copies
        @test !haskey(c.settings.zones["base"], "eta") && length(c.layout.zones) == 2
        @test Case(l).settings.zones == Dict()                                              # no settings: empty ones
        @test_throws ArgumentError Case(l, Settings(; zones=Dict("cliff" => (; rho=1))))   # no such zone
        @test_throws ArgumentError Case(l, Settings(; sides=Dict("front" => "x")))         # a y side in 2D
        c = Case(Layout(; L=[10, 5], nel=[10, 5], zones=l.zones[1:2]), Settings(; zones=Dict("base" => (; rho=2700), "lens" => (; rho=2100)),
                 defaults=Dict("rho" => 1000.0)))
        @test zone_at(c, (5.0, 1.5)) == zone_at(c.layout, (5.0, 1.5)) == 2
        @test zone_index(c, [1.0, 5.0], [0.5, 2.5]) == zone_index(c.layout, [1.0, 5.0], [0.5, 2.5])
        @test property(c, "rho", [1.0, 5.0], [0.5, 2.5, 4.0]) == [2700.0 1000.0 1000.0; 2700.0 2100.0 1000.0]   # the settings' default
        @test points(c) == points(c.layout) && partition(c).regions == partition(c.layout).regions
        d = mktempdir()
        @test read(write_geo(joinpath(d, "x.geo"), c), String) == read(write_geo(joinpath(mkpath(joinpath(d, "l")), "x.geo"), c.layout), String)
        f = save_case(joinpath(d, "case.toml"), c); back = load_case(f)                  # one file
        @test [z.name for z ∈ back.layout.zones] == ["base", "lens"] && back.settings.zones == c.settings.zones && back.layout.folder == d
        g, soft = save_layout(joinpath(d, "g.toml"), c.layout), save_settings(joinpath(d, "soft.toml"), Settings(; zones=Dict("lens" => (; rho=1))))
        @test load_case(g, soft).settings.zones == Dict("lens" => Dict("rho" => 1.0))      # one geometry, its settings apart
        @test_throws ArgumentError load_case(g, save_settings(joinpath(d, "bad.toml"), Settings(; zones=Dict("cliff" => (; rho=1)))))
        other = joinpath(d, "other.toml")                                                  # another program's tables: refused
        write(other, "bcs = [\"roller\"]\n[domain]\nL = [1.0, 1.0]\nnel = [1, 1]\n[material]\nE = 1.0\n")
        @test_throws r"bcs, material" load_case(other)
        @test_throws ArgumentError load_case(g, other)
    end
    @testset "groups of nodes: shapes, kinds, files, the editor's values (PFEM)" begin
        zs = [Zone("base", Block([0, 0], [10, 2]))]
        gs = [Zone("footing", Block([4, 1.5], [6, 2])), Zone("pin", Spot([0, 0])), Zone("lasso", Polygon([[0, 0], [1, 0], [0, 1]]))]
        l  = Layout(; L=[10, 5], nel=[10, 5], zones=zs, groups=gs)
        c  = Case(l, Settings(; groups=Dict("footing" => "fixed", "pin" => "fixed x")))
        @test !inside(Spot([1, 1]), (1.0, 1.0)) && Spot([2, 1]).at == [2.0, 1.0]
        @test_throws ArgumentError Spot([1, 2, 3])
        @test_throws ArgumentError Layout(; L=[10, 5], nel=[10, 5], groups=[gs[1], gs[1]])           # names unique
        @test_throws ArgumentError Case(l, Settings(; groups=Dict("raft" => "fixed")))                 # no such group
        back = load_case(save_case(joinpath(mktempdir(), "g.toml"), c))                               # TOML round trip
        @test [g.name for g ∈ back.layout.groups] == ["footing", "pin", "lasso"]
        @test back.layout.groups[2].shape isa Spot && back.layout.groups[2].shape.at == [0.0, 0.0]
        @test back.layout.groups[1].shape.lo == [4.0, 1.5] && back.layout.groups[3].shape isa Polygon
        @test back.settings.groups == c.settings.groups && isempty(partition(back).regions[1].holes)   # zones untouched
        cat = Catalog(Dict("group" => Dict("kinds" => ["fixed", "fixed x", "fixed z"], "colors" => ["#b22222", "#4682b4", "#2e8b57"])))
        @test cat.groups == ["fixed", "fixed x", "fixed z"] && read_catalog(write_catalog(joinpath(mktempdir(), "c.toml"), cat)).groups == cat.groups
        @test_throws ArgumentError Catalog(; groups=["fixed"], group_colors=["#000", "#111"])
        e  = ED.Editor(c; pages=[ED.PhysicsPage()], catalog=cat)                                      # the window keeps them
        ce = ED.current_case(e)
        @test [g.name for g ∈ ce.layout.groups] == ["footing", "pin", "lasso"] && ce.layout.groups[1].shape.hi == [6.0, 2.0]
        @test ce.settings.groups == c.settings.groups
        # picked on the Boundaries page: a host's mesh of 9 vertices on a 2 × 2 grid of [0, 10] × [0, 2]
        xs = [[x, z] for z ∈ (0.0, 1.0, 2.0) for x ∈ (0.0, 5.0, 10.0)]
        mesh(c) = (; vertices=xs, triangles=[[1, 2, 5], [1, 5, 4], [2, 3, 6], [2, 6, 5], [4, 5, 8], [4, 8, 7], [5, 6, 9], [5, 9, 8]],
                    edge=Vector{Float64}[], bubble=Vector{Float64}[], info=["8 elements"])
        element(c) = (; label="T3", text=String[], nodes=[], points=[], pressure=[])
        e  = ED.Editor(Case(Layout(; L=[10, 5], nel=[10, 5], zones=zs)); pages=[ED.BoundariesPage()], catalog=cat, mesh)
        @test !ED.page_json(ED.BoundariesPage(), e).pick                                                     # no mesh yet: a drag pans
        ED.press!(e, 2.0, 2.0); @test isnothing(e.pick) && !isnothing(e.grab); ED.release!(e)
        ED.generate_mesh!(e)
        @test boundary_vertices(mesh(nothing).triangles, 9) == [true, true, true, true, false, true, true, true, true]
        ED.press!(e, 4.9, 1.95); ED.release!(e)                                                        # a click: the nearest boundary
        @test e.selection[1] isa Spot && e.selection[2] == [8]                                         # node within the snap radius
        ED.press!(e, 4.6, 1.1); ED.release!(e)                                                         # nearer the centre (inside) and
        @test isnothing(e.selection) && occursin("No boundary node", e.status[])                       # far from (5, 2): nothing, cleared
        ED.press!(e, -1.0, 0.5); ED.move!(e, 11.0, 1.5); ED.release!(e)                                 # a box over the middle row:
        @test e.selection[2] == [4, 6]                                                                  # its ends only
        ED.press!(e, 4.0, 0.5); ED.move!(e, 6.0, 1.5); ED.release!(e)                                   # round the centre alone
        @test isnothing(e.selection) && occursin("No boundary node", e.status[])
        ED.press!(e, -1.0, 1.5); ED.move!(e, 6.0, 1.5); ED.move!(e, 11.0, 2.5)                          # a box: the top row
        @test length(ED.page_overlay(ED.BoundariesPage(), e, (x, z) -> [x, z]).sketch) == 5                  # the band drawn
        ED.release!(e)
        @test e.selection[1] isa Block && e.selection[2] == [7, 8, 9]
        ED.page_calls(ED.BoundariesPage()).add_group                                                         # (registered for QML)
        ED.add_group!(e.values, e.selection[1], 1); e.selection = nothing                               # what add_group does
        e.pickmode = :lasso                                                                             # a lasso round the left column
        ED.press!(e, -1.0, -1.0); ED.move!(e, 1.0, -1.0); ED.move!(e, 1.0, 3.0); ED.move!(e, -1.0, 3.0); ED.release!(e)
        @test e.selection[1] isa Polygon && e.selection[2] == [1, 4, 7]
        ED.add_group!(e.values, e.selection[1], 3)
        d = ED.page_json(ED.BoundariesPage(), e)
        @test [g.name for g ∈ d.groups] == ["group 1", "group 2"] && [g.count for g ∈ d.groups] == ["3", "3"]
        @test [g.kind for g ∈ d.groups] == [0, 2] && d.groups[1].color == "#b22222"
        bg = ED.page_background(ED.BoundariesPage(), e, ED.transform(e, 800.0, 600.0))
        @test length(bg.marks) == 3 && length(bg.marks[3].xy) == 6                                     # two groups and the pick
        ED.rename_group!(e.values, 1, "top"); ED.set_group_kind!(e.values, 1, 2)
        ED.rename_group!(e.values, 2, "top")                                                            # taken: refused
        cg = ED.current_case(e)
        @test [g.name for g ∈ cg.layout.groups] == ["top", "group 2"] && cg.settings.groups == Dict("top" => "fixed x", "group 2" => "fixed z")
        ED.delete_group!(e.values, 1); @test [g.name for g ∈ e.values.groups] == ["group 2"]
        ED.undo!(e); @test [g.name for g ∈ e.values.groups] == ["top", "group 2"]                       # the values' undo
        ED.undo!(e); ED.undo!(e); @test e.values.kinds["group 1"] == "fixed"
        # a group's values (here a displacement's): shown for its kind only, kept with the case, undone
        cv = Catalog(Dict("group" => Dict("kinds" => ["fixed", "displacement"],
                                          "fields" => [Dict("key" => "ux", "label" => "ux [m]", "show_if" => Dict("kind" => ["displacement"]))])))
        @test read_catalog(write_catalog(joinpath(mktempdir(), "c.toml"), cv)).group_fields[1].key == "ux"
        e = ED.Editor(Case(Layout(; L=[10, 5], nel=[10, 5], zones=zs)); pages=[ED.BoundariesPage()], catalog=cv, mesh)
        ED.generate_mesh!(e)
        ED.add_group!(e.values, Block([-1.0, -1.0], [1.0, 3.0]), 1)
        @test isempty(ED.page_json(ED.BoundariesPage(), e).groups[1].fields)                          # fixed: no value
        ED.set_group_kind!(e.values, 1, 2)
        @test [f.key for f ∈ ED.page_json(ED.BoundariesPage(), e).groups[1].fields] == ["ux"]
        ED.page_calls(ED.BoundariesPage()).set_group_value                                                  # (registered for QML)
        ED.set_group_value!(e.values, 1, "ux", "0.25")
        ED.set_group_value!(e.values, 1, "ux", "abc"); @test occursin("not a number", e.status[])
        @test ED.page_json(ED.BoundariesPage(), e).groups[1].fields[1].text == "0.25"
        ED.rename_group!(e.values, 1, "left")
        cg = ED.current_case(e)
        @test cg.settings.group_values == Dict("left" => Dict{String,Any}("ux" => 0.25))
        f = joinpath(mktempdir(), "g_case.toml"); save_case(f, cg)
        @test load_case(f).settings.group_values == cg.settings.group_values
        ED.set_group_value!(e.values, 1, "ux", ""); @test isempty(ED.current_case(e).settings.group_values)
        ED.undo!(e); @test e.values.gvalues["left"]["ux"] == 0.25
        @test_throws ArgumentError Case(Layout(; L=[10, 5], nel=[10, 5], zones=zs), Settings(; group_values=Dict("nope" => Dict("ux" => 1.0))))
        # with the host's conditions (x held at x = 0, z at z = 0) and side kinds: each boundary node drawn by its condition
        boundary(c, m) = [(v[1] == 0.0, v[2] == 0.0) for v ∈ m.vertices]
        cb = Catalog(Dict("boundary" => Dict("kinds" => ["free", "roller", "fixed"], "default" => "free"),
                          "group" => Dict("kinds" => ["free", "roller", "fixed"])))
        pages = [ED.PhysicsPage(), ED.MeshPage(), ED.BoundariesPage()]
        e = ED.Editor(Case(Layout(; L=[10, 5], nel=[10, 5], zones=zs)); pages, catalog=cb, mesh, element, boundary)
        @test isempty(ED.page_json(ED.PhysicsPage(), e).bcs)                                            # the sides are here
        e.page = 3
        @test !ED.page_json(ED.BoundariesPage(), e).ready && isempty(ED.page_json(ED.BoundariesPage(), e).legend)
        ED.page_calls(ED.BoundariesPage()).boundary_mesh; ED.generate_mesh!(e)
        d = ED.page_json(ED.BoundariesPage(), e)
        @test d.ready && length(d.sides) == 4 && [l.text for l ∈ d.legend] ==
              ["free: 3", "x held, slides along z: 2", "z held, slides along x: 2", "fixed: 1"]
        bg = ED.page_background(ED.BoundariesPage(), e, ED.transform(e, 800.0, 600.0))
        @test [m.shape for m ∈ bg.marks] == ["ring", "hbar", "vbar", "square"] && length(bg.marks[4].xy) == 2
        ED.set_bc!(e.values, "left", "fixed")                                                           # a side: the mesh stays
        @test ED.mesh_ready(e)
        e.page = 2                                                                                      # the Mesh page: a drag pans
        ED.press!(e, 2.0, 1.0); @test isnothing(e.pick) && !isnothing(e.grab); ED.release!(e)
    end
    @testset "a 3D layout in its x–z plane" begin
        zones = [Zone("base", Block([0, 0], [20, 4])), Zone("wedge", Polygon([[0, 4], [20, 4], [0, 8]])), Zone("lens", Ball([14, 3], 1.5))]
        flat, slab = Layout(; L=[20, 10], nel=[20, 10], zones), Layout(; L=[20, 3, 10], nel=[20, 6, 10], zones)
        xs, zs = 0.5:1.0:19.5, 0.5:1.0:9.5
        @test zone_index(slab, xs, zs) == zone_index(flat, xs, zs) && points(slab) == points(flat)
        @test partition(slab).regions == partition(flat).regions
        @test zone_at(slab, (14.0, 2.9, 3.0)) == zone_at(flat, (14.0, 3.0)) == 3        # x–z shapes extend along y
        @test zone_at(Layout(; L=[2, 2, 2], nel=[1, 1, 1], zones=[Zone("ball", Ball([1, 1, 1], 0.5))]), (1.0, 1.2, 1.0)) == 1   # a 3D shape
    end
    @testset "sampling: zones, properties, points" begin
        l = Layout(; L=[4, 2], nel=[4, 2], ni=1, zones=[Zone("a", Block([0, 0], [4, 1])), Zone("b", Block([1, 0.5], [3, 1.5]))])
        s = Settings(; zones=Dict("a" => (; rho=2000), "b" => (; eta=5)), defaults=Dict("rho" => 1000.0))
        @test zone_at(l, (0.5, 0.5)) == 1 && zone_at(l, (2.0, 0.75)) == 2 && zone_at(l, (0.5, 1.5)) == 0   # the last zone wins
        @test zone_at(l, (2.0, 7.0, 0.75)) == 2                                             # extruded: (x, y, z)
        xs, zs = 0.5:1.0:3.5, 0.5:1.0:1.5                                                  # the cell centres
        @test zone_index(l, xs, zs) == [1 0; 2 2; 2 2; 1 0]
        @test property(l, s, "rho", xs, zs) == [2000 1000; 1000 1000; 1000 1000; 2000 1000]   # b does not set it: the default
        @test isequal(property(l, s, :eta, xs, zs), [NaN NaN; 5 5; 5 5; NaN NaN])           # no default: NaN
        p = points(l); @test p.zone == [1, 2, 2, 1, 2, 2] && (p.x[2], p.z[2]) == (1.5, 0.5)   # ni = 1: the cell centres
        @test zone_at(l.zones, (2.0, 0.75)) == 2 && ED.subcell_centres([4.0, 2.0], [4, 2], 2) == [0.25:0.5:3.75, 0.25:0.5:1.75]
        @test_throws ArgumentError property(Layout(; L=[1, 1], nel=[1, 1], zones=[Zone("a", Block([0, 0], [1, 1]))]),
                                            Settings(; zones=Dict("a" => (; v=[1, 2]))), :v, [0.5], [0.5])
    end
    @testset "partition: disjoint regions, shared edges, sides" begin
        area(p, r) = ED.signed_area(p.vertices, r.outer) + sum((ED.signed_area(p.vertices, h) for h ∈ r.holes); init=0.0)
        zone_area(p, k) = sum(area(p, r) for r ∈ p.regions if r.zone == k)
        l = Layout(; L=[4, 2], nel=[4, 2], zones=[Zone("a", Block([0, 0], [4, 1])), Zone("b", Block([1, 0.5], [3, 1.5])),
                                                  Zone("c", Block([-1, 1.5], [0.5, 3]))])  # reaching out of the domain
        p = partition(l)
        @test zone_area(p, 1) ≈ 3 && zone_area(p, 2) ≈ 2 && zone_area(p, 3) ≈ 0.25 && zone_area(p, 0) ≈ 8 - 5.25   # a minus b; clipped
        @test all(r -> area(p, r) > 0 && isempty(r.holes), p.regions) && sum(r -> area(p, r), p.regions) ≈ 8
        @test all(k -> p.left[k] != p.right[k], eachindex(p.edges))                        # an edge between two regions
        @test all(k -> (p.side[k] == "") == (-1 ∉ (p.left[k], p.right[k])), eachindex(p.edges))
        len(k) = hypot((p.vertices[p.edges[k][2]] .- p.vertices[p.edges[k][1]])...)
        @test [sum(len(k) for k ∈ findall(==(s), p.side)) for s ∈ ED.side_names(2)] ≈ [2, 2, 4, 4]   # the domain's sides, covered
        @test length(unique(p.vertices)) == length(p.vertices) && [0.0, 1.0] ∈ p.vertices && [3.0, 1.0] ∈ p.vertices   # shared
        @test count(r -> r.zone == 1, partition(l; background=false).regions) == 1 && all(r -> r.zone > 0, partition(l; background=false).regions)
        ring = Layout(; L=[10, 10], nel=[10, 10], zones=[Zone("ring", Polygon([[[2, 2], [8, 2], [8, 8], [2, 8]], [[4, 4], [6, 4], [6, 6], [4, 6]]])),
                                                         Zone("disk", Ball([5, 5], 3.0))])        # over the ring's hole
        q = partition(ring; ngon=24)
        n = 24; disk = n/2*9*sin(2π/n)                                                     # the inscribed 24-gon's area
        @test isapprox(zone_area(q, 2), disk; rtol=1e-12) && isapprox(zone_area(q, 1), 36 - disk; rtol=1e-12)
        @test isapprox(zone_area(q, 0), 64; rtol=1e-12)
        @test count(r -> r.zone == 0, q.regions) == 1 && length(only(r for r ∈ q.regions if r.zone == 0).holes) == 1   # around the ring
        @test_throws ArgumentError partition(Layout(; L=[1, 1], nel=[1, 1], zones=[Zone("r", Region(x -> true))]))
        g = read(write_geo(joinpath(mktempdir(), "l.geo"), l; h=0.25), String)
        @test count("\nPoint(", g) == length(p.vertices) && count("\nLine(", g) == length(p.edges) && occursin("h = 0.25;", g)
        @test count("\nPlane Surface(", g) == length(p.regions) && all(n -> occursin("Physical Surface(\"$n\")", g), ["a", "b", "c", "background"])
        @test all(s -> occursin("Physical Curve(\"$s\")", g), ED.side_names(2))
    end
    @testset "catalogs: fields, values, files" begin
        f = Field("n", :integer; values=[1, 2], default=1, min=1)
        @test ED.field_value(f, "2") === 2 && ED.field_value(f, 3.0) === 3
        @test_throws ArgumentError ED.field_value(f, "0")
        @test_throws ArgumentError ED.field_value(f, "1.5")
        @test_throws ArgumentError ED.field_value(f, "x")
        @test ED.field_value(ED.field(CAT.options, "grid.lengths"), "[1, 2]") == [1.0, 2.0]
        @test ED.field_value(ED.field(CAT.options, "plot.what"), ["deviator", "p"]) == ["q", "p"]    # by name or value
        @test_throws ArgumentError ED.field_value(ED.field(CAT.options, "model.kind"), "elastic")
        @test_throws ArgumentError Field("x", :slider)
        @test_throws ArgumentError Catalog(; boundary=["a"], side="b")
        @test CAT.side == "free" && ED.sections(CAT) == ["model", "grid", "plot"]
        back = read_catalog(write_catalog(joinpath(mktempdir(), "c.toml"), CAT))
        @test (back.boundary, back.colors, back.side) == (CAT.boundary, CAT.colors, CAT.side)
        @test all(k -> ED.field_dict.(getfield(back, k)) == ED.field_dict.(getfield(CAT, k)), (:zone, :options, :run))
        @test isempty(read_catalog(write_catalog(joinpath(mktempdir(), "e.toml"), Catalog())).options)
        d = Dict("zone" => [Dict("key" => "rho", "default" => 3300.0)], "boundary" => Dict("kinds" => ["a", "b"], "default" => "b"),
                 "run" => [Dict("key" => "nt", "kind" => "integer", "min" => 1)])               # plain data, as a host may give it
        c = Catalog(d); @test only(c.zone).default == 3300.0 && c.side == "b" && only(c.run).kind == :integer && Catalog(c) === c
        @test ED.Editor(Case(Layout(; L=[1, 1], nel=[1, 1])); pages=PAGES, catalog=d).values.catalog.side == "b"     # the window takes it as is
    end
    @testset "option pages, conditions any of, the sequence (PFEM)" begin
        c = Catalog(; zone=CAT.zone, options=[CAT.options;
                        Field("physics.heat", :menu; values=["off", "on"], default="off", page="physics");
                        Field("physics.k"; default=1.0, page="physics", show_if=[Dict("physics.heat" => ["on"]), Dict("model.kind" => ["cohesive"])]);
                        Field("bc.drained", :list; values=["left", "top"], default=String[], page="boundaries")],
                    sequence=[Field("analysis", :menu; values=["static", "dynamic"], default="static"),
                              Field("t_end"; default=1.0, show_if=[Dict("analysis" => ["dynamic"]), Dict("physics.heat" => ["on"])]),
                              Field("steps.n", :integer; default=5, min=1, show_if=Dict("analysis" => ["static"]))],
                    entry="period")
        @test_throws ArgumentError Field("x"; page="nowhere")
        @test ED.sections(c, "physics") == ["physics"] && ED.sections(c, "options") == ["model", "grid", "plot"] && ED.sections(c, "boundaries") == ["bc"]
        back = read_catalog(write_catalog(joinpath(mktempdir(), "c.toml"), c))             # pages, the sequence, conditions: as written
        @test all(k -> ED.field_dict.(getfield(back, k)) == ED.field_dict.(getfield(c, k)), (:options, :sequence)) && back.entry == "period"
        @test Catalog().entry == "item"                                                      # what an entry is called: by default
        l = Layout(; L=[4.0, 2.0], nel=[4, 2], zones=[Zone("soil", Block([0, 0], [4, 2]))])
        e = ED.Editor(Case(l); pages=[ED.PhysicsPage(), ED.OptionsPage(), ED.WorkflowPage(), ED.CreatePage()], catalog=c)
        rows(page) = [r.key for g ∈ ED.option_groups(e.values, page) for r ∈ g.rows]
        @test rows("options") == [f.key for f ∈ CAT.options] && rows("physics") == ["physics.heat"] && rows("boundaries") == ["bc.drained"]
        ED.set_option!(e.values, "physics.heat", 2); @test rows("physics") == ["physics.heat", "physics.k"]   # one condition holds …
        ED.tick_option!(e.values, "physics.heat", false); ED.set_option!(e.values, "model.kind", 2)
        @test rows("physics") == ["physics.heat", "physics.k"]                                # … or the other
        ED.set_page!(e, :physics); @test occursin("\"physics.heat\"", ED.panel_json(e))      # shown on the Physics page
        ED.set_page!(e, :options); @test !occursin("physics.heat", ED.panel_json(e))           # not on Options
        ED.set_page!(e, :workflow); @test occursin("\"entries\":[]", ED.panel_json(e)) && occursin("+ Add period", ED.panel_json(e))
        v = e.values
        ED.add_entry!(v); ED.add_entry!(v)                                                     # two entries,
        @test v.sequence == [Dict("analysis" => "static"), Dict("analysis" => "static")]      # their drop-downs at their defaults
        ED.pick_entry!(v, 2, "analysis", 2); ED.set_entry!(v, 2, "t_end", "3"); ED.set_entry!(v, 2, "t_end", "x")   # invalid: ignored
        ED.set_entry!(v, 1, "steps.n", "4")                                                    # a dotted key: in a table of the entry
        @test v.sequence[2] == Dict("analysis" => "dynamic", "t_end" => 3.0) && v.sequence[1]["steps"] == Dict("n" => 4)
        @test ED.entry_value(v.sequence[2], c.sequence[3]) == 5                               # not set: the default
        shown(i) = [f.key for f ∈ c.sequence if ED.entry_shown(v, i, f)]
        @test shown(1) == ["analysis", "steps.n"] && shown(2) == ["analysis", "t_end"]         # by the entry's own values
        ED.set_option!(v, "physics.heat", 2); @test shown(1) == ["analysis", "t_end", "steps.n"]   # or an option
        ED.move_entry!(v, 2, -1)
        @test v.sequence[1]["analysis"] == "dynamic" && v.sequence[2]["steps"] == Dict("n" => 4)
        ED.move_entry!(v, 1, -1); @test v.sequence[1]["analysis"] == "dynamic"                # nowhere to go
        ED.set_entry!(v, 1, "t_end", " "); @test !haskey(v.sequence[1], "t_end")              # blank: the default
        ED.set_entry!(v, 2, "steps.n", ""); @test !haskey(v.sequence[2], "steps")             # and an emptied table goes
        ED.set_entry!(v, 2, "steps.n", "4")
        cs = ED.current_settings(e)
        @test cs.sequence == [Dict("analysis" => "dynamic"), Dict("analysis" => "static", "steps" => Dict("n" => 4))]
        f = save_settings(joinpath(mktempdir(), "s.toml"), cs)
        @test load_settings(f).sequence == cs.sequence                                         # as TOML: an array of tables
        cs.sequence[1]["analysis"] = "static"; @test v.sequence[1]["analysis"] == "dynamic"   # the settings: a copy
        ED.remove_entry!(v, 1); @test v.sequence == [Dict("analysis" => "static", "steps" => Dict("n" => 4))]
        @test occursin("\"title\":\"Period 1\"", ED.panel_json(e))
        old = joinpath(mktempdir(), "old.toml"); write(old, "[settings.time]\nperiod = [{analysis = \"static\"}]\n")
        @test_throws ArgumentError load_settings(old)                                         # the older format: refused
        # PFEM: the file by part: each value in its key's part's table, an entry split by part, flat keys nested
        sp = Settings(; zones=Dict("soil" => Dict("material.mechanical.E" => 1e7, "material.n0" => 0.3, "rho" => 2.0)),
                        sides=Dict("left" => "roller"), groups=Dict("top" => "drained"), group_values=Dict("top" => Dict("p" => 1.0)),
                        options=Dict("discretization.element" => "T7", "evolution.G" => 9.81),
                        sequence=[Dict("evolution.analysis" => "static", "sequence.load_steps" => 2),
                                  Dict("evolution.analysis" => "dynamic")])
        @test sp.options == Dict("discretization" => Dict("element" => "T7"), "evolution" => Dict("G" => 9.81))   # nested
        lp = Layout(; L=[1, 1], nel=[1, 1], zones=[Zone("soil", Block([0, 0], [1, 1]))], groups=[Zone("top", Block([0, 1], [1, 1]))])
        f  = save_layout(joinpath(mktempdir(), "p.toml"), lp, sp); t = ED.TOML.parsefile(f)
        @test t["material"]["zone"]["soil"]["mechanical"]["E"] == 1e7 && t["case"]["zone"]["soil"]["rho"] == 2.0
        @test t["evolution"]["sides"]["left"] == "roller" && t["evolution"]["group"]["top"] == Dict("kind" => "drained", "p" => 1.0)
        @test t["evolution"]["period"] == [Dict("analysis" => "static"), Dict("analysis" => "dynamic")]
        @test t["sequence"]["period"] == [Dict("load_steps" => 2), Dict()]                   # one table per entry in each part
        @test first(split(read(f, String), "\n")) == "[space]" && t["space"]["zone"][1]["name"] == "soil"
        back = load_settings(f)
        @test back.zones == sp.zones && back.options == sp.options && back.sides == sp.sides && back.sequence == sp.sequence
        @test back.groups == sp.groups && back.group_values == sp.group_values && load_layout(f).groups[1].name == "top"
        # the Physics page by sections: the zone's values in none, then each section a switch unrolling its own
        cs = Catalog(; zone=[Field("E"; section="m"), Field("rho"; default=1.0)],
                     options=[Field("m.status", :menu; values=["on", "off"], default="on", page="physics", section="m"),
                              Field("t.status", :menu; values=["off", "on"], default="off", page="physics", section="t"),
                              Field("t.k"; default=1.0, page="physics", section="t")],
                     sections=[(; key="m", label="Mech", switch="m.status"), (; key="t", label="Therm", switch="t.status")],
                     combinations=[["m"], ["t", "m"]])
        @test cs.combinations == [["m"], ["m", "t"]]                                          # each set sorted
        back = read_catalog(write_catalog(joinpath(mktempdir(), "s.toml"), cs))
        @test back.sections == cs.sections && back.combinations == cs.combinations && [f.section for f ∈ back.zone] == ["m", ""]
        p = ED.Editor(Case(l); pages=[ED.PhysicsPage()], catalog=cs); ED.select_zone!(p.geometry, 1)
        j() = ED.page_json(ED.PhysicsPage(), p)
        @test [x.key for x ∈ j().props] == ["rho"] && [x.key for x ∈ j().sections[1].props] == ["E"]
        @test !j().sections[2].on && isempty(j().sections[2].props) && isempty(j().sections[2].options)
        ED.switch_section!(p.values, "t.status", true)
        @test j().sections[2].on && [r.key for g ∈ j().sections[2].options for r ∈ g.rows] == ["t.k"]   # not its switch
        ED.switch_section!(p.values, "m.status", false)                                    # Therm alone: not offered
        @test j().sections[1].on && occursin("Therm together: not offered (offered: Mech, Mech + Therm)", p.values.status[])
    end
    @testset "drawing a zone" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10]))
        ED.new_zone!(e.geometry)
        foreach(p -> click!(e, p...), [(0.1, 0.05), (64.1, 0.1), (64.0, 1.95), (22.5, 12.05), (0.05, 12.0), (0.2, 0.1)])   # last: closes
        ED.set_prop!(e.values, ED.zone_id(e.geometry), "phi", "7.5")
        @test ED.ready!(e) && ED.create!(e, joinpath(mktempdir(), "drawn")) && e.result.layout isa Layout
        l, s = e.result.layout, e.result.settings                                           # the geometry, and its settings
        v = only(l.zones).shape.vertices
        @test length(v) == 5 && v[1] == [0.0, 0.0] && v[4][2] ≈ 15*L2/20                  # snapped to the sub-cell lattice
        @test s.zones["zone 1"]["phi"] ≈ 7.5*π/180 rtol=1e-14
    end
    @testset "closing on the first vertex" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10]))
        ED.new_zone!(e.geometry); click!(e, 10.0, 2.0); click!(e, 30.0, 2.0)
        first = copy(e.geometry.drawing[1]); near = first .+ 0.3                                     # within the snap radius
        ED.move!(e, near...); @test e.cursor[2] != :close                                   # 2 vertices: no closing yet
        ED.press!(e, near...); ED.release!(e); @test length(e.geometry.drawing) == 2                 # and no repeated first vertex
        click!(e, 30.0, 8.0)
        ED.move!(e, near...)
        @test e.cursor == (first, :close) && occursin("close", e.readout)                  # snapped onto it
        @test occursin("\"r\":9", ED.overlay_json(e, 800.0, 600.0))                           # drawn as the closing marker
        ED.press!(e, near...); ED.release!(e)
        @test isnothing(e.geometry.drawing) && length(e.geometry.regions) == 1                                # closed, exactly on it:
        @test e.geometry.regions[1].vertices[1] == first && length(e.geometry.regions[1].vertices) == 3       # no extra vertex
    end
    @testset "snap radius follows the zoom; the cursor's colour and shape" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10], zones=[Zone("base", Block([0, 0], [L1, 4]))]))
        v = [0.0, 4.0]; @test v ∈ e.geometry.regions[1].vertices
        r0 = ED.tol(e); ED.zoom!(e, 5.0, 4.0, 0.1); @test ED.tol(e) ≈ 0.1r0               # 10× in: a 10× smaller radius
        ED.move!(e, (v .+ 0.5r0)...);  @test e.cursor[2] == :grid                          # no longer on the vertex
        ED.move!(e, (v .+ 0.05r0)...); @test e.cursor[2] == :vertex
        ED.fit!(e)
        cur() = ED.cursor_json(e, (x, z) -> [x, z])
        ED.move!(e, v...);      @test cur().color == "#9ca3af" && cur().shape == "square"   # not drawing: grey
        ED.move!(e, 30.0, 4.0); @test cur().color == "#9ca3af" && cur().shape == "diamond"  # on the base's top edge
        ED.new_zone!(e.geometry); ED.move!(e, 30.0, 9.0)
        @test cur().color == "#dc2626" && cur().shape == "ring"                             # drawing: red
        @test occursin("\"drawing\":true", ED.panel_json(e))                              # the crosshair, the highlighted button
    end
    @testset "navigating: dragging the canvas, the middle button, a trackpad, fitting" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10], zones=[Zone("base", Block([0, 0], [L1, 4]))])); v0 = e.view
        ED.zoom!(e, 10.0, 2.0, 0.5); v = e.view
        ED.press!(e, 20.0, 8.0); @test !isnothing(e.grab) && occursin("\"panning\":true", ED.panel_json(e))   # on nothing: pans
        ED.move!(e, 25.0, 9.0); @test all(e.view .≈ v .- (5.0, 5.0, 1.0, 1.0))               # the grabbed point follows the cursor
        ED.release!(e); @test isnothing(e.grab)
        ED.press!(e, 30.0, 4.0); @test isnothing(e.grab) && !isempty(e.geometry.drag); ED.release!(e)   # on an edge: an edit, not a pan
        ED.new_zone!(e.geometry); click!(e, 10.0, 8.0); v = e.view
        ED.press!(e, 12.0, 8.0; pan=true); ED.move!(e, 11.0, 8.0); ED.release!(e)            # the middle button, while drawing
        @test length(e.geometry.drawing) == 1 && all(e.view .≈ v .+ (1.0, 1.0, 0.0, 0.0))
        v = e.view; ED.wheel!(e, 10.0, 8.0, 0.0, (2.0, -1.0))                                 # two fingers: the content follows
        @test all(e.view .≈ v .- (2.0, 2.0, -1.0, -1.0))
        v = e.view; ED.wheel!(e, 10.0, 8.0, 120.0, (2.0, -1.0); zoom=true); @test e.view[2] - e.view[1] ≈ 0.9(v[2] - v[1])   # Cmd: zoom
        v = e.view; ED.wheel!(e, 10.0, 8.0, -120.0, (0.0, 0.0)); @test e.view[2] - e.view[1] ≈ (v[2] - v[1])/0.9   # a mouse wheel: zoom
        ED.set_page!(e, 3); ED.press!(e, 1.0, 1.0); @test !isnothing(e.grab); ED.release!(e)   # options: the canvas only pans
        ED.set_page!(e, 1); @test e.view == v0                                                # fitted (also the Fit view button)
        t = ED.transform(e, 800.0, 600.0); P = ED.canvas_padding()                                       # a 4:1 domain on a 4:3 canvas:
        @test t.box == (P.left, P.top, 800 - P.left - P.right, 600 - P.top - P.bottom)      # the axes fill the canvas,
        @test all(t.view[1:2] .≈ e.view[1:2]) && t.view[3] < e.view[3] && t.view[4] > e.view[4]  # widened along z only,
        @test all(t.todata(t.topx(3.0, 2.0)...) .≈ (3.0, 2.0)) && all(t.topx(1.0, 1.0) .- t.topx(0.0, 0.0) .≈ (t.s, -t.s))   # equal scales
    end
    @testset "the selected zone: clicked inside; zones drawn where they apply" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10], zones=[Zone("base", Block([0, 0], [L1, 4])), Zone("top", Block([0, 4], [L1, 8]))]))
        @test e.geometry.selected == 1
        click!(e, 30.0, 6.0); @test e.geometry.selected == 2                                          # a click inside a zone selects it
        ED.press!(e, 30.0, 2.0); ED.move!(e, 35.0, 2.0); ED.release!(e); @test e.geometry.selected == 2   # a drag pans, keeps it
        j = ED.overlay_json(e, 800.0, 600.0)                                                  # drawn where it applies: outside
        @test occursin("\"selected\":false,\"later\":[1]", j) && occursin("\"selected\":true,\"later\":[]", j)   # the later zones
        push!(e.geometry.regions, ED.circle_region(99, "lens", [50.0, 12.0], 1.0))   # away from both: covers neither
        @test occursin("\"later\":[1]", ED.overlay_json(e, 800.0, 600.0)) && !occursin("\"later\":[1,2]", ED.overlay_json(e, 800.0, 600.0))
        @test occursin("\"color\":\"$(ED.zone_color(2))\"", ED.panel_json(e))                # its swatch in the panel
        ED.set_page!(e, 2); click!(e, 30.0, 2.0); @test e.geometry.selected == 1                       # Physics: a click selects too,
        ED.press!(e, 0.0, 4.0); @test isempty(e.geometry.drag) && !isnothing(e.grab); ED.release!(e)   # but edits no shape (a vertex): pans
        @test e.geometry.regions[1].vertices[4] == [0.0, 4.0]
    end
    @testset "a new zone is cut out of the earlier ones" begin
        rock = [Zone("rock", Block([0, 0], [20, 8]))]                                      # on a 0.5 m lattice
        fresh() = editor(Layout(; L=[40, 20], nel=[40, 20], zones=rock))
        rect!(e, a, b) = (ED.new_zone!(e.geometry, :rectangle); click!(e, a...); click!(e, b...))
        points(e, rs=e.geometry.regions) = ED.drawn_points(e.geometry.L, e.geometry.nel, e.geometry.ni, rs)
        e = fresh(); before = deepcopy(e.geometry.regions)                                           # a notch
        rect!(e, (10, 4), (30, 12))
        @test Set(e.geometry.regions[1].vertices) == Set([[0.0, 0], [20, 0], [20, 4], [10, 4], [10, 8], [0, 8]]) && e.geometry.regions[1].sizes == [6]
        @test [20.0, 4.0] ∈ e.geometry.regions[2].vertices && [10.0, 8.0] ∈ e.geometry.regions[2].vertices   # where they cross: shared vertices
        @test points(e) == points(e, [before; e.geometry.regions[2]]) && e.status[] == "Cut out of rock."   # the points: as before (later wins)
        ED.undo!(e); @test length(e.geometry.regions) == 1 && e.geometry.regions[1].vertices == before[1].vertices   # one undo step
        e = fresh(); rect!(e, (0, 3), (20, 5))                                              # a band across: two parts
        @test e.geometry.regions[1].sizes == [4, 4] && points(e) == points(e, [before; e.geometry.regions[2]])
        ED.press!(e, 0.0, 0.0; right=true); @test sort(e.geometry.regions[1].sizes) == [3, 4]             # an outline's vertex deleted …
        ED.press!(e, 20.0, 0.0; right=true); @test sort(e.geometry.regions[1].sizes) == [3, 4]            # … down to 3
        click!(e, 10.0, 8.0); @test sort(e.geometry.regions[1].sizes) == [3, 5]                            # one inserted on the other outline
        e = fresh(); ED.new_zone!(e.geometry, :circle); click!(e, 10, 4); click!(e, 11, 4)            # a circle inside: a hole
        @test sort(e.geometry.regions[1].sizes) == [4, 32] && ED.iscircle(e.geometry.regions[2]) && points(e) == points(e, [before; e.geometry.regions[2]])
        e = fresh(); rect!(e, (20, 0), (30, 8)); @test e.geometry.regions[1].sizes == [4] && e.status[] == ""   # beside it: unchanged
        e = fresh(); rect!(e, (0, 0), (30, 12))                                             # over all of it: removed
        @test length(e.geometry.regions) == 1 && e.geometry.selected == 1 && e.status[] == "Covered by it, removed: rock."
    end
    @testset "the picked vertex, typed" begin
        e = editor(Layout(; L=[20.0, 10.0], nel=[20, 10],
                           zones=[Zone("A", Block([0, 0], [20, 4])), Zone("B", Polygon([[0, 4], [20, 4], [20, 8], [0, 8]]))]))
        A, B = () -> e.geometry.regions[1].vertices, () -> e.geometry.regions[2].vertices
        @test isnothing(e.geometry.picked) && occursin("\"vertex\":null", ED.panel_json(e))         # nothing picked: no row
        ED.move!(e, 20.0, 4.0); ED.press!(e, 20.0, 4.0); ED.release!(e)                     # click the shared corner
        @test e.geometry.picked == [20.0, 4.0] && e.geometry.selected == 2 && occursin("\"vertex\":{\"x\":\"20.0\",\"z\":\"4.0\"}", ED.panel_json(e))
        ED.set_picked!(e.geometry, "z", "5")
        @test [20.0, 5.0] ∈ A() && [20.0, 5.0] ∈ B() && [20.0, 4.0] ∉ A() && e.geometry.picked == [20.0, 5.0]   # moved in both zones
        ED.set_picked!(e.geometry, "x", "abc"); @test e.geometry.picked == [20.0, 5.0]                         # not a number: ignored
        ED.undo!(e); @test [20.0, 4.0] ∈ B() && occursin("\"vertex\":null", ED.panel_json(e))   # the picked one is gone
        ED.move!(e, 0.0, 8.0); ED.press!(e, 0.0, 8.0); ED.release!(e); n = length(B())
        ED.remove_picked!(e.geometry); @test length(B()) == n - 1 && isnothing(e.geometry.picked)              # deleted
        @test occursin("\"picked\":null", ED.overlay_json(e, 800.0, 600.0))
    end
    @testset "new zones: rectangle, triangle" begin
        e = editor(Layout(; L=[20.0, 10.0], nel=[20, 10], zones=[Zone("base", Block([0, 0], [20, 2]))]))
        ED.new_zone!(e.geometry, :rectangle); click!(e, 4.0, 2.0); click!(e, 4.0, 6.0)               # not opposite corners
        @test length(e.geometry.regions) == 1 && occursin("opposite", e.status[])
        click!(e, 10.0, 6.0)
        @test length(e.geometry.regions) == 2 && isnothing(e.geometry.drawing) && Set(e.geometry.regions[2].vertices) == Set([[4.0, 2.0], [10.0, 2.0], [10.0, 6.0], [4.0, 6.0]])
        @test [4.0, 2.0] ∈ e.geometry.regions[1].vertices && [10.0, 2.0] ∈ e.geometry.regions[1].vertices     # corners on the base: shared
        ED.new_zone!(e.geometry, :triangle); click!(e, 12.0, 2.0); click!(e, 18.0, 2.0)
        ED.move!(e, 15.0, 7.0); @test length(ED.sketch_px(e, (x, z) -> [x, z])) == 4          # closed back to its first corner
        click!(e, 15.0, 7.0)
        @test length(e.geometry.regions) == 3 && isnothing(e.geometry.drawing) && length(e.geometry.regions[3].vertices) == 3   # closes on its third
        @test_throws ArgumentError ED.new_zone!(e.geometry, :hexagon)
        @test [rg.name for rg ∈ e.geometry.regions] == ["base", "zone 1", "zone 2"]                 # unique names: a zone's values go by it
        ED.select_zone!(e.geometry, 2); ED.delete_zone!(e.geometry)
        ED.new_zone!(e.geometry, :rectangle); click!(e, 4.0, 6.0); click!(e, 8.0, 8.0)
        @test [rg.name for rg ∈ e.geometry.regions] == ["base", "zone 2", "zone 1"]                 # the first free one, not a third "zone 2"
        ED.rename_zone!(e.geometry, "base"); @test e.geometry.regions[e.geometry.selected].name == "zone 1" && occursin("already called base", e.status[])
        ED.rename_zone!(e.geometry, " "); @test e.geometry.regions[e.geometry.selected].name == "zone 1"               # no empty name
        ED.rename_zone!(e.geometry, "lens"); @test e.geometry.regions[e.geometry.selected].name == "lens"
    end
    @testset "circles (Ball zones)" begin
        l = Layout(; L=[1.0, 1.0], nel=[20, 20], zones=[Zone("disk 1", Ball([0.25, 0.25], 0.1)), Zone("disk 2", Ball([0.75, 0.75], 0.1))])
        s = Settings(; zones=Dict("disk 1" => (; v=[1.0, 1.0]), "disk 2" => (; v=[-1.0, -1.0])))
        e = editor(l, s)
        @test all(ED.iscircle, e.geometry.regions) && e.geometry.regions[1].centre == [0.25, 0.25] && e.geometry.regions[1].radius == 0.1
        back = ED.current_layout(e).zones
        @test all(i -> back[i].shape isa Ball && back[i].shape.centre == l.zones[i].shape.centre &&
                       back[i].shape.radius == l.zones[i].shape.radius, 1:2)
        @test ED.current_settings(e).zones == s.zones                                        # their values carried
        ED.new_zone!(e.geometry, :circle); click!(e, 0.5, 0.5); click!(e, 0.6, 0.5)                          # centre, then a point on it
        c = e.geometry.regions[3]; @test ED.iscircle(c) && c.centre == [0.5, 0.5] && c.radius ≈ 0.1 && e.geometry.selected == 3
        ED.move!(e, 0.5, 0.5); ED.press!(e, 0.5, 0.5); ED.move!(e, 0.7, 0.6); ED.release!(e)  # drag the centre
        @test c.centre ≈ [0.7, 0.6] && c.radius ≈ 0.1
        h = ED.radius_handle(c); ED.move!(e, h...); ED.press!(e, h...); ED.move!(e, 0.95, 0.6); ED.release!(e)
        @test c.radius ≈ 0.25                                                               # the handle sets the radius
        ED.set_circle!(e.geometry, "r", "0.15"); ED.set_circle!(e.geometry, "r", "-1"); @test c.radius == 0.15   # typed; ≤ 0 ignored
        ED.undo!(e); @test e.geometry.regions[3].radius ≈ 0.25
        @test occursin("\"circle\":{\"x\":", ED.panel_json(e)) && occursin("\"handles\"", ED.overlay_json(e, 800.0, 600.0))
    end
    @testset "a picture to draw on: its scale, and the domain fitted to it" begin
        e = editor(Layout(; L=[30.0, 20.0], nel=[30, 20]))                              # h = 1 m
        ED.use_picture!(e.geometry, true); @test e.geometry.picture && occursin("Choose a picture", e.status[])   # the Domain section's choice
        ED.set_backdrop!(e.geometry, "section.png")
        @test occursin("\"backdrop\":null", ED.background_json(e, 800.0, 600.0))           # drawn once its size is known
        ED.backdrop_size!(e.geometry, 800, 400); b = e.geometry.backdrop
        @test (b.x0, b.z0, b.width, ED.height(b)) == (0.0, 0.0, 30.0, 15.0) && e.geometry.L == [30.0, 15.0]   # the domain's width; fitted
        @test occursin("\"backdrop\":{\"url\":\"file://", ED.background_json(e, 800.0, 600.0))
        ED.set_backdrop_field!(e.geometry, "width", "24"); @test ED.height(b) == 12.0 && e.geometry.L == [24.0, 12.0] && e.geometry.nel == [24, 12]
        # a scale bar drawn 5 m long on the picture, as it shows at width 24: its ends 6 m apart; true width 20 m
        ED.scale_bar!(e.geometry); ED.key!(e, "escape"); @test isnothing(e.geometry.calib)                  # Escape cancels
        ED.scale_bar!(e.geometry); ED.press!(e, 2.0, 1.0); ED.press!(e, 8.0, 1.0)                  # its ends: clicks, not edits
        @test length(e.geometry.calib) == 2 && !e.geometry.resizing && occursin("\"shown\":\"6.0\"", ED.panel_json(e))
        ED.apply_scale!(e.geometry, "-5"); ED.apply_scale!(e.geometry, "abc"); @test b.width == 24.0 && length(e.geometry.calib) == 2   # no valid length
        ED.apply_scale!(e.geometry, "5")
        @test b.width ≈ 20.0 && ED.height(b) ≈ 10.0 && e.geometry.L ≈ [20.0, 10.0] && isnothing(e.geometry.calib)   # scaled, domain fitted
        ED.set_backdrop_field!(e.geometry, "width", "20.3"); @test e.geometry.L == [20.0, 10.0] && e.geometry.nel == [20, 10]   # in whole square elements
        ED.set_backdrop_field!(e.geometry, "width", "20")
        ED.set_backdrop_field!(e.geometry, "x0", "-2"); @test b.x0 == -2.0 && e.geometry.L ≈ [18.0, 10.0]   # moved (cropped): the domain follows
        ED.set_backdrop_field!(e.geometry, "opacity", "3"); ED.set_backdrop_field!(e.geometry, "width", "abc")
        @test b.opacity == 1.0 && b.width ≈ 20.0                                            # clamped; ignored
        ED.use_picture!(e.geometry, false)                                                           # a domain again: hidden, kept
        @test occursin("\"backdrop\":null", ED.background_json(e, 800.0, 600.0)) && !isnothing(e.geometry.backdrop)
        ED.use_picture!(e.geometry, true); @test occursin("\"backdrop\":{", ED.background_json(e, 800.0, 600.0))
        ED.remove_backdrop!(e.geometry); @test isnothing(e.geometry.backdrop) && occursin("\"backdrop\":null", ED.panel_json(e))
    end
    @testset "editing: snapping, shared edges, drag, undo" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10]))
        ED.new_zone!(e.geometry); foreach(p -> click!(e, p...), [(0.1, 0.1), (64.0, 0.05), (64.0, 4.0), (0.05, 4.05), (0.2, 0.2)])
        ED.new_zone!(e.geometry); foreach(p -> click!(e, p...), [(0.3, 4.3), (0.0, 12.0), (22.0, 12.0), (30.3, 4.3)]); ED.key!(e, "enter")
        A, B = e.geometry.regions[1].vertices, e.geometry.regions[2].vertices
        @test B[1] ∈ A && B[end][2] == A[3][2] && B[end] ∈ A                                # vertex snap; the edge snap split A's edge
        corner = copy(B[1])
        ED.move!(e, corner...); ED.press!(e, corner...); ED.move!(e, 0.0, 7*L2/20); ED.release!(e)
        @test e.geometry.regions[2].vertices[1] != corner && e.geometry.regions[2].vertices[1] ∈ e.geometry.regions[1].vertices   # dragged together
        ED.key!(e, "z"; cmd=true);  @test e.geometry.regions[2].vertices[1] == corner                # undo
        ED.key!(e, "z"; cmd=true, shift=true); @test e.geometry.regions[2].vertices[1] != corner     # redo
        ED.press!(e, e.geometry.regions[1].vertices[2]...; right=true)                              # right click: delete a vertex
        @test length(e.geometry.regions[1].vertices) == length(A) - 1
        e.geometry.ni = 3; ED.new_zone!(e.geometry); foreach(p -> click!(e, p...), [(40.1, 10.1), (50.0, 10.0), (45.0, 14.0)]); ED.key!(e, "enter")
        h3 = (L1/120, L2/30)
        @test all(v -> all(isapprox.(v ./ h3, round.(v ./ h3); atol=1e-6)), e.geometry.regions[3].vertices)
        ED.select_zone!(e.geometry, 3); ED.swap_zone!(e.geometry, -1); @test e.geometry.selected == 2
        ED.delete_zone!(e.geometry); @test length(e.geometry.regions) == 2
    end
    @testset "cached points and checks, the cursor readout" begin
        e = editor(Layout(; L=[L1, L2], nel=[40, 10]))
        ED.new_zone!(e.geometry); foreach(p -> click!(e, p...), [(0.0, 0.0), (64.0, 0.0), (64.0, 4.0), (0.0, 4.0)]); ED.key!(e, "enter")
        p = ED.preview_points(e)
        @test ED.preview_points(e) === p && p == ED.drawn_points(e.geometry.L, e.geometry.nel, e.geometry.ni, e.geometry.regions)  # cached, and right
        c = ED.checks(e); @test ED.checks(e) === c
        corner = copy(e.geometry.regions[1].vertices[3])
        ED.move!(e, corner...); ED.press!(e, corner...); ED.move!(e, 64.0, 8.0)
        @test ED.preview_points(e) === p                                                    # dragging: kept until release
        ED.release!(e)
        q = ED.preview_points(e)
        @test q !== p && q == ED.drawn_points(e.geometry.L, e.geometry.nel, e.geometry.ni, e.geometry.regions) && length(q[1]) > length(p[1])
        @test ED.checks(e) !== c                                                            # the zone changed
        c = ED.checks(e); ED.set_prop!(e.values, ED.zone_id(e.geometry), "E", "50"); @test ED.checks(e) !== c               # so did its constants
        status = e.status[]; ED.move!(e, 10.0, 2.0)
        @test e.status[] == status && startswith(e.readout, "x = ")                          # coordinates on the canvas
        @test occursin("\"readout\":\"x = ", ED.overlay_json(e, 800.0, 600.0))
        ED.leave!(e); @test e.readout == ""
    end
    @testset "domain, sides, zone properties, options, run, files" begin
        e = editor(Layout(; L=[10.0, 5.0], nel=[20, 10]))
        H = ED.handle_point(e.geometry, ED.tol(e)); @test all(H .> e.geometry.L)                                        # the handle, off the corner
        ED.press!(e, H...); @test e.geometry.resizing
        ED.move!(e, (H .+ (3.3, 1.7))...); ED.release!(e)
        @test e.geometry.L == [13.0, 7.0] && e.geometry.nel == [26, 14]                                       # snapped to 1 m, h = 0.5
        ED.undo!(e); @test e.geometry.L == [10.0, 5.0] && e.geometry.nel == [20, 10]                          # undo: the domain too
        ED.redo!(e); @test e.geometry.L == [13.0, 7.0] && e.geometry.nel == [26, 14]
        ED.set_domain_field!(e.geometry, "h", "1"); @test e.geometry.nel == [13, 7]                          # the typed fields
        ED.set_domain_field!(e.geometry, "h", "1"); ED.undo!(e); @test e.geometry.nel == [26, 14]              # unchanged: no undo step
        ED.redo!(e); @test e.geometry.nel == [13, 7]
        ED.set_domain_field!(e.geometry, "Lx", "abc"); ED.set_domain_field!(e.geometry, "Lz", "-2"); @test e.geometry.L == [13.0, 7.0]   # ignored
        @test e.values.sides == Dict(s => "free" for s ∈ ED.side_names(2))                                # the catalog's default
        ED.set_bc!(e.values, "bottom", "fixed"); ED.set_bc!(e.values, "top", "glued")                   # not a kind: ignored
        @test e.values.sides["bottom"] == "fixed" && e.values.sides["top"] == "free"
        ED.undo!(e.values); @test e.values.sides["bottom"] == "free"; ED.redo!(e.values); @test e.values.sides["bottom"] == "fixed"   # an undo step: the values'
        ED.set_page!(e, :physics); ED.undo!(e); @test e.values.sides["bottom"] == "free"; ED.redo!(e)   # Physics' undo: the values
        ED.set_page!(e, :layout)
        @test occursin("\"color\":\"#b22222\"", ED.background_json(e, 800.0, 600.0))         # drawn in its kind's colour
        ED.set_domain_field!(e.geometry, "width", "4"); @test e.geometry.width == 4.0 && e.geometry.nely == 4
        ED.new_zone!(e.geometry); foreach(p -> click!(e, p...), [(0, 0), (13, 0), (13, 3), (0, 3)]); ED.key!(e, "enter")   # same page
        ED.set_prop!(e.values, ED.zone_id(e.geometry), "E", "50"); ED.set_prop!(e.values, ED.zone_id(e.geometry), "phi", "30")
        @test values(e) == Dict("E" => 5e7, "phi" => 30π/180)
        ED.set_page!(e, :physics); @test occursin("φ [°]", ED.panel_json(e)) && occursin("default 1.0", ED.panel_json(e))   # E's default, in MPa
        ED.set_default!(e.values, "E", "2"); @test e.values.defaults["E"] == 2e6 && occursin("default 2.0", ED.panel_json(e))   # the default, set
        @test ED.current_settings(e).defaults["E"] == 2e6
        ED.undo!(e); @test !haskey(e.values.defaults, "E"); ED.redo!(e)                             # an undo step (Physics: the values)
        ED.set_default!(e.values, "E", ""); @test !haskey(e.values.defaults, "E") && ED.current_settings(e).defaults["E"] == 1e6   # blank: the catalog's
        ED.set_option!(e.values, "model.kind", 2); @test e.values.options["model"]["kind"] == "cohesive"
        @test !occursin("φ [°]", ED.panel_json(e))                                          # hidden: show_if
        ED.type_option!(e.values, "model.damping", "0.25"); @test e.values.options["model"]["damping"] == 0.25
        ED.type_option!(e.values, "model.damping", "abc");  @test e.values.options["model"]["damping"] == 0.25   # invalid: ignored
        ED.type_option!(e.values, "grid.lengths", "1, 2"); @test e.values.options["grid"]["lengths"] == [1.0, 2.0]
        ED.type_option!(e.values, "grid.n", "12.5"); @test !haskey(e.values.options["grid"], "n")         # not an integer
        ED.tick_option!(e.values, "grid.lengths", false); @test !haskey(e.values.options, "grid")
        ED.tick_value!(e.values, "plot.what", 2, true); @test e.values.options["plot"]["what"] == ["p", "q"]
        e.values.section = "plot"; ED.set_page!(e, :options); @test occursin("\"deviator\"", ED.panel_json(e))   # shown by its name
        @test occursin("\"tabs\":[\"1 Layout\",\"2 Physics\",\"3 Options\",\"4 Create\"]", ED.panel_json(e))
        ED.set_run!(e.values, "dt", "0.5"); ED.set_run!(e.values, "dt", "-1"); @test e.values.run["dt"] == 0.5    # below its min: ignored
        ED.set_page!(e, :create)
        @test occursin("dt [s]", ED.panel_json(e)) && !occursin("\"steps\"", ED.panel_json(e))
        ED.pick_run!(e.values, "mode", 2); ED.set_run!(e.values, "steps", "20")
        @test e.values.run == Dict("mode" => "slow", "dt" => 0.5, "steps" => 20)
        @test occursin("\"steps\"", ED.panel_json(e)) && !occursin("dt [s]", ED.panel_json(e))   # shown by mode
        push!(e.geometry.regions, ED.circle_region(99, "far", [50.0, 50.0], 1.0))   # outside, no point: warnings
        @test length(ED.checks(e).warnings) == 2 && occursin("points in the x–z plane, 13 × 4 × 7 cells", only(ED.checks(e).info))
        @test !ED.ready!(e) && occursin("again", e.status[]) && ED.ready!(e)                   # Create… twice
        folder = joinpath(mktempdir(), "layers")
        @test ED.create!(e, folder * "/") && e.finished && isfile(joinpath(folder, "layers_case.toml"))   # made, the case in it
        r, s = e.result.layout, e.result.settings
        @test r isa Layout && r.folder == folder && r.L == [13.0, 4.0, 7.0] && r.nel == [13, 4, 7]   # the width: 3D
        @test s.run["steps"] == 20 && s.options["model"]["kind"] == "cohesive"
        @test s.sides["bottom"] == "fixed" && s.zones["zone 1"] == Dict("E" => 5e7, "phi" => 30π/180)
        @test load_settings(joinpath(folder, "layers_case.toml")).zones == s.zones          # written with its settings
        e2 = editor(Layout(; L=[1, 1], nel=[2, 2])); ED.set_backdrop!(e2.geometry, "section.png")
        ED.load!(e2, joinpath(folder, "layers_case.toml"))                                # Start from a file
        @test length(e2.geometry.regions) == 2 && e2.geometry.width == 4.0 && e2.values.run["steps"] == 20 && e2.geometry.folder == folder
        @test e2.geometry.backdrop.file == "section.png" && e2.geometry.picture                              # the picture stays
        ED.load!(e2, "nothere.toml"); @test startswith(e2.status[], "Not loaded")
        @test_throws ArgumentError editor(Layout(; L=[1, 1], nel=[2, 2], zones=[Zone("r", Region(x -> x[1] < 0.5))]))
        @test ED.qml_index(nothing) == -1 && ED.julia_index(ED.qml_index(3)) == 3              # indices crossing to QML
        @test ED.localpath("file:///a/%C3%89tudes%20x%23%25") == "/a/Études x#%" && ED.localpath("/a b") == "/a b"   # URLs from Qt
        @test ED.localpath(ED.fileurl("/tmp/a b#c%d")) == "/tmp/a b#c%d" && ED.localpath("file:///C:/a%20b") == "C:/a b"
        rs = [ED.DrawnRegion(1, "a", [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]), ED.DrawnRegion(2, "b", [[1.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]])]
        @test !ED.delete_vertex!(rs, [1.0, 0.0]) && length.(getfield.(rs, :vertices)) == [3, 4]   # shared with a triangle: kept
        @test ED.delete_vertex!(rs, [2.0, 0.0]) && length.(getfield.(rs, :vertices)) == [3, 3]
        @test occursin("\"tab\":$(e.page - 1)", ED.panel_json(e))
        f = editor(Layout(; L=[10.0, 5.0], nel=[10, 5], zones=[Zone("all", Block([0, 0], [10, 5]))]))
        ED.press!(f, 10.0, 5.0); @test !f.geometry.resizing && !isempty(f.geometry.drag); ED.release!(f)     # the corner: its vertex, not the domain
        ED.new_zone!(f.geometry); @test occursin("\"handle\":null", ED.overlay_json(f, 800.0, 600.0)) && !ED.on_handle(f.geometry, ED.handle_point(f.geometry, ED.tol(f)), ED.tol(f))   # none while drawing
        j = ED.json((; a=[1, 2.5], b="x\"y", c=nothing, d=true)); @test j == "{\"a\":[1.0,2.5],\"b\":\"x\\\"y\",\"c\":null,\"d\":true}"
    end
    @testset "a catalog from a file, and another loaded in the window" begin
        f = write_catalog(joinpath(mktempdir(), "mine.toml"), CAT)
        @test Catalog(f).side == "free" && ED.Editor(Case(Layout(; L=[1, 1], nel=[1, 1])); pages=PAGES, catalog=f).values.catalog.boundary == ["free", "fixed"]   # a path will do
        e = editor(Layout(; L=[10.0, 5.0], nel=[10, 5], zones=[Zone("a", Block([0, 0], [10, 2]))]),
                   Settings(; zones=Dict("a" => (; E=5e7, phi=0.5, v=[1.0, 0.0]))))
        ED.set_option!(e.values, "model.kind", 2); ED.type_option!(e.values, "grid.n", "20"); ED.pick_run!(e.values, "mode", 2); ED.set_run!(e.values, "steps", "30")
        e.values.run["host"] = "kept"; ED.set_bc!(e.values, "bottom", "fixed"); ED.set_prop!(e.values, ED.zone_id(e.geometry), "E", "60")   # an undo step: E 5e7 → 6e7
        other = Catalog(; zone=[Field("E"; label="E [GPa]", scale=1e-9, default=2e9), Field("rho"; default=2700.0)],
                          boundary=["free", "periodic"], side="periodic",
                          options=[Field("model.kind", :menu; values=["frictional", "cohesive", "viscous"], default="viscous")],
                          run=[Field("steps", :integer; default=5, min=1), Field("cfl"; default=0.5)])
        ED.load_catalog!(e.values, write_catalog(joinpath(mktempdir(), "other.toml"), other))
        @test e.status[] == "Catalog other.toml loaded: zone properties 2, options 1, run settings 2."
        @test values(e) == Dict("E" => 6e7, "phi" => 0.5, "v" => [1.0, 0.0])               # φ not listed: carried
        @test ED.current_settings(e).zones["a"] == Dict("E" => 6e7, "phi" => 0.5, "v" => [1.0, 0.0])        # nothing lost
        @test e.values.options == Dict("model" => Dict("kind" => "cohesive"))                      # still valid: kept; grid.n dropped
        @test e.values.run == Dict("steps" => 30, "cfl" => 0.5, "host" => "kept")                  # kept; a new default; a host's own
        @test e.values.sides["bottom"] == "periodic" && e.values.sides["left"] == "free"                 # no "fixed" any more: the default
        ED.set_page!(e, :physics); j = ED.panel_json(e); @test occursin("E [GPa]", j) && occursin("default 2.0", j)
        ED.set_page!(e, :options); @test occursin("\"sections\":[\"model\"]", ED.panel_json(e))
        ED.undo!(e.values); @test values(e) == Dict("E" => 5e7, "phi" => 0.5, "v" => [1.0, 0.0])   # undo: all kept
        ED.load_catalog!(e.values, "nothere.toml"); @test startswith(e.status[], "Catalog not loaded") && e.values.catalog.zone[1].label == "E [GPa]"
    end
    @testset "an empty catalog: no properties, sides or options" begin
        e = ED.Editor(Case(Layout(; L=[4, 2], nel=[4, 2], zones=[Zone("a", Block([0, 0], [4, 2]))]), Settings(; zones=Dict("a" => (; E=1.0))));
                      pages=PAGES, catalog=Catalog())
        @test values(e) == Dict("E" => 1.0)                                                 # carried through
        ED.set_page!(e, :options); j = ED.panel_json(e)
        @test occursin("\"tabs\":[\"1 Layout\",\"2 Physics\",\"3 Options\",\"4 Create\"]", j) && occursin("\"sections\":[]", j)   # Options: always
        @test occursin("\"none\":true", j)                                                  # "This catalog has no options."
        ED.set_page!(e, :physics); j = ED.panel_json(e)
        @test occursin("\"kinds\":[]", j) && occursin("no zone properties", j) && occursin("no boundary kinds", j)   # said
        @test occursin("\"props\":[]", j) && isempty(e.values.sides) && ED.current_settings(e).zones["a"] == Dict("E" => 1.0)
        @test ED.checks(e) == (; errors=String[], warnings=String[], info=["32 points, 4 × 2 cells"])
        ED.set_page!(e, 3); ED.load_catalog!(e.values, write_catalog(joinpath(mktempdir(), "cat.toml"), CAT))   # Load catalog… there
        @test !isempty(e.values.catalog.options) && occursin("\"none\":false", ED.panel_json(e))
    end
    ENV["QT_QPA_PLATFORM"] = get(ENV, "QT_QPA_PLATFORM", "offscreen"); ENV["QT_QUICK_BACKEND"] = "software"
    @testset "the pages a window has: draw(layout), draw(case), assign(case)" begin
        l = Layout(; L=[20.0, 10.0], nel=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6])), Zone("rock", Block([0, 0], [20, 2]))])
        s = Settings(; zones=Dict("rock" => (; E=5e7)), sides=Dict("bottom" => "fixed"))
        g = ED.Editor(Case(l); pages=[ED.LayoutPage(), ED.CreatePage()])                    # draw(layout)'s: no values
        @test isnothing(g.values) && occursin("\"tabs\":[\"1 Layout\",\"2 Create\"]", ED.panel_json(g))
        @test ED.current_settings(g).zones == Dict() && occursin("\"color\":\"#cccccc\"", ED.background_json(g, 800.0, 600.0))   # grey sides
        ED.set_page!(g, :create); @test occursin("\"fields\":[]", ED.panel_json(g))           # no run settings
        @test_throws ArgumentError ED.set_page!(g, :physics)
        @test_throws ArgumentError ED.Editor(Case(l); pages=PAGES)                             # Physics, Options: a catalog needed
        a = ED.Editor(Case(l, s); pages=[ED.PhysicsPage(), ED.OptionsPage(), ED.CreatePage()], catalog=CAT)   # assign(case)'s
        ED.press!(a, 0.0, 6.0); @test isempty(a.geometry.drag) && !isnothing(a.grab); ED.release!(a)   # a vertex: no edit, a pan
        click!(a, 10.0, 1.0); @test a.geometry.selected == 2 && occursin("\"value\":\"50.0\"", ED.panel_json(a))   # rock selected
        @test occursin("\"handles\":[]", ED.overlay_json(a, 800.0, 600.0))                 # its vertices not drawn as handles
        f = save_settings(joinpath(mktempdir(), "soft.toml"), Settings(; zones=Dict("soil" => (; E=1e6))))
        a.load = file -> Case(l, load_settings(file)); ED.load!(a, f)                          # Start from a file: settings
        @test ED.current_settings(a).zones == Dict("soil" => Dict("E" => 1e6)) && length(a.geometry.regions) == 2
        names(e) = sort(collect(keys(ED.qml_calls(e))))
        @test :set_prop ∈ names(a) && :new_zone ∉ names(a) && :new_zone ∈ names(g) && :set_prop ∉ names(g)   # only its pages' calls
        ALL = [PAGES; ED.MeshPage(); ED.BoundariesPage(); ED.WorkflowPage()]                  # PFEM: and the mesh's pages, the periods'
        @test allunique(reduce(vcat, collect.(keys.([ED.frame_calls(); ED.page_calls.(ALL)]))))   # names: unique across pages
        qcalls(file) = Set(Symbol.(m.captures[1] for m ∈ eachmatch(r"Julia\.(\w+)\(", read(file, String))))   # what a QML file calls:
        @test all(p -> qcalls(ED.page_qml(p)) ⊆ Set([keys(ED.frame_calls())...; keys(ED.page_calls(p))...]), ALL)   # registered
        @test qcalls(ED.QMLFILE) ⊆ Set(keys(ED.frame_calls()))
        @test qcalls(joinpath(dirname(ED.page_qml(ED.OptionsPage())), "OptionGroups.qml")) ⊆ Set(keys(ED.frame_calls()))   # PFEM: shared rows
        @test all(p -> occursin("import jlqml", read(ED.page_qml(p), String)), PAGES)       # the Julia object, in every file
        e = editor(l, s)                                                                     # draw(case)'s: values by zone id
        ED.select_zone!(e.geometry, 2); ED.rename_zone!(e.geometry, "bedrock")
        @test ED.current_settings(e).zones == Dict("bedrock" => Dict("E" => 5e7))            # they follow a renamed zone
        ED.delete_zone!(e.geometry); @test ED.current_settings(e).zones == Dict()             # gone with it …
        ED.undo!(e); @test ED.current_settings(e).zones == Dict("bedrock" => Dict("E" => 5e7))   # … and back (Layout: the geometry)
        ED.set_page!(e, :physics); ED.select_zone!(e.geometry, 2); ED.set_prop!(e.values, ED.zone_id(e.geometry), "E", "60")
        ED.set_page!(e, :layout); ED.undo!(e)                                                # Layout's undo: the geometry only
        @test values(e, 2) == Dict("E" => 6e7) && e.geometry.regions[2].name == "rock"
        ED.set_page!(e, :physics); ED.undo!(e); @test values(e, 2) == Dict("E" => 5e7)        # Physics': the values
        e2 = editor(Layout(; L=[4.0, 2.0], nel=[4, 2])); ED.set_page!(e2, :physics)
        @test occursin("No zones yet: draw them on Layout.", ED.panel_json(e2)) && occursin("\"props\":[]", ED.panel_json(e2))
    end
    @testset "the window, offscreen" begin
        d = mktempdir()
        l = Layout(; L=[20.0, 10.0], nel=[20, 10], zones=[Zone("soil", Block([0, 0], [20, 6])), Zone("rock", Block([0, 0], [20, 2]))])
        s = Settings(; zones=Dict("rock" => (; E=5e7)), sides=Dict("bottom" => "fixed"))
        all4 = [:layout, :physics, :options, :create]
        @test isnothing(draw(Case(l, s); catalog=CAT, shots=(d, all4)))                         # closes itself; no Create…: nothing
        @test all(k -> isfile(joinpath(d, "$k.png")), all4)
        d2 = mktempdir()                                                                       # a second window, same session:
        @test isnothing(draw(l; shots=(d2, all4))) && isfile(joinpath(d2, "create.png")) && !isfile(joinpath(d2, "physics.png"))   # its pages only
        d3 = mktempdir()
        @test isnothing(assign(Case(l, s); catalog=CAT, shots=(d3, all4))) && !isfile(joinpath(d3, "layout.png")) && isfile(joinpath(d3, "physics.png"))
        e = ED.Editor(Case(l); pages=[ED.LayoutPage(), ED.CreatePage()]); pic = write_bmp(joinpath(d2, "a picture.bmp"), 550, 600)   # a space in its name
        ED.set_backdrop!(e.geometry, pic); ED.window(e; shots=(d2, [:layout]))              # Qt measured it, the domain followed:
        @test e.geometry.backdrop.npx == (550, 600) && e.geometry.L == [20.0, 22.0]          # 20 × 21.8 m, whole elements
    end
end
