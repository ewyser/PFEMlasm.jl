# Compiled when the package precompiles, not at the first use in a session: the drawing window's Julia side (every
# page's panel and canvas, the checks, the mesh preview) on the block case, with each element and both formulations.
# No window opens (the editor needs no Qt). Before this, a session's first window spent ~30 s compiling these.
@setup_workload begin
    PD = PFEMDraw
    pages = [PD.LayoutPage(), PD.PhysicsPage(), PD.MeshPage(), PD.BoundariesPage(), PD.OptionsPage(), PD.WorkflowPage(),
             PD.CreatePage()]
    @compile_workload begin
        for element ∈ string.(keys(get_elements()))
            e = PD.Editor(block_case(; h=2.0, element); pages, catalog=get_catalog(), check=check_case, mesh=mesh_preview,
                          element=element_preview, boundary=boundary_preview)
            for p ∈ (:layout, :physics, :mesh, :boundaries, :options, :create)
                PD.set_page!(e, p)
                p == :mesh && PD.generate_mesh!(e)
                PD.panel_json(e)
                PD.background_json(e, 900.0, 800.0)
                PD.overlay_json(e, 900.0, 800.0)
            end
            PD.set_option!(e.values, "discretization.formulation", 2)            # mixed
            PD.panel_json(e)
            PD.background_json(e, 900.0, 800.0)
        end
    end
end
