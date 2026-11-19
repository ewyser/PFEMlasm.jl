# What the drawing window's Create page lists (`check_case`).

"""
    check_case(case) -> (; errors, warnings, info)

What the drawing window's Create page lists, without meshing (the Mesh page meshes on request): an error for an
option, a run setting or a zone value its catalog field does not take (`case_option`, `zone_value`: then nothing
else is checked, the rest reads them), for the mixed formulation on an element without a pressure (T3, T6), for a 3D layout, for nothing to mesh, for a group of nodes
of an unknown kind and for a roller group picked by a click (one node: no direction; a box or lasso holding one node is
found only once meshed, by `case_groups`); for no physics, for a period whose analysis the problem's physics cannot
run yet (`get_solvable_periods`, for what evolves over it as the problem derives it, `derived_unknowns`; an equilibrium
of heat or flow alone: nothing evolves; with pore water: not separated from the flow), for a period's value not of its
field's type (`period_option`), `run.stage` or `run.steps` (older formats, `case_periods`), the old keys
`run.analysis`, `options.hydro` and `options.mechanics` (now `hydraulic`, `mechanical`), and what the continuum and its
discretization refuse (`case_discretization_plan`, `case_evolution`, `sequence`: a ramp after the first period, a step
that is not positive, …); a warning
for a period's settings nothing reads (a key the catalog does not have, the steps of the other kind of period); each
zone's number of elements asked and its element size.
"""
function check_case(case::Case)
    out = (; errors=String[], warnings=String[], info=String[])
    cat = case_catalog()
    check_values!(out, case, cat)                            # every value of its field's type first: the rest reads them
    isempty(out.errors) || return out
    el, physics = case_element(case), case_unknowns(case)
    check_setup!(out, case, el, physics)
    check_legacy!(out, case)
    periods = check_periods!(out, case, physics)
    check_groups!(out, case)
    check_sides!(out, case)
    check_plan!(out, case, physics, periods)
    check_unread!(out, case, cat)
    case_size!(out, case, el)
    return out
end

# every option, run setting and zone value read as its field reads it (`case_option`, `zone_value`)
function check_values!(out, case, cat)
    (; errors, warnings, info) = out
                                                              # every value of its field's type first (`case_option`,
    for f ∈ [cat.options; cat.run]                            # `zone_value`): the checks below read them
        try case_option(case, f.key) catch err
            err isa ArgumentError || rethrow()
            push!(errors, err.msg)
        end
    end
    for k ∈ eachindex(case.layout.zones), f ∈ cat.zone
        try zone_value(case, k, f.key) catch err
            err isa ArgumentError || rethrow()
            push!(errors, "zone $(case.layout.zones[k].name): $(err.msg)")
        end
    end
    remesh = get(get(case.settings.options, "mesh", Dict()), "remesh", "on")
    remesh isa Real && pushfirst!(errors, "mesh.remesh is now on or off, and the angle below which it remeshes " *
                                          "mesh.remesh_angle (20° by default): $(remesh)° was " *
                                          (remesh > 0 ? "mesh.remesh = \"on\", mesh.remesh_angle = $remesh" : "mesh.remesh = \"off\""))
    return out
end

# the remesh angle, the element the physics needs, some physics
function check_setup!(out, case, el, physics)
    (; errors, warnings, info) = out
    case_option(case, "mesh.remesh_angle") ≤ 90 || push!(errors, "mesh.remesh_angle = $(case_option(case, "mesh.remesh_angle"))° is above 90°")
    :pw ∈ physics && :u ∈ physics && !has_pressure(el) &&
        push!(errors, "a saturated case needs a P2+ element (T7 or T7straight: displacement, total and pore pressure), not $(element_label(el))")
    isempty(physics) && push!(errors, "no physics: turn on the mechanical, thermal or hydraulic one (Physics page)")
    return out
end

# keys of older formats, refused with their new names
function check_legacy!(out, case)
    (; errors, warnings, info) = out
    for (was, now) ∈ (("hydro", "hydraulic"), ("mechanics", "mechanical"))
        haskey(case.settings.options, was) && push!(errors, "options.$was is now options.$now")
    end
    for (sec, key, now) ∈ (("thermal", "rho_l", "water.rho"), ("thermal", "cl", "water.c"),          # the material
                           ("thermal", "kappa_l", "water.kappa"), ("thermal", "rho_c", "ice.rho"),       # given once:
                           ("thermal", "cc", "ice.c"), ("thermal", "kappa_c", "ice.kappa"),             # the skeleton,
                           ("thermal", "Lf", "ice.Lf"), ("hydraulic", "rho_w", "water.rho"),             # the water, the
                           ("hydraulic", "Kw", "water.Kw"), ("pores", "rho_w", "water.rho"),             # ice (2026-11-16)
                           ("pores", "Kw", "water.Kw"), ("thermal", "Tf", "water.Tm"))
        haskey(get(case.settings.options, sec, Dict()), key) && push!(errors, "$sec.$key is now $now")
    end
    for (name, vals) ∈ [("defaults", case.settings.defaults); [("zone $z", v) for (z, v) ∈ case.settings.zones]]
        haskey(vals, "rho0") && push!(errors, "$name: rho0 is now rho_s, the grains' density (the discretum's is " *
                                              "(1 − n0) rho_s + n0 ρw; a dry body: n0 = 0, rho_s its density)")
    end
    haskey(case.settings.run, "analysis") &&
        push!(errors, "run.analysis is no longer read: the run is its periods, [[settings.sequence]] (analysis = static, quasi-static or dynamic)")
    return out
end

# each period: solvable, its values of their fields' types, its keys read; the periods
function check_periods!(out, case, physics)
    (; errors, warnings, info) = out
    periods = try case_periods(case) catch err
        err isa ArgumentError || rethrow()
        push!(errors, err.msg); Dict{String,Any}[]
    end
    fields = case_catalog().sequence
    for (k, p) ∈ enumerate(periods)
        try
            analysis = period_option(case, p, "analysis")
            U = derived_unknowns(physics, analysis != "static")    # what the problem derives (`period_unknowns`)
            if !isempty(physics) && (U, analysis) ∉ get_solvable_periods()
                why = analysis == "static" && :u ∉ physics ? ": no time elapses in an equilibrium, so nothing evolves" : ""
                push!(errors, "period $k: a $analysis analysis of a $(physics_name(U)) problem: not yet$why")
            end
            for f ∈ fields                                    # each value of its field's type
                period_option(case, p, f.key)
            end
            unread = setdiff(dotted_keys(p), [f.key for f ∈ fields])
            unused = analysis == "static" ? "steps.dt" : "steps.load_steps"    # the other kind of period's steps
            unused ∈ dotted_keys(p) && push!(unread, unused)
            analysis == "static" && "ramp" ∈ dotted_keys(p) && push!(unread, "ramp")   # an equilibrium: in full
            isempty(unread) || push!(warnings, "period $k: $(join(sort(collect(unread)), ", ")) not read ($analysis)")
        catch err
            err isa ArgumentError || rethrow()
            push!(errors, "period $k: $(err.msg)")
        end
    end
    return periods
end

# what `case_groups` refuses, as far as known without the mesh, and values a group's kind does not read
function check_groups!(out, case)
    (; errors, warnings, info) = out
    for g ∈ case.layout.groups                                # what case_groups refuses, as far as known without the mesh
        kind = group_kind(case, g)
        vals = group_values(case, g)
        odd  = setdiff(keys(get(case.settings.group_values, g.name, Dict{String,Any}())), keys(vals))
        isempty(odd) || push!(warnings, "group \"$(g.name)\": $(join(sort(collect(odd)), ", ")) not read (a $kind group)")
        try group_condition(case, g) catch err               # an unknown kind, a value missing (the condition's own)
            err isa ArgumentError || rethrow()
            push!(errors, err.msg)
            continue
        end
        if kind == "roller" && g.shape isa Spot
            push!(errors, "group \"$(g.name)\": a roller on one node has no direction to slide along (use fixed, or pick several nodes)")
        end
    end
    return out
end

# the sides' kinds (`case_sides`) and names
function check_sides!(out, case)
    (; errors, warnings, info) = out
    for (sd, kind) ∈ case.settings.sides                     # the sides' kinds (`case_sides`), and their names
        if sd ∉ get_side_names()
            push!(warnings, "side \"$sd\" not read: the domain's sides are $(join(get_side_names(), ", "))")
        elseif kind ∉ get_side_kinds()
            push!(errors, side_kind_error(sd, kind))
        end
    end
    return out
end

# the history as built (`case_discretization_plan`, `case_evolution`, `sequence`: what the constructors refuse), and
# remeshing a consolidation
function check_plan!(out, case, physics, periods)
    (; errors, warnings, info) = out
    if isempty(errors) && !isempty(physics) && !isempty(case.layout.zones) && length(case.layout.L) == 2   # the history as built
        try                                                  # the discretization, the evolution and its steps
            case_discretization_plan(case)
            check_conditions(case_space(case), case_unknowns(case), case_conditions(case); who="check_case")
            sequence(case_evolution(case); steps=[case_time_steps(case, p) for p ∈ case_periods(case)])
        catch err
            err isa ArgumentError || rethrow()
            push!(errors, err.msg)
        end
    end
    if case_option(case, "mesh.remesh") == "on" && any(p -> period_option(case, p, "analysis") != "static", periods) &&
       :u ∈ physics && :pw ∈ physics                         # `case_solver`: a consolidation does not remesh (a rigid
                                                             # body has nothing to remesh)
        push!(warnings, "mesh.remesh: a consolidation does not remesh (not yet): its periods in time run on the " *
                        "mesh as it deforms")
    end
    return out
end

# what nothing reads: the groups of a physics switched off, more groups than a particle holds, unknown option and zone keys
function check_unread!(out, case, cat)
    (; errors, warnings, info) = out
    f = get_unknown_fields()                                 # the groups of a physics switched off: kept by the
    for k ∈ keys(f)                                          # window, not read (until 2026-11-18 said of the thermal ones only)
        word, type = getfield(f, k).word, getfield(f, k).condition
        case_option(case, "$word.status") == "on" && continue
        kinds = condition_kinds(type)
        odd = [g.name for g ∈ case.layout.groups if group_kind(case, g) ∈ kinds]
        isempty(odd) || push!(warnings, "$word groups ($(join(odd, ", "))) are not read with $word.status off")
    end
    length(case.layout.groups) ≤ max_groups() ||
        push!(errors, "at most $(max_groups()) groups of nodes, got $(length(case.layout.groups))")
    known = Set(f.key for f ∈ cat.options)                   # keys nothing reads: a typo gives the default silently
    for key ∈ dotted_keys(case.settings.options)
        key ∈ known || any(e -> occursin(key, e), errors) || push!(warnings, "option $key not read (no such option)")
    end
    zkeys = Set(f.key for f ∈ cat.zone)
    names = Set(z.name for z ∈ case.layout.zones)
    for (where, vals) ∈ [("defaults", case.settings.defaults); [("zone $z", v) for (z, v) ∈ case.settings.zones]]
        if startswith(where, "zone ") && where[6:end] ∉ names
            push!(warnings, "$where: no such zone in the layout, its values not read")
            continue
        end
        odd = [k for k ∈ keys(vals) if k ∉ zkeys && !any(e -> occursin(k, e), errors)]
        isempty(odd) || push!(warnings, "$where: $(join(sort(odd), ", ")) not read (no such zone value)")
    end
    return out
end

# the mesh asked for, without meshing: its elements, nodes and degrees of freedom (`info`), or why not
function case_size!(out, case, el)
    (; errors, warnings, info) = out
    try
        length(case.layout.L) == 2 || throw(ArgumentError("PFEMlasm is 2D (x–z): this layout is $(length(case.layout.L))D"))
        p = PFEMDraw.partition(case; background=false)
        isempty(p.regions) && throw(ArgumentError("no zone to mesh: draw a zone"))
        zs = zone_sizes(case, p)
        N  = sum(zs.N)                                     # nodes of a large mesh: V ≈ N/2, edges ≈ 3N/2, one bubble each
        NN = nodes_per_element(el)
        nn = round(Int, N / 2 + (NN ≥ 6 ? 3N / 2 : 0) + (NN == 7 ? N : 0))
        np = case_option(case, "solver.formulation") == "mixed" && has_pressure(el) ? round(Int, 3N) : 0
        push!(info, "$(round(Int, N)) elements of $(element_label(el)) asked: ≈ $nn nodes, ≈ $(2nn + np) degrees of freedom" *
                    (np > 0 ? " ($np pressure)" : ""))
        for (k, z) ∈ enumerate(case.layout.zones)
            push!(info, "$(z.name): $(round(Int, zs.N[k])) elements, h ≈ $(round(zs.h[k]; sigdigits=3)) m")
        end
    catch err
        msg = err isa ArgumentError ? err.msg : sprint(showerror, err)
        msg ∈ errors || push!(errors, msg)                   # the plan's, listed once
    end
    return out
end

# an entry's keys, a nested table's as `table.key` (the catalog's form)
function dotted_keys(d::AbstractDict, prefix="")
    keys_ = String[]
    for (k, v) ∈ d
        v isa AbstractDict ? append!(keys_, dotted_keys(v, prefix * k * ".")) : push!(keys_, prefix * k)
    end
    return keys_
end
