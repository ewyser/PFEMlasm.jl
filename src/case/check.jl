# Checking a case before it is run (`check_case`): what the drawing window's Create page lists.

"""
    check_case(case) -> (; errors, warnings, info)

Checks a case without meshing it and returns what the drawing window's Create page lists: `errors`, `warnings` and
`info`, each a vector of strings. `run_case` refuses a case with errors. The errors:
- keys of a case file older than 2026-11-20, not by part; then nothing else is checked (`test/case/convert.jl`
  converts the file);
- an option or zone value its catalog field does not take (`case_option`, `zone_value`); then nothing
  else is checked, since the rest reads them;
- no physics, `sequence.remesh_angle` above 90°, a 3D layout, nothing to mesh, and a saturated body or the mixed
  formulation on an element without a pressure (T3, T6);
- a group of an unknown kind or missing a value its kind needs, a roller group picked by a click (one node: no
  direction), more than 64 groups, a side of a kind that is not a side's. A box or lasso holding one node is found
  only once meshed (`case_groups`);
- a period whose analysis the case's physics cannot run yet (`get_solvable_periods`, for the fields that evolve over
  it, `derived_unknowns`): an equilibrium of heat or flow alone, over which nothing evolves, or with pore water, which
  is not separated from the flow; a period's value its field does not take (`period_option`);
- what the continuum and its discretization refuse (`case_discretization_plan`, `case_evolution`, `sequence`): a ramp
  after the first period, a step that is not positive, ….

The warnings are for settings nothing reads (a key the catalog does not have, a period's steps of the other kind, a
side's name that is not one, the groups of a field switched off) and for remeshing on with a consolidation, which
does not remesh. The info gives the number of elements asked, with its nodes and degrees of freedom, and each zone's
number of elements and element size.
"""
function check_case(case::Case)
    out = (; errors=String[], warnings=String[], info=String[])
    cat = case_catalog()
    check_legacy!(out, case)                                 # keys not by part: every value would be a default
    isempty(out.errors) || return out
    check_values!(out, case, cat)                            # values of their fields' types first: the rest reads them
    isempty(out.errors) || return out
    el, physics = case_element(case), case_unknowns(case)
    check_setup!(out, case, el, physics)
    periods = check_periods!(out, case, physics)
    check_groups!(out, case)
    check_sides!(out, case)
    check_plan!(out, case, physics, periods)
    check_unread!(out, case, cat)
    case_size!(out, case, el)
    return out
end

# an error for each option and zone value its catalog field does not take (`case_option`, `zone_value`)
function check_values!(out, case, cat)
    (; errors, warnings, info) = out
    for f ∈ cat.options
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
    return out
end

# the remesh angle, a P2+ element for a saturated body, some physics switched on
function check_setup!(out, case, el, physics)
    (; errors, warnings, info) = out
    case_option(case, "sequence.remesh_angle") ≤ 90 || push!(errors, "sequence.remesh_angle = $(case_option(case, "sequence.remesh_angle"))° is above 90°")
    :pw ∈ physics && :u ∈ physics && !has_pressure(el) &&
        push!(errors, "a saturated case needs a P2+ element (T7 or T7straight: displacement, total and pore pressure), not $(element_label(el))")
    isempty(physics) && push!(errors, "no physics: turn on the mechanical, thermal or hydraulic one (Physics page)")
    return out
end

# a case file older than 2026-11-20, its keys not by part (`mesh.element`, a zone's `E`): refused with the converter's
# name, since read by part it would silently take every default
function check_legacy!(out, case)
    (; errors, warnings, info) = out
    parts = ("material", "fields", "evolution", "discretization", "sequence", "output")
    old = [k for k ∈ keys(case.settings.options) if k ∉ parts]
    for vals ∈ [[case.settings.defaults]; collect(values(case.settings.zones))]
        append!(old, [k for k ∈ keys(vals) if first(split(k, '.')) ∉ parts])
    end
    append!(old, [k for p ∈ case.settings.sequence for k ∈ keys(p) if k ∉ parts])
    append!(old, ["run.$k" for k ∈ keys(case.settings.run)])
    isempty(old) || push!(errors, "keys of a case file before 2026-11-20 ($(join(sort(unique(old)), ", "))): the keys " *
                                  "are by part now (material, fields, evolution, discretization, sequence, output); " *
                                  "convert the file (test/case/convert.jl)")
    return out
end

# each period solvable, its values of their fields' types, its keys read; returns the periods
function check_periods!(out, case, physics)
    (; errors, warnings, info) = out
    periods = try case_periods(case) catch err
        err isa ArgumentError || rethrow()
        push!(errors, err.msg); Dict{String,Any}[]
    end
    fields = case_catalog().sequence
    for (k, p) ∈ enumerate(periods)
        try
            analysis = period_option(case, p, "evolution.analysis")
            U = derived_unknowns(physics, analysis != "static")    # what the problem derives (`period_unknowns`)
            if !isempty(physics) && (U, analysis) ∉ get_solvable_periods()
                why = analysis == "static" && :u ∉ physics ? ": no time elapses in an equilibrium, so nothing evolves" : ""
                push!(errors, "period $k: a $analysis analysis of $(fields_name(U)): not yet$why")
            end
            for f ∈ fields                                    # each value of its field's type
                period_option(case, p, f.key)
            end
            unread = setdiff(dotted_keys(p), [f.key for f ∈ fields])
            unused = analysis == "static" ? "sequence.dt" : "sequence.load_steps"   # the other kind of period's steps
            unused ∈ dotted_keys(p) && push!(unread, unused)
            analysis == "static" && "evolution.ramp" ∈ dotted_keys(p) && push!(unread, "evolution.ramp")   # no ramp
            isempty(unread) || push!(warnings, "period $k: $(join(sort(collect(unread)), ", ")) not read ($analysis)")
        catch err
            err isa ArgumentError || rethrow()
            push!(errors, "period $k: $(err.msg)")
        end
    end
    return periods
end

# what `case_groups` refuses, as far as it is known without the mesh, and the values a group's kind does not read
function check_groups!(out, case)
    (; errors, warnings, info) = out
    for g ∈ case.layout.groups
        kind = group_kind(case, g)
        vals = group_values(case, g)
        odd  = setdiff(keys(get(case.settings.group_values, g.name, Dict{String,Any}())), keys(vals))
        isempty(odd) || push!(warnings, "group \"$(g.name)\": $(join(sort(collect(odd)), ", ")) not read (a $kind group)")
        try group_condition(case, g) catch err               # an unknown kind, a value missing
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
    for (sd, kind) ∈ case.settings.sides
        if sd ∉ get_side_names()
            push!(warnings, "side \"$sd\" not read: the domain's sides are $(join(get_side_names(), ", "))")
        elseif kind ∉ get_side_kinds()
            push!(errors, side_kind_error(sd, kind))
        end
    end
    return out
end

# what the constructors refuse as the case is built (`case_discretization_plan`, the conditions, `case_evolution`,
# `sequence`), and remeshing on with a consolidation
function check_plan!(out, case, physics, periods)
    (; errors, warnings, info) = out
    if isempty(errors) && !isempty(physics) && !isempty(case.layout.zones) && length(case.layout.L) == 2
        try
            case_discretization_plan(case)
            check_conditions(case_space(case), case_unknowns(case), case_conditions(case); who="check_case")
            sequence(case_evolution(case); steps=[case_time_steps(case, p) for p ∈ case_periods(case)])
        catch err
            err isa ArgumentError || rethrow()
            push!(errors, err.msg)
        end
    end
    if case_option(case, "sequence.remesh") == "on" && any(p -> period_option(case, p, "evolution.analysis") != "static", periods) &&
       :u ∈ physics && :pw ∈ physics                         # `case_solver`: a consolidation does not remesh (a rigid
                                                             # body has nothing to remesh)
        push!(warnings, "sequence.remesh: a consolidation does not remesh (not yet): its periods in time run on the " *
                        "mesh as it deforms")
    end
    return out
end

# what nothing reads: the groups of a field switched off, unknown option and zone keys; and more groups than a particle
# holds
function check_unread!(out, case, cat)
    (; errors, warnings, info) = out
    f = get_unknown_fields()                                 # the groups of a field switched off: kept by the
    for k ∈ keys(f)                                          # window, not read
        word, type = getfield(f, k).word, getfield(f, k).condition
        case_option(case, "fields.$k") == "on" && continue
        kinds = condition_kinds(type)
        odd = [g.name for g ∈ case.layout.groups if group_kind(case, g) ∈ kinds]
        isempty(odd) || push!(warnings, "$word groups ($(join(odd, ", "))) are not read with fields.$k off")
    end
    length(case.layout.groups) ≤ max_places() ||
        push!(errors, "at most $(max_places()) groups of nodes, got $(length(case.layout.groups))")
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

# the mesh asked for, without meshing: its elements, nodes and degrees of freedom (`info`), or why there is none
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
        np = case_option(case, "discretization.formulation") == "mixed" && has_pressure(el) ? round(Int, 3N) : 0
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
