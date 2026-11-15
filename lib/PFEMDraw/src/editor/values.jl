# Copied from EasyDraw.jl @ 7cca3ad : src/editor/values.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# The window's values: the settings being assigned with what a catalog offers (each zone's values, their defaults, the
# sides' boundary kinds, the options, the run settings) and their own undo. They know the zones only by id (a
# `DrawnRegion`'s), so that a zone's values follow it when it is renamed and come back when it is undone; the names
# are the geometry's, read when the settings are written out (`current_settings`).

# an undo step of the values: the zones' values, the defaults, the sides and the groups of nodes as they were
struct ValuesSnapshot
    zones    :: Dict{Int,Dict{String,Any}}
    defaults :: Dict{String,Any}
    sides    :: Dict{String,String}
    groups   :: Vector{Zone}                                 # PFEM
    kinds    :: Dict{String,String}
    gvalues  :: Dict{String,Dict{String,Any}}
end

"""
    Values(settings, catalog, ids; groups=[], status=Ref(""))

The settings a window assigns, from `settings`, with what `catalog` (a `Catalog`, or a `Dict` shaped like its TOML)
offers; `ids` maps each zone's name to its id in the window's geometry; `groups` are the layout's groups of nodes
(PFEM: picked on the Mesh page, so they live with the values and their undo, shapes and kinds together).

# Fields
- `catalog::Catalog`: what the window offers.
- `zones::Dict{Int,Dict{String,Any}}`: each zone's values, by zone id, then by key (SI): all of them, those the catalog
  lists shown, the others carried through. A deleted zone's stay, for undo.
- `defaults::Dict{String,Any}`: the settings' own defaults of the zone values, over the catalog's.
- `sides::Dict{String,String}`: a boundary kind per side.
- `options::Dict{String,Any}`: the options ticked, nested by the parts of their keys.
- `run::Dict{String,Any}`: the run settings, by key; with the catalog's steps fields (PFEM), the periods' steps under
  `"steps"`, a vector of each one's values by key (a value not set: the field's default).
- `time::Dict{String,Any}`: the model's time (PFEM): with the catalog's period fields, the periods under `"period"`,
  a vector of each period's values by key, paired in order with their steps.
- `section::String`: the options page shown.
- `groups::Vector{Zone}`: the groups of nodes picked (PFEM), each a name and the shape picked.
- `kinds::Dict{String,String}`: each group's kind, by name.
- `gvalues::Dict{String,Dict{String,Any}}`: each group's values, by name, then by key (the catalog's `group_fields`).
- `history`, `future::Vector{ValuesSnapshot}`: undo and redo (the zones' values, the defaults, the sides, the groups).
- `status::Base.RefValue{String}`: where its edits report (the window's status line).
"""
Base.@kwdef mutable struct Values
    catalog  :: Catalog
    zones    :: Dict{Int,Dict{String,Any}}
    defaults :: Dict{String,Any}
    sides    :: Dict{String,String}
    options  :: Dict{String,Any}
    run      :: Dict{String,Any}
    section  :: String
    time     :: Dict{String,Any}                               = Dict{String,Any}()      # PFEM
    groups   :: Vector{Zone}                                   = Zone[]                  # PFEM
    kinds    :: Dict{String,String}                            = Dict{String,String}()
    gvalues  :: Dict{String,Dict{String,Any}}                  = Dict{String,Dict{String,Any}}()
    history  :: Vector{ValuesSnapshot}                         = ValuesSnapshot[]
    future   :: Vector{ValuesSnapshot}                         = ValuesSnapshot[]
    status   :: Base.RefValue{String}                          = Ref("")
end
function Values(s::Settings, catalog, ids::AbstractDict; groups=Zone[], status::Base.RefValue{String}=Ref(""))
    catalog = Catalog(catalog)                               # a Catalog, or a Dict shaped like its TOML
    sides = isempty(catalog.boundary) ? copy(s.sides) : merge(Dict(side => catalog.side for side ∈ side_names(2)), s.sides)
    run   = merge(Dict{String,Any}(f.key => f.default for f ∈ catalog.run if !isnothing(f.default)), deepcopy(s.run))
    zones = Dict{Int,Dict{String,Any}}(ids[name] => copy(v) for (name, v) ∈ s.zones)
    secs  = sections(catalog)
    return Values(; catalog, zones, defaults=copy(s.defaults), sides, options=deepcopy(s.options), run,
                    section=isempty(secs) ? "" : first(secs), groups=collect(Zone, groups), kinds=copy(s.groups),
                    gvalues=deepcopy(s.group_values), time=deepcopy(s.time), status)
end

function snapshot(v::Values)
    return ValuesSnapshot(deepcopy(v.zones), copy(v.defaults), copy(v.sides), copy(v.groups), copy(v.kinds), deepcopy(v.gvalues))
end
function checkpoint!(v::Values, before=snapshot(v))
    push!(v.history, before); length(v.history) > 200 && popfirst!(v.history); empty!(v.future)
    return v
end
function restore!(v::Values, from, to)
    isempty(from) && return v
    push!(to, snapshot(v)); s = pop!(from)
    v.zones, v.defaults, v.sides, v.groups, v.kinds, v.gvalues = s.zones, s.defaults, s.sides, s.groups, s.kinds, s.gvalues
    return v
end
undo!(v::Values) = restore!(v, v.history, v.future)
redo!(v::Values) = restore!(v, v.future, v.history)

# ---- PFEM: groups of nodes (the Mesh page): each an undo step

"Add a group of nodes picked with `shape`, of the catalog's group kind `j`, named `group n` (the first free n); its name."
function add_group!(v::Values, shape::AbstractShape, j::Integer)
    1 ≤ j ≤ length(v.catalog.groups) || throw(ArgumentError("no group kind $j"))
    names = Set(g.name for g ∈ v.groups)
    n = 1
    while "group $n" ∈ names
        n += 1
    end
    checkpoint!(v)
    name = "group $n"
    v.groups = [v.groups; Zone(name, shape)]
    v.kinds = merge(v.kinds, Dict(name => v.catalog.groups[j]))
    return name
end
"Set group `k`'s kind to the catalog's group kind `j`."
function set_group_kind!(v::Values, k::Integer, j::Integer)
    (1 ≤ k ≤ length(v.groups) && 1 ≤ j ≤ length(v.catalog.groups)) || return v
    checkpoint!(v)
    v.kinds = merge(v.kinds, Dict(v.groups[k].name => v.catalog.groups[j]))
    return v
end
"Rename group `k` to `text` (stripped); refused, with a status message, when blank or another group's name."
function rename_group!(v::Values, k::Integer, text::AbstractString)
    1 ≤ k ≤ length(v.groups) || return v
    name, old = strip(text), v.groups[k].name
    name == old && return v
    if isempty(name) || any(g -> g.name == name, v.groups)
        v.status[] = isempty(name) ? "A group needs a name." : "There is already a group \"$name\"."
        return v
    end
    checkpoint!(v)
    v.groups = [i == k ? Zone(name, g.shape) : g for (i, g) ∈ enumerate(v.groups)]
    kinds = copy(v.kinds)
    haskey(kinds, old) && (kinds[name] = pop!(kinds, old))
    v.kinds = kinds
    gv = copy(v.gvalues)
    haskey(gv, old) && (gv[name] = pop!(gv, old))
    v.gvalues = gv
    return v
end
"Delete group `k`."
function delete_group!(v::Values, k::Integer)
    1 ≤ k ≤ length(v.groups) || return v
    checkpoint!(v)
    name = v.groups[k].name
    v.groups = [g for (i, g) ∈ enumerate(v.groups) if i != k]
    v.kinds = filter(((n, _),) -> n != name, v.kinds)
    v.gvalues = filter(((n, _),) -> n != name, v.gvalues)
    return v
end

"""
    set_group_value!(values, k, key, text) -> values

Set group `k`'s value `key` (one of the catalog's `group_fields`) to the number `text` holds, in the field's shown unit
(divided by its `scale`); a blank `text` removes it. A text that is not a finite number is refused with a status
message. An undo step.
"""
function set_group_value!(v::Values, k::Integer, key::AbstractString, text::AbstractString)
    1 ≤ k ≤ length(v.groups) || return v
    f = field(v.catalog.group_fields, key)
    name, t = v.groups[k].name, strip(text)
    x = isempty(t) ? nothing : tryparse(Float64, t)
    if !isempty(t) && (isnothing(x) || !isfinite(x))
        v.status[] = "$(f.label): \"$t\" is not a number."
        return v
    end
    checkpoint!(v)
    vals = copy(get(v.gvalues, name, Dict{String,Any}()))
    isnothing(x) ? delete!(vals, String(key)) : (vals[String(key)] = x / f.scale)
    v.gvalues = merge(v.gvalues, Dict(name => vals))
    return v
end

# whether a group's value is shown: its field's `show_if` lists the group's kind under "kind" (or nothing)
function group_field_shown(v::Values, f::Field, kind)
    return meets(f, k -> k == "kind" ? kind : current(v, k))
end

# the zone values' defaults: the catalog's, the settings' own over them
zone_defaults(v::Values) = merge(Dict{String,Any}(f.key => f.default for f ∈ v.catalog.zone if !isnothing(f.default)), v.defaults)
# zone `id`'s values (none yet: empty)
zone_values(v::Values, id) = get(v.zones, id, Dict{String,Any}())

"""
    set_prop!(values, id, key, text)

Set zone `id`'s value `key` to the number in `text`, in the field's shown unit (`scale`); a blank or invalid text
removes it (the zone then takes the default). An undo step.
"""
function set_prop!(v::Values, id, key, text)
    id == 0 && return v
    x = number(text)
    new = isnothing(x) ? nothing : x/field(v.catalog.zone, key).scale
    get(zone_values(v, id), key, nothing) == new && return v
    checkpoint!(v)
    z = get!(v.zones, id, Dict{String,Any}())
    isnothing(new) ? delete!(z, key) : (z[key] = new)
    return v
end
"""
    set_default!(values, key, text)

Set the default of zone property `key`, the value a zone gets where it sets none, to the number in `text` in the
field's shown unit (`scale`); a blank or invalid text restores the catalog's default. An undo step.
"""
function set_default!(v::Values, key, text)
    x = number(text)
    new = isnothing(x) ? nothing : x/field(v.catalog.zone, key).scale
    get(v.defaults, key, nothing) == new && return v
    checkpoint!(v)
    isnothing(new) ? delete!(v.defaults, key) : (v.defaults[key] = new)
    return v
end
"Set the boundary kind of `side` to `kind`, one of the catalog's (an undo step)."
function set_bc!(v::Values, side, kind)
    (side ∈ side_names(3) && string(kind) ∈ v.catalog.boundary) || return v
    get(v.sides, side, nothing) == string(kind) && return v
    checkpoint!(v); v.sides[side] = string(kind)
    return v
end

# ---- options: rows by key ("basis.which", "output.what.point.solid"), stored nested in `v.options` by its parts

# an option's section and the rest of its key
key_path(key) = (k = split(key, "."); (String(k[1]), String.(k[2:end])))
option_field(v::Values, key) = field(v.catalog.options, key)
# the current value of an option (its override, else its default) or a run setting
function current(v::Values, key)
    i = findfirst(f -> f.key == key, v.catalog.options)
    isnothing(i) && return get(v.run, key, nothing)
    return something(getoption(v.options, key_path(key)...), Some(v.catalog.options[i].default))
end
# whether a field is shown: one of its `show_if` conditions holds (each of its keys has one of the listed values)
function shown(v::Values, f::Field)
    return meets(f, k -> current(v, k))
end

# pick value j of a drop-down row (ticks it)
function set_option!(v::Values, key, j)
    f = option_field(v, key)
    setoption!(v.options, key_path(key)..., f.values[Int(j)])
    return v
end
# type a value into a numeric row (ticks it); an invalid text is ignored
function type_option!(v::Values, key, text)
    f = option_field(v, key)
    x = try field_value(f, text) catch; return v end
    setoption!(v.options, key_path(key)..., x)
    return v
end
# tick or untick a row (unticked: the default again)
function tick_option!(v::Values, key, on::Bool)
    f, (sec, path) = option_field(v, key), key_path(key)
    on ? setoption!(v.options, sec, path, something(getoption(v.options, sec, path), Some(f.default))) : deleteoption!(v.options, sec, path)
    return v
end
# tick or untick value i of a list row (ticks the row)
function tick_value!(v::Values, key, i, on::Bool)
    f, (sec, path) = option_field(v, key), key_path(key)
    cur = something(getoption(v.options, sec, path), f.default)
    new = on ? union(cur, [f.values[Int(i)]]) : setdiff(cur, [f.values[Int(i)]])
    setoption!(v.options, sec, path, [x for x ∈ f.values if x ∈ new])                # in the listed order
    return v
end
function set_section!(v::Values, i)
    v.section = sections(v.catalog)[Int(i)]
    return v
end

# ---- run settings: typed (an invalid value is ignored), or picked from a drop-down

function set_run!(v::Values, key, text)
    f = field(v.catalog.run, key)
    x = try field_value(f, strip(text)) catch; return v end
    v.run[key] = x
    return v
end
function pick_run!(v::Values, key, j)
    v.run[key] = field(v.catalog.run, key).values[Int(j)]
    return v
end

# ---- PFEM: the model's periods and their steps (the Workflow page), paired in order, each a Dict of its values; like
# the run settings, not undo steps

"Each period's steps (its time discretization): each one's values, by key (none: an empty vector)."
period_steps(v::Values) = get(v.run, "steps", Dict{String,Any}[])
"The model's periods: each period's values, by key (none: an empty vector)."
periods(v::Values) = get(v.time, "period", Dict{String,Any}[])
"The number of boxes on the Workflow page: periods paired with their steps, the longer list's length."
workflow_length(v::Values) = max(length(period_steps(v)), length(periods(v)))
# entry `i` of the list `key` of `d`, the list grown to `i` with empty ones as needed (one list may be the shorter)
function grown_entry(d, key, i::Integer)
    list = get!(d, key, Dict{String,Any}[])
    while length(list) < i
        push!(list, Dict{String,Any}())
    end
    return list[i]
end
# a value of a period's or its steps' entry `st`: its own, else its field's default
entry_value(st, f::Field) = get(st, f.key, f.default)
"""
    period_shown(values, i, f) -> Bool

Whether field `f` of box `i` (a period's or its steps') is shown: one of its conditions holds, the values of period `i`
and its steps read before the options.
"""
function period_shown(v::Values, i::Integer, f::Field)
    p  = i ≤ length(periods(v)) ? periods(v)[i] : Dict{String,Any}()
    st = i ≤ length(period_steps(v)) ? period_steps(v)[i] : Dict{String,Any}()
    function lookup(k)
        j = findfirst(g -> g.key == k, v.catalog.period)
        isnothing(j) || return entry_value(p, v.catalog.period[j])
        j = findfirst(g -> g.key == k, v.catalog.steps)
        isnothing(j) || return entry_value(st, v.catalog.steps[j])
        return current(v, k)
    end
    return meets(f, lookup)
end
"Add a period and its steps at the end, their drop-downs at their defaults."
function add_period!(v::Values)
    n = workflow_length(v)
    menus(fields) = Dict{String,Any}(f.key => f.default for f ∈ fields if f.kind == :menu && !isnothing(f.default))
    isempty(v.catalog.steps) || (v.run["steps"] = [period_steps(v); [Dict{String,Any}() for _ ∈ length(period_steps(v))+1:n]; menus(v.catalog.steps)])
    isempty(v.catalog.period) || (v.time["period"] = [periods(v); [Dict{String,Any}() for _ ∈ length(periods(v))+1:n]; menus(v.catalog.period)])
    return v
end
"Remove period `i` with its steps."
function remove_period!(v::Values, i::Integer)
    1 ≤ i ≤ workflow_length(v) || return v
    i ≤ length(period_steps(v)) && (v.run["steps"] = [st for (k, st) ∈ enumerate(period_steps(v)) if k != i])
    i ≤ length(periods(v)) && (v.time["period"] = [p for (k, p) ∈ enumerate(periods(v)) if k != i])
    return v
end
"Move period `i` with its steps by `d` places (−1 up, 1 down), within the list."
function move_period!(v::Values, i::Integer, d::Integer)
    n, j = workflow_length(v), i + d
    (1 ≤ i ≤ n && 1 ≤ j ≤ n) || return v
    for (fields, dict, key) ∈ ((v.catalog.steps, v.run, "steps"), (v.catalog.period, v.time, "period"))
        isempty(fields) && continue
        grown_entry(dict, key, n)                            # as long as the boxes
        s = copy(dict[key]); s[i], s[j] = s[j], s[i]; dict[key] = s
    end
    return v
end
# box `i`'s field `key`: the catalog's period field and the period's values, or the steps field and the steps'
function box_field(v::Values, i::Integer, key)
    j = findfirst(f -> f.key == key, v.catalog.period)
    isnothing(j) || return v.catalog.period[j], grown_entry(v.time, "period", i)
    return field(v.catalog.steps, key), grown_entry(v.run, "steps", i)
end
"Type `text` into box `i`'s field `key` (its period's or its steps'); an invalid text is ignored, a blank one restores the default."
function set_period!(v::Values, i::Integer, key, text)
    1 ≤ i ≤ workflow_length(v) || return v
    f, st = box_field(v, i, key)
    isempty(strip(text)) && (delete!(st, f.key); return v)
    x = try field_value(f, strip(text)) catch; return v end
    st[f.key] = x
    return v
end
"Pick value `j` of box `i`'s drop-down `key` (its period's or its steps')."
function pick_period!(v::Values, i::Integer, key, j)
    1 ≤ i ≤ workflow_length(v) || return v
    f, st = box_field(v, i, key)
    st[key] = f.values[Int(j)]
    return v
end

"""
    load_catalog!(values, file)

"Load catalog…" (Options page): what the window offers from now on, from a catalog's TOML file (e.g. a solver's own,
`read_catalog`). Nothing assigned is lost: each zone keeps all its values, those the new catalog lists shown, the
others carried through; the option overrides and run settings it lists are kept where still valid, the old catalog's
others dropped, run settings neither lists (a host's own) kept; a side whose kind it lacks takes its default (also in
the undo steps). Loading is not undone by undo: load the previous catalog back. A file that is not a catalog is
reported and changes nothing.
"""
function load_catalog!(v::Values, file)
    c = try Catalog(String(file)) catch err
        v.status[] = "Catalog not loaded: " * sprint(showerror, err); return v
    end
    valid(f, x) = isnothing(x) ? nothing : (try field_value(f, x) catch; nothing end)
    options = Dict{String,Any}()
    for f ∈ c.options
        x = valid(f, getoption(v.options, key_path(f.key)...))
        isnothing(x) || setoption!(options, key_path(f.key)..., x)
    end
    old = Set(f.key for f ∈ v.catalog.run)
    run = Dict{String,Any}(k => x for (k, x) ∈ v.run if k ∉ old)
    for f ∈ c.run
        x = something(valid(f, get(v.run, f.key, nothing)), f.default, Some(nothing))
        isnothing(x) || (run[f.key] = x)
    end
    if !isempty(c.boundary)                                  # a side of a kind it lacks: its default (also in the undo steps)
        for sides ∈ [[v.sides]; [s.sides for s ∈ v.history]; [s.sides for s ∈ v.future]]
            foreach(s -> get(sides, s, "") ∈ c.boundary || (sides[s] = c.side), collect(keys(sides)))
        end
    end
    v.catalog, v.options, v.run, v.section = c, options, run, isempty(sections(c)) ? "" : first(sections(c))
    v.status[] = "Catalog $(basename(String(file))) loaded: zone properties $(length(c.zone)), options $(length(c.options)), run settings $(length(c.run))."
    return v
end

"""
    current_settings(values, regions, D) -> Settings

The settings assigned, for zones `regions` (the geometry's: their ids and current names) in a `D`-dimensional domain:
each zone's values under its name, the defaults (the catalog's with the settings' own), the sides the domain has, the
options and the run settings.
"""
function current_settings(v::Values, regions, D)
    zones = Dict(rg.name => copy(zone_values(v, rg.id)) for rg ∈ regions)
    return Settings(; zones=filter(((_, x),) -> !isempty(x), zones), defaults=zone_defaults(v),
                      sides=filter(((s, _),) -> s ∈ side_names(D), v.sides), options=deepcopy(v.options), run=deepcopy(v.run),
                      groups=filter(((g, _),) -> any(z -> z.name == g, v.groups), v.kinds),
                      group_values=filter(((g, x),) -> !isempty(x) && any(z -> z.name == g, v.groups), v.gvalues),
                      time=deepcopy(v.time))
end
