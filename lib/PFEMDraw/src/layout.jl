# Copied from EasyDraw.jl @ 7cca3ad : src/layout.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
"""
    Zone

A named part of a model's geometry: the points in its shape. Where zones overlap, a point belongs to the last zone
that contains it. A zone's values (a material, say) are not part of it: they are in the [`Settings`](@ref), under its
name.

# Fields
- `name::String`: the zone's name, unique in its layout.
- `shape::AbstractShape`: its [`Polygon`](@ref), [`Block`](@ref), [`Ball`](@ref) or [`Region`](@ref).

# Constructors
    Zone(name, shape)

# Throws
- `ArgumentError`: when values are given as keywords (`Zone(name, shape; E=1)`, as before `Settings`): they go in the
  settings.

# Examples
```jldoctest
julia> z = Zone("lens", Ball([5, 2], 1.0));

julia> z.name, inside(z.shape, (5.0, 2.5))
("lens", true)
```

See also [`Layout`](@ref), [`Settings`](@ref), [`zone_at`](@ref).
"""
struct Zone
    name  :: String
    shape :: AbstractShape
    function Zone(name::AbstractString, shape::AbstractShape; values...)
        isempty(values) ||
            throw(ArgumentError("zone \"$name\": a zone is geometry only; give its values as Settings(; zones=Dict(\"$name\" => …))"))
        return new(String(name), shape)
    end
end


"""
    Layout

A model's geometry, as drawn in the window or written in code: its domain, the grid it is drawn on and its zones.
What a program needs besides (zone values, boundary kinds, options, run settings) is in its [`Settings`](@ref).

The domain is 2D (x–z) or 3D (x, y, z). A shape given in x–z extends along y, so a 3D layout of x–z shapes is a 2D
model extruded along y. The window and the functions that work in the x–z plane ([`zone_index`](@ref),
[`property`](@ref), [`points`](@ref), [`partition`](@ref), [`write_geo`](@ref)) take a 3D layout's x and z.

# Fields
- `L::Vector{Float64}`: the domain's size, `[Lx, Lz]` or `[Lx, Ly, Lz]`: the domain is `[0, Lx] × [0, Lz]`, or
  `[0, Lx] × [0, Ly] × [0, Lz]`.
- `nel::Vector{Int}`: the number of cells along each axis, in the same order.
- `ni::Int`: points per cell and axis, where the window previews points and [`points`](@ref) samples (`1`: the cell
  centres).
- `zones::Vector{Zone}`: the zones, in order (where they overlap, the later one wins), each with its own name.
- `groups::Vector{Zone}`: groups of nodes picked in the window (PFEM), each a name and the shape picked: a
  [`Block`](@ref) (a box), a [`Polygon`](@ref) (a lasso) or a [`Spot`](@ref) (a click, the node nearest to it). Their
  kinds are in the settings (`groups`). Names unique among the groups.
- `folder::String`: the folder the layout was created in (the window's Create…) or read from; `""` otherwise.

# Constructors
    Layout(; L, nel, ni=2, zones=[], groups=[], folder="")

# Throws
- `ArgumentError`: when `L` and `nel` do not have 2 or 3 entries each, a size or count is not positive, or two zones
  (or two groups) have the same name.

# Examples
```jldoctest
julia> l = Layout(; L=[100, 50], nel=[50, 25], zones=[Zone("lens", Ball([50, 20], 5.0))]);

julia> l.L, l.nel, l.ni
([100.0, 50.0], [50, 25], 2)

julia> slab = Layout(; L=[100, 10, 50], nel=[50, 5, 25], zones=l.zones);   # the same, extruded 10 m along y

julia> zone_at(slab, (50.0, 7.0, 20.0))
1
```

See also [`Settings`](@ref), [`save_layout`](@ref), [`draw`](@ref).
"""
struct Layout
    L      :: Vector{Float64}
    nel    :: Vector{Int}
    ni     :: Int
    zones  :: Vector{Zone}
    groups :: Vector{Zone}                                   # PFEM
    folder :: String
end
function Layout(; L, nel, ni::Integer=2, zones=Zone[], groups=Zone[], folder="")
    L, nel = Float64.(collect(L)), Int.(collect(nel))
    length(L) == length(nel) && length(L) ∈ (2, 3) ||
        throw(ArgumentError("L and nel need 2 entries (x, z) or 3 (x, y, z) each"))
    all(L .> 0) && all(nel .≥ 1) && ni ≥ 1 || throw(ArgumentError("L > 0, nel ≥ 1 and ni ≥ 1 are needed"))
    names = [z.name for z ∈ zones]
    twice = unique(filter(n -> count(==(n), names) > 1, names))
    isempty(twice) || throw(ArgumentError("zone names must be unique: $(join(twice, ", ")) used twice or more"))
    names = [g.name for g ∈ groups]
    twice = unique(filter(n -> count(==(n), names) > 1, names))
    isempty(twice) || throw(ArgumentError("group names must be unique: $(join(twice, ", ")) used twice or more"))
    return Layout(L, nel, Int(ni), collect(Zone, zones), collect(Zone, groups), String(folder))
end

"""
    Settings

What a program asks for besides a model's geometry, as plain data: each zone's values (by zone name), each value's
default, a boundary kind per side, the options and the run settings. The drawing window edits them with what the
program's [`Catalog`](@ref) lists; the program reads them, with the layout as a [`Case`](@ref). One set of settings may serve
several layouts whose zones have the same names, and one layout several sets of settings.

# Fields
- `zones::Dict{String,Dict{String,Any}}`: each zone's values, by zone name, then by key: `zones["rock"]["E"]`. A
  number is stored as a `Float64`, a list of numbers as a `Vector{Float64}`, anything else as given.
- `defaults::Dict{String,Any}`: each zone value's default, by key, for the zones that do not set it.
- `sides::Dict{String,String}`: a boundary kind per side: `"left"` and `"right"` (x), `"bottom"` and `"top"` (z), and
  in 3D `"front"` and `"back"` (y = 0 and y = Ly).
- `options::Dict{String,Any}`: the options set, nested by the parts of their keys: `"solver.method"` is
  `options["solver"]["method"]`. Only the options ticked in the window are there.
- `run::Dict{String,Any}`: the run settings, by key.
- `groups::Dict{String,String}`: each group of nodes' kind (PFEM), by group name.
- `group_values::Dict{String,Dict{String,Any}}`: each group's values (PFEM), by group name, then by key, as a zone's.
- `sequence::Vector{Dict{String,Any}}`: an ordered list of entries the model goes through (PFEM; a program's periods,
  stages, …, as its catalog names them), each its values by key, nested by the parts of a key (`"steps.dt"` is
  `entry["steps"]["dt"]`).

# Constructors
    Settings(; zones=Dict(), defaults=Dict(), sides=Dict(), options=Dict(), run=Dict(), groups=Dict(), group_values=Dict(),
               sequence=[])

A zone's values may be given as a `Dict` or a `NamedTuple`: `zones=Dict("rock" => (; E=5e7))`. PFEM: the options and
an entry's values may be given flat, by dotted key (`options=Dict("solver.method" => "dr")`): they are nested.

# Throws
- `ArgumentError`: when a side is not one of the six names.

# Examples
```jldoctest
julia> s = Settings(; zones=Dict("rock" => (; E=5e7)), sides=Dict("bottom" => "fixed"));

julia> s.zones["rock"]["E"], s.sides["bottom"]
(5.0e7, "fixed")
```

See also [`Layout`](@ref), [`save_settings`](@ref), [`draw`](@ref).
"""
struct Settings
    zones    :: Dict{String,Dict{String,Any}}
    defaults :: Dict{String,Any}
    sides    :: Dict{String,String}
    options  :: Dict{String,Any}
    run      :: Dict{String,Any}
    groups   :: Dict{String,String}                          # PFEM
    group_values :: Dict{String,Dict{String,Any}}            # PFEM
    sequence :: Vector{Dict{String,Any}}                     # PFEM
end
function Settings(; zones=Dict(), defaults=Dict(), sides=Dict(), options=Dict(), run=Dict(), groups=Dict(), group_values=Dict(),
                    sequence=[])
    s = Dict{String,String}(String(k) => String(v) for (k, v) ∈ pairs(sides))
    all(∈(side_names(3)), keys(s)) || throw(ArgumentError("the sides are $(side_names(3))"))
    z = Dict{String,Dict{String,Any}}(String(name) => zone_values(v) for (name, v) ∈ pairs(zones))
    g = Dict{String,String}(String(k) => String(v) for (k, v) ∈ pairs(groups))
    gv = Dict{String,Dict{String,Any}}(String(name) => zone_values(v) for (name, v) ∈ pairs(group_values))
    return Settings(z, string_keys(defaults), s, nest_keys(string_keys(options)), string_keys(run), g, gv,
                    Dict{String,Any}[nest_keys(string_keys(e)) for e ∈ sequence])
end
# PFEM: a dotted key of the options or of an entry nested by its parts (`"mesh.element" => "T7"` as
# `"mesh" => Dict("element" => "T7")`), as they are stored, so that settings written in code may give them flat
function nest_keys(d::AbstractDict)
    out = Dict{String,Any}()
    for (k, v) ∈ d
        v = v isa AbstractDict ? nest_keys(v) : v
        path = split(k, '.')
        t = out
        for p ∈ path[1:end-1]
            t = get!(t, p, Dict{String,Any}())
        end
        last = String(path[end])
        get(t, last, nothing) isa AbstractDict && v isa AbstractDict ? merge!(t[last], v) : (t[last] = v)
    end
    return out
end

# a zone's values: numbers as Float64, lists of numbers as Vector{Float64}, anything else as given
function zone_values(values)
    number_list(v) = (v isa AbstractVector || v isa Tuple) && all(x -> x isa Real, v)
    return Dict{String,Any}(String(k) => v isa Real ? Float64(v) : number_list(v) ? Float64.(collect(v)) : v
                            for (k, v) ∈ pairs(values))
end
# a nested Dict (or NamedTuple) with string keys
function string_keys(d)
    return Dict{String,Any}(String(k) => v isa AbstractDict || v isa NamedTuple ? string_keys(v) : v for (k, v) ∈ pairs(d))
end

"""
    side_names(D) -> Tuple

The sides of a `D`-dimensional domain: x is `"left"` and `"right"`, z `"bottom"` and `"top"`, and in 3D y is `"front"`
and `"back"` (y = 0 and y = Ly).
"""
function side_names(D::Integer)
    D == 3 && return ("left", "right", "front", "back", "bottom", "top")
    return ("left", "right", "bottom", "top")
end

# the domain's x and z entries, where the window and the x–z functions work (a 3D layout's shapes extend along y)
function xz_domain(l::Layout)
    return [l.L[1], l.L[end]], [l.nel[1], l.nel[end]]
end

"""
    check_settings(layout, settings) -> nothing

Whether `settings` suit `layout`: values only for zones it has, kinds only for groups it has, and only the sides its
domain has (no `"front"` or `"back"` in 2D). The functions that take both check it ([`draw`](@ref), [`save_layout`](@ref), [`property`](@ref)).

# Throws
- `ArgumentError`: when they do not.
"""
function check_settings(l::Layout, s::Settings)
    unknown = setdiff(keys(s.zones), [z.name for z ∈ l.zones])
    isempty(unknown) || throw(ArgumentError("settings for zones the layout does not have: $(join(sort(collect(unknown)), ", "))"))
    unknown = setdiff(union(keys(s.groups), keys(s.group_values)), [g.name for g ∈ l.groups])
    isempty(unknown) || throw(ArgumentError("settings for groups the layout does not have: $(join(sort(collect(unknown)), ", "))"))
    names = side_names(length(l.L))
    all(∈(names), keys(s.sides)) || throw(ArgumentError("the sides of a $(length(l.L))D layout are $(names)"))
    return nothing
end

# ---- files (PFEM: by part since 2026-11-20): the geometry in `[space]`, each value in the table of its key's part, the
# key's first part (`"material.mechanical.E"`: the part `material`); a key without a dot in the part `settings`

# the part a key belongs to (`case` for a key without a dot) and the rest of its path: `"material.mechanical.E"` → ("material", ["mechanical", "E"])
function key_part(key::AbstractString)
    parts = split(key, '.')
    length(parts) == 1 && return "case", [String(key)]
    return String(parts[1]), String.(parts[2:end])
end
# the reserved tables of a part (PFEM): its zones' values, their defaults, the sequence's entries; and the conditions'
# part's sides and groups
const PART_TABLES = ("zone", "defaults", "period")
const CONDITIONS_PART = "evolution"
# `value` put at the key path `path` of the nested Dict `d`
function put!(d, path, value)
    for k ∈ path[1:end-1]
        d = get!(d, k, Dict{String,Any}())
    end
    d[path[end]] = value
    return nothing
end
# a nested Dict's leaves as dotted keys under `prefix`
function leaves(d::AbstractDict, prefix::AbstractString)
    out = Dict{String,Any}()
    for (k, v) ∈ d
        key = isempty(prefix) ? k : prefix * "." * k
        v isa AbstractDict ? merge!(out, leaves(v, key)) : (out[key] = v)
    end
    return out
end
# a key read back from its part and path: the part `case` holds the keys without a dot
function part_key(part, path)
    return part == "case" ? join(path, ".") : join([part; path], ".")
end

function layout_dict(l::Layout)
    shapes(zs) = [merge(shape_dict(z.shape), Dict{String,Any}("name" => z.name)) for z ∈ zs]
    d = Dict{String,Any}("L" => l.L, "nel" => l.nel, "ni" => l.ni, "zone" => shapes(l.zones))
    isempty(l.groups) || (d["group"] = shapes(l.groups))
    return Dict{String,Any}("space" => d)
end
function settings_dict(s::Settings)
    d = Dict{String,Any}()
    for (name, vals) ∈ s.zones, (k, v) ∈ vals                # a zone's values: [<part>.zone.<name>]
        part, path = key_part(k)
        put!(d, [part; "zone"; name; path], v)
    end
    for (k, v) ∈ s.defaults                                  # their defaults: [<part>.defaults]
        part, path = key_part(k)
        put!(d, [part; "defaults"; path], v)
    end
    for (part, t) ∈ s.options                                # the options, nested by their keys' parts already
        t isa AbstractDict || (put!(d, ["case", part], t); continue)
        merge!(get!(d, part, Dict{String,Any}()), deepcopy(t))
    end
    isempty(s.run) || (d["run"] = copy(s.run))
    cond = Dict{String,Any}()                                # the sides, the groups' kinds and values: [evolution]
    isempty(s.sides) || (cond["sides"] = copy(s.sides))
    for name ∈ union(keys(s.groups), keys(s.group_values))
        g = Dict{String,Any}(get(s.group_values, name, Dict{String,Any}()))
        haskey(s.groups, name) && (g["kind"] = s.groups[name])
        put!(cond, ["group", name], g)
    end
    isempty(cond) || merge!(get!(d, CONDITIONS_PART, Dict{String,Any}()), cond)
    if !isempty(s.sequence)                                  # each entry split by part: [[<part>.period]], one per entry
        parts = unique([first(key_part(k)) for e ∈ s.sequence for k ∈ keys(leaves(e, ""))])
        for part ∈ parts
            get!(d, part, Dict{String,Any}())["period"] = map(s.sequence) do e
                t = Dict{String,Any}()
                for (k, v) ∈ leaves(e, "")
                    p, path = key_part(k)
                    p == part && put!(t, path, v)
                end
                t
            end
        end
    end
    return d
end
# the parts in the order a case file lists them (PFEM): the body, its evolution, how both are made numerical, the output;
# any other part after them, by name; the tables inside a part by name
const PART_ORDER = ("space", "material", "fields", "evolution", "discretization", "sequence", "output")
function part_rank(k)
    i = findfirst(==(k), PART_ORDER)
    return (isnothing(i) ? length(PART_ORDER) + 1 : i, k)
end
function write_toml(file, d)
    mkpath(dirname(abspath(file)))
    open(io -> TOML.print(io, d; sorted=true, by=part_rank), file, "w")
    return file
end

"""
    save_layout(file, layout::Layout) -> file
    save_layout(file, layout::Layout, settings::Settings) -> file

Write `layout` to `file` as TOML, with its `settings` when given (one model per file), making its folder if needed
(PFEM: by part since 2026-11-20; until then `[domain]`, `[[zone]]`, `[[group]]` and `[settings.*]`, still read):

- `[space]`: `L`, `nel` and `ni`;
- one `[[space.zone]]` table per zone: its `name` and its shape (`shape = "polygon"` with `vertices`, or `rings` for
  several outlines; `"block"` with `lo` and `hi`; `"ball"` with `centre` and `radius`);
- one `[[space.group]]` table per group of nodes (PFEM): its `name` and its shape (as a zone's, or `shape = "spot"`
  with `at`);
- with settings, the tables [`save_settings`](@ref) writes.

The folder is not written: it is where the file is.

# Throws
- `ArgumentError`: when a zone is a [`Region`](@ref), a Julia function, which a file cannot hold, or the settings do
  not suit the layout ([`check_settings`](@ref)).

# Examples
```jldoctest
julia> l = Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2]))]);

julia> file = save_layout(joinpath(mktempdir(), "model.toml"), l, Settings(; zones=Dict("base" => (; rho=2000))));

julia> load_layout(file).zones[1].name, load_settings(file).zones["base"]["rho"]
("base", 2000.0)
```

See also [`load_layout`](@ref), [`save_settings`](@ref).
"""
function save_layout(file::AbstractString, l::Layout)
    return write_toml(file, layout_dict(l))
end
function save_layout(file::AbstractString, l::Layout, s::Settings)
    check_settings(l, s)
    return write_toml(file, merge(layout_dict(l), settings_dict(s)))
end

"""
    save_settings(file, settings::Settings) -> file

Write `settings` alone to `file` as TOML, making its folder if needed, so that one geometry can be used with several
settings. PFEM: each value in the table of its key's part, the key's first part (`"material.mechanical.E"`: the part
`material`, the rest a path in it; a key without a dot in the part `case`), so a file reads by part:

- `[<part>.zone.<name>]`: each zone's values of that part (`[material.zone.soil.mechanical]` holds `E`);
- `[<part>.defaults]`: their defaults;
- `[<part>]`: the options, nested by their keys' parts (`[material.water]` holds `Kw`);
- `[[<part>.period]]`: the sequence's entries, each split by part, one table per entry in every part an entry has;
- `[evolution.sides]`, `[evolution.group.<name>]` (a group's `kind` and its values): the conditions' part;
- `[run]`: the run settings.

`zone`, `defaults` and `period` in a part, `sides` and `group` in `evolution`, and the parts `space` and `run` are
reserved. An empty table is left out.

# Examples
```jldoctest
julia> file = save_settings(joinpath(mktempdir(), "soft.toml"), Settings(; zones=Dict("base" => (; rho=1800))));

julia> load_settings(file).zones["base"]["rho"]
1800.0
```

See also [`load_settings`](@ref), [`save_layout`](@ref).
"""
function save_settings(file::AbstractString, s::Settings)
    return write_toml(file, settings_dict(s))
end

# the top-level tables of a layout file in the format before 2026-11-20 (PFEM): the geometry, the settings, and an
# older file's settings at the top level
function layout_tables()
    return ("domain", "zone", "group", "settings", "sides", "defaults", "options", "run")
end
# whether a file's tables are in the format before 2026-11-20 (`[domain]`, `[settings]`, or older)
function legacy_file(d::AbstractDict)
    return !haskey(d, "space") && any(k -> haskey(d, k), ("domain", "settings", "sides", "defaults", "options"))
end
"""
    load_layout(file) -> Layout

Read the geometry of a layout file, with or without settings ([`save_layout`](@ref) writes it): its `[space]` (PFEM:
since 2026-11-20; a file before has `[domain]`, `[[zone]]` and `[[group]]`, still read). Its `folder` is the file's
folder.

The settings are not read here ([`load_settings`](@ref) reads them). In a file before 2026-11-20, tables neither has,
from another program's file, are ignored with a warning. A zone without a name is called `"zone i"`, by its position.
An older file's `width` and `nely` (a 2D layout extruded along y) are read as a 3D domain.

# Throws
- `ArgumentError`: when the file has no `[space]` (nor `[domain]`) table, a zone's `shape` is not `"polygon"`,
  `"block"` or `"ball"`, or two zones have the same name.

See also [`draw`](@ref), which also takes a layout file.
"""
function load_layout(file::AbstractString)
    d = TOML.parsefile(file)
    named(t, what) = [Zone(String(get(z, "name", "$what $i")), parse_shape(z, String(get(z, "name", "$what $i"))))
                      for (i, z) ∈ enumerate(get(t, what, []))]
    if haskey(d, "space")
        sp = d["space"]
        return Layout(; L=sp["L"], nel=sp["nel"], ni=get(sp, "ni", 2), zones=named(sp, "zone"), groups=named(sp, "group"),
                        folder=dirname(abspath(file)))
    end
    haskey(d, "domain") || throw(ArgumentError("$(basename(file)) has no [space] table (L, nel): not a layout's geometry"))
    other = setdiff(keys(d), layout_tables())                # another program's file?
    isempty(other) || @warn "$(basename(file)): not part of a layout, ignored: $(join(sort(collect(other)), ", "))."
    dom = d["domain"]
    L, nel = dom["L"], dom["nel"]
    if haskey(dom, "width")                                  # an older file: a 2D layout extruded along y
        L, nel = [L[1], dom["width"], L[2]], [nel[1], dom["nely"], nel[2]]
    end
    return Layout(; L, nel, ni=get(dom, "ni", 2), zones=named(d, "zone"), groups=named(d, "group"),
                    folder=dirname(abspath(file)))
end

"""
    load_settings(file) -> Settings

Read the settings of a settings file ([`save_settings`](@ref)) or of a layout file holding them
([`save_layout`](@ref)); a file without any gives empty settings. PFEM: by part since 2026-11-20 (every table but
`[space]` and `[run]` a part); a file before, its `[settings.*]` tables, is still read.

An older layout file kept its settings at the top level (`[sides]`, `[defaults]`, `[options]`, `[run]`) and each
zone's values in its `[[zone]]` table: they are read into the settings.

# Throws
- `ArgumentError`: `[settings.time]`, the sequence's older format (PFEM); a part's sequence entries not one table
  per entry.
"""
function load_settings(file::AbstractString)
    d = TOML.parsefile(file)
    legacy_file(d) || return parts_settings(d, file)
    if haskey(d, "settings")
        t = d["settings"]
        haskey(t, "time") && throw(ArgumentError("$file: [settings.time] is an older format: the entries the model goes " *
                                                 "through are [[settings.sequence]]; write the file again"))
        return Settings(; zones=get(t, "zones", Dict()), defaults=get(t, "defaults", Dict()), sides=get(t, "sides", Dict()),
                          options=get(t, "options", Dict()), run=get(t, "run", Dict()), groups=get(t, "groups", Dict()),
                          group_values=get(t, "group_values", Dict()), sequence=get(t, "sequence", []))
    end
    zones = Dict{String,Any}()                               # an older layout file, or a file without settings
    shape = ("name", "shape", "vertices", "rings", "lo", "hi", "centre", "radius")   # a zone's keys; the others, its values
    for (i, z) ∈ enumerate(get(d, "zone", []))
        values = Dict(k => v for (k, v) ∈ z if k ∉ shape)
        isempty(values) || (zones[String(get(z, "name", "zone $i"))] = values)
    end
    return Settings(; zones, defaults=get(d, "defaults", Dict()), sides=get(d, "sides", Dict()),
                      options=get(d, "options", Dict()), run=get(d, "run", Dict()))
end
# the settings of a file by part (`save_settings`): each part's reserved tables taken out, the rest its options
function parts_settings(d::AbstractDict, file)
    zones, defaults, options = Dict{String,Dict{String,Any}}(), Dict{String,Any}(), Dict{String,Any}()
    sides, groups, gvalues = Dict{String,String}(), Dict{String,String}(), Dict{String,Dict{String,Any}}()
    entries = Dict{String,Vector{Any}}()
    for (part, t) ∈ d
        part ∈ ("space", "run") && continue
        t isa AbstractDict || continue
        t = copy(t)
        for (name, z) ∈ pop!(t, "zone", Dict{String,Any}())
            merge!(get!(zones, name, Dict{String,Any}()), Dict(part_key(part, split(k, '.')) => v for (k, v) ∈ leaves(z, "")))
        end
        merge!(defaults, Dict(part_key(part, split(k, '.')) => v for (k, v) ∈ leaves(pop!(t, "defaults", Dict{String,Any}()), "")))
        haskey(t, "period") && (entries[part] = pop!(t, "period"))
        if part == CONDITIONS_PART
            merge!(sides, Dict{String,String}(String(k) => String(v) for (k, v) ∈ pop!(t, "sides", Dict{String,Any}())))
            for (name, g) ∈ pop!(t, "group", Dict{String,Any}())
                g = copy(g)
                haskey(g, "kind") && (groups[name] = String(pop!(g, "kind")))
                isempty(g) || (gvalues[name] = g)
            end
        end
        if part == "case"                                    # the keys without a dot
            merge!(options, t)
        elseif !isempty(t)
            options[part] = t
        end
    end
    n = isempty(entries) ? 0 : maximum(length, values(entries))
    all(e -> length(e) == n, values(entries)) ||
        throw(ArgumentError("$file: the parts' [[period]] tables are not one per entry ($(join(["$p: $(length(e))" for (p, e) ∈ entries], ", ")))"))
    sequence = [begin
                    e = Dict{String,Any}()
                    for (part, es) ∈ entries, (k, v) ∈ leaves(es[i], "")
                        part == "case" ? put!(e, split(k, '.'), v) : put!(e, [part; split(k, '.')], v)
                    end
                    e
                end for i ∈ 1:n]
    return Settings(; zones, defaults, sides, options, run=get(d, "run", Dict()), groups, group_values=gvalues, sequence)
end

