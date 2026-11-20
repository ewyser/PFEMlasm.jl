# Copied from EasyDraw.jl @ 7cca3ad : src/case.jl; EasyDraw renamed PFEMDraw, changes marked "PFEM:"
# A case: a layout with its settings, what a program is given to solve, and its file

"""
    Case

A layout with its settings: a model's geometry and the values assigned to it, what a program is given to solve.
PFEMDraw gives the values no meaning; the program reads them (ElastoPlasm.jl: its `case_physics` and `Solver`). The
case keeps its own copies of both, checked against each other ([`check_settings`](@ref PFEMDraw.check_settings)): to
change a model, build a new case. One geometry can take several settings, `Case(layout, settings_a)` and
`Case(layout, settings_b)`.

# Fields
- `layout::Layout`: the geometry: the domain, its grid and the zones.
- `settings::Settings`: the values: each zone's, by zone name, their defaults, a boundary kind per side, the options and
  the run settings.

# Constructors
    Case(layout, settings=Settings())

# Throws
- `ArgumentError`: when the settings do not suit the layout (values for a zone it does not have, a side its domain does
  not have).

# Examples
```jldoctest
julia> c = Case(Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2]))]),
                Settings(; zones=Dict("base" => (; rho=2000))));

julia> c.settings.zones["base"]["rho"], zone_at(c, (5.0, 1.0))
(2000.0, 1)
```

See also [`save_case`](@ref), [`load_case`](@ref), [`draw`](@ref).
"""
struct Case
    layout   ::Layout
    settings ::Settings
    function Case(layout::Layout, settings::Settings=Settings())
        l, s = deepcopy(layout), deepcopy(settings)          # the case's own: nothing outside can change them
        check_settings(l, s)
        return new(l, s)
    end
end

"""
    save_case(file, case) -> file

Write a case to `file` as TOML, its layout with its settings, one model per file, making its folder if needed: the
tables [`save_layout`](@ref) and [`save_settings`](@ref) write.

# Throws
- `ArgumentError`: when a zone is a [`Region`](@ref), a Julia function, which a file cannot hold.

# Examples
```jldoctest
julia> c = Case(Layout(; L=[10, 5], nel=[10, 5], zones=[Zone("base", Block([0, 0], [10, 2]))]),
                Settings(; zones=Dict("base" => (; rho=2000))));

julia> load_case(save_case(joinpath(mktempdir(), "model.toml"), c)).settings.zones["base"]["rho"]
2000.0
```

See also [`load_case`](@ref).
"""
function save_case(file::AbstractString, c::Case)
    return save_layout(file, c.layout, c.settings)
end

"""
    load_case(file) -> Case
    load_case(geometry, settings) -> Case

Read a case from its file ([`save_case`](@ref)), or from a geometry file and a settings file, so that one geometry
serves several settings ([`save_layout`](@ref), [`save_settings`](@ref)). The layout's folder is the geometry file's.

A case file holds a layout and its settings only. PFEM: by part since 2026-11-20 (`save_layout`, `save_settings`):
every table a part. A file before, `[domain]` and `[settings]`, is still read; one of those with other top-level
tables (another program's, or a format whose values another program read differently) is refused rather than read in
part.

# Throws
- `ArgumentError`: when a file has tables a case file does not, is not a layout's geometry ([`load_layout`](@ref)), or
  the settings do not suit the layout.

See also [`save_case`](@ref).
"""
function load_case(file::AbstractString)
    return load_case(file, file)
end
function load_case(geometry::AbstractString, settings::AbstractString)
    for file ∈ unique([geometry, settings])
        d = TOML.parsefile(file)
        legacy_file(d) || continue                           # PFEM: by part, every table a part
        other = setdiff(keys(d), layout_tables())
        isempty(other) || throw(ArgumentError("$(basename(file)) is not a case file: it has $(join(sort(collect(other)), ", ")), " *
                                              "which a layout and its settings do not"))
    end
    return Case(load_layout(geometry), load_settings(settings))
end
