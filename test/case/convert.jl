# Converts case files of the format before 2026-11-20 (`[domain]`, `[[zone]]`, `[settings.*]`, keys not by part) to the
# format by part (`[space]`, `[material]`, `[fields]`, `[evolution]`, `[discretization]`, `[sequence]`, `[output]`):
# each key renamed by the table below, the file written again by `save_case`, its header comments kept (the lines
# starting with `#` before the first table; comments elsewhere are lost). A key the table does not know is kept as it
# is and named (`check_case` then refuses it). Run from the repository's root:
#   julia --project test/case/convert.jl file.toml…      (each file rewritten in place)
using PFEMlasm
import PFEMlasm: PFEMDraw

# the keys by part, old => new: a zone's values, the options, the run setting `G` (now an option), a period's values
const ZONE_KEYS = Dict("mesh.elements" => "discretization.elements", "E" => "material.mechanical.E",
    "nu" => "material.mechanical.nu", "c0" => "material.mechanical.c0", "phi" => "material.mechanical.phi",
    "psi" => "material.mechanical.psi", "sigma_t" => "material.mechanical.sigma_t", "T0" => "fields.T0",
    "n0" => "material.n0", "rho_s" => "material.rho_s", "cs" => "material.thermal.cs",
    "kappa_s" => "material.thermal.kappa_s", "beta_s" => "material.thermal.beta_s",
    "dc_max" => "material.freezing.dc_max", "dphi_max" => "material.freezing.dphi_max",
    "eta_c" => "material.freezing.eta_c", "kw" => "material.hydraulic.kw")
const OPTION_KEYS = Dict("mesh.element" => "discretization.element", "mesh.sizing" => "discretization.sizing",
    "mesh.h" => "discretization.h", "solver.formulation" => "discretization.formulation",
    "mesh.alpha" => "sequence.alpha", "mesh.remesh" => "sequence.remesh", "mesh.remesh_angle" => "sequence.remesh_angle",
    "solver.gamma" => "sequence.gamma", "mechanical.status" => "fields.u", "thermal.status" => "fields.T",
    "hydraulic.status" => "fields.pw", "material.law" => "material.mechanical.law",
    "material.behaviour" => "material.mechanical.behaviour", "material.model" => "material.mechanical.model",
    "thermal.sfcc" => "material.freezing.sfcc", "thermal.M" => "material.freezing.M",
    "thermal.Sres" => "material.freezing.Sres", "thermal.lambda" => "material.freezing.lambda",
    "thermal.P0" => "material.freezing.P0", "thermal.chi" => "material.thermal.chi",
    "hydraulic.impedance" => "material.freezing.impedance", "water.rho" => "material.water.rho",
    "water.c" => "material.water.c", "water.kappa" => "material.water.kappa", "water.Tm" => "material.water.Tm",
    "water.Kw" => "material.water.Kw", "ice.rho" => "material.ice.rho", "ice.c" => "material.ice.c",
    "ice.kappa" => "material.ice.kappa", "ice.Lf" => "material.ice.Lf", "hydraulic.drained" => "evolution.drained",
    "plot.status" => "output.status", "plot.every" => "output.every", "G" => "evolution.G")
const PERIOD_KEYS = Dict("analysis" => "evolution.analysis", "elastic" => "evolution.elastic",
    "duration" => "evolution.duration", "ramp" => "evolution.ramp", "steps.load_steps" => "sequence.load_steps",
    "steps.dt" => "sequence.dt")

# a nested Dict's leaves by dotted key
flat(d, prefix="") = Dict{String,Any}(k => v for (key, x) ∈ d
                                      for (k, v) ∈ (x isa AbstractDict ? flat(x, prefix * key * ".") : Dict(prefix * key => x)))
# the values renamed by `table`, a key it does not know kept and named
function renamed(d, table, what, unknown)
    out = Dict{String,Any}()
    for (k, v) ∈ d
        haskey(table, k) || push!(unknown, "$what $k")
        out[get(table, k, k)] = v
    end
    return out
end

function convert_case(file)
    haskey(PFEMDraw.TOML.parsefile(file), "space") && return println("$file: already by part")
    header = join(Iterators.takewhile(l -> startswith(l, "#"), split(read(file, String), "\n")), "\n")
    c = load_case(file)
    s = c.settings
    unknown = String[]
    zones   = Dict(name => renamed(v, ZONE_KEYS, "zone $name:", unknown) for (name, v) ∈ s.zones)
    options = renamed(merge(flat(s.options), s.run), OPTION_KEYS, "option", unknown)
    periods = [renamed(flat(p), PERIOD_KEYS, "period:", unknown) for p ∈ s.sequence]
    t = PFEMDraw.Settings(; zones, defaults=renamed(s.defaults, ZONE_KEYS, "default", unknown), sides=s.sides, options,
                            groups=s.groups, group_values=s.group_values, sequence=periods)
    save_case(file, Case(c.layout, t))
    isempty(header) || write(file, header * "\n\n" * read(file, String))
    println("$file: converted", isempty(unknown) ? "" : "; keys kept as they were: " * join(unknown, ", "))
end

foreach(convert_case, ARGS)
