# The report's data-model figure (docs/report/pfem/fig/datamodel.tex, Fig. "The data model"), in the style of its
# Fig. 15 (fig:sol-flow): boxes coloured by role, a bold name and a short line, labelled arrows, top to bottom. The
# layout is placed by hand below; what each box lists is read from the code (reflect.jl), and every arrow drawn must
# be a field of its type holding the type it points to, else this script stops; a field holding a type drawn but not
# drawn as an arrow is listed. Run from the repository's root:
#   PFEMLASM_QUIET=1 julia --project docs/datamodel/tikz.jl
using PFEMlasm, InteractiveUtils
const P = PFEMlasm
include(joinpath(@__DIR__, "reflect.jl"))
using .DataModel: typeinfo, referenced

# ---- what is drawn: (name, type or nothing, role, x [cm], y [cm], width [mm], text or nothing: the type's fields)
# roles: :dat data (orange), :mut data that evolves (deeper orange), :fun a function (blue, rounded)
fields(T) = join(["\\code{$(n)}" for (n, _, _) ∈ typeinfo(T).fields], ", ")
const UNKNOWNS = [P.MechanicalUnknown, P.ThermalUnknown, P.HydraulicUnknown]   # in the fields' order
function unknowns_text()
    Set(subtypes(P.AbstractUnknown)) == Set(UNKNOWNS) || error("the unknowns' types changed: $(subtypes(P.AbstractUnknown))")
    return join(["\\code{$(nameof(S))}: " * fields(S) for S ∈ UNKNOWNS], "\\\\ ")
end
nfields(T) = length(fieldnames(T))
const PARTS = [P.MechanicalSkeleton, P.ThermalSkeleton, P.HydraulicSkeleton, P.Freezing]   # the skeleton's, in order
function skeleton_text()
    sk    = Base.unwrap_unionall(P.Skeleton)
    names = [f for f ∈ fieldnames(sk) if f ∉ (:ρs, :n, :deforming)]   # each part field holding its part
    length(names) == length(PARTS) && all(Base.unwrap_unionall(S).name.wrapper ∈ referenced(fieldtype(sk, f))
                                          for (f, S) ∈ zip(names, PARTS)) || error("the skeleton's parts changed: $names")
    return "\\textbf{\\code{Skeleton}}\\\\ " * fields(P.Skeleton) * "\\\\[2pt] its parts\\\\ " *
           join(["\\code{$(nameof(S))}: " * fields(S) for S ∈ PARTS], "\\\\ ")
end

boxes() = [
    # what: the body
    (:skel,  nothing,      :dat,  1.3,    0.7, 60, skeleton_text()),
    (:wi,    nothing,      :dat,  6.0,    0.0, 26, "\\textbf{\\code{Water}}\\\\ $(fields(P.Water))\\\\[2pt] \\textbf{\\code{Ice}}\\\\ $(fields(P.Ice))"),
    (:mat,   P.Material,   :dat,  3.6,   -2.5, 40, nothing),
    (:flds,  P.Fields,     :dat,  7.6,   -2.5, 22, nothing),
    (:space, P.Space,      :dat, 10.6,   -2.5, 22, nothing),
    (:cont,  P.Continuum,  :dat,  5.6,   -4.3, 36, nothing),
    # how: its evolution
    (:cond,  P.Conditions, :dat, 12.9,    0.0, 24, nothing),
    (:per,   P.Period,     :dat, 17.9,    0.0, 40, nothing),
    (:evo,   P.Evolution,  :dat, 17.9,   -4.3, 26, nothing),
    # made numerical
    (:disc,  nothing,      :fun,  5.6,   -6.0, 70, "\\code{discretize(C; element, elements | h, min_angle, mixed)}: in space; the zones meshed, the material to the points, the initial values"),
    (:seqf,  nothing,      :fun, 17.9,   -6.0, 50, "\\code{sequence(E; steps, options)}: in time; a solver per period"),
    (:D,     P.Discretum,  :mut,  5.6,   -8.1, 110, nothing),
    (:seq,   P.Sequence,   :dat, 17.9,   -8.1, 40, nothing),
    (:state, P.State,      :mut,  0.9,  -10.5, 20, nothing),
    (:props, P.Properties, :dat,  3.8,  -10.5, 28, nothing),
    (:unk,   nothing,      :mut,  7.6,  -10.5, 36, "\\textbf{\\code{AbstractUnknown}}, one per field\\\\ " * unknowns_text()),
    (:part,  P.Particles,  :dat, 10.85,  -10.5, 20, nothing),
    (:prog,  P.Progress,   :mut, 13.6,  -10.5, 24, nothing),
    (:lr,    P.LoadReached,:mut, 13.6,  -12.6, 30, nothing),
    (:solv,  nothing,      :dat, 17.9,  -10.5, 44, "\\textbf{\\code{Solver}}\\\\ {\\footnotesize $(fields(P.Solver))}\\\\ the groups' options not given: the kind of step's defaults, resolved by \\code{solve!}"),
    (:solve, nothing,      :fun,  9.6,  -14.4, 140, "\\code{solve!(D, S; after, from, verbose, progress)}: each period a \\textbf{\\code{PeriodRun}} ($(fields(P.PeriodRun))) under its conditions in force, solved by \\code{load!} (an equilibrium) or \\code{run!} (in time); \\code{after(D, s)} at each step; the discretum moves, the descriptions and the sequence do not"),
]

# ---- the arrows: (from, to, the field it is (from's type), the type it holds or `nothing` (not checked: a type
# parameter), the TikZ path, label, label options); the label is put on the path's last segment
edges() = [
    (:mat,  :skel,  "skeleton",   nothing,   "(mat.north -| skel.south) -- (skel.south)",   "skeleton", "right"),
    (:mat,  :wi,    "water",      P.Water,      "(mat.north -| wi.south) -- (wi.south)",       "water, ice", "right"),
    (:cont, :mat,   "material",   P.Material,   "(cont.north -| mat.south) -- (mat.south)",    "material", "left"),
    (:cont, :flds,  "fields",     P.Fields,     "(cont.north -| flds.south) -- (flds.south)",  "fields", "right"),
    (:cont, :space, "space",      P.Space,      "(cont.east) -| (space.south)",                "space", "right, pos=0.75"),
    (:per,  :cond,  "conditions", P.Conditions, "(per.west) -- (per.west -| cond.east)",        "conditions", "above"),
    (:evo,  :per,   "periods",    P.Period,     "(evo.north) -- (evo.north |- per.south)",      "periods", "right"),
    (:D,    :state, "state",      P.State,      "(D.south -| state.north) -- (state.north)",    "", "left"),
    (:D,    :props, "properties", P.Properties, "(D.south -| props.north) -- (props.north)",    "properties", "left"),
    (:D,    :unk,   "unknowns",   nothing,      "(D.south -| unk.north) -- (unk.north)",        "unknowns", "left"),
    (:D,    :part,  "particles",  P.Particles,  "(D.south -| part.north) -- (part.north)",      "particles", "right"),
    (:D,    :prog,  "progress",   P.Progress,   "(D.east) -| (prog.north)",                     "progress", "right, pos=0.75"),
    (:prog, :lr,    "load",       P.LoadReached,"(prog.south) -- (lr.north)",                   "load", "right"),
    (:seq,  :solv,  "solvers",    P.Solver,     "(seq.south) -- (seq.south |- solv.north)",     "solvers: one per period", "right"),
]
# the references (dashed): the discretum and the sequence refer, they copy nothing
references() = [
    (:D,   :cont, "continuum", P.Continuum, "(D.west) -- (-0.9,-8.1) |- (cont.west)", "continuum", "above, pos=0.75"),
    (:seq, :evo,  "evolution", P.Evolution, "(seq.east) -- (21.2,-8.1) |- (evo.east)", "evolution", "above, pos=0.75"),
]
# the calls (solid, blue)
calls() = [("(cont.south) -- (disc.north)", ""), ("(disc.south) -- (D.north)", "returns"),
           ("(evo.south) -- (seqf.north)", ""), ("(seqf.south) -- (seq.north)", "returns"),
           ("(D.west) -- (-1.4,-8.1) |- (solve.west)", ""), ("(solv.east) -- (21.7,-10.5) |- (solve.east)", "")]

# a node put on a path's last segment: after its last operator (`--`, `-|`, `|-`)
function labelled(path, node)
    isempty(node) && return path
    m = match(r"(--|-\||\|-)\s*(\([^()]*\))\s*$", path)
    m === nothing && error("no last segment in $path")
    return path[1:m.offset-1] * m.captures[1] * " " * node * " " * m.captures[2]
end

const STYLE = Dict(:dat => "dt", :mut => "dm", :fun => "st")

function check(edges, types)
    drawn = Set{Tuple{Any,String}}()
    for (a, b, f, R, _, _, _) ∈ edges
        T = types[a]
        T === nothing && continue
        D = Base.unwrap_unionall(T)
        Symbol(f) ∈ fieldnames(D) || error("$(nameof(T)) has no field $f")
        t = fieldtype(D, Symbol(f))
        R === nothing || R ∈ referenced(t) || error("$(nameof(T)).$f does not hold a $(nameof(R))")
        push!(drawn, (T, f))
    end
    return drawn
end

function main()
    bs, es, rs = boxes(), edges(), references()
    types = Dict(b[1] => b[2] for b ∈ bs)
    # Water and Ice share one box, the skeleton and its parts another; the conditions in force and those a load was reached under are held by value,
    # listed in their boxes, not drawn as arrows
    drawn = check(vcat(es, rs), types)
    union!(drawn, [(P.Material, "ice"), (P.Progress, "conditions"), (P.LoadReached, "conditions")])
    union!(drawn, [(P.Skeleton, f) for f ∈ ("mechanical", "thermal", "hydraulic", "freezing")])   # in its box
    placed = Set(filter(!isnothing, [b[2] for b ∈ bs]))
    union!(placed, [P.Water, P.Ice, P.Skeleton, PARTS..., P.Solver, P.MechanicalUnknown, P.ThermalUnknown, P.HydraulicUnknown])
    missing = String[]
    for T ∈ placed, (n, t) ∈ zip(fieldnames(Base.unwrap_unionall(T)), Base.unwrap_unionall(T).types)
        any(R -> R ∈ placed && R !== T, referenced(t)) && (T, string(n)) ∉ drawn && push!(missing, "$(nameof(T)).$n")
    end

    io = IOBuffer()
    println(io, "% Generated by docs/datamodel/tikz.jl from the code: do not edit (the layout is placed there, the fields read).")
    println(io, "\\begin{tikzpicture}[font=\\small,")
    println(io, "  st/.style={box, rounded corners=3pt, fill=blue!7, text width=#1},")
    println(io, "  dt/.style={box, fill=orange!12, text width=#1},")
    println(io, "  dm/.style={box, fill=orange!28, text width=#1},")
    println(io, "  fl/.style={font=\\footnotesize},")
    println(io, "  lab/.style={font=\\scriptsize, text=black!70, fill=white, inner sep=1pt}]")
    for (k, T, role, x, y, w, text) ∈ bs
        body = text === nothing ? "\\textbf{\\code{$(nameof(T))}}\\\\ {\\footnotesize $(fields(T))}" :
               role === :fun ? text : "{\\footnotesize $text}"
        println(io, "\\node[$(STYLE[role])=$(w)mm] ($k) at ($x,$y) {$body};")
    end
    for (_, _, _, _, path, label, opt) ∈ es
        println(io, "\\draw[call] ", labelled(path, isempty(label) ? "" : "node[lab, $opt]{$label}"), ";")
    end
    for (_, _, _, _, path, label, opt) ∈ rs
        println(io, "\\draw[flow] ", labelled(path, "node[lab, $opt]{$label}"), ";")
    end
    for (path, label) ∈ calls()
        println(io, "\\draw[call, blue!60!black] ", labelled(path, isempty(label) ? "" : "node[lab, right]{$label}"), ";")
    end
    println(io, "\\end{tikzpicture}")
    out = joinpath(@__DIR__, "..", "report", "pfem", "fig", "datamodel.tex")
    write(out, String(take!(io)))
    println("wrote $(normpath(out)); fields holding a drawn type, not drawn: ", isempty(missing) ? "none" : join(sort(missing), ", "))
end

main()
