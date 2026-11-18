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
const UNKNOWNS = [P.MechanicalUnknowns, P.ThermalUnknowns, P.HydraulicUnknowns]   # in the fields' order
function unknowns_text()
    Set(subtypes(P.AbstractUnknowns)) == Set(UNKNOWNS) || error("the unknowns' types changed: $(subtypes(P.AbstractUnknowns))")
    return join(["\\code{$(nameof(S))}: " * fields(S) for S ∈ UNKNOWNS], "\\\\ ")
end
nfields(T) = length(fieldnames(T))

boxes() = [
    # the description: the material, the conditions, the history
    (:skel,  P.Skeleton,   :dat,  2.1,    0.0, 40, nothing),
    (:wi,    nothing,      :dat,  5.9,    0.0, 28, "\\textbf{\\code{Water}}\\\\ $(fields(P.Water))\\\\[2pt] \\textbf{\\code{Ice}}\\\\ $(fields(P.Ice))"),
    (:cond,  P.Conditions, :dat,  9.0,    0.0, 24, nothing),
    (:per,   P.Period,     :dat, 13.9,    0.0, 40, nothing),
    (:phys,  P.Physics,    :dat,  5.6,   -2.3, 84, nothing),
    (:time,  P.Time,       :dat, 12.6,   -2.3, 26, nothing),
    (:init,  P.Initial,    :dat, 15.2,   -2.3, 16, nothing),
    (:space, P.Space,      :dat,  2.0,   -4.0, 30, nothing),
    (:cont,  P.Continuum,  :dat,  7.6,   -4.0, 44, nothing),
    # how it is discretised
    (:disc,  nothing,      :fun,  7.6,   -5.6, 92, "\\code{discretize(C; element, elements | h, min_angle, mixed, steps)}: the zones meshed, the material copied to the quadrature points, the initial state"),
    # the solution
    (:D,     P.Discretum,  :mut,  7.6,   -7.3, 86, nothing),
    (:state, P.State,      :mut,  1.55,  -9.9, 24, nothing),
    (:props, P.Properties, :dat,  4.6,   -9.9, 28, nothing),
    (:unk,   nothing,      :mut,  8.4,   -9.9, 40, "\\textbf{\\code{AbstractUnknowns}}\\\\ " * unknowns_text()),
    (:part,  P.Particles,  :dat, 11.75,  -9.9, 20, nothing),
    (:prog,  P.Progress,   :mut, 14.6,   -9.9, 26, nothing),
    (:prob,  P.Problem,    :dat,  4.6,  -12.3, 40, nothing),
    (:solv,  nothing,      :dat, 11.6,  -12.3, 50, "\\textbf{\\code{Solver}}\\\\ $(nfields(P.Solver)) options: the iteration (\\code{tol}, \\code{itmax}, \\ldots), the step control, the remeshing; \\code{nothing}: the kind of step's default"),
    (:solve, nothing,      :fun,  7.6,  -14.2, 110, "\\code{solve!(P)}: each period a \\textbf{\\code{PeriodRun}} ($(fields(P.PeriodRun))), solved by \\code{load!} (an equilibrium) or \\code{run!} (in time); the discretum moves, the description does not"),
]

# ---- the arrows: (from, to, the field it is (from's type), the type it holds, the TikZ path, label, label options);
# the label is put on the path's last segment
edges() = [
    (:phys, :skel,  "skeleton",   P.Skeleton,   "(phys.north -| skel.south) -- (skel.south)",   "skeleton", "right"),
    (:phys, :wi,    "water",      P.Water,      "(phys.north -| wi.south) -- (wi.south)",       "water, ice", "right"),
    (:phys, :cond,  "conditions", P.Conditions, "(phys.north -| cond.south) -- (cond.south)",   "conditions", "right"),
    (:per,  :cond,  "conditions", P.Conditions, "(per.west) -- (per.west -| cond.east)",        "conditions", "above"),
    (:time, :per,   "periods",    P.Period,     "(time.north) -- (time.north |- per.south)",    "periods", "left"),
    (:time, :init,  "initial",    P.Initial,    "(time.east) -- (init.west)",                   "", "above"),
    (:cont, :space, "space",      P.Space,      "(cont.west) -- (space.east)",                  "space", "above"),
    (:cont, :phys,  "physics",    P.Physics,    "(cont.north) -- (cont.north |- phys.south)",   "physics", "right"),
    (:cont, :time,  "time",       P.Time,       "(cont.east) -| (time.south)",                  "time", "right, pos=0.75"),
    (:D,    :state, "state",      P.State,      "([yshift=-2.5mm]D.west) -| (state.north)",     "state", "left, pos=0.75"),
    (:D,    :props, "properties", P.Properties, "(D.south -| props.north) -- (props.north)",    "properties", "left"),
    (:D,    :unk,   "mechanical", P.MechanicalUnknowns, "(D.south -| unk.north) -- (unk.north)", "mechanical,\\\\ thermal, hydraulic", "left, align=right"),
    (:D,    :part,  "particles",  P.Particles,  "(D.south -| part.north) -- (part.north)",      "particles", "right"),
    (:D,    :prog,  "progress",   P.Progress,   "(D.east) -| (prog.north)",                     "progress", "right, pos=0.75"),
    (:prob, :solv,  "solvers",    P.Solver,     "(prob.east) -- (solv.west)",                   "solvers: one per period", "above"),
]
# the references (dashed): the discretum and the problem refer, they copy nothing
references() = [
    (:D, :cont, "continuum", P.Continuum, "([yshift=2mm]D.east) -- (13.2,-7.1) |- ([yshift=-2.5mm]cont.east)", "continuum; its \\code{physics} in force", "right, pos=0.25, align=left, text width=24mm"),
    (:prob, :D, "discretum", P.Discretum, "(prob.west) -- (0.0,-12.3) |- (D.west)", "discretum", "right, pos=0.08"),
]
# the calls (solid, blue)
calls() = [("(cont.south) -- (disc.north)", ""), ("(disc.south) -- (D.north)", "returns"),
           ("(prob.south) -- (prob.south |- solve.north)", "")]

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
        R ∈ referenced(t) || error("$(nameof(T)).$f does not hold a $(nameof(R))")
        push!(drawn, (T, f))
    end
    return drawn
end

function main()
    bs, es, rs = boxes(), edges(), references()
    types = Dict(b[1] => b[2] for b ∈ bs)
    # the unknowns' box stands for the discretum's three fields; Water and Ice share one
    drawn = check(vcat(es, rs), types)
    union!(drawn, [(P.Discretum, "thermal"), (P.Discretum, "hydraulic"), (P.Physics, "ice"),   # in a shared box
                   (P.Discretum, "physics"),       # named on the continuum's arrow
                   (P.Progress, "conditions")])    # a reference to the physics' conditions it reached its load under
    placed = Set(filter(!isnothing, [b[2] for b ∈ bs]))
    union!(placed, [P.Water, P.Ice, P.Solver, P.MechanicalUnknowns, P.ThermalUnknowns, P.HydraulicUnknowns])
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
