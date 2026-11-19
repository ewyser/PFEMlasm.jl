# PFEMlasm's types read by reflection: their fields, field types, subtypes and the docstrings' `# Fields`. Shared by
# make.jl (the diagrams) and the test that every field is described (test/testset/docs.jl); a module of its own, so
# its names meet no test's.
module DataModel
using PFEMlasm, InteractiveUtils
const P = PFEMlasm

# ---- the views: the types each opens from, and the ones it shows without their fields (described in another view)
const VIEWS = [
    (key="continuum", title="What: the Continuum",
     text="A body, independent of any mesh: where it is, what it is made of, the fields it has and their initial values.",
     roots=[P.Continuum], leaves=Type[]),
    (key="evolution", title="How: the Evolution",
     text="How the body evolves: its periods, each its duration, loading, conditions and the fields that evolve.",
     roots=[P.Evolution], leaves=Type[]),
    (key="discretum", title="Made numerical: the Discretum and the Sequence",
     text="The body in space (the discretum on its mesh: its state and properties at the quadrature points, its unknowns at the nodes, what it has gone through) and its evolution in time (the sequence: each period's steps and solver).",
     roots=[P.Discretum, P.Sequence], leaves=Type[P.Continuum, P.Evolution, P.Conditions]),
]
# the families of types a field may hold (shown with their members)
const FAMILIES = [P.AbstractCondition, P.AbstractUnknown, P.AbstractTriangleElement, P.AbstractElasticLaw,
                  P.AbstractSFCC, P.Retention]

ours(T) = parentmodule(T) ∈ (P, P.PFEMDraw)
U(T) = Base.unwrap_unionall(T)

# the package's types a field type refers to (inside Unions, arrays, pairs, dicts, type parameters)
function referenced(t, acc=Set{Any}())
    if t isa TypeVar
        t.ub === Any || referenced(t.ub, acc)
    elseif t isa Union
        referenced(t.a, acc); referenced(t.b, acc)
    elseif t isa UnionAll
        referenced(U(t), acc)
    elseif t isa DataType
        if ours(t) && t.name.wrapper !== P.ByZone   # one of ours: an edge; its parameters are its own business
            push!(acc, t.name.wrapper)
        else                                        # a container (arrays, pairs, dicts, ByZone): what it holds
            foreach(p -> p isa Type || p isa TypeVar ? referenced(p, acc) : nothing, t.parameters)
        end
    end
    return acc
end

# how many a field holds of a type: one, maybe one, many
function multiplicity(t)
    t isa Union && Nothing <: t && return "0..1"
    t isa DataType && t <: AbstractArray && return "*"
    t isa DataType && t <: AbstractDict && return "*"
    return "1"
end

# a type written short, Mermaid's generics as ~…~ (one level only)
function short(t; inner=false)
    t isa TypeVar && return t.ub === Any ? string(t.name) : short(t.ub; inner)
    if t isa Union
        ts = Base.uniontypes(t)
        rest = filter(!=(Nothing), ts)
        s = join([short(x; inner=inner || length(rest) > 1) for x ∈ rest], " | ")
        return length(rest) < length(ts) ? s * "?" : s
    end
    t isa UnionAll && return short(U(t); inner)
    t isa DataType || return string(t)
    n = string(nameof(t))
    # an Array read off its parameters: `eltype`, `ndims` on a type with a free type variable fail at random
    isarr = t.name === Base.unwrap_unionall(Array).name
    isarr && (N = t.parameters[2]; n = N == 1 ? "Vector" : N == 2 ? "Matrix" : "Array")
    nameof(t) == :SArray && return "SVector"
    ps = isarr ? [t.parameters[1]] : [p for p ∈ t.parameters if p isa Type || p isa TypeVar]
    (inner || isempty(ps) || t === Function) && return n
    return n * "~" * join([short(p; inner=true) for p ∈ ps], ", ") * "~"
end

# the docstring's `# Fields`: name => description
function field_docs(T, fields)
    d = Dict{String,String}()
    text = try string(Base.Docs.doc(T)) catch; "" end
    sec = findfirst("# Fields", text)
    sec === nothing && return d, false
    for line ∈ split(text[last(sec):end], '\n')
        l = strip(line)
        startswith(l, "#") && !startswith(l, "# Fields") && break
        (startswith(l, "* ") || startswith(l, "- ")) || continue
        # a bullet may define several fields ("`a`, `b ::T`: …") and, after a "; ", more ("…; `c`: …")
        for (k, seg) ∈ enumerate(split(l[3:end], "; "))
            startswith(seg, "`") || continue
            i = findfirst(r"`:(\s|$)", seg)
            i === nothing && continue
            head, desc = seg[1:first(i)], strip(seg[first(i)+2:end])
            for span ∈ split(head, '`')[2:2:end]                  # the code spans, in order
                n = String(first(split(span, r"\s|::")))
                occursin(r"^[\p{L}_][\p{L}\p{N}_₀-₉!]*$", n) || continue  # an identifier, not `:strain`
                (k == 1 || n ∈ fields) && (d[n] = desc)   # after a "; ", only a field's name opens a definition
            end
        end
    end
    return d, true
end

struct TypeInfo
    T::Any
    fields::Vector{Tuple{String,String,String}}   # name, type, description
    undocumented::Vector{String}
    stale::Vector{String}                         # documented, not a field
    hasdoc::Bool
end
function typeinfo(T)
    D = U(T)
    names = String[string(n) for n ∈ fieldnames(D)]
    docs, hasdoc = field_docs(T, names)
    fields = [(n, short(t), get(docs, n, "")) for (n, t) ∈ zip(names, D.types)]
    return TypeInfo(T, fields, filter(n -> !haskey(docs, n), names), sort!(setdiff(collect(keys(docs)), names)), hasdoc)
end

# a view: the types reached from its roots, its edges
function walk(roots, leaves)
    seen, order, edges, queue = Set{Any}(), Any[], Tuple{Any,Any,String,String}[], Any[roots...]
    while !isempty(queue)
        T = popfirst!(queue)
        T ∈ seen && continue
        push!(seen, T); push!(order, T)
        (T ∈ leaves || isabstracttype(T)) && continue
        D = U(T)
        # by name: a Set's order follows the types' hashes, which change from session to session
        for (n, t) ∈ zip(fieldnames(D), D.types), R ∈ sort!(collect(referenced(t)); by=mname)
            R === T && continue
            push!(edges, (T, R, string(n), multiplicity(t)))
            R ∈ seen || push!(queue, R)
        end
    end
    return order, edges
end

mname(T) = string(nameof(T))
function mermaid_view(order, edges, leaves)
    io = IOBuffer()
    println(io, "classDiagram")
    println(io, "  direction LR")
    for T ∈ order
        if isabstracttype(T)
            println(io, "  class $(mname(T)){\n    <<abstract>>\n  }")
        elseif T ∈ leaves || !ours(T)
            println(io, "  class $(mname(T))")
        else
            println(io, "  class $(mname(T)){")
            for (n, t, _) ∈ typeinfo(T).fields
                println(io, "    $n : $(replace(t, r"[{}]" => ""))")
            end
            println(io, "  }")
        end
    end
    for (A, B, n, m) ∈ edges
        println(io, "  $(mname(A)) --> \"$m\" $(mname(B)) : $n")
    end
    return String(take!(io))
end

function family_view()
    io = IOBuffer()
    println(io, "classDiagram")
    println(io, "  direction LR")
    function down(A)
        for S ∈ subtypes(A)
            println(io, "  $(mname(A)) <|-- $(mname(S))")
            isabstracttype(S) && down(S)
        end
    end
    foreach(down, FAMILIES)
    return String(take!(io))
end

# every type of the data model: those the views reach and the families' members, the package's own, concrete
function model_types()
    ts = Any[]
    for v ∈ VIEWS
        order, _ = walk(v.roots, Type[])
        append!(ts, order)
    end
    down(A) = for S ∈ subtypes(A); isabstracttype(S) ? down(S) : push!(ts, S); end
    foreach(down, FAMILIES)
    return unique(filter(T -> ours(T) && !isabstracttype(T), ts))
end

# whether a type's docstring describes exactly its fields (a type without fields needs none)
function in_step(i::TypeInfo)
    isempty(i.fields) && return true
    return i.hasdoc && isempty(i.undocumented) && isempty(i.stale)
end

end # module
