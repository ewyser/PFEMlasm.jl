# The data model drawn from the code: PFEMlasm's types read by reflection (fields, field types, subtypes, the
# docstrings' `# Fields`), written as Mermaid class diagrams with a table per type, and the docstrings checked against
# the fields. Nothing here is typed by hand but which types open each view.
#   PFEMLASM_QUIET=1 julia --project docs/datamodel/make.jl     → docs/datamodel/datamodel.md, datamodel.html
using PFEMlasm, InteractiveUtils
const P = PFEMlasm

# ---- the views: the types each opens from, and the ones it shows without their fields (described in another view)
const VIEWS = [
    (key="continuum", title="The description: Continuum",
     text="What is solved, independent of any mesh: space, time, physics.",
     roots=[P.Continuum], leaves=Type[]),
    (key="discretum", title="The solution: Problem and Discretum",
     text="What a run holds: the discretum on its mesh, its state and properties at the quadrature points, its unknowns at the nodes, and the solvers of its periods.",
     roots=[P.Problem], leaves=Type[P.Continuum, P.Physics, P.Conditions]),
]
# the families of types a field may hold (shown with their members)
const FAMILIES = [P.AbstractCondition, P.AbstractUnknowns, P.AbstractTriangleElement, P.AbstractElasticLaw,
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
    t <: AbstractArray && (n = ndims(t) == 1 ? "Vector" : ndims(t) == 2 ? "Matrix" : "Array"; true)
    nameof(t) == :SArray && return "SVector"
    ps = t <: AbstractArray ? [eltype(t)] : [p for p ∈ t.parameters if p isa Type || p isa TypeVar]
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
        for (n, t) ∈ zip(fieldnames(D), D.types), R ∈ referenced(t)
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

# ---- output
esc(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")
code(s) = replace(esc(s), r"`([^`]+)`" => s"<code>\1</code>")

function main()
    dir = @__DIR__
    views = [(v, walk(v.roots, v.leaves)...) for v ∈ VIEWS]
    shown = unique(vcat([filter(T -> ours(T) && !isabstracttype(T) && T ∉ v.leaves, o) for (v, o, _) ∈ views]...))
    infos = typeinfo.(shown)
    diagrams = [(v.key, v.title, v.text, mermaid_view(o, e, v.leaves)) for (v, o, e) ∈ views]
    push!(diagrams, ("families", "The families", "The abstract types a field may hold, and their members.", family_view()))
    drift = filter(i -> !i.hasdoc || !isempty(i.undocumented) || !isempty(i.stale), infos)

    open(joinpath(dir, "datamodel.md"), "w") do io
        println(io, "# PFEMlasm's data model\n\nGenerated by `docs/datamodel/make.jl` from the code; do not edit.\n")
        for (_, title, text, m) ∈ diagrams
            println(io, "## $title\n\n$text\n\n```mermaid\n$m```\n")
        end
        println(io, "## The types\n")
        for i ∈ infos
            println(io, "### `$(mname(i.T))`\n\n| field | type | meaning |\n|---|---|---|")
            for (n, t, d) ∈ i.fields
                println(io, "| `$n` | `$t` | $(replace(d, "|" => "\\|")) |")
            end
            println(io)
        end
    end

    html = IOBuffer()
    print(html, read(joinpath(dir, "head.html"), String))
    println(html, "<main>")
    println(html, "<header><p class=\"eyebrow\">PFEMlasm · generated from the code</p><h1>Data model</h1>",
            "<p class=\"lede\">Every type below is read from the package by reflection: its fields, their types, and the ",
            "meaning its docstring gives each. Regenerate with <code>julia --project docs/datamodel/make.jl</code>.</p>",
            "<nav>", join(["<a href=\"#$k\">$(esc(t))</a>" for (k, t, _, _) ∈ diagrams], ""),
            "<a href=\"#types\">The types</a><a href=\"#drift\">Docstrings against fields</a></nav></header>")
    for (k, title, text, m) ∈ diagrams
        println(html, "<section id=\"$k\"><h2>$(esc(title))</h2><p>$(esc(text))</p>",
                "<div class=\"diagram\"><pre class=\"mermaid\">\n$(esc(m))</pre></div></section>")
    end
    println(html, "<section id=\"types\"><h2>The types</h2><div class=\"types\">")
    for i ∈ infos
        println(html, "<article id=\"t-$(mname(i.T))\"><h3>$(mname(i.T))</h3><div class=\"scroll\"><table>",
                "<thead><tr><th>field</th><th>type</th><th>meaning</th></tr></thead><tbody>")
        for (n, t, d) ∈ i.fields
            cls = isempty(d) ? " class=\"missing\"" : ""
            println(html, "<tr$cls><td><code>$(esc(n))</code></td><td><code>$(esc(replace(t, '~' => "")))</code></td>",
                    "<td>$(isempty(d) ? "no description" : code(d))</td></tr>")
        end
        println(html, "</tbody></table></div></article>")
    end
    println(html, "</div></section><section id=\"drift\"><h2>Docstrings against fields</h2>")
    if isempty(drift)
        println(html, "<p>Every field of every type shown is described in its docstring, and no docstring describes a field that does not exist.</p>")
    else
        println(html, "<p>$(length(drift)) of $(length(infos)) types: a field the docstring does not describe, or a description of a field that does not exist.</p><ul class=\"drift\">")
        for i ∈ drift
            parts = String[]
            i.hasdoc || push!(parts, "no <code># Fields</code> section")
            isempty(i.undocumented) || push!(parts, "not described: " * join(["<code>$(esc(n))</code>" for n ∈ i.undocumented], ", "))
            isempty(i.stale) || push!(parts, "described, not a field: " * join(["<code>$(esc(n))</code>" for n ∈ i.stale], ", "))
            println(html, "<li><a href=\"#t-$(mname(i.T))\">$(mname(i.T))</a>: ", join(parts, "; "), "</li>")
        end
        println(html, "</ul>")
    end
    println(html, "</section></main>")
    write(joinpath(dir, "datamodel.html"), String(take!(html)))
    println("$(length(infos)) types, $(length(diagrams)) diagrams; docstrings out of step with their fields: ",
            isempty(drift) ? "none" : join(mname.(getfield.(drift, :T)), ", "))
end

main()
