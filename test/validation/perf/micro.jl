# micro-benchmarks of the pieces of a step, 1 thread, on the slump's final body; thermal/hydraulic on their cases
include(joinpath(@__DIR__, "common.jl"))
using InteractiveUtils
const PF = PFEMlasm
tmin(f, n=20) = (f(); minimum(@elapsed(f()) for _ in 1:n))
function warn_lines(f, types)
    s = sprint(io -> code_warntype(io, f, types))
    bad = [l for l in split(s, '\n') if occursin(r"::(Any|Union|Core\.Box)|Discretum\{|Variables", l) == false && false]
    nonconc = [strip(l) for l in split(s, '\n') if occursin(r"::(Any\b|Union\{)", l)]
    return nonconc
end

println("### slump: body after run")
case = perf_case("slump"); c0 = perf_case("slump"; coarsen=10.0); run_case(c0)
B, res = run_case(case)
ne = size(B.mesh.e2n, 2); println("ne=$ne nv=$(B.mesh.nv) element=$(B.mesh.element)")
g = SVector(0.0, -9.81)
t_geo = tmin(() -> FiniteElements(B.mesh)); println("FiniteElements(mesh)              : $(round(1e6t_geo,digits=1)) us")
geo = FiniteElements(B.mesh)
a_geo = @allocated FiniteElements(B.mesh); println("FiniteElements alloc               : $a_geo bytes")
t_step = tmin(() -> PF.Step(B; g, plastic=true, geo)); println("Step(B)                      : $(round(1e6t_step,digits=1)) us")
S  = PF.Step(B; g, plastic=true, geo)
fixed_B = PFEMlasm.node_fixed(B)
Δu = [SVector(1e-4*sin(i), -1e-4*cos(i)) .* SVector(!fixed_B[i][1], !fixed_B[i][2]) for i in 1:length(B.mesh.x)]
r  = similar(Δu)
for pl in (true, false)
    Sx = PF.Step(B; g, plastic=pl, geo)
    t = tmin(() -> PF.residual!(r, B, Sx, Δu), 200)
    al = @allocated PF.residual!(r, B, Sx, Δu)
    println("residual! plastic=$pl         : $(round(1e6t,digits=1)) us  ($(round(1e9t/(ne),digits=1)) ns/element) alloc=$al bytes, inverted=$(Sx.inverted[])")
end
# trial-state share: time elastic_step alone vs residual
Sx = PF.Step(B; g, plastic=true, geo)
law, cm = Sx.law, Sx.models
let e2n=B.mesh.e2n
  NQ = size(geo.dΩ,1); NN=size(e2n,1)
  function trial_only()
    s = 0.0
    for e in 1:ne
        U = SMatrix{NN,2,Float64,2NN}(ntuple(k -> Δu[e2n[(k-1)%NN+1,e]][(k-1)÷NN+1], Val(2NN)))
        for q in 1:NQ
            ΔF = SMatrix{2,2}(I) + U' * geo.∇N[q,e]
            ϵ, τ = PF.elastic_step(law, ΔF, B.state.ϵ[q,e], B.state.τ[q,e], cm[q,e], B.state.J[q,e])
            s += ϵ.vol
        end
    end
    s
  end
  tt = tmin(trial_only, 100)
  println("elastic_step only (loop)    : $(round(1e6tt,digits=1)) us")
end
# scatter + postprocess share: time the tail of residual! by timing with an empty-geometry ... approximated by profile (see profile.jl)
# DR setup costs
t_se = tmin(() -> PF.stiffness_estimate(B, geo)); println("stiffness_estimate           : $(round(1e6t_se,digits=1)) us")
t_en = tmin(() -> PF.external_norm(B, S)); println("external_norm                : $(round(1e6t_en,digits=1)) us")
dg, rs = PF.stiffness_estimate(B, geo)
nres = Ref(0)
res! = (rr, x) -> (nres[] += 1; PF.residual!(rr, B, S, x))
h = PF.element_size(geo)
v0 = PF.power_start(SVector{2,Float64}, length(Δu))
t_pw = tmin(() -> PF.power_λmax(Δu, res!, dg, h; start=copy(v0)), 5)
nres[] = 0; λcold = PF.power_λmax(Δu, res!, dg, h; start=copy(v0)); n_cold = nres[]
vw = copy(v0); PF.power_λmax(Δu, res!, dg, h; start=vw)
nres[] = 0; λwarm = PF.power_λmax(Δu, res!, dg, h; start=vw); n_warm = nres[]
println("power_λmax cold              : $(round(1e3t_pw,digits=2)) ms, $n_cold residuals (λ=$λcold); warm: $n_warm residuals (λ=$λwarm)")
println("   => at nλ=500: cold power it costs $(round(100*n_cold/500,digits=1)) % of iterations, warm $(round(100*n_warm/500,digits=1)) %")
# allocations inside a DR step: relax! on a small load increment
Bc = deepcopy(B)
function one_relax(Bc)
    PF.relax!(Bc, SVector(0.0, -0.5); plastic=false, solver=PF.Solver(; tol=1e-6, itmax=3000, progress=false))
end
one_relax(Bc)
Bc = deepcopy(B)
al = @allocated (out = one_relax(Bc)); t = @elapsed (Bc2 = deepcopy(B); one_relax(Bc2))
println("relax! (tol 1e-6, 0.5 m/s2): iterations=$(out[1]) alloc=$(round(al/1e6,digits=2)) MB  => $(round(al/max(out[1],1),digits=0)) bytes/iteration")
# alloc of dyrel iteration without residual: solve! split
println("\n### code_warntype: non-concrete lines")
for (nm, f, ty) in [("residual!", PF.residual!, (typeof(r), typeof(B), typeof(S), typeof(Δu))),
                    ("power_λmax", PF.power_λmax, (typeof(Δu), typeof(res!), typeof(dg), Float64)),
                    ("update!", PF.update!, (PF.Relaxing{typeof(Δu),typeof(dg),Float64,PF.Remeasure{typeof(identity)}},)),
                    ("stiffness_estimate", PF.stiffness_estimate, (typeof(B), typeof(geo))),
                    ("elastic_step", PF.elastic_step, (typeof(law), SMatrix{2,2,Float64,4}, eltype(B.state.ϵ), eltype(B.state.τ), eltype(cm), Float64)),
                    ("plastic_step", PF.plastic_step, (typeof(law), eltype(B.state.ϵ), eltype(B.state.τ), Float64, eltype(cm), Float64))]
    try
        ls = warn_lines(f, ty)
        println("-- $nm: $(length(ls)) lines with Any/Union"); foreach(l -> println("     ", first(l, 160)), first(ls, 12))
    catch e
        println("-- $nm: code_warntype failed: ", first(sprint(showerror, e), 150))
    end
end
# dyrel!/solve!: a concrete Relaxing from a real solve (types as built)
ty_solve = (typeof(Δu), typeof(B), typeof(S))
ls = warn_lines(PF.solve!, ty_solve); println("-- solve!: $(length(ls)) lines with Any/Union"); foreach(l -> println("     ", first(l, 160)), first(ls, 12))
ls = warn_lines(PF.relax!, (typeof(B), typeof(g))); println("-- relax! (kw-less sig): $(length(ls)) lines with Any/Union")
println("   (relax!'s keyword body: see Discretum type; Solver fields are untyped `Any`: struct Solver has no field types)")
println("Solver fieldtypes all Any: ", all(==(Any), fieldtypes(PF.Solver)))
println("Discretum type fully concrete: ", isconcretetype(typeof(B)))
for f in fieldnames(typeof(B))
    ft = fieldtype(typeof(B), f); isconcretetype(ft) || println("   Discretum field not concrete: $f :: $ft")
end

println("\n### remesh!")
Br = deepcopy(B)
trm = @elapsed PF.remesh!(Br); println("remesh! slump (final body): $(round(1e3trm,digits=1)) ms; elements $(size(Br.mesh.e2n,2))")
trm = minimum(@elapsed(PF.remesh!(deepcopy(B))) for _ in 1:3); println("   best of 3 (incl deepcopy): $(round(1e3trm,digits=1)) ms")
t_ma = tmin(() -> PF.min_angle(B.mesh), 50); println("min_angle: $(round(1e6t_ma,digits=1)) us")

for nm in ("th2_case2", "thaw_slump", "tang_selfweight")
    println("\n### $nm: point evaluation")
    try
        c = perf_case(nm); Bt = case_discretum(c); C = Bt.continuum; P = C.physics
        ne_t = size(Bt.mesh.e2n, 2); println("ne=$ne_t")
        if PF.has_field(P, :T)
            tp = tmin(() -> PF.thermal_points(Bt), 10); println("thermal_points(P,B): $(round(1e3tp,digits=3)) ms ($(round(1e6tp/ne_t,digits=2)) us/element)")
        end
        if PF.has_field(P, :pw)
            hp = tmin(() -> PF.hydraulic_points(Bt), 10); println("hydraulic_points(P,B): $(round(1e3hp,digits=3)) ms ($(round(1e6hp/ne_t,digits=2)) us/element)")
        end
        tg = tmin(() -> FiniteElements(Bt.mesh), 10); println("FiniteElements: $(round(1e3tg,digits=3)) ms")
    catch e
        println("failed: ", first(sprint(showerror, e), 200))
    end
end
