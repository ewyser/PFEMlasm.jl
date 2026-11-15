# DR iterations against the spectrum of the Jacobi-preconditioned tangent at rest: κ = λmax/λmin, N_theory = ½√κ ln(1/tol)
include(joinpath(@__DIR__, "common.jl"))
const PF = PFEMlasm

# only the case's first period (a static, elastic-start one), as run_case builds it, with its period and load steps
function first_period(case)
    B = case_body(case); p, st = case_periods(case)[1], case_steps(case)[1]
    γ = Float64(case_option(case, "solver.gamma")) * maximum(c -> c.Gc, B.cmp)
    ctx = (; γ, after=nothing,
           remesh=(; remesh_angle=Float64(case_option(case, "mesh.remesh")), α=Float64(case_option(case, "mesh.alpha"))),
           overrides=PF.Solver())
    return B, PF.case_solver(case, p, ctx), γ, PF.case_period(case, p), PF.case_steps(case, p, st)
end

function spectrum(B, g; plastic=false)
    geo = FiniteElements(B.mesh); S = PF.Step(B; g, plastic, geo)
    nn = length(B.mesh.x); free = [(n,d) for n in 1:nn for d in 1:2 if !B.fixed[n][d]]
    r0 = zeros(SVector{2,Float64}, nn); Δ0 = zeros(SVector{2,Float64}, nn)
    h = PF.element_size(geo); ε = 1e-6 * h
    nf = length(free); K = zeros(nf, nf)
    rp = similar(r0); rm = similar(r0)
    for (j,(n,d)) in enumerate(free)
        Δp = copy(Δ0); Δp[n] = Δp[n] + ε .* SVector(d==1, d==2)
        Δm = copy(Δ0); Δm[n] = Δm[n] - ε .* SVector(d==1, d==2)
        PF.residual!(rp, B, S, Δp); PF.residual!(rm, B, S, Δm)
        for (i,(m,e)) in enumerate(free)
            K[i,j] = -(rp[m][e] - rm[m][e]) / (2ε)
        end
    end
    K = (K + K') / 2
    dg, rs = PF.stiffness_estimate(B, geo)
    Md = [dg[n][d] for (n,d) in free]
    A = Symmetric(K ./ sqrt.(Md) ./ sqrt.(Md)')
    λ = eigvals(A)
    λg = maximum(n -> maximum(rs[n] ./ dg[n]), 1:nn)
    res! = (rr, x) -> PF.residual!(rr, B, S, x)
    λp = PF.power_λmax(Δ0, res!, dg, h; start=PF.power_start(SVector{2,Float64}, nn))
    return (; λmin=λ[1], λmax=λ[end], λneg=count(<=(0), λ), nfree=nf, λg, λp, λused=PF.λmax_estimate(λg, λp, 1.2))
end


# one DR step as solve! does it, recording the Rayleigh damping estimates at each check
function step_run(B, g, plastic; tol=1e-9, c_cfl=0.98, c_damp=0.9, nλ=500)
    geo = FiniteElements(B.mesh); S = PF.Step(B; g, plastic, geo)
    Δu = zeros(SVector{2,Float64}, length(B.mesh.x)); r = similar(Δu)
    res! = (rr, x) -> PF.residual!(rr, B, S, x)
    dg, nf, λnow, stop = PF.displacement_setup(B, S, Δu, res!, r, PF.external_norm(B, S); λstart=nothing, λmax_safety=1.2, diverge=Inf, diverged=Ref(false))
    fu = PF.Relaxing(Δu, r, dg, λnow(Δu), nf; c_cfl, refresh=PF.Remeasure(λnow, nλ))
    λ0 = (c_cfl*2/fu.Δτ)^2   # λmax used at start
    rec = Float64[]
    st = F -> begin
        w = F[1]; c = PF.damping_rate(w.a, w.p, w.r, w.r₀, w.dg, 1.0)
        push!(rec, (c/2)^2); stop(Δu)
    end
    it = PF.dyrel!((fu,), F -> res!(r, Δu); tol, itmax=2_000_000, c_cfl, c_damp, ncheck=10, stop=st, name="theory")
    return it, λ0, rec
end

tol = 1e-9; ccfl = 0.98; q = 0.9
println("case,coarsen,ne,nfree,λmin,λmax,λg,λp,λused,κ,κ_used,N_meas,N_half=½√κ ln,ratio_half,N_sharp=√κ ln/(2 ccfl q),ratio_sharp,λmin_est_median,λmin_est_last,est/true")
for (name, cs) in (("column", [2.0, 1.0, 0.5, 0.25]), ("slump", [3.0, 2.0, 1.5, 1.0]), ("oedometer", [2.0, 1.0, 0.5]))
    for c in cs
        case = perf_case(name; coarsen=c)
        try
            B, st, γ, period, steps = first_period(case)
            ne = size(B.mesh.e2n, 2)
            g = SVector(0.0, -B.continuum.physics.G / steps.n)
            sp = spectrum(deepcopy(B), g; plastic=period.plastic)
            it, λ0, rec = step_run(deepcopy(B), g, period.plastic)
            κ = sp.λmax / sp.λmin; κu = sp.λused / sp.λmin
            Nh = 0.5 * sqrt(κ) * log(1/tol); Ns = sqrt(κ) * log(1/tol) / (2 * ccfl * q)
            med = isempty(rec) ? NaN : median(rec); lst = isempty(rec) ? NaN : rec[end]
            @printf("%s,%.2f,%d,%d,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%.4g,%d,%.0f,%.2f,%.0f,%.2f,%.4g,%.4g,%.2f (negλ=%d)\n", name, c, ne, sp.nfree, sp.λmin, sp.λmax, sp.λg, sp.λp, sp.λused,
                    κ, κu, it, Nh, it/Nh, Ns, it/Ns, med, lst, med/sp.λmin, sp.λneg)
        catch e
            println(name, " ", c, " FAILED ", first(sprint(showerror, e), 300))
        end
        flush(stdout)
    end
end
