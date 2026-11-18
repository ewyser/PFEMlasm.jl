# residual! alone at this process's thread count, on three slump meshes; plus the serial tail (scatter) timed separately
include(joinpath(@__DIR__, "common.jl"))
const PF = PFEMlasm
tmin(f, n) = (f(); minimum(@elapsed(f()) for _ in 1:n))
function bench(cs)
    case = perf_case("slump"; coarsen=cs); B = case_discretum(case)
    geo = FiniteElements(B.mesh); ne = size(B.mesh.e2n, 2)
    g = SVector(0.0, -9.81); S = PF.Step(B; g, plastic=true, geo)
    fixed_B = PFEMlasm.node_fixed(B)
    Δu = [SVector(1e-4*sin(i), -1e-4*cos(i)) .* SVector(!fixed_B[i][1], !fixed_B[i][2]) for i in 1:length(B.mesh.x)]
    r = similar(Δu)
    f() = PF.residual!(r, B, S, Δu)
    t = tmin(f, 300)
    fe, bad = S.work; e2n = B.mesh.e2n; NN = size(e2n,1)
    function tail(r, fe, e2n)
        fill!(r, zero(eltype(r)))
        for e in axes(e2n,2), a in 1:size(e2n,1)
            n = e2n[a,e]; r[n] += fe[a,e]
        end
        fixed_B = PFEMlasm.node_fixed(B)
        for n in eachindex(r); r[n] = r[n] .* .!fixed_B[n]; end
        r
    end
    tt = tmin(() -> tail(r, fe, e2n), 300)
    al = @allocated f()
    @printf("threads=%d coarsen=%.1f ne=%d residual!=%.1f us  serial tail (fill+scatter+mask)=%.1f us (%.0f%%)  alloc=%d B\n", Threads.nthreads(), cs, ne, 1e6t, 1e6tt, 100tt/t, al)
end
for cs in (2.0, 1.0, 0.5, 0.25); bench(cs); end
