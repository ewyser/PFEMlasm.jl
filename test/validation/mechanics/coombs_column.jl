# Moved from dump/column/coombs.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Coombs, Charlton, Cortis & Augarde (2018, CMAME 338:1, §4.1): an elastic column compressed under self weight,
# l₀ = 50 m high, 2 m wide, rollers on the base and sides, E = 1 MPa, ν = 0, ρ₀ = 80 kg/m³, g = 10 m/s² in 50 load steps.
# Exact Cauchy stress σzz = −ρ₀g(l₀ − Z) (Eq 42), Z the initial height; error (Eq 44)
# Σ_q |σzz,q − σzzᵃ(Z_q)| V_q⁰ / (ρ₀ g l₀ V₀) over the quadrature points. One cell across (a stated choice: the paper
# does not give it), nz cells up. Usage: julia -t 8 --project=<PFEMlasm> coombs.jl. Writes coombs.jld2.
using PFEMlasm, StaticArrays, LinearAlgebra, JLD2
using PFEMlasm: get_elements   # not exported
const P = PFEMlasm

W, l0, E, ν, ρ0, g = 2.0, 50.0, 1.0e6, 0.0, 80.0, 10.0
K, G = get_elastic_moduli(E, ν)
model = VonMises{Float64,2}(G, K, 0.0, 1.0e12, 1.0e12)            # elastic: never reached (the period elastic anyway)
roll = [:left => Roller(), :right => Roller(), :bottom => Roller()]
nzs = [1, 2, 4, 8, 16, 32, 64]
res = Dict{String,Any}("nz" => nzs, "h" => l0 ./ nzs)
for (name, el) ∈ pairs(get_elements())
    err, sxx, its, wall = Float64[], Float64[], Int[], Float64[]
    for nz ∈ nzs
        xv, tri = rectangle_triangles((W, l0), (1, nz))
        C   = Continuum(; space=Space(; L=[W, Inf]), material=Material(; skeleton=Skeleton(; ρs=ρ0, mechanical=MechanicalSkeleton(; model))), fields=Fields(; u=0))
        B   = discretize(C, TriMesh(xv, tri; element=el))
        S   = sequence(Evolution([Period(; conditions=Conditions(roll...; G=g))]); steps=[LoadSteps(50)])   # one equilibrium, 50 load steps
        geo = P.FiniteElements(B.mesh)
        Z   = getindex.(geo.xq, 2)                                 # the points' initial height
        V   = copy(geo.dΩ)                                         # and initial volume
        t   = @elapsed it = only(solve!(B, S))
        σ   = [get_tensor(B.state.τ[i], Val(2)) / B.state.J[i] for i ∈ CartesianIndices(B.state.τ)]
        e   = sum(abs(σ[i][2, 2] + ρ0 * g * (l0 - Z[i])) * V[i] for i ∈ eachindex(σ)) / (ρ0 * g * l0 * W * l0)
        push!(err, e); push!(sxx, maximum(s -> abs(s[1, 1]), σ) / (ρ0 * g * l0)); push!(its, sum(it)); push!(wall, t)
        println("$name nz = $nz: error $(round(e, sigdigits=3)), max |σxx|/(ρ₀gl₀) $(round(sxx[end], sigdigits=2)), ",
                "$(sum(it)) DR iterations, $(round(t, digits=1)) s")
    end
    slopes = [log(err[k] / err[k+1]) / log(2) for k ∈ 1:length(err)-1]
    println("$name slopes: ", round.(slopes, digits=2))
    res[string(name)] = (; err, sxx, its, wall, slopes)
end
jldsave(joinpath(@__DIR__, "out", "coombs.jld2"); res)
