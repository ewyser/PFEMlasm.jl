# PFEM: new in PFEMlasm. Saturated hydro-mechanics, step 1: transient Darcy flow on a rigid skeleton. The pore pressure
# lives on the vertices (PFEM's particles), linear in each element (P1, Taylor–Hood with the quadratic displacement of
# step 2); each step solved by DR, as the coupled problem will be (Duretz et al. 2026, GMD 19:5343, §7.2: the fluid
# pressure relaxed with its own pseudo-time step and damping).

export Darcy, darcy!, darcy_residual!, p1_weights

"""
    Darcy{T2}

A saturated porous body's fluid, for Darcy flow through it (`darcy!`): what the mass balance of the pore fluid needs at
the quadrature points, and its boundary conditions at the vertices.

# Fields
- `n ::Matrix{T2}`: the porosity at each quadrature point (`NQ × elements`).
- `k ::Matrix{T2}`: the hydraulic conductivity [m/s] at each quadrature point; the mobility (permeability over
  viscosity) is `k/(ρw g₀)` with the standard gravity `g₀ = 9.81` m/s², whatever the body force (a stated choice: the
  usual definition of a conductivity).
- `Kw ::T2`: the fluid's bulk modulus [Pa] (`Inf`: incompressible).
- `ρw ::T2`: the fluid's density [kg/m³].
- `drained ::Vector{Bool}`: per vertex, whether its pore pressure is held at zero (a drained boundary); the others are
  impermeable unless drained.

# Constructors
    Darcy(mesh; n, k, Kw=2.2e9, ρw=1000.0, drained=x -> false)

`n` and `k` are values, or functions of a quadrature point's position; `drained(x)` of a vertex's.
"""
struct Darcy{T2}
    n       ::Matrix{T2}
    k       ::Matrix{T2}
    Kw      ::T2
    ρw      ::T2
    drained ::Vector{Bool}
end
function Darcy(mesh::TriMesh{T2}; n, k, Kw::Real=2.2e9, ρw::Real=1000.0, drained=x -> false) where {T2}
    geo = Geometry(mesh)
    at(v, x) = v isa Function ? T2(v(x)) : T2(v)
    return Darcy{T2}([at(n, x) for x ∈ geo.xq], [at(k, x) for x ∈ geo.xq], T2(Kw), T2(ρw),
                     Bool[drained(mesh.x[i]) for i ∈ 1:mesh.nv])
end

"""
    p1_weights(Val(NN), T2) -> SMatrix{3,NN,T2}

The values of the three corner linear functions `Lᵢ` at an element's `NN` nodes (corners 1–3, then the edge nodes
4 = (1,2), 5 = (2,3), 6 = (3,1), then the bubble 7): `N̂ = W * N` interpolates `Lᵢ` by the element's own nodal basis,
which reproduces it exactly (it lies in the element's space), on straight and curved elements alike, and `∇N̂ = W * ∇N`.
"""
function p1_weights(::Val{3}, ::Type{T2}) where {T2}
    return SMatrix{3,3,T2}(I)
end
function p1_weights(::Val{6}, ::Type{T2}) where {T2}
    h, z, o = T2(0.5), zero(T2), one(T2)
    return SMatrix{3,6,T2}(o, z, z, z, o, z, z, z, o, h, h, z, z, h, h, h, z, h)
end
function p1_weights(::Val{7}, ::Type{T2}) where {T2}
    t = T2(1 / 3)
    return hcat(p1_weights(Val(6), T2), SVector{3,T2}(t, t, t))
end

const G0 = 9.81                                              # the standard gravity of a hydraulic conductivity [m/s²]

"""
    darcy_residual!(r, mesh, geo, d, pw, pwn, Δt, g) -> r

The fluid mass balance's out-of-balance at each vertex for the pore pressure `pw` [Pa] at the step's end, from `pwn`
at its start, over `Δt` (backward Euler), on a rigid skeleton:
`rᵢ = −∫ N̂ᵢ (n/Kw)(pw − pwn) dΩ − Δt ∫ ∇N̂ᵢ · λ (∇pw − ρw g) dΩ`, `λ = k/(ρw g₀)` the mobility, the weak form of
`(n/Kw) ∂pw/∂t = ∇·[λ (∇pw − ρw g)]` with impermeable boundaries (natural); the sign is the pseudo-transient one, so
that relaxing `pw` along `r` converges. A drained vertex gets `r = 0`.
"""
function darcy_residual!(r::AbstractVector{T2}, mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, pw, pwn, Δt::T2,
                         g::SVector{2,T2}) where {T2,NN,NQ}
    W = p1_weights(Val(NN), T2)
    fill!(r, zero(T2))
    s = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    for e ∈ axes(mesh.e2n, 2)
        v  = (mesh.e2n[1, e], mesh.e2n[2, e], mesh.e2n[3, e])
        P  = SVector{3,T2}(pw[v[1]], pw[v[2]], pw[v[3]])
        Pn = SVector{3,T2}(pwn[v[1]], pwn[v[2]], pwn[v[3]])
        re = zero(SVector{3,T2})
        for q ∈ 1:NQ
            Nh = W * geo.N[q]                                # the three P1 functions at the point
            Gh = W * geo.∇N[q, e]                            # their gradients, 3 × 2
            λ  = d.k[q, e] / (d.ρw * T2(G0))
            re += (Nh * (d.n[q, e] * s * dot(Nh, P - Pn)) + Δt * λ * (Gh * (Gh' * P - d.ρw * g))) * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            r[v[a]] -= re[a]
        end
    end
    for i ∈ eachindex(r)
        d.drained[i] && (r[i] = zero(T2))
    end
    return r
end

# the Jacobi diagonal of the (linear, symmetric) flow operator and a Gershgorin bound on its largest eigenvalue once
# preconditioned: the sum of the element matrices' absolute values over the diagonal (an upper bound), free vertices
function darcy_operator(mesh::TriMesh, geo::Geometry{T2,NN,NQ}, d::Darcy{T2}, Δt::T2) where {T2,NN,NQ}
    W  = p1_weights(Val(NN), T2)
    s  = isinf(d.Kw) ? zero(T2) : one(T2) / d.Kw
    dg = zeros(T2, mesh.nv)
    rs = zeros(T2, mesh.nv)
    for e ∈ axes(mesh.e2n, 2)
        A = zero(SMatrix{3,3,T2})
        for q ∈ 1:NQ
            Nh, Gh = W * geo.N[q], W * geo.∇N[q, e]
            λ = d.k[q, e] / (d.ρw * T2(G0))
            A += (d.n[q, e] * s * Nh * Nh' + Δt * λ * Gh * Gh') * geo.dΩ[q, e]
        end
        for a ∈ 1:3
            i = mesh.e2n[a, e]
            dg[i] += A[a, a]
            rs[i] += sum(abs, A[a, :])
        end
    end
    λmax = zero(T2)
    for i ∈ eachindex(dg)
        if d.drained[i] || !(dg[i] > 0)
            dg[i] = one(T2)
        else
            λmax = max(λmax, rs[i] / dg[i])
        end
    end
    return dg, max(λmax, eps(T2))
end

"""
    darcy!(pw, mesh, d; t_end, Δt, g=(0, −9.81), tol=1e-9, itmax=1_000_000, after=nothing) -> Vector{Int}

Transient Darcy flow through the rigid porous body `mesh` with fluid `d` (`Darcy`), the pore pressure `pw` [Pa] at its
vertices advanced from its current values to `t_end` in steps of `Δt` (the last shortened to land on it), each by
backward Euler (`darcy_residual!`) solved by DR (`dyrel!`) with the operator's Jacobi diagonal and a Gershgorin bound
on its spectrum (exact enough: the operator is linear and does not change within a step), the drained vertices held at
zero; the convergence measured against the step's residual at its start. `after(pw, (; step, t))`, if given, after
each step. Returns the DR iterations of each step.
"""
function darcy!(pw::Vector{T2}, mesh::TriMesh{T2}, d::Darcy{T2}; t_end::Real, Δt::Real,
                g=SVector{2,T2}(0, -9.81), tol::Real=1.0e-9, itmax::Int=1_000_000, after=nothing) where {T2}
    length(pw) == mesh.nv || throw(ArgumentError("darcy!: one pore pressure per vertex ($(mesh.nv)), got $(length(pw))"))
    geo = Geometry(mesh)
    g   = SVector{2,T2}(g)
    its = Int[]
    t   = zero(T2)
    for i ∈ eachindex(pw)
        d.drained[i] && (pw[i] = zero(T2))
    end
    while t < T2(t_end) - eps(T2) * max(one(T2), abs(T2(t_end)))
        dt  = min(T2(Δt), T2(t_end) - t)
        pwn = copy(pw)
        r   = similar(pw)
        res! = (r, x) -> darcy_residual!(r, mesh, geo, d, x, pwn, dt, g)
        dg, λmax = darcy_operator(mesh, geo, d, dt)
        res!(r, pw)
        nf  = sqrt(sum(abs2, r))
        iszero(nf) && (nf = one(T2))
        it  = dyrel!(pw, res!, r, dg, λmax, nf; tol=T2(tol), itmax, c_cfl=T2(0.98), c_damp=T2(0.9), ncheck=10,
                     name="darcy!")
        t  += dt
        push!(its, it)
        isnothing(after) || after(pw, (; step=length(its), t))
    end
    return its
end
