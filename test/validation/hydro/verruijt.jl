# Analytical solutions of Verruijt (2015), *Theory and Problems of Poroelasticity* (library: books/poroelasticity/),
# incompressible fluid and particles (α = 1, S = 0), as the validation scripts compare with them. Pressures in units of
# the load, lengths and times as given. Each function cites its equations.

# Talbot's inversion of a Laplace transform `f(s)` at the time `t` (Verruijt Eqs 3.37–3.39, after Abate & Whitt 2006),
# `M` terms
function talbot(f, t; M=24)
    s = 0.0
    for k ∈ 0:M - 1
        if k == 0
            δ = 2M / 5
            γ = exp(δ) / 2
        else
            c = cot(k * π / M)
            δ = 2k * π / 5 * (c + im)
            γ = (1 + im * (k * π / M) * (1 + c^2) - im * c) * exp(δ)
        end
        s += real(γ * f(δ / t))
    end
    return 2 / (5t) * s
end

# the roots of `g` on (lo, hi) found by bisection, `g` changing sign once there
function bisect(g, lo, hi; tol=1.0e-14)
    glo = g(lo)
    while hi - lo > tol * max(1.0, abs(hi))
        mid = (lo + hi) / 2
        gm  = g(mid)
        if sign(gm) == sign(glo)
            lo, glo = mid, gm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

"""
    two_layers(; h1, h2, c1, c2, k1, k2, nterms=200) -> (z, t) -> p/p0

Consolidation of two layers (Verruijt §2.6.1): `z` from the interface (upper layer `0 < z < h1`, drained at its top;
lower `−h2 < z < 0`, impermeable at its base), the same compressibility in both, conductivities `k1`, `k2`,
consolidation coefficients `c1`, `c2`; the pore pressure after a step load, over its initial value, as a function of
`(z, t)`. Eqs 2.234–2.241, the roots `x_j` of Eq 2.236 found once, scanned in steps of `ε` and bisected, as Verruijt
describes.
"""
function two_layers(; h1, h2, c1, c2, k1, k2, nterms=200)
    t1, t2 = h1^2 / c1, h2^2 / c2                          # Eq 2.234
    t12    = sqrt(t1 / t2)                                 # Eq 2.237
    β      = k2 / k1 * sqrt(c1 / c2)                       # Eq 2.226: k₂q₂/(k₁q₁), q = √(s/c); √(k₂/k₁) for one m_v
    Q(x)   = -β * sin(t12 * x) * sin(x) + cos(t12 * x) * cos(x)   # Eq 2.236
    roots  = Float64[]
    ε      = 1.0e-3 * min(1.0, 1 / t12)
    x      = ε
    while length(roots) < nterms
        if sign(Q(x)) != sign(Q(x + ε))
            push!(roots, bisect(Q, x, x + ε))
        end
        x += ε
    end
    den = [(1 + β * t12) * cos(t12 * xj) * sin(xj) + (β + t12) * sin(t12 * xj) * cos(xj) for xj ∈ roots]
    function p(z, t)
        s = 0.0
        for (xj, d) ∈ zip(roots, den)
            num = z ≥ 0 ? cos(xj) * cos(t12 * xj * z / h1) - β * sin(xj) * sin(t12 * xj * z / h1) :   # Eq 2.240
                          cos(xj) * cos(xj * z / h2) - sin(xj) * sin(xj * z / h2)                    # Eq 2.241
            s += num / d * exp(-xj^2 * t / t2) / xj
        end
        return 2s
    end
    return p
end

"""
    periodic_load(z, t; h, c, t0, nterms=400) -> p/q′

A layer under the periodic load `q sin²(πt/t0)` (Verruijt §2.4): `z` from its impermeable base, drained at `z = h`,
consolidation coefficient `c`; the pore pressure over `q′` (`q` for incompressible constituents, Eq 2.90). The complete
solution, Eq 2.166 (the steady state 2.159 and the consolidation terms 2.163), `t_c = h²/c` (Eq 2.167).
"""
function periodic_load(z, t; h, c, t0, nterms=400)
    a  = sqrt(π / (c * t0))                                # Eq 2.97
    w  = cosh((1 + im) * a * z) / cosh((1 + im) * a * h) - 1
    ω  = 2π * t / t0
    p  = -imag(w) / 2 * sin(ω) + real(w) / 2 * cos(ω)
    tc = h^2 / c
    for k ∈ 0:nterms - 1
        m  = 1 + 2k
        p += 2 / π * (-1)^k / m * cos(m * π * z / (2h)) / (1 + m^4 * π^2 * t0^2 / (64tc^2)) * exp(-m^2 * π^2 * t / (4tc))
    end
    return p
end

"""
    mandel(x, t; a, c, ν, nterms=200) -> p/p0

Mandel's problem (Verruijt §3.2.1): a strip `−a < x < a` drained at its sides, loaded at `t = 0` through a rigid,
frictionless plate, plane strain; the pore pressure over its initial value `p0 = q/2` (Eq 3.31). Eq 3.36 with `4η` for
its printed `2η`: as printed it is `p/q` (it gives ½ at `t = 0`, and half of Verruijt's own Fig 3.3); the residues of
Eq 3.32 at its poles give `4η`, and Talbot's inversion of Eq 3.32 (`mandel_laplace`) agrees with it (the script checks
both). The roots `ξ_j` of `tan ξ = 2ηξ` (Eq 3.34), one in each `((j − 1)π, (j − 1)π + π/2)`; `η` of Eq 3.24, `c` of
Eq 3.13.
"""
function mandel(x, t; a, c, ν, nterms=200)
    η = (1 - ν) / (1 - 2ν)
    s = 0.0
    for j ∈ 1:nterms
        lo, hi = (j - 1) * π + 1.0e-12, (j - 1) * π + π / 2 - 1.0e-12
        ξ  = bisect(ξ -> sin(ξ) - 2η * ξ * cos(ξ), lo, hi)
        s += cos(ξ) * (cos(ξ * x / a) - cos(ξ)) / (1 - 2η * cos(ξ)^2) * exp(-ξ^2 * c * t / a^2)
    end
    return 4η * s
end

# the Laplace transform of Mandel's pore pressure over p0 (Eq 3.32), to check `talbot` against the series
function mandel_laplace(x, s; a, c, ν)
    η = (1 - ν) / (1 - 2ν)
    ξ = a * sqrt(s / c)
    return 2η / s * (cosh(ξ * x / a) - cosh(ξ)) / (sinh(ξ) / ξ - 2η * cosh(ξ))
end

"""
    mandel_strain(t; a, c, ν, G, q) -> ε_zz

The vertical strain under Mandel's rigid plate (uniform in the strip), by Talbot's inversion of its transform, derived
here from Verruijt §3.2.1: Hooke's law in plane strain, `σ′_zz = −λε − 2Gε_zz` (stresses positive in compression,
`σ′ = σ − p`), with Eq 3.6 for `σ_zz` and Eq 3.18 (`p = (K + 4G/3)ε + b`, `b` uniform in `x`), gives
`ε_zz = −b/(2G)`, and Eqs 3.19–3.21 with 3.28 give `b̄ = −(K + 4G/3) C₁ cosh ξ`, `ξ = a√(s/c)`:

    ε̄_zz = η q / (2G s) · cosh ξ / (sinh ξ/ξ − 2η cosh ξ).

Its limits: `−q/(4G)` at `t = 0⁺` (undrained, incompressible) and `−q(1 − ν)/(2G) = −q(1 − ν²)/E` drained, both checked
by the script. Negative: a shortening.
"""
function mandel_strain(t; a, c, ν, G, q)
    η = (1 - ν) / (1 - 2ν)
    function f(s)
        ξ = a * sqrt(s / c)
        return η * q / (2G * s) / (tanh(ξ) / ξ - 2η)
    end
    return talbot(f, t)
end
