# Example cases, written in code.

"""
    block_case(; h=0.5, element="T7", plastic=true) -> Case

Sutcliffe et al.'s §4.3 block (2026): an 8 × 8 m block on a smooth base (roller) beside a symmetry plane (roller), in
a 20 × 10 m domain, meshed at element size `h` (`2·64/h²` elements). Von Mises with `c₀ = 20` kPa (the Lode reading),
`E = 1` MPa, `ν = 0.3`, `ρ₀ = 1000` kg/m³; `g = 10` m/s² in 10 load steps, one equilibrium period. With
`plastic=false` it is elastic.
"""
function block_case(; h::Real=0.5, element::AbstractString="T7", plastic::Bool=true)
    layout = Layout(; L=[20.0, 10.0], nel=[round(Int, 20 / h), round(Int, 10 / h)], ni=1,
                      zones=[Zone("block", Block([0.0, 0.0], [8.0, 8.0]))])
    settings = Settings(; zones=Dict("block" => Dict("discretization.elements" => round(Int, 2 * 64 / h^2), "material.mechanical.E" => 1.0e6, "material.mechanical.nu" => 0.3,
                                                     "material.rho_s" => 1000.0, "material.mechanical.c0" => 2.0e4)),
                          sides=Dict("left" => "roller", "bottom" => "roller"),
                          options=Dict("discretization.element" => element, "evolution.G" => 10.0,
                                       "material.mechanical.behaviour" => plastic ? "plastic" : "elastic"),
                          sequence=[Dict("evolution.analysis" => "static", "sequence.load_steps" => 10)])
    return Case(layout, settings)
end

"""
    slump_case(; L=[64.1584, 16.0396], nel=[40, 10], ni=2, lz=12.8, h=1.0, element="T7straight", E=1.0e6, nu=0.3,
               rho=2430.0, plastic=true, c0=20.0e3, phi=20π/180, phi_base=7.5π/180, remesh=false) -> Case

ElastoPlasm's slump (`ElastoPlasm/src/home/script/example/slump.jl`, `slump(L, nel)`), its geometry copied. The slope
`z = 0.625 Lx − 1.25 x` is cut into a layer up to the highest boundary of ElastoPlasm's sub-cells (`nel`, `ni` per
cell) below `lz`, on a base layer below `0.3 lz`: a second zone, elastically the same (in ElastoPlasm it differs only
in its friction angle and temperature). Rollers on the left, right and bottom (ElastoPlasm's default `bcs`). Each zone
is meshed at element size `h` (`2·area/h²` elements).

Hencky, `E = 1 MPa`, `ν = 0.3`, and `ρ = (1 − n₀)ρ₀ = 2430 kg/m³`, ElastoPlasm's solid mass with its default
`ρ₀ = 2700`, `n₀ = 0.1`. Drucker–Prager when `plastic` (the default; `plastic=false`: elastic), with ElastoPlasm's
default cohesion `c0` and friction angles (`phi`; `phi_base` in the base layer), and no softening: ElastoPlasm's
default softens (`Hp = −30 kPa` to `cᵣ = 4 kPa`), regularised by its nonlocal plastic strain, which PFEMlasm does not
have. `remesh` sets `sequence.remesh`, off by default here because the recorded slump runs did not remesh.

Plastic, the slope cannot stand under full gravity (a static analysis stalls near g ≈ 3.4 m/s², no equilibrium
beyond), so the case has two periods: an elastic equilibrium in 10 load steps, then a dynamic period that lets it flow
for `duration = 5` s, ElastoPlasm's plastic period (`tep`), from `dt = 0.05` s (the plastic slump's,
`dump/plastic/slump.jl`). Elastic, it has one equilibrium.
"""
function slump_case(; L=[64.1584, 16.0396], nel=[40, 10], ni::Integer=2, lz::Real=12.8, h::Real=1.0,
                    element::AbstractString="T7straight", E::Real=1.0e6, nu::Real=0.3, rho::Real=2430.0,
                    plastic::Bool=true, c0::Real=20.0e3, phi::Real=20π / 180, phi_base::Real=7.5π / 180, remesh::Bool=false)
    Lx, sub = L[1], L[end] / (nel[end] * ni)
    wl   = 0.15 * lz
    top  = min(sub * floor(lz / sub), 0.625 * Lx)
    xs(z) = (0.625 * Lx - z) / 1.25
    slope = [[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(top), top], [0.0, top]]
    base  = [[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(2wl), 2wl], [0.0, 2wl]]
    area(p) = abs(sum(p[i][1] * p[mod1(i + 1, end)][2] - p[mod1(i + 1, end)][1] * p[i][2] for i ∈ eachindex(p))) / 2
    N(a) = round(Int, 2a / h^2)
    values(n, φ) = Dict{String,Any}("discretization.elements" => n, "material.mechanical.E" => Float64(E), "material.mechanical.nu" => Float64(nu), "material.rho_s" => Float64(rho),
                                    "material.mechanical.c0" => Float64(c0), "material.mechanical.phi" => Float64(φ))
    layout = Layout(; L=Float64.(L), nel, ni, zones=[Zone("slope", Polygon(slope)), Zone("base", Polygon(base))])
    behaviour = plastic ? Dict("material.mechanical.behaviour" => "plastic", "material.mechanical.model" => "DP") :
                          Dict("material.mechanical.behaviour" => "elastic")
    settings = Settings(; zones=Dict("slope" => values(N(area(slope) - area(base)), phi), "base" => values(N(area(base)), phi_base)),
                          sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller", "top" => "free"),
                          options=merge(Dict("discretization.element" => element, "sequence.remesh" => remesh ? "on" : "off",
                                             "evolution.G" => 9.81), behaviour),
                          sequence=plastic ? [Dict("evolution.analysis" => "static", "evolution.elastic" => true, "sequence.load_steps" => 10),
                                              Dict("evolution.analysis" => "dynamic", "evolution.duration" => 5.0, "sequence.dt" => 0.05)] :
                                             [Dict("evolution.analysis" => "static", "sequence.load_steps" => 10)])
    return Case(layout, settings)
end
