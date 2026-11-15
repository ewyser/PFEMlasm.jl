# Example cases, written in code.

"""
    block_case(; h=0.5, element="T7", plastic=true) -> Case

Sutcliffe et al.'s §4.3 block (2026): an 8 × 8 m block on a smooth base (roller) beside a symmetry plane (roller), in a
20 × 10 m domain, meshed at element size `h` (`2·64/h²` elements), von Mises with `c₀ = 20` kPa (the Lode reading), `E = 1` MPa, `ν = 0.3`,
`ρ₀ = 1000` kg/m³, `g = 10` m/s² in 10 load steps (one equilibrium period).
"""
function block_case(; h::Real=0.5, element::AbstractString="T7", plastic::Bool=true)
    layout = Layout(; L=[20.0, 10.0], nel=[round(Int, 20 / h), round(Int, 10 / h)], ni=1,
                      zones=[Zone("block", Block([0.0, 0.0], [8.0, 8.0]))])
    settings = Settings(; zones=Dict("block" => Dict("mesh.elements" => round(Int, 2 * 64 / h^2), "E" => 1.0e6, "nu" => 0.3,
                                                     "rho0" => 1000.0, "c0" => 2.0e4)),
                          sides=Dict("left" => "roller", "bottom" => "roller"),
                          options=Dict("mesh" => Dict("element" => element),
                                       "material" => Dict("behaviour" => plastic ? "plastic" : "elastic")),
                          time=Dict("period" => [Dict{String,Any}("analysis" => "static")]),
                          run=Dict("G" => 10.0, "steps" => [Dict{String,Any}("lstps" => 10)]))
    return Case(layout, settings)
end

"""
    slump_case(; L=[64.1584, 16.0396], nel=[40, 10], ni=2, lz=12.8, h=1.0, element="T7straight", E=1.0e6, nu=0.3,
               rho=2430.0, plastic=true, c0=20.0e3, phi=20π/180, phi_base=7.5π/180, remesh=0.0) -> Case

ElastoPlasm's slump (`ElastoPlasm/src/home/script/example/slump.jl`, `slump(L, nel)`), its geometry copied: a slope
`z = 0.625 Lx − 1.25 x` cut into a layer up to the highest boundary of ElastoPlasm's sub-cells (`nel`, `ni` per cell)
below `lz`, on a base layer below `0.3 lz` (a second zone, elastically the same; in ElastoPlasm it differs only in its
friction angle and temperature), rollers on the left, right and bottom (ElastoPlasm's default `bcs`). Hencky,
`E = 1 MPa`, `ν = 0.3`, and `ρ = (1 − n₀)ρ₀ = 2430 kg/m³`: ElastoPlasm's solid mass with its default `ρ₀ = 2700`,
`n₀ = 0.1`. Each zone meshed at element size `h` (`2·area/h²` elements). Drucker–Prager (`plastic`, the default; `plastic=false`: elastic)
with ElastoPlasm's default cohesion `c0` and friction angles (`phi`, `phi_base` in the base layer) and no softening
(ElastoPlasm's default softens, `Hp = −30 kPa` to `cᵣ = 4 kPa`, regularised by its nonlocal plastic strain, which
PFEMlasm does not have); `remesh` is the case's `mesh.remesh` [°]. Plastic, its time is two periods: the slope
cannot stand under full gravity (a static analysis stalls near g ≈ 3.4 m/s², no equilibrium beyond), so an equilibrium
loads it elastic (10 load steps), then a dynamic period lets it flow for `duration = 5` s, ElastoPlasm's plastic period
(`tep`), from `dt = 0.05` s (the plastic slump's, `dump/plastic/slump.jl`); elastic, one equilibrium.
"""
function slump_case(; L=[64.1584, 16.0396], nel=[40, 10], ni::Integer=2, lz::Real=12.8, h::Real=1.0,
                    element::AbstractString="T7straight", E::Real=1.0e6, nu::Real=0.3, rho::Real=2430.0,
                    plastic::Bool=true, c0::Real=20.0e3, phi::Real=20π / 180, phi_base::Real=7.5π / 180, remesh::Real=0.0)
    Lx, sub = L[1], L[end] / (nel[end] * ni)
    wl   = 0.15 * lz
    top  = min(sub * floor(lz / sub), 0.625 * Lx)
    xs(z) = (0.625 * Lx - z) / 1.25
    slope = [[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(top), top], [0.0, top]]
    base  = [[0.0, 0.0], [Lx, 0.0], [Lx, wl], [xs(wl), wl], [xs(2wl), 2wl], [0.0, 2wl]]
    area(p) = abs(sum(p[i][1] * p[mod1(i + 1, end)][2] - p[mod1(i + 1, end)][1] * p[i][2] for i ∈ eachindex(p))) / 2
    N(a) = round(Int, 2a / h^2)
    values(n, φ) = Dict{String,Any}("mesh.elements" => n, "E" => Float64(E), "nu" => Float64(nu), "rho0" => Float64(rho),
                                    "c0" => Float64(c0), "phi" => Float64(φ))
    layout = Layout(; L=Float64.(L), nel, ni, zones=[Zone("slope", Polygon(slope)), Zone("base", Polygon(base))])
    behaviour = plastic ? Dict("behaviour" => "plastic", "model" => "DP") : Dict("behaviour" => "elastic")
    settings = Settings(; zones=Dict("slope" => values(N(area(slope) - area(base)), phi), "base" => values(N(area(base)), phi_base)),
                          sides=Dict("left" => "roller", "right" => "roller", "bottom" => "roller", "top" => "free"),
                          options=Dict("mesh" => Dict("element" => element, "remesh" => Float64(remesh)), "material" => behaviour),
                          time=Dict("period" => plastic ? [Dict{String,Any}("analysis" => "static", "elastic" => true),
                                                           Dict{String,Any}("analysis" => "dynamic", "duration" => 5.0)] :
                                                          [Dict{String,Any}("analysis" => "static")]),
                          run=Dict("G" => 9.81, "steps" => plastic ? [Dict{String,Any}("lstps" => 10), Dict{String,Any}("dt" => 0.05)] :
                                                                     [Dict{String,Any}("lstps" => 10)]))
    return Case(layout, settings)
end
