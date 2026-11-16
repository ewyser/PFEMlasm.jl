# Moved from dump/duretz/setup.jl (audit FX.1): references in ref/, outputs in out/ (git-ignored).
mkpath(joinpath(@__DIR__, "out"))
# Duretz, Souche, de Borst & Le Pourhiet (2018, G-cubed 19:4904), Test 1 (Fig 2, Table 1): a 4 × 2 km plane-strain box in
# pure shear (x shortened, y extended, Δε = 5e-5 per increment, free-slip sides), elastoplastic, non-associated
# Drucker–Prager F = √J₂ − C cos φ − P sin φ, Q = √J₂ − P sin ψ (their Eqs 11-12; φ = 30°, ψ = 10°, C = 30 MPa, ideal),
# G = 10 GPa, K = 20 GPa, a circular inclusion r = 100 m at the centre with G = 2.5 GPa. PFEMlasm's CappedDruckerPrager
# has exactly this cone (Popov et al.'s Eq 13: k = sin φ, C cos φ, kq = sin ψ); its tensile cap is put just above the
# apex (σₜ = 0.99 C cot φ = 51.4 MPa), far from any stress reached here (|p| ≲ 30 MPa).
using PFEMlasm
const P = PFEMlasm
L, H, r = 4000.0, 2000.0, 100.0
G, K, Ginc = 1.0e10, 2.0e10, 2.5e9
C, φ, ψ = 3.0e7, 30π / 180, 10π / 180
E(G, K) = 9K * G / (3K + G)
ν(G, K) = (3K - 2G) / (2(3K + G))
function duretz_case(; h=40.0, hinc=10.0, element="T6straight")
    zone(G, n) = Dict{String,Any}("mesh.elements" => n, "E" => E(G, K), "nu" => ν(G, K), "rho0" => 1.0, "c0" => C,
                                  "phi" => φ, "psi" => ψ, "sigma_t" => 0.99C * cos(φ) / sin(φ))
    Ainc = π * r^2
    layout = Layout(; L=[L, H], nel=[round(Int, L / h), round(Int, H / h)], ni=1,
                      zones=[Zone("matrix", Block([0.0, 0.0], [L, H])), Zone("inclusion", Ball([L / 2, H / 2], r))])
    settings = Settings(; zones=Dict("matrix" => zone(G, round(Int, 2(L * H - Ainc) / h^2)), "inclusion" => zone(Ginc, round(Int, 2Ainc / hinc^2))),
                          sides=Dict("left" => Roller(), "right" => Roller(), "bottom" => Roller(), "top" => Roller()),
                          options=Dict("mesh" => Dict{String,Any}("element" => element, "sizing" => "elements", "remesh" => 0.0),
                                       "material" => Dict{String,Any}("behaviour" => "plastic", "model" => "DPC")),
                          run=Dict{String,Any}("G" => 0.0))   # one equilibrium (no period written)
    return Case(layout, settings)
end
