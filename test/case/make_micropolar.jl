# Writes the micropolar validation cases (O'Hare, Coombs, Gourgiotis & Augarde 2026, CMAME 449:118516) into
# test/case/micropolar/: their §4.1 shear layer and §4.2 biaxial test, values from the paper and the authors' code
# (github.com/TedOHare/Micropolar-MPM @ 2a85e28; docs/notes/micropolar_ohare2026.md). julia --project=../validation make_micropolar.jl
using PFEMlasm
root = joinpath(@__DIR__, "micropolar")
stage(a; kw...) = Dict{String,Any}("analysis" => a, (String(k) => v for (k, v) ∈ kw)...)
off  = Dict{String,Any}("status" => "off")
function write(file, case, header)
    mkpath(root)
    f = joinpath(root, file)
    save_case(f, case)
    Base.write(f, join("# " .* split(header, "\n"), "\n") * "\n\n" * read(f, String))
end
free = Dict("left" => "free", "right" => "free", "bottom" => "free", "top" => "free")
mdp(E, ν, c, φ, ψ, ℓ, κr) = Dict{String,Any}("E" => E, "nu" => ν, "rho0" => 0.0, "c0" => c, "phi" => φ, "psi" => ψ, "ell" => ℓ,
                                            "kappa_ratio" => κr)
plastic = Dict{String,Any}("status" => "on", "behaviour" => "plastic", "model" => "MDP")

# §4.1 shear layer: a 10 × 100 mm column (an infinite layer's slice), λ = μ = 4 GPa (E = 10 GPa, ν = 0.25), k = 100 MPa
# (c from Eq 74), H = 0, φ = 8.6°, ψ = 2°, ℓ = 5 mm, κ = μ/10; the central row's yield strength 10 % lower; every node's
# vertical displacement held, the base held, the top displaced 20 mm; θ free. Their grids: 9, 19, 39 cells tall (1, 2, 4
# wide); here a T6 mesh of the same size h = 100 mm / cells, its sides free as in their code (periodic sides, the
# paper's "horizontal displacement gradients are excluded", confine the dilatancy: with ψ > 0 both models then harden
# to 66 MPa at 20 mm, no localisation; their curves soften, so the slice widens). ℓ = 0 is the classical
# counterpart: the same law and yield function without microrotation (Q the polar rotation of Fᵉ, no couple stress).
# Not ℓ → 0 with θ kept: a continuous θ field coupled through κ still resists a rotation jump across the band, a
# regularisation of its own (the band spread over three rows).
φ, ψ = 8.6π / 180, 2π / 180
c41  = 1.0e8 * (3 - sin(φ)) / (6cos(φ))
for (name, nz) ∈ (("coarse", 9), ("medium", 19), ("fine", 39)), (kind, κr, ℓ) ∈ (("micropolar", 0.1, 5.0e-3), ("classical", 0.1, 0.0))
    H, W = 0.1, 0.01
    zl, zh = floor(nz / 2) * H / nz, ceil(nz / 2) * H / nz
    e = 1.0e-6
    write("shear_layer_$(kind)_$(name)_case.toml",
          Case(Layout(; L=[W, H], nel=[1, nz], ni=1,
                      zones=[Zone("layer", Block([0.0, 0.0], [W, H])), Zone("weak", Block([0.0, zl], [W, zh]))],
                      groups=[Zone("slice", Block([-e, -e], [W + e, H + e])), Zone("base", Block([-e, -e], [W + e, e])),
                              Zone("top", Block([-e, H - e], [W + e, H + e]))]),
               Settings(; zones=Dict("layer" => mdp(1.0e10, 0.25, c41, φ, ψ, ℓ, κr), "weak" => mdp(1.0e10, 0.25, 0.9c41, φ, ψ, ℓ, κr)),
                        sides=free, groups=Dict("slice" => "displacement", "base" => "displacement", "top" => "displacement"),
                        group_values=Dict("slice" => Dict("uz" => 0.0), "base" => Dict("ux" => 0.0, "uz" => 0.0),
                                          "top" => Dict("ux" => 0.02, "uz" => 0.0)),
                        options=Dict("material" => plastic, "plot" => off,
                                     "mesh" => Dict("element" => "T6", "sizing" => "h", "h" => H / nz, "remesh" => 0.0)),
                        run=Dict("G" => 0.0, "stage" => [stage("static"; lstps=100)]))),
          "O'Hare et al. (2026, CMAME 449:118516, refs/PFEM/regularization/1-s2.0-S0045782525007881-main.pdf) §4.1, the shear\n" *
          "layer, $(kind) ($(kind == "classical" ? "the classical counterpart ℓ = 0" : "κ = μ/10, ℓ = 5 mm")), $name mesh (h = 100/$nz mm; " *
          "their $nz cells tall): a 10 × 100 mm slice,\nλ = μ = 4 GPa, k = 100 MPa (c = k(3 − sin φ)/(6 cos φ)), φ = 8.6°, " *
          "ψ = 2°, H = 0; the central row ($(round(1e3zl, digits=2))–$(round(1e3zh, digits=2)) mm)\n10 % weaker; vertical motion " *
          "held everywhere, the base held, the top displaced 20 mm in 100 steps; θ free; the sides free. Their\nFigs 5–7 (force–displacement, " *
          "χ, the band against ℓ). SI.")
end

# §4.2 biaxial test: the quarter (25 × 50 mm) of a 50 × 100 mm specimen, λ = μ = 8 MPa (E = 20 MPa, ν = 0.25), c = 100 kPa,
# φ = 30°, ψ = 10° (also 0°, 20°), ℓ = 2 mm, κ = μ/10, H = 0; base: vertical held; left: horizontal held; top: horizontal
# held and displaced 10 mm down (20 % axial strain); right free; θ free; weightless. h = 5, 2.5, 1.67, 1.25 mm.
for (h, ψd) ∈ ((5.0e-3, 10), (2.5e-3, 10), (1.0e-2 / 6, 10), (1.25e-3, 10), (2.5e-3, 0), (2.5e-3, 20))
    W, Hb = 0.025, 0.05
    e = 1.0e-6
    tag = "h$(round(1e3h, digits=2))_psi$(ψd)"
    write("biaxial_$(tag)_case.toml",
          Case(Layout(; L=[W, Hb], nel=[round(Int, W / h), round(Int, Hb / h)], ni=1, zones=[Zone("sample", Block([0.0, 0.0], [W, Hb]))],
                      groups=[Zone("top", Block([-e, Hb - e], [W + e, Hb + e]))]),
               Settings(; zones=Dict("sample" => mdp(2.0e7, 0.25, 1.0e5, 30π / 180, ψd * π / 180, 2.0e-3, 0.1)),
                        sides=Dict("left" => "roller", "bottom" => "roller", "right" => "free", "top" => "free"),
                        groups=Dict("top" => "displacement"), group_values=Dict("top" => Dict("ux" => 0.0, "uz" => -0.01)),
                        options=Dict("material" => plastic, "plot" => off,
                                     "mesh" => Dict("element" => "T6", "sizing" => "h", "h" => h, "remesh" => 20.0)),
                        run=Dict("G" => 0.0, "stage" => [stage("static"; lstps=40)]))),
          "O'Hare et al. (2026) §4.2, the plane strain biaxial test, h = $(round(1e3h, digits=2)) mm, ψ = $(ψd)°: the quarter " *
          "(25 × 50 mm) of a 50 × 100 mm\nspecimen, λ = μ = 8 MPa, c = 100 kPa, φ = 30°, ℓ = 2 mm, κ = μ/10, H = 0; base " *
          "vertical and left horizontal held (symmetry),\nthe top held horizontally (their code) and displaced 10 mm (20 % " *
          "axial strain) in 40 steps; right free; θ free;\nweightless. Their Figs 10–15 (band from the bottom-left, width ≈ " *
          "10ℓ, inclination ≈ 45° + ψ/2). SI.")
end
