# What several test files share: a soil's moduli (E = 10 MPa, ν = 0.3), a von Mises material with them, and rollers on
# the sides and the base of a box of width W.

const K, G = get_elastic_moduli(1.0e7, 0.3)
const vm   = VonMises{Float64,2}(G, K, 0.0, 2.0e4, 2.0e4)

# rollers on the walls and the base of a box of width W (`discretum(…; rollers(W)...)`)
function rollers(W)
    return domain((W, Inf); left=Roller(), right=Roller(), bottom=Roller())
end

# shapes picking nodes for a group (`Group`): the line z = c or x = c (within the space's tolerance), and everything
function at_z(c)
    return Block([-1.0e3, c], [1.0e3, c])
end
function at_x(c)
    return Block([c, -1.0e3], [c, 1.0e3])
end
function everywhere()
    return Block([-1.0e3, -1.0e3], [1.0e3, 1.0e3])
end

