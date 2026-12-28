# The four solids of Archimedes' On Conoids and Spheroids, each with the conic that sweeps it out and the axis the
# conic turns about: the right-angled conoid, the obtuse-angled conoid with the cone that envelops it, the oblong
# spheroid, and the flat spheroid. Writes four_solids.svg and four_solids.png.
#
#     julia --project four_solids.jl

include("plotting.jl")
include("solids.jl")

# The page, in px.
const SIZE = (1236, 456)
const FLOOR = 74                          # the height of the plane that the conoids stand on
const CENTERS = (148, 456, 744, 1050)     # where the four axes are, from the left edge

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)

# The enveloping cone is 300 px tall and 132 px in radius at the floor, so the asymptotes meet at 47.5°. The line
# adjacent to the axis is half the height of the cone, which leaves the base of the conoid clearly inside the base of
# the cone. The ellipse of the spheroids has half-axes of 150 and 92 px.
four_solids!(fig.scene; floor = FLOOR, centers = CENTERS, tall = 300, paraboloid_radius = 112, cone_tall = 300,
             cone_radius = 132, adjacent = 150, shorter = 92)

save_figure(fig, "four_solids")
