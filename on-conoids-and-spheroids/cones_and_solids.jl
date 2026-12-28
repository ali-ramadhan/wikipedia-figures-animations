# The four solids of Archimedes' On Conoids and Spheroids under the cones that their conics were cut from. Top row: a
# right-angled, an obtuse-angled, and an acute-angled cone, each cut by a plane at right angles to one side, which
# gives a parabola, a hyperbola, and an ellipse. Bottom row: the solid that each conic sweeps out when it turns about
# its axis. Writes cones_and_solids.svg and cones_and_solids.png.
#
#     julia --project cones_and_solids.jl

include("plotting.jl")
include("solids.jl")
include("cones.jl")

#####
##### Parameters
#####

# The angle at the vertex of each cone, in degrees. They fix the shapes of the hyperbola and the ellipse below, since
# each conic in the bottom row is the one cut from the cone above it, at another scale.
const OBTUSE = 105
const ACUTE = 75

# The page, in px.
const SIZE = (1314, 812)
const FLOOR = 112                         # the height of the plane that the conoids stand on
const SHELF = 590                         # the height of the centers of the bases of the cones
const CENTERS = (160, 499, 822, 1128)     # where the axes of the four solids are, from the left edge
const GAP = 10                            # between an arrow and what it comes from or points to

# The solids.
const TALL = 300                          # the right-angled conoid and the oblong spheroid
const PARABOLOID_RADIUS = 112
const CONE_TALL = 200                     # the cone that envelops the obtuse-angled conoid
const ADJACENT = 85                       # from the vertex of that cone down to the vertex of the conoid

# The asymptotes of a hyperbola of eccentricity e move away from its axis by √(e² - 1) for each unit along it, and the
# shorter axis of an ellipse of eccentricity e is √(1 - e²) of the longer.
const CONE_RADIUS = CONE_TALL * sqrt(eccentricity(OBTUSE)^2 - 1)
const SHORTER = TALL / 2 * sqrt(1 - eccentricity(ACUTE)^2)

# The cones: the length of a side, and how far from the vertex each is cut.
const SLANT = 205
const CUTS = (parabola = 43, hyperbola = 47, ellipse = 43)

#####
##### The figure
#####

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)
scene = fig.scene

tops = four_solids!(scene; floor = FLOOR, centers = CENTERS, tall = TALL, paraboloid_radius = PARABOLOID_RADIUS,
                    cone_tall = CONE_TALL, cone_radius = CONE_RADIUS, adjacent = ADJACENT, shorter = SHORTER,
                    turns = :below)

"""A cone whose sides meet at `angle`, with the center of its base on the shelf at `x`."""
cone_on_shelf!(x, angle, cut) = cone!(scene, (x, SHELF + SLANT * cosd(angle / 2)), angle, SLANT, cut)

"""An arrow from under a cone to over a solid."""
link!(foot, top; shift = 0) = arrow!(scene, foot + Point2f(shift, -GAP), top + Point2f(0, PAST + GAP))

# The right-angled cone and its parabola, over the right-angled conoid.
foot = cone_on_shelf!(CENTERS[1], 90, CUTS.parabola)
link!(foot, tops[1])

# The obtuse-angled cone and its hyperbola, over the obtuse-angled conoid.
foot = cone_on_shelf!(CENTERS[2], OBTUSE, CUTS.hyperbola)
link!(foot, tops[2])

# The acute-angled cone and its ellipse, over the two spheroids.
foot = cone_on_shelf!((CENTERS[3] + CENTERS[4]) / 2, ACUTE, CUTS.ellipse)
link!(foot, tops[3]; shift = -24)
link!(foot, tops[4]; shift = 24)

save_figure(fig, "cones_and_solids")
