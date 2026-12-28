# The two stacks of slabs between which Archimedes traps a segment of a right-angled conoid (Props. 19 to 22). Left: the
# segment with the inner stack, which lies inside it. Right: the outer stack, which encloses it. The slabs of the
# inner stack are the slabs of the outer stack, one step lower, so the outer stack is larger by its bottom slab alone,
# which is one slab of the cylinder around the segment. Writes stacks.svg and stacks.png.
#
#     julia --project stacks.jl

include("plotting.jl")
include("solids.jl")

#####
##### Parameters
#####

# The axis of the segment is divided into this many equal parts. Eight is the number Archimedes takes (Dijksterhuis
# 1987, p. 246).
const SLABS = 8

# The page, in px.
const SIZE = (772, 520)
const FLOOR = 72                          # the height of the base of the segment
const CENTERS = (192, 580)                # where the two axes are, from the left edge

# The segment: its height, and the radius of its base.
const TALL = 360
const RADIUS = 150

#####
##### The stacks
#####

const TOP = FLOOR + TALL
const THICK = TALL / SLABS

"""The radius of the conoid at the depth `depth` below its vertex."""
radius_at(depth) = RADIUS * sqrt(depth / TALL)

"""The level `count` slabs below the vertex."""
level(count) = TOP - count * THICK

"""The cylinder on the same base and axis as the segment, faintly."""
function cylinder!(scene, x)
    for edge in (-RADIUS, RADIUS)
        lines!(scene, Point2f[(x + edge, FLOOR), (x + edge, TOP)]; color = FAINT, linewidth = HAIRLINE)
    end
    lines!(scene, ellipse((x, TOP), RADIUS, FLATTEN * RADIUS); color = FAINT, linewidth = HAIRLINE)
    lines!(scene, near_half((x, FLOOR), RADIUS); color = FAINT, linewidth = HAIRLINE)

    return nothing
end

"""The parabola that sweeps out the conoid, and the axis it turns about."""
function parabola_and_axis!(scene, x)
    conic!(scene, [Point2f(x + across, TOP - parabola(TALL, RADIUS)(across)) for across in range(-RADIUS, RADIUS; length = 241)])
    axis!(scene, x, FLOOR - FLATTEN * RADIUS - PAST, TOP + FLATTEN * RADIUS + PAST)

    return nothing
end

"""
The inner stack. On each plane of division stands a slab that reaches down to the next plane, so it has the radius of
the conoid at its top and stays inside. There is none on the base.
"""
function inner_stack!(scene, x)
    for count in SLABS:-1:2
        slab!(scene, x, level(count), level(count - 1), radius_at((count - 1) * THICK); color = BLUE)
    end

    return nothing
end

"""
The outer stack. On each plane of division, and on the base, stands a slab that reaches up to the next plane, so it
has the radius of the conoid at its bottom and sticks out. The one on the base is as wide as the cylinder.
"""
function outer_stack!(scene, x)
    for count in SLABS:-1:1
        slab!(scene, x, level(count), level(count - 1), radius_at(count * THICK); color = count == SLABS ? ORANGE : BLUE)
    end

    return nothing
end

#####
##### The figure
#####

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)
scene = fig.scene

# The segment, with the inner stack inside it.
x = CENTERS[1]
cylinder!(scene, x)
conoid!(scene, x, FLOOR, TOP, parabola(TALL, RADIUS))
inner_stack!(scene, x)
parabola_and_axis!(scene, x)

# The outer stack, with the segment inside it.
x = CENTERS[2]
cylinder!(scene, x)
outer_stack!(scene, x)
parabola_and_axis!(scene, x)

save_figure(fig, "stacks")
