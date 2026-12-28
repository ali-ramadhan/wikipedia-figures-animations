# The volume theorems of Archimedes' On Conoids and Spheroids. Four segments, each with the cone on the same base and
# axis inside it, and under each the ratio of the segment to that cone: a segment of a right-angled conoid (Props. 21
# and 22), of an obtuse-angled conoid (Props. 25 and 26), half a spheroid (Props. 27 and 28), and a smaller segment of
# a spheroid (Props. 29 and 30). Writes ratios.svg and ratios.png.
#
#     julia --project ratios.jl

include("plotting.jl")
include("solids.jl")

#####
##### Parameters
#####

# The page, in px.
const SIZE = (1240, 470)
const FLOOR = 122                         # the height of the bases of the conoids, and of the foot of the spheroids
const CENTERS = (168, 472, 774, 1054)     # where the four axes are, from the left edge
const RATIOS = 34                         # the baseline of the ratios
const TALL = 300                          # the height that every panel reaches

# The right-angled conoid: a segment as tall as TALL, of this radius at its base.
const PARABOLOID_RADIUS = 112

# The obtuse-angled conoid. Its asymptotes meet at the height FLOOR + TALL and move away from the axis by SLOPE for
# each unit of depth. The vertex of the conoid is the line adjacent to the axis below that point, and the axis of the
# segment is the rest of the way down to the floor.
const ADJACENT = 100
const SLOPE = 0.44

# The spheroid: half its axis, the radius of its equator, and the axis of the smaller segment.
const HALF = TALL / 2
const EQUATOR = 110
const CAP = 100

# Text and measures, in px.
const DIGITS = 36                         # the ratios
const AWAY = 22                           # from an axis to the measure beside it

#####
##### Pieces
#####

"""
A segment with its vertex at the height `top` and its base at `base`, and the cone on the same base and axis inside
it. `curve` is the conic from one end of the base over the vertex to the other end.
"""
function segment_and_cone!(scene, x, base, top, curve)
    radius = curve[end][1] - x
    rim = near_half((x, base), radius)

    poly!(scene, [curve; reverse(rim)]; color = SOLID)
    poly!(scene, [Point2f[(x, top)]; reverse(rim)]; color = tint(ORANGE, 0.34))
    circle!(scene, (x, base), radius)
    lines!(scene, Point2f[(x - radius, base), (x, top), (x + radius, base)]; color = ORANGE, linewidth = HAIRLINE + 0.6,
           linecap = :round, joinstyle = :round)
    conic!(scene, curve)

    return nothing
end

"""The part of a conic, given by its depth below `top`, that is above the height `base`."""
function arch(x, base, top, conic)
    radius = reach(conic, top - base)

    return [Point2f(x + across, top - conic(across)) for across in range(-radius, radius; length = 241)]
end

"""The part of the ellipse of the spheroid about `center` that is above the height `base`."""
function cap(center, base)
    angle = asind(clamp((base - center[2]) / HALF, -1, 1))        # at the ends of the base, from the level of the center

    return ellipse(center, EQUATOR, HALF; from = 180 - angle, to = angle, step = 1)
end

"""The ratio of a segment to its cone, under the panel at `x`: the segment's term in ink and the cone's in orange."""
function ratio!(scene, x, segment, cone)
    text!(scene, Point2f(x, RATIOS); text = rich(rich(segment...; color = INK), rich(" : "; color = MUTED), rich(cone...; color = ORANGE)),
          font = ROMAN, fontsize = DIGITS, align = (:center, :baseline))

    return nothing
end

#####
##### The figure
#####

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)
scene = fig.scene
top = FLOOR + TALL
h, a = letter("h"), letter("a")

# 1. A segment of a right-angled conoid is half as large again as its cone.
x = CENTERS[1]
segment_and_cone!(scene, x, FLOOR, top, arch(x, FLOOR, top, parabola(TALL, PARABOLOID_RADIUS)))
axis!(scene, x, FLOOR - FLATTEN * PARABOLOID_RADIUS - PAST, top + PAST)
ratio!(scene, x, ("3",), ("2",))

# 2. A segment of an obtuse-angled conoid. With h the axis of the segment and a the line adjacent to the axis, from
# the vertex of the conoid up to the point where the asymptotes meet, the segment is to its cone as h + 3a to h + 2a.
x = CENTERS[2]
meet, vertex = top, top - ADJACENT
for side in (-1, 1)
    lines!(scene, Point2f[(x, meet), (x + side * SLOPE * TALL, FLOOR)]; color = BLUE, linewidth = HAIRLINE, linecap = :round)
end
segment_and_cone!(scene, x, FLOOR, vertex, arch(x, FLOOR, meet, hyperbola(ADJACENT, SLOPE)))
axis!(scene, x, FLOOR - FLATTEN * SLOPE * TALL - PAST, meet + PAST)
measure!(scene, x + AWAY, vertex, meet, "a")
measure!(scene, x + AWAY, FLOOR, vertex, "h")
dot!(scene, (x, meet); color = BLUE)
dot!(scene, (x, vertex))
ratio!(scene, x, ("(", h, " + 3", a, ")"), ("(", h, " + 2", a, ")"))

# 3. Half a spheroid, cut off by a plane through the center, is twice its cone.
x = CENTERS[3]
center = Point2f(x, FLOOR + HALF)
lines!(scene, ellipse(center, EQUATOR, HALF); color = FAINT, linewidth = HAIRLINE)
segment_and_cone!(scene, x, center[2], top, cap(center, center[2]))
axis!(scene, x, FLOOR - PAST, top + PAST)
dot!(scene, center; color = MUTED)
ratio!(scene, x, ("2",), ("1",))

# 4. A smaller segment of the same spheroid. With h the axis of the segment and a half the axis of the spheroid, from
# the vertex of the segment down to the center, the segment is to its cone as 3a - h to 2a - h.
x = CENTERS[4]
center = Point2f(x, FLOOR + HALF)
lines!(scene, ellipse(center, EQUATOR, HALF); color = FAINT, linewidth = HAIRLINE)
segment_and_cone!(scene, x, top - CAP, top, cap(center, top - CAP))
axis!(scene, x, FLOOR - PAST, top + PAST)
measure!(scene, x + AWAY, top - CAP, top, "h"; at = 0.42)
measure!(scene, x - AWAY, center[2], top, "a"; out = -11, at = 0.07)
dot!(scene, center; color = MUTED)
ratio!(scene, x, ("(3", a, " − ", h, ")"), ("(2", a, " − ", h, ")"))

save_figure(fig, "ratios")
