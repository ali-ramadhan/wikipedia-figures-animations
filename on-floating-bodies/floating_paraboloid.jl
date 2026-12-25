# A segment of a paraboloid floating at a tilt, as in Book II of Archimedes' On Floating Bodies: the section through
# its axis, the surface of the fluid, the three centers of gravity, and the two forces that Archimedes compares.
# Writes floating_paraboloid.svg and floating_paraboloid.png.
#
#     julia --project floating_paraboloid.jl

include("paraboloid.jl")
include("plotting.jl")
use_latin_modern!()

#####
##### Parameters
#####

# The solid, in units of the parameter of its parabola: as tall as its parameter, 0.35 times as dense as the fluid,
# and with its axis 18° from the vertical. By Prop. 4 it rests upright, so here it is turning back.
const TALL = 1.0
const DENSITY = 0.35
const TILT = deg2rad(18)
const θ = π / 2 - TILT                    # the angle between the axis and the surface, as in Heath

@assert DENSITY >= upright_threshold(TALL) && base_is_clear(TALL, DENSITY, θ) && righting_lever(TALL, DENSITY, θ) > 0

# The page, in px.
const SIZE = (700, 522)
const VERTEX = (424, 84)                  # the vertex A, from the bottom left corner
const UNIT = 290                          # the parameter of the parabola

# Strokes and text, in px.
const OUTLINE = 3.0
const HAIRLINE = 1.4                              # the axes of the solid and of its immersed part, and the line FCH
const DASHES = Linestyle([0, 6, 10] ./ HAIRLINE)  # 6 on, 4 off
const SURFACE = 2.4                               # the surface of the fluid
const FORCE = (width = 3.6, head = (15.0, 12.5))  # the arrows: line width, and head length and width
const TURN = (width = 1.6, head = (11.0, 8.5))    # the arrow that shows which way the solid turns
const PULL = 0.45                                 # the length of each force arrow, in parameters
const GAP = 5.0                                   # between the tip of an arrow and its dot
const DOT = 4.6                                   # radius of the dots at the centers of gravity
const RING = 2.2                                  # the ring of paper around each dot, drawn as its stroke
const FONT = 30
const LATEX_DROP = 0.29FONT                       # Makie sets a LaTeX string this far above its baseline (measured)

#####
##### Geometry
#####

const POINTS = section_points(TALL, DENSITY, θ)
const LEVEL = height(POINTS.V, TILT)      # the height of the surface above the vertex

"""Where a point is drawn: one of the section, as (x, y) from the vertex, or one on the page, as (across, height)."""
pixel(point; section = true) = Point2f(VERTEX .+ UNIT .* (section ? (across(point, TILT), height(point, TILT)) : point))
on_page(point) = (across(point, TILT), height(point, TILT))

#####
##### Elements
#####

"""A line through `points` of the section."""
function path!(scene, points; color = MUTED, width = HAIRLINE, dashed = false)
    linestyle, linecap = dashed ? (DASHES, :butt) : (:solid, :round)
    lines!(scene, pixel.(points); color, linewidth = width, linestyle, linecap)

    return nothing
end

"""An arrow between two points on the page, in px, with a line of `width` and a `head` of the given length and width."""
function arrow!(scene, tail, tip; color, width, head)
    tail, tip = Point2f(tail), Point2f(tip)
    along = (tip - tail) / hypot((tip - tail)...)
    sideways = Point2f(-along[2], along[1])
    long, wide = head

    back = tip - long * along             # between the two barbs
    notch = tip - 0.72long * along
    shaft_end = tip - 0.6long * along     # inside the head

    lines!(scene, Point2f[tail, shaft_end]; color, linewidth = width, linecap = :round)
    poly!(scene, Point2f[tip, back + wide / 2 * sideways, notch, back - wide / 2 * sideways]; color)

    return nothing
end

"""A dot at a point of the section, with a ring of paper around it."""
dot!(scene, point; color) = scatter!(scene, pixel(point); color, markersize = 2DOT + RING, strokecolor = PAPER,
                                     strokewidth = RING)

"""A label whose baseline starts at `offset` px from a point of the section, or ends there with `align = :right`."""
function label!(scene, point, offset, text; align = :left)
    drop = text isa LaTeXString ? LATEX_DROP : 0
    text!(scene, pixel(point); text, fontsize = FONT, color = INK, align = (align, :baseline),
          offset = offset .- (0, drop))

    return nothing
end

#####
##### The diagram
#####

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)
scene = fig.scene

# The fluid, from the bottom of the page up to its surface, and the solid floating in it.
surface = VERTEX[2] + UNIT * LEVEL
poly!(scene, Point2f[(0, 0), (SIZE[1], 0), (SIZE[1], surface), (0, surface)]; color = (BLUE, 0.13))
floating_section!(scene, point -> pixel(point; section = false), TALL, TILT, LEVEL; width = OUTLINE)
lines!(scene, Point2f[(0, surface), (SIZE[1], surface)]; color = BLUE, linewidth = SURFACE)

# The axis AN of the solid, the axis PV of its immersed part, and the line through the three centers of gravity.
path!(scene, [POINTS.A, POINTS.N]; dashed = true)
path!(scene, [POINTS.P, POINTS.V]; dashed = true)
path!(scene, [POINTS.F, POINTS.H])

# The outline again, over the surface and the axes.
lines!(scene, pixel.([outline(TALL); POINTS.B]); color = INK, linewidth = OUTLINE, joinstyle = :round, linecap = :round)

# The upward push on the immersed part, through F, and the weight of the part above the surface, through H. The two
# are equal: each is the fraction 1 - s of the weight of the solid. Each arrow comes from outside the solid and stops
# short of its dot, which leaves the space between F and H clear for C.
reach = Point2f(0, DOT + RING + GAP)
push_tip, weight_tip = pixel(POINTS.F) - reach, pixel(POINTS.H) + reach
arrow!(scene, push_tip - Point2f(0, PULL * UNIT), push_tip; color = BLUE, FORCE...)
arrow!(scene, weight_tip + Point2f(0, PULL * UNIT), weight_tip; color = ORANGE, FORCE...)

dot!(scene, POINTS.C; color = INK)
dot!(scene, POINTS.F; color = BLUE)
dot!(scene, POINTS.H; color = ORANGE)

# Which way the two forces turn the solid: an arc about C, clockwise, back toward the upright.
arc = [on_page(POINTS.C) .+ 0.72 .* (cosd(a), sind(a)) for a in 136:-1:101]
lines!(scene, [pixel(point; section = false) for point in arc[1:end-4]]; color = INK, linewidth = TURN.width,
       linecap = :round)
arrow!(scene, pixel(arc[end-4]; section = false), pixel(arc[end]; section = false); color = INK, TURN...)

# The letters of Heath's figures, each placed by hand beside its point.
label!(scene, POINTS.A, (10, -28), L"A")
label!(scene, POINTS.N, (-4, 12), L"N"; align = :right)
label!(scene, POINTS.B, (-12, -4), L"B"; align = :right)
label!(scene, POINTS.B′, (10, -2), L"B'")
label!(scene, POINTS.Q, (-16, -30), L"Q"; align = :right)
label!(scene, POINTS.Q′, (14, 10), L"Q'")
label!(scene, POINTS.P, (4, -34), L"P")
label!(scene, POINTS.V, (-10, 10), L"V"; align = :right)
label!(scene, POINTS.C, (-13, -6), L"C"; align = :right)
label!(scene, POINTS.F, (-14, -8), L"F"; align = :right)
label!(scene, POINTS.H, (13, -4), L"H")

save_figure(fig, "floating_paraboloid")
