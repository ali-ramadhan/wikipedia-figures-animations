# The colors, the strokes, the pieces that the drawings are made of, and the function that saves a figure. Adapted from
# `on-floating-bodies`.

using CairoMakie

#####
##### Colors
#####

const INK = colorant"#0b0b0b"
const MUTED = colorant"#52514e"           # the axes, the circles of the solids, and the arrows that show the turning
const FAINT = colorant"#a3a298"           # what is only there for comparison: an enclosing cylinder, the rest of a spheroid
const PAPER = colorant"#ffffff"

const BLUE = colorant"#2a78d6"            # the asymptotes and the cone they sweep out, and the slabs of a stack
const ORANGE = colorant"#eb6834"          # the line adjacent to the axis, and the slab by which two stacks differ
const SOLID = colorant"#efeee9"           # the solids

"""`color` mixed with paper: all color at 1, all paper at 0. Opaque, so that it hides what is behind it."""
tint(color, strength) = CairoMakie.Makie.Colors.weighted_color_mean(strength, color, PAPER)

#####
##### Text
#####

# Latin Modern Roman at its 8-point design size, to match the formulas of the article. Makie draws text as outlines,
# so the font does not have to be where the file is shown.
const ROMAN = joinpath(@__DIR__, "fonts", "lmroman8-regular.otf")
const ITALIC = joinpath(@__DIR__, "fonts", "lmroman8-italic.otf")

"""A letter that stands for a length, in italic."""
letter(name) = rich(name; font = ITALIC)

#####
##### Strokes, in px
#####

const OUTLINE = 5.0                       # the conics
const HAIRLINE = 2.2                      # the axes and the circles
const DASHES = Linestyle([0, 8, 14] ./ HAIRLINE)  # 8 on, 6 off: the axes
const HIDDEN = Linestyle([0, 5, 10] ./ HAIRLINE)  # 5 on, 5 off: the far half of a circle
const SLAB = 1.6                          # the edges of a slab
const MARK = 1.8                          # the marks of the angles
const DOT = 6.0                           # radius of a dot
const RING = 2.6                          # the ring of paper around a dot, drawn as its stroke

# A circle of a solid, such as its base, is drawn as an ellipse this many times as tall as it is wide.
const FLATTEN = 0.27

#####
##### Pieces
#####

"""Points of the ellipse about `center` with half-width `across` and half-height `up`, from the angle `from` to `to`."""
ellipse(center, across, up; from = 0, to = 360, step = 2) =
    [Point2f(center[1] + across * cosd(θ), center[2] + up * sind(θ)) for θ in range(from, to; step = sign(to - from) * step)]

"""The near half of the circle of radius `radius` about `center`, from left to right."""
near_half(center, radius) = ellipse(center, radius, FLATTEN * radius; from = 180, to = 360)

"""
A circle of a solid, of radius `radius` about the point `center` of its axis: the near half as a line, and the far
half, which the solid hides, dashed.
"""
function circle!(scene, center, radius; color = MUTED)
    lines!(scene, ellipse(center, radius, FLATTEN * radius; from = 0, to = 180); color, linewidth = HAIRLINE,
           linestyle = HIDDEN, linecap = :butt)
    lines!(scene, near_half(center, radius); color, linewidth = HAIRLINE, linecap = :round)

    return nothing
end

"""
A slab: a cylinder of radius `radius` about the axis at `x`, from the height `bottom` to the height `top`. Its side is
a tint of `color`, its top a lighter one, and its edges thin lines of `color`.
"""
function slab!(scene, x, bottom, top, radius; color)
    side = [near_half((x, bottom), radius); reverse(near_half((x, top), radius))]
    lid = ellipse((x, top), radius, FLATTEN * radius)

    poly!(scene, side; color = tint(color, 0.42))
    poly!(scene, lid; color = tint(color, 0.20))
    lines!(scene, [side; side[1:1]]; color, linewidth = SLAB, joinstyle = :round)
    lines!(scene, lid; color, linewidth = SLAB)

    return nothing
end

"""
The axis of revolution, dashed, at `x` from `top` down to about `bottom`. The foot moves by a few px so that the line
ends with a whole dash.
"""
function axis!(scene, x, bottom, top)
    dash, period = 8, 14                  # as in DASHES
    bottom = top - (period * round((top - bottom - dash) / period) + dash)
    lines!(scene, Point2f[(x, top), (x, bottom)]; color = MUTED, linewidth = HAIRLINE, linestyle = DASHES, linecap = :butt)

    return nothing
end

"""An arrowhead with its tip at `tip`, pointing `along`, of the given length and width."""
function arrowhead!(scene, tip, along; color, long, wide)
    tip = Point2f(tip)
    along = Point2f(along) / hypot(along...)
    sideways = Point2f(-along[2], along[1])
    back, notch = tip - long * along, tip - 0.72long * along

    poly!(scene, Point2f[tip, back + wide / 2 * sideways, notch, back - wide / 2 * sideways]; color)

    return nothing
end

"""
An arrow that goes around the axis at `center`, to show that the curve turns about it. It starts behind the axis,
comes around in front of it, and ends on the near side.
"""
function turn!(scene, center; radius = 32, long = 18.0, wide = 14.0)
    loop = ellipse(center, radius, FLATTEN * radius; from = 65, to = 325, step = 1)
    tip = loop[end]
    along = Point2f(-sind(325), FLATTEN * cosd(325))      # the tangent to the loop at its end

    lines!(scene, loop[1:end-12]; color = MUTED, linewidth = HAIRLINE, linecap = :round)
    arrowhead!(scene, tip, along; color = MUTED, long, wide)

    return nothing
end

"""A straight arrow from `tail` to `tip`."""
function arrow!(scene, tail, tip; color = MUTED, long = 17.0, wide = 13.0)
    tail, tip = Point2f(tail), Point2f(tip)
    along = (tip - tail) / hypot((tip - tail)...)

    lines!(scene, Point2f[tail, tip - 0.6long * along]; color, linewidth = HAIRLINE, linecap = :round)
    arrowhead!(scene, tip, along; color, long, wide)

    return nothing
end

"""The mark of a right angle at `corner`, between the directions `one` and `other`."""
function right_angle!(scene, corner, one, other; size = 12)
    corner, one, other = Point2f(corner), Point2f(one) / hypot(one...), Point2f(other) / hypot(other...)

    lines!(scene, Point2f[corner + size * one, corner + size * (one + other), corner + size * other]; color = INK,
           linewidth = MARK, joinstyle = :miter, linecap = :butt)

    return nothing
end

"""The mark of an angle at `corner`: an arc from the direction `from` to the direction `to`, in degrees."""
function angle!(scene, corner, from, to; radius = 28)
    lines!(scene, ellipse(corner, radius, radius; from, to, step = 1); color = INK, linewidth = MARK, linecap = :butt)

    return nothing
end

"""
A measure beside an axis: a thin line at `x` from the height `from` to the height `to`, with a tick at each end, and
`name` beside it, to the right if `out` is positive and to the left if it is negative. `at` is how far along the line
the name is, from 0 at `from` to 1 at `to`.
"""
function measure!(scene, x, from, to, name; out = 11, at = 0.5, size = 30, tick = 7)
    for points in (Point2f[(x, from), (x, to)], Point2f[(x - tick, from), (x + tick, from)], Point2f[(x - tick, to), (x + tick, to)])
        lines!(scene, points; color = INK, linewidth = SLAB, linecap = :round)
    end
    text!(scene, Point2f(x + out, from + at * (to - from)); text = letter(name), font = ROMAN, fontsize = size, color = INK,
          align = (out > 0 ? :left : :right, :center))

    return nothing
end

"""A dot at `point`, with a ring of paper around it."""
dot!(scene, point; color = INK) = scatter!(scene, Point2f(point); color, markersize = 2DOT + RING, strokecolor = PAPER,
                                           strokewidth = RING)

"""A conic, as a heavy line through `points`."""
conic!(scene, points) = lines!(scene, points; color = INK, linewidth = OUTLINE, joinstyle = :round, linecap = :round)

#####
##### Saving
#####

const OUTPUT_DIRECTORY = mkpath(get(ENV, "OUTPUT_DIRECTORY", joinpath(@__DIR__, "output")))

"""Save `figure` to the output directory as `name.svg` and `name.png`."""
function save_figure(figure, name)
    for format in ("svg", "png")
        path = joinpath(OUTPUT_DIRECTORY, "$name.$format")
        save(path, figure; px_per_unit = 2)
        println("Wrote $path")
    end

    return nothing
end
