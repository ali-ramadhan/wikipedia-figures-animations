# The f-plane: a plane tangent to a rotating sphere at latitude φ₀, with its local axes and the rotation vector Ω
# resolved into its vertical and northward components. Writes tangent_plane.svg and tangent_plane.png.
#
#     julia --project tangent_plane.jl

include("plotting.jl")
use_latin_modern!()

#####
##### Parameters
#####

# The view: an orthographic projection from the latitude ELEVATION, with the point of tangency at the latitude LATITUDE
# and at LONGITUDE east of the meridian that faces the viewer.
const LATITUDE = deg2rad(40)
const LONGITUDE = deg2rad(-55)
const ELEVATION = deg2rad(14)

# The page, in px.
const SIZE = (536, 598)
const ORIGIN = (275, 256)                 # the center of the sphere, from the bottom left corner
const R = 210                             # radius of the sphere

# Lengths in space, in radii of the sphere.
const PLANE = (x = 0.43, y = 0.52)        # half the sides of the patch of tangent plane
const AXES = (x = 0.54, y = 0.64, z = 0.78)
const OMEGA = 0.62                        # the arrows for Ω
const ARC = 0.30                          # radius of the arc that marks φ₀
const SPIN = (radius = 0.16, height = 1.20, degrees = 120:2:420)   # the arrow around the rotation axis

# Strokes and text, in px.
const HAIRLINE = 1.4                              # circles on the sphere and dashed lines
const DASHES = Linestyle([0, 6, 10] ./ HAIRLINE)  # 6 on, 4 off
const THIN = (width = 1.6, head = (11.0, 8.5))    # arrows for the axes: line width, and head length and width
const THICK = (width = 3.6, head = (15.0, 12.5))  # arrows for Ω and its components
const DOT = 4.2                                   # radius of the dot at the point of tangency
const FONT = 32
const LATEX_DROP = 0.29FONT                       # Makie sets a LaTeX string this far above its baseline (measured)

# The shading of the sphere: discs around a highlight, each lighter than the one below it.
const HIGHLIGHT = (-0.28R, 0.40R)         # on the page, from the center of the sphere
const STEPS = 32

# The key to the two components, on the page from the center of the sphere: the baseline of its first row, the
# distance between rows, the length of an arrow and its height above the baseline, and where a label starts.
const KEY = (x = 84, y = 262, rows = 45, arrow = 43, raise = 7, label = 56)

#####
##### Geometry
#####

# Points in space are in radii from the center of the sphere, with z along the rotation axis and x through the equator
# on the meridian that faces the viewer. Points on the page are in px from the center of the sphere, with y upward.

east(λ) = (-sin(λ), cos(λ), 0.0)
north(φ, λ) = (-sin(φ) * cos(λ), -sin(φ) * sin(λ), cos(φ))
up(φ, λ) = (cos(φ) * cos(λ), cos(φ) * sin(λ), sin(φ))

const CENTER = (0.0, 0.0, 0.0)
const POLE = (0.0, 0.0, 1.0)
const P = up(LATITUDE, LONGITUDE)                                   # the point of tangency
const X̂, Ŷ, Ẑ = east(LONGITUDE), north(LATITUDE, LONGITUDE), P     # the local axes

const Ω = (0.0, 0.0, OMEGA)                                         # the rotation vector, to the scale of the diagram
const Ω_UP = OMEGA * sin(LATITUDE) .* Ẑ                             # its component along the local vertical
const Ω_NORTH = OMEGA * cos(LATITUDE) .* Ŷ                          # and its component toward the north

const TURN = deg2rad.(-180:0.5:180)
const GAP = (NaN, NaN, NaN)                                         # a point that breaks a line

"""Whether a point in space is on the half of the sphere that faces the viewer."""
faces_viewer((x, y, z)) = cos(ELEVATION) * x + sin(ELEVATION) * z >= 0

"""Where a point is drawn in the figure. A point in space is projected onto the page first."""
pixel((x, y, z)::NTuple{3, Real}) = pixel((R * y, R * (cos(ELEVATION) * z - sin(ELEVATION) * x)))
pixel(point::NTuple{2, Real}) = Point2f(ORIGIN .+ point)

#####
##### Elements
#####

# Each takes its points in space or on the page.

"""A line through `points`."""
function path!(scene, points; color, width = HAIRLINE, dashed = false)
    linestyle, linecap = dashed ? (DASHES, :butt) : (:solid, :round)
    lines!(scene, pixel.(points); color, linewidth = width, linestyle, linecap, joinstyle = :round)

    return nothing
end

"""A curve on the sphere, dashed where it is on the far side."""
function curve!(scene, points)
    path!(scene, [faces_viewer(point) ? GAP : point for point in points]; color = FAR, dashed = true)
    path!(scene, [faces_viewer(point) ? point : GAP for point in points]; color = NEAR)

    return nothing
end

"""An arrow from `tail` to `tip`, with a line of `width` and a `head` of the given length and width."""
function arrow!(scene, tail, tip; color, width, head)
    tail, tip = pixel(tail), pixel(tip)
    along = (tip - tail) / hypot((tip - tail)...)
    across = Point2f(-along[2], along[1])
    long, wide = head

    back = tip - long * along             # between the two barbs
    notch = tip - 0.72long * along
    shaft_end = tip - 0.6long * along     # inside the head

    lines!(scene, Point2f[tail, shaft_end]; color, linewidth = width, linecap = :round)
    poly!(scene, Point2f[tip, back + wide / 2 * across, notch, back - wide / 2 * across]; color)

    return nothing
end

"""A label whose baseline starts at `offset` px from `point`, or ends there with `align = :right`."""
function label!(scene, point, offset, text; align = :left, font = :regular)
    drop = text isa LaTeXString ? LATEX_DROP : 0
    text!(scene, pixel(point); text, font, fontsize = FONT, color = INK, align = (align, :baseline),
          offset = offset .- (0, drop))

    return nothing
end

"""The sphere, shaded from light at the highlight to dark at the far edge."""
function sphere!(scene)
    reach = R + hypot(HIGHLIGHT...)       # from the highlight to the far edge

    for step in STEPS:-1:1
        radius = reach * step / STEPS
        ring = [HIGHLIGHT .+ radius .* (cos(θ), sin(θ)) for θ in range(0, 2π; length = 121)]
        disc = [point .* min(1, R / hypot(point...)) for point in ring]   # the part of it on the sphere
        color = weighted_color_mean((step - 0.5) / STEPS, SHADE.dark, SHADE.light)
        poly!(scene, pixel.(disc); color)
    end

    path!(scene, [R .* (cos(θ), sin(θ)) for θ in TURN]; color = NEAR)

    return nothing
end

#####
##### The diagram
#####

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)
scene = fig.scene

# The rotation axis below the sphere, which the sphere hides as far as its edge.
path!(scene, [(0.0, 0.0, -1.2), CENTER]; color = INK, width = THIN.width)

sphere!(scene)

# The equator, the circle of latitude φ₀, and the meridian through the point of tangency.
curve!(scene, [up(0.0, λ) for λ in TURN])
curve!(scene, [up(LATITUDE, λ) for λ in TURN])
curve!(scene, [up(φ, LONGITUDE) for φ in deg2rad.(0:0.5:90)])

# Inside the sphere: the rotation axis, and the radii to the point of tangency and to the equator below it, which
# make the angle φ₀.
for line in ([(0.0, 0.0, -1.0), POLE], [CENTER, P], [CENTER, up(0.0, LONGITUDE)])
    path!(scene, line; color = MUTED, dashed = true)
end

path!(scene, [ARC .* up(φ, LONGITUDE) for φ in range(0, LATITUDE; length = 40)]; color = INK)

# The patch of tangent plane.
corners = [P .+ (a * PLANE.x) .* X̂ .+ (b * PLANE.y) .* Ŷ for (a, b) in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
poly!(scene, pixel.(corners); color = (BLUE, 0.17), strokecolor = BLUE, strokewidth = HAIRLINE)

# The local axes: x and y across the patch, and z out of it.
x_tip, y_tip, z_tip = P .+ AXES.x .* X̂, P .+ AXES.y .* Ŷ, P .+ AXES.z .* Ẑ

arrow!(scene, P .- PLANE.x .* X̂, x_tip; color = INK, THIN...)
arrow!(scene, P .- PLANE.y .* Ŷ, y_tip; color = INK, THIN...)
arrow!(scene, P, z_tip; color = INK, THIN...)

# Ω at the point of tangency, its two components, and the parallelogram that they make.
path!(scene, [P .+ Ω_UP, P .+ Ω]; color = MUTED, dashed = true)
path!(scene, [P .+ Ω_NORTH, P .+ Ω]; color = MUTED, dashed = true)

arrow!(scene, P, P .+ Ω_NORTH; color = ORANGE, THICK...)
arrow!(scene, P, P .+ Ω_UP; color = BLUE, THICK...)
arrow!(scene, P, P .+ Ω; color = INK, THICK...)
poly!(scene, Circle(pixel(P), DOT); color = INK)

# Ω on the rotation axis, with an arrow around it for the sense of the rotation. The arrow passes behind the axis, up
# to 270°, and then in front of it.
turn = [(SPIN.radius * cosd(θ), SPIN.radius * sind(θ), SPIN.height) for θ in SPIN.degrees]
behind = count(<=(270), SPIN.degrees)

path!(scene, turn[1:behind]; color = INK, width = THIN.width)
arrow!(scene, POLE, POLE .+ Ω; color = INK, THICK...)
path!(scene, turn[behind:end-5]; color = INK, width = THIN.width)
arrow!(scene, turn[end-5], turn[end]; color = INK, THIN...)

# The labels, each placed by hand beside what it names. The vector Ω is bold.
label!(scene, POLE .+ Ω, (13, -18), "Ω"; font = BOLD)
label!(scene, P .+ Ω, (-14, -18), "Ω"; font = BOLD, align = :right)
label!(scene, x_tip, (7, -10), L"x")
label!(scene, y_tip, (-16, 2), L"y"; align = :right)
label!(scene, z_tip, (-9, -6), L"z"; align = :right)
label!(scene, ARC .* up(LATITUDE / 2, LONGITUDE), (-10, -6), L"\varphi_0"; align = :right)

# The key, with each arrow at the middle of its label's x-height. MathTeXEngine leaves out the thin space that LaTeX
# puts before sin and cos.
for (row, (color, name)) in enumerate(((BLUE, L"\Omega\,\sin\varphi_0"), (ORANGE, L"\Omega\,\cos\varphi_0")))
    x, y = KEY.x, KEY.y - (row - 1) * KEY.rows
    arrow!(scene, (x, y + KEY.raise), (x + KEY.arrow, y + KEY.raise); color, THICK...)
    label!(scene, (x + KEY.label, y), (0, 0), name)
end

save_figure(fig, "tangent_plane")
