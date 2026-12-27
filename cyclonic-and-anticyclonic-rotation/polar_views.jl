# Cyclonic and anticyclonic rotation: the Earth seen from above each pole, with the sense of its rotation there and, in
# each hemisphere, a vortex that turns the same way (cyclonic) and one that turns the opposite way (anticyclonic).
# Writes polar_views.svg and polar_views.png.
#
#     julia --project polar_views.jl

include("plotting.jl")
use_latin_modern!()

#####
##### Parameters
#####

# The page, in px.
const SIZE = (872, 482)
const R = 200                             # radius of each globe

# The two views. Each is an orthographic projection from above a pole: where that pole is on the page, from the bottom
# left corner, and the sign of the latitudes that the view shows.
const NORTH = (pole = (216, 266), hemisphere = +1)
const SOUTH = (pole = (656, 266), hemisphere = -1)

# Angles on the globe, in degrees.
const PARALLELS = (30, 60)
const VORTEX = (latitude = 45, radius = 19)           # the center of each vortex and its radius, as an arc
const LONGITUDE = (cyclone = -90, anticyclone = 90)   # which put them left and right of the pole in both views
const SPIN = 15                           # radius of the arrows around each pole
const SWEEP = 16:2:164                    # one of the two arrows of a turn, as angles around its center

# Strokes and text, in px.
const HAIRLINE = 1.4                      # the parallels and the edge of each globe
const ARROW = (width = 4.2, head = (17.0, 14.5))   # line width, and head length and width
const HALO = 2.2                          # the band of paper around each arrow
const FONT = 32
const LATEX_DROP = 0.29FONT               # Makie sets a LaTeX string this far above its baseline (measured)
const HALF_CAPITAL = 0.34FONT             # from the baseline of Ω up to its middle
const CAPTION = 50                        # from the bottom of a globe down to the baseline of the label below it

# The shading of the ocean: discs around a highlight, each lighter than the one below it.
const HIGHLIGHT = (-0.28R, 0.40R)         # on the page, from the pole
const STEPS = 32

# Natural Earth's land polygons at 1:110 million.
const LAND_FILE = joinpath(@__DIR__, "data", "ne_110m_land.geojson")

#####
##### Geometry
#####

# Points in space are in radii from the center of the Earth, with z along the rotation axis and x through the equator
# on the Greenwich meridian. Latitudes φ and longitudes λ are in degrees. Points on the page are in px, with y upward.

east(λ) = (-sind(λ), cosd(λ), 0.0)
north(φ, λ) = (-sind(φ) * cosd(λ), -sind(φ) * sind(λ), cosd(φ))
up(φ, λ) = (cosd(φ) * cosd(λ), cosd(φ) * sind(λ), sind(φ))

"""
Where a point in space is drawn in `view`. Both views have 90°E on the right, so the Greenwich meridian runs down the
page from the North Pole and up the page from the South Pole, as on most polar maps.
"""
pixel(view, (x, y, z)) = Point2f(view.pole .+ R .* (y, -view.hemisphere * x))

"""
The circle of angular `radius` around the point at latitude `φ` and longitude `λ`, at the angles `θ`. The angles run
from east toward north, which is counterclockwise for a viewer above the ground.
"""
function circle(φ, λ, radius, θ)
    return [cosd(radius) .* up(φ, λ) .+ sind(radius) .* (cosd(α) .* east(λ) .+ sind(α) .* north(φ, λ)) for α in θ]
end

#####
##### Land
#####

"""The land polygons in the GeoJSON file at `path`. Each is a vector of rings, and each ring a vector of (λ, φ)."""
function read_land(path)
    polygon = r"\"coordinates\":(\[.*?\]\]\])"      # [ring, ring, ...]: the outline and then any holes
    ring = r"\[((?:\[[^\[\]]*\],?)+)\]"             # [[λ, φ], [λ, φ], ...]
    pair = r"\[([^\[\]]*)\]"

    point(text) = Tuple(parse.(Float64, split(text, ',')))
    points(text) = [point(only(found.captures)) for found in eachmatch(pair, text)]
    rings(text) = [points(only(found.captures)) for found in eachmatch(ring, text)]

    return [rings(only(found.captures)) for found in eachmatch(polygon, read(path, String))]
end

"""
The part of a `ring` of (λ, φ) that `view` shows. The ring is cut at the equator (Sutherland–Hodgman), and where the cut
runs along the equator it gets a point every 2° or less, so that it follows the edge of the globe.
"""
function visible(view, ring)
    shown((λ, φ)) = view.hemisphere * φ >= 0
    crossing((λ₁, φ₁), (λ₂, φ₂)) = (λ₁ + (λ₂ - λ₁) * φ₁ / (φ₁ - φ₂), 0.0)

    cut = NTuple{2, Float64}[]
    for (a, b) in zip(ring, circshift(ring, -1))
        shown(a) && push!(cut, a)
        shown(a) != shown(b) && push!(cut, crossing(a, b))
    end

    path = NTuple{2, Float64}[]
    for ((λ₁, φ₁), (λ₂, φ₂)) in zip(cut, circshift(cut, -1))
        steps = φ₁ == φ₂ == 0 ? ceil(Int, abs(λ₂ - λ₁) / 2) : 1
        append!(path, [(λ₁ + (λ₂ - λ₁) * step / steps, φ₁) for step in 0:max(steps, 1)-1])
    end

    return path
end

#####
##### Elements
#####

"""A label whose baseline is centered `offset` px from `point` on the page."""
function label!(scene, point, offset, text; font = :regular)
    drop = text isa LaTeXString ? LATEX_DROP : 0
    text!(scene, Point2f(point); text, font, fontsize = FONT, color = INK, align = (:center, :baseline),
          offset = offset .- (0, drop))

    return nothing
end

"""The hemisphere that `view` shows: the shaded ocean, the land, the parallels, and the equator at its edge."""
function globe!(scene, view, land)
    reach = R + hypot(HIGHLIGHT...)       # from the highlight to the far edge

    for step in STEPS:-1:1
        radius = reach * step / STEPS
        ring = [HIGHLIGHT .+ radius .* (cos(θ), sin(θ)) for θ in range(0, 2π; length = 121)]
        disc = [point .* min(1, R / hypot(point...)) for point in ring]   # the part of it on the globe
        color = weighted_color_mean((step - 0.5) / STEPS, SHADE.dark, SHADE.light)
        poly!(scene, [Point2f(view.pole .+ point) for point in disc]; color)
    end

    for rings in land
        outlines = [[pixel(view, up(φ, λ)) for (λ, φ) in visible(view, ring)] for ring in rings]
        outline, holes = first(outlines), filter(!isempty, outlines[2:end])
        isempty(outline) && continue
        poly!(scene, Polygon(outline, holes); color = LAND, strokecolor = LAND, strokewidth = 0.5)
    end

    for (φ, color) in ((PARALLELS[1], FAR), (PARALLELS[2], FAR), (0, NEAR))
        lines!(scene, Circle(Point2f(view.pole), R * cosd(φ)); color, linewidth = HAIRLINE)
    end

    return nothing
end

"""An arrow along `points` on the page, with its head at the last of them and a band of paper around it."""
function curved_arrow!(scene, points; color)
    long, wide = ARROW.head
    tip = last(points)
    behind(distance) = findlast(point -> hypot((tip - point)...) >= distance, points)

    along = tip - points[behind(long)]
    along /= hypot(along...)
    across = Point2f(-along[2], along[1])

    back = tip - long * along             # between the two barbs
    notch = tip - 0.72long * along
    shaft = points[1:behind(0.6long)]     # ends inside the head
    head = Point2f[tip, back + wide / 2 * across, notch, back - wide / 2 * across]

    lines!(scene, shaft; color = PAPER, linewidth = ARROW.width + 2HALO, linecap = :round)
    poly!(scene, head; color = PAPER, strokecolor = PAPER, strokewidth = 2HALO)
    lines!(scene, shaft; color, linewidth = ARROW.width, linecap = :round)
    poly!(scene, head; color)

    return nothing
end

"""
A turn about the point at latitude `φ` and longitude `λ`: two arrows around the circle of angular `radius`. For a
viewer above the ground they run counterclockwise if `sense` is +1 and clockwise if it is -1.
"""
function turn!(scene, view, φ, λ, radius, sense; color)
    for half in (0, 180)
        θ = half .+ (sense > 0 ? SWEEP : reverse(SWEEP))
        curved_arrow!(scene, [pixel(view, point) for point in circle(φ, λ, radius, θ)]; color)
    end

    return nothing
end

#####
##### The diagram
#####

fig = Figure(size = SIZE, figure_padding = 0, backgroundcolor = PAPER)
scene = fig.scene

land = read_land(LAND_FILE)

for (view, sign) in ((NORTH, L"f > 0"), (SOUTH, L"f < 0"))
    globe!(scene, view, land)

    # The Earth turns toward the east: counterclockwise about the North Pole and clockwise about the South Pole, for a
    # viewer above each. That is the sense of the local vertical component of Ω, and so the sign of f.
    pole, spin = 90 * view.hemisphere, view.hemisphere
    φ = VORTEX.latitude * view.hemisphere

    # The two arrows of a turn leave gaps to its east and west. Starting the turn about the pole from the cyclone's
    # meridian puts its gaps above and below on the page, like those of the vortices.
    turn!(scene, view, pole, LONGITUDE.cyclone, SPIN, spin; color = INK)
    turn!(scene, view, φ, LONGITUDE.cyclone, VORTEX.radius, spin; color = BLUE)           # with the Earth
    turn!(scene, view, φ, LONGITUDE.anticyclone, VORTEX.radius, -spin; color = ORANGE)    # against it

    label!(scene, view.pole, (0, -HALF_CAPITAL), "Ω"; font = BOLD)
    label!(scene, view.pole, (0, -R - CAPTION), sign)
end

save_figure(fig, "polar_views")
