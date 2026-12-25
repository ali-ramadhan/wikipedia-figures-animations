# How a segment of a paraboloid floats with its base upward, according to Book II of Archimedes' On Floating Bodies:
# upright, tilted with its base clear of the surface, or tilted with its base partly submerged, for each height and
# relative density. Writes stability_regions.svg and stability_regions.png.
#
#     julia --project stability_regions.jl

include("paraboloid.jl")
include("plotting.jl")
use_latin_modern!()

#####
##### Parameters
#####

const TALLEST = 4.0                       # the greatest height shown, in parameters

# A solid drawn in each region where it comes to rest, as (height, relative density). The drawing is centered on that
# point of the chart.
const EXAMPLES = ((1.3, 0.68), (1.56, 0.17), (3.0, 0.27))

# The page, in px.
const SIZE = (680, 500)
const FONT = 30                           # the labels of the axes
const TICKS = 26                          # the tick labels
const PICTURE = 72                        # the greater of the width and height of each drawing

# Strokes, in px.
const LINE = 3.0                          # the curve above which the solid rests upright
const CURVE = 2.0                         # the curves on which the rim of the base touches the surface
const MARK = 1.3                          # the lines at h = 3p/4 and 15p/8
const DASHES = Linestyle([0, 6, 10] ./ MARK)
const SKETCH = 1.8                        # the outline of each drawing
const WATER = (width = 1.6, reach = 10)   # its surface, and how far that runs past the solid on each side

#####
##### The regions
#####

# The solid rests upright on and above the curve s = (h - 3/4)²/h², and at every density when h ≤ 3/4 (Props. 2
# and 4). Below the curve it rests tilted (Prop. 8), and between the two curves of Prop. 10, which begin at h = 15/8,
# the surface cuts its base.

const HEIGHTS = range(3 / 4, TALLEST; length = 400)
const TALL_HEIGHTS = range(15 / 8, TALLEST; length = 400)

const UPRIGHT_EDGE = Point2f.(HEIGHTS, upright_threshold.(HEIGHTS))
const LOWER_TOUCH = Point2f.(TALL_HEIGHTS, first.(touching_densities.(TALL_HEIGHTS)))
const UPPER_TOUCH = Point2f.(TALL_HEIGHTS, last.(touching_densities.(TALL_HEIGHTS)))

#####
##### The figure
#####

set_theme!(ARTICLE_THEME)
fig = Figure(size = SIZE, fontsize = FONT, figure_padding = (6, 22, 4, 14))

ax = Axis(fig[1, 1];
          xlabel = L"h/p", ylabel = L"s",
          xticks = ([0, 3 / 4, 15 / 8, 3, 4], [L"0", L"3/4", L"15/8", L"3", L"4"]),
          yticks = ([0, 0.5, 1], ["0", "0.5", "1"]),
          xticklabelsize = TICKS, yticklabelsize = TICKS,
          limits = (0, TALLEST, 0, 1))

poly!(ax, vcat(Point2f[(0, 0)], UPRIGHT_EDGE, Point2f[(TALLEST, 1), (0, 1)]); color = (BLUE, 0.14))
poly!(ax, vcat(UPRIGHT_EDGE, Point2f[(TALLEST, 0)]); color = (ORANGE, 0.16))
poly!(ax, vcat(UPPER_TOUCH, reverse(LOWER_TOUCH)); color = (ORANGE, 0.24))

for h in (3 / 4, 15 / 8)
    lines!(ax, [h, h], [0, 1]; color = MUTED, linewidth = MARK, linestyle = DASHES)
end

lines!(ax, LOWER_TOUCH; color = INK, linewidth = CURVE)
lines!(ax, UPPER_TOUCH; color = INK, linewidth = CURVE)
lines!(ax, UPRIGHT_EDGE; color = INK, linewidth = LINE, linecap = :round)

# The drawings, in px from the bottom left corner of the axes. Each is the section of the solid in the position of
# rest that the direct model finds, to the same size whatever its height.
CairoMakie.Makie.update_state_before_display!(fig)
const PLOT = ax.scene.viewport[]

for (h, s) in EXAMPLES
    rest = resting_position(h, s)
    @assert rest.settled && rest.position == position_of_rest(h, s)

    corners = [(across(point, rest.φ), height(point, rest.φ)) for point in outline(h)]
    left, right = extrema(first.(corners))
    bottom, top = extrema(last.(corners))
    scale = PICTURE / max(right - left, top - bottom)
    middle = ((left + right) / 2, (bottom + top) / 2)

    center = (h / TALLEST * PLOT.widths[1], s * PLOT.widths[2])
    pixel(point) = Point2f(center .+ scale .* (point .- middle))

    floating_section!(ax, pixel, h, rest.φ, rest.c; width = SKETCH, space = :pixel)
    lines!(ax, [pixel((left, rest.c)) - Point2f(WATER.reach, 0), pixel((right, rest.c)) + Point2f(WATER.reach, 0)];
           color = BLUE, linewidth = WATER.width, space = :pixel)
end

save_figure(fig, "stability_regions")
