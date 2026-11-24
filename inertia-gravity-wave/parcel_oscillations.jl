# Water in a rotating, stratified tank, displaced vertically, horizontally, and at an angle: first one parcel (top),
# then the plane wave its motion belongs to (bottom). Writes parcel_oscillations.webm and a still,
# parcel_oscillations.png.
#
#     julia --project parcel_oscillations.jl

include("plotting.jl")

using LinearAlgebra: ⋅
using CairoMakie.Makie.GeometryBasics: GLTriangleFace

#####
##### Motion
#####

const N = 3                                # buoyancy frequency, in units of the Coriolis parameter f
const SLANT = acos(sqrt(3 / 8))            # the angle from the vertical for which ω = 2f
const AMPLITUDE = 0.55                     # displacement along the direction of motion; the tank is 2 wide
const WAVELENGTH = 1.6
const NEIGHBORS = range(-WAVELENGTH / 2, WAVELENGTH / 2; length = 5)   # rest positions of a wave's parcels

"""
The plane wave whose parcels move at the angle `slant` from the vertical in the x–z plane: their direction of motion ê,
along the crests; the direction K̂ of the wave vector, across the crests and downward; and the frequency ω.
"""
function motion(slant)
    ê = Vec3d(sin(slant), 0, cos(slant))
    K̂ = Vec3d(cos(slant), 0, -sin(slant))
    ω = sqrt(N^2 * cos(slant)^2 + sin(slant)^2)
    return (; ê, K̂, ω)
end

"""
The position at time `t` of the parcel at rest at `X`: displaced along ê and, by the Coriolis force, across the x–z
plane, so that its horizontal motion turns clockwise.
"""
function position(m, X, t)
    θ = 2π / WAVELENGTH * (m.K̂ ⋅ X) - m.ω * t
    return X + AMPLITUDE * (-sin(θ) * m.ê + Vec3d(0, m.ê[1] / m.ω * cos(θ), 0))
end

# Each column: its angle and labels, whether the wave carries energy (only when the motion is neither vertical nor
# horizontal), and where the arrows start on the back wall, (x, z), clear of the parcels.
cases = [(slant = 0.0, title = "(a) Vertical", name = "buoyancy oscillation",
          frequency = rich(italic("ω"), " = ", italic("N")), energy = false, arrows = Vec2d(-0.9, 0.72)),
         (slant = π / 2, title = "(b) Horizontal", name = "inertial oscillation",
          frequency = rich(italic("ω"), " = ", italic("f")), energy = false, arrows = Vec2d(-0.82, 0.88)),
         (slant = SLANT, title = "(c) At an angle", name = "inertia–gravity wave",
          frequency = rich(italic("ω"), " = 2", italic("f")), energy = true, arrows = Vec2d(-0.95, 0.55))]
motions = [motion(c.slant) for c in cases]

@assert [m.ω for m in motions] ≈ [3, 1, 2]
for m in motions[2:3]
    a, b = position(m, zero(Vec3d), 0), position(m, zero(Vec3d), 0.01)
    @assert a[1] * b[2] - a[2] * b[1] < 0      # clockwise
end

#####
##### Drawing
#####

const WATER_TOP = colorant"#e3eefb"        # the walls are light at the top, where the water is lightest,
const WATER_BOTTOM = colorant"#a3c6f0"     # and darker at the bottom
const FLOOR = colorant"#93bbeb"
const LAYER = (colorant"#5f93d6", 0.45)    # lines of constant density
const PLAIN_WALL = colorant"#e6f0fb"
const BAND = colorant"#a9c9ef"             # where a wave's parcels are displaced forward along ê
const TABLE = colorant"#d3d2cb"
const SHADOW = (INK, 0.55)
const TRAIL = 0.75                         # length of a trail, in periods of the parcel's motion
const AZIMUTH = 1.30π
const ELEVATION = 0.16π

quad!(ax, corners, colors) = mesh!(ax, Point3f.(corners), [1 2 3; 1 3 4]; color = colors, shading = NoShading)

"""A disc of radius `r` in the plane z = `z₀`, centered on the z axis."""
function disc!(ax, r, z₀; color)
    θ = range(0, 2π; length = 121)
    points = [[Point3f(0, 0, z₀)]; [Point3f(r * cos(t), r * sin(t), z₀) for t in θ[1:end-1]]]
    faces = reduce(vcat, [1 i + 1 mod1(i + 1, 120) + 1] for i in 1:120)
    mesh!(ax, points, faces; color, shading = NoShading)
    lines!(ax, [Point3f(r * cos(t), r * sin(t), z₀) for t in θ]; color = MUTED, linewidth = 1.5)
end

"""The turntable, with an arrow along its front edge for its counterclockwise rotation."""
function turntable!(ax)
    disc!(ax, 1.55, -1.08; color = TABLE)
    r, z = 1.45, -1.08
    arc = range(AZIMUTH - 0.6, AZIMUTH + 0.55; length = 60)
    lines!(ax, [Point3f(r * cos(t), r * sin(t), z) for t in arc]; color = INK, linewidth = 3)
    tip, back = arc[end] + 0.12, arc[end] - 0.02
    head = Point3f[(r * cos(tip), r * sin(tip), z), ((r + 0.1) * cos(back), (r + 0.1) * sin(back), z),
                   ((r - 0.1) * cos(back), (r - 0.1) * sin(back), z)]
    mesh!(ax, head, [1 2 3]; color = INK, shading = NoShading)
end

"""
The bands of the back wall where the parcels are displaced forward along ê, as one mesh: the parts of the square
−1 ≤ x, z ≤ 1 between lines of constant phase θ = π and 2π (mod 2π).
"""
function crest_bands(m, t; y = 0.995)
    κ = 2π / WAVELENGTH
    u(p) = m.K̂[1] * p[1] + m.K̂[3] * p[2]     # distance along K̂ of the point p = (x, z) of the wall
    square = Point2d[(-1, -1), (1, -1), (1, 1), (-1, 1)]
    lo, hi = extrema(u.(square))
    points, faces = Point3f[], GLTriangleFace[]
    first_band = floor(Int, (κ * lo - m.ω * t) / 2π) - 1
    for n in first_band:(first_band + 8)
        u₁, u₂ = (2π * n + π + m.ω * t) / κ, (2π * n + 2π + m.ω * t) / κ
        (u₂ < lo || u₁ > hi) && continue
        band = clip(clip(square, u, u₁, true), u, u₂, false)
        length(band) < 3 && continue
        offset = length(points)
        append!(points, [Point3f(q[1], y, q[2]) for q in band])
        append!(faces, [GLTriangleFace(offset + 1, offset + j, offset + j + 1) for j in 2:(length(band) - 1)])
    end
    return Makie.GeometryBasics.Mesh(points, faces)
end

"""The part of the convex `polygon` where u ≥ `level` (if `above`) or u ≤ `level` (Sutherland–Hodgman clipping)."""
function clip(polygon, u, level, above)
    inside(q) = above ? u(q) >= level : u(q) <= level
    clipped = eltype(polygon)[]
    for (i, a) in enumerate(polygon)
        b = polygon[mod1(i + 1, length(polygon))]
        inside(a) && push!(clipped, a)
        if inside(a) != inside(b)
            push!(clipped, a + (level - u(a)) / (u(b) - u(a)) * (b - a))
        end
    end
    return clipped
end

"""An empty tank on its turntable: the far walls, the floor, and the far edges."""
function tank!(ax; back_wall)
    turntable!(ax)
    wall_colors = [WATER_BOTTOM, WATER_BOTTOM, WATER_TOP, WATER_TOP]
    back_wall == :layers && quad!(ax, [(-1, 1, -1), (1, 1, -1), (1, 1, 1), (-1, 1, 1)], wall_colors)
    back_wall == :plain && quad!(ax, [(-1, 1, -1), (1, 1, -1), (1, 1, 1), (-1, 1, 1)], fill(PLAIN_WALL, 4))
    quad!(ax, [(1, -1, -1), (1, 1, -1), (1, 1, 1), (1, -1, 1)], wall_colors)
    quad!(ax, [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1)], fill(FLOOR, 4))
    for z in (-0.6, -0.2, 0.2, 0.6)
        back_wall == :layers && lines!(ax, Point3f[(-1, 1, z), (1, 1, z)]; color = LAYER, linewidth = 1.5)
        lines!(ax, Point3f[(1, 1, z), (1, -1, z)]; color = LAYER, linewidth = 1.5)
    end
    for edge in ([(-1, 1, -1), (-1, 1, 1)], [(1, 1, -1), (1, 1, 1)], [(1, -1, -1), (1, -1, 1)],
                 [(-1, 1, -1), (1, 1, -1)], [(1, -1, -1), (1, 1, -1)])
        lines!(ax, Point3f.(edge); color = (MUTED, 0.6), linewidth = 1.5)
    end
end

"""The near edges of the tank, drawn last."""
function near_edges!(ax)
    for edge in ([(-1, -1, -1), (-1, -1, 1)], [(-1, -1, -1), (1, -1, -1)], [(-1, -1, -1), (-1, 1, -1)],
                 [(-1, -1, 1), (1, -1, 1)], [(-1, -1, 1), (-1, 1, 1)], [(1, -1, 1), (1, 1, 1)],
                 [(-1, 1, 1), (1, 1, 1)])
        lines!(ax, Point3f.(edge); color = (MUTED, 0.6), linewidth = 1.5)
    end
end

"""A parcel at rest at `X`, with its fading trail and, optionally, its shadows on the floor and the back wall."""
function parcel!(ax, m, X, time; shadows = false)
    period = 2π / m.ω
    trail = @lift([position(m, X, $time - TRAIL * period * (1 - s)) for s in range(0, 1; length = 80)])
    here = @lift(position(m, X, $time))
    if shadows
        fade = [(INK, 0.45 * s^1.5) for s in range(0, 1; length = 80)]
        floor_shadow(p) = Point3f(p[1], p[2], -0.995)
        wall_shadow(p) = Point3f(p[1], 0.995, p[3])
        lines!(ax, @lift(floor_shadow.($trail)); color = fade, linewidth = 3)
        lines!(ax, @lift(wall_shadow.($trail)); color = fade, linewidth = 3)
        scatter!(ax, @lift([floor_shadow($here), wall_shadow($here)]); color = SHADOW, markersize = 14)
    end
    lines!(ax, @lift(Point3f.($trail)); color = [(ORANGE, s^1.5) for s in range(0, 1; length = 80)], linewidth = 5)
    meshscatter!(ax, @lift([Point3f($here)]); markersize = 0.11, color = ORANGE)
end

const CRESTS = INK                         # the arrow for the way the crests move
const ENERGY = AQUA                        # the arrow for the way the energy goes
const ARROW = 0.42                         # length of an arrow's shaft

on_wall(q) = Point3f(q[1], 0.985, q[2])

"""
An arrow on the back wall from `from` along the unit vector `along` in the x–z plane, on a halo of the background
color so that it stays clear as the bands move under it.
"""
function wall_arrow!(ax, from, along; color)
    tip = from + ARROW * along
    across = Vec2d(-along[2], along[1])
    head = [tip + 0.14 * along, tip + 0.08 * across, tip - 0.08 * across]
    middle = sum(head) / 3
    halo = [middle + 1.6 * (q - middle) for q in head]
    lines!(ax, on_wall.([from, tip]); color = PAPER, linewidth = 10)
    mesh!(ax, on_wall.(halo), [1 2 3]; color = PAPER, shading = NoShading)
    lines!(ax, on_wall.([from, tip]); color, linewidth = 4)
    mesh!(ax, on_wall.(head), [1 2 3]; color, shading = NoShading)
end

function tank_axis(position)
    ax = Axis3(position; aspect = :data, azimuth = AZIMUTH, elevation = ELEVATION, perspectiveness = 0.2,
               limits = (-1.56, 1.56, -1.56, 1.56, -1.1, 1.02), protrusions = 0, viewmode = :fitzoom)
    hidedecorations!(ax)
    hidespines!(ax)
    ax.xypanelvisible = false
    ax.xzpanelvisible = false
    ax.yzpanelvisible = false
    return ax
end

#####
##### Layout
#####

# Text sizes for the lead image, about 340 px wide in the article, where a size of 44 is about 10 px high.
const TITLE_SIZE = 44
const TEXT_SIZE = 40

# Each 3-D axis fits the box of its limits, whose corners stick out well beyond the tank and its table, so the axes
# overlap by these negative gaps to bring the panels close together.
const COLUMN_GAP = -216
const ROW_GAP = -121
const LABEL_GAP = -108                     # between the row labels and the first column
const HEADER_GAP = -76                     # between the column headers and the top row
const LEGEND_GAP = -43                     # between the bottom row and the legend
const RIGHT_PADDING = -115                 # lets the last column's empty margin run off the edge

set_theme!(ARTICLE_THEME)
fig = Figure(size = (1500, 1246), fontsize = TEXT_SIZE, figure_padding = (4, RIGHT_PADDING, 6, 8))
time = Observable(0.0)

Label(fig[4, 0], "One parcel"; rotation = π / 2, font = :bold, fontsize = TITLE_SIZE, tellheight = false)
Label(fig[5, 0], "A wave"; rotation = π / 2, font = :bold, fontsize = TITLE_SIZE, tellheight = false)

for (i, (case, m)) in enumerate(zip(cases, motions))
    Label(fig[1, i], case.title; font = :bold, fontsize = TITLE_SIZE, tellwidth = false)
    Label(fig[2, i], case.name; tellwidth = false)
    Label(fig[3, i], case.frequency; tellwidth = false)

    ax = tank_axis(fig[4, i])
    tank!(ax; back_wall = :layers)
    parcel!(ax, m, zero(Vec3d), time; shadows = true)
    near_edges!(ax)

    ax = tank_axis(fig[5, i])
    tank!(ax; back_wall = :plain)
    mesh!(ax, @lift(crest_bands(m, $time)); color = BAND, shading = NoShading)
    for s in NEIGHBORS
        parcel!(ax, m, s * m.K̂, time)
    end
    wall_arrow!(ax, case.arrows, Vec2d(m.K̂[1], m.K̂[3]); color = CRESTS)
    case.energy && wall_arrow!(ax, case.arrows, Vec2d(m.ê[1], m.ê[3]); color = ENERGY)
    near_edges!(ax)
end

arrow_entry(color) = [LineElement(; color, linewidth = 4, points = Point2f[(0, 0.5), (0.72, 0.5)]),
                      MarkerElement(; color, marker = :rtriangle, markersize = 24, points = Point2f[(0.8, 0.5)])]
Legend(fig[6, 1:3], [arrow_entry(CRESTS), arrow_entry(ENERGY)], ["crests move", "energy"]; orientation = :horizontal,
       framevisible = false, labelsize = TEXT_SIZE, patchsize = (64, 30), colgap = 50, padding = (0, 0, 0, 0),
       tellwidth = false)

# The row labels sit in column 0, so the gaps between columns are numbered from 0.
colgap!(fig.layout, 0, LABEL_GAP)
colgap!(fig.layout, 1, COLUMN_GAP)
colgap!(fig.layout, 2, COLUMN_GAP)
rowgap!(fig.layout, 1, 0)
rowgap!(fig.layout, 2, 0)
rowgap!(fig.layout, 3, HEADER_GAP)
rowgap!(fig.layout, 4, ROW_GAP)
rowgap!(fig.layout, 5, LEGEND_GAP)

#####
##### Output
#####

# In one inertial period, 2π/f, the parcels go around 3, 1, and 2 times, so the animation loops.
const FRAMES_PER_PERIOD = 200              # 8 s at 25 frames per second
const PERIODS = 2

save_animation(n -> time[] = 2π * n / FRAMES_PER_PERIOD, fig, 0:(PERIODS * FRAMES_PER_PERIOD - 1),
               "parcel_oscillations"; framerate = 25)

time[] = 2π * 0.6
save_figure(fig, "parcel_oscillations"; formats = ("png",))
