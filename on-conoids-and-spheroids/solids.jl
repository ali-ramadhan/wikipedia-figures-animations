# The four solids of the treatise, as both figures draw them: the right-angled conoid, the obtuse-angled conoid with
# the cone that envelops it, the oblong spheroid, and the flat spheroid. Each conic is in the plane of the page, with
# its axis upright, and the conoids stand on their bases, vertex up.

#####
##### The conics
#####

# A conic is given by its depth below the highest point of its panel, as a function of the distance from its axis.

"""The parabola that is `radius` from its axis at the depth `tall` below its vertex."""
parabola(tall, radius) = x -> tall * (x / radius)^2

"""
The branch of a hyperbola whose vertex is `adjacent` below the point where its asymptotes meet. The asymptotes move
away from the axis by `slope` for each unit of depth.
"""
hyperbola(adjacent, slope) = x -> adjacent * sqrt(1 + (x / (slope * adjacent))^2)

"""How far from its axis a conic is at the depth `depth`."""
reach(conic, depth) = bisect(x -> conic(x) - depth, 0, 10depth)

function bisect(f, low, high)
    for _ in 1:60
        middle = (low + high) / 2
        f(middle) < 0 ? (low = middle) : (high = middle)
    end

    return (low + high) / 2
end

#####
##### The solids
#####

"""
A conoid: the segment that the plane at the height `floor` cuts off, tinted, with its base and the conic that sweeps
it out. `conic` gives the depth below `top`. Returns the radius of the base.
"""
function conoid!(scene, x, floor, top, conic)
    radius = reach(conic, top - floor)
    curve = [Point2f(x + across, top - conic(across)) for across in range(-radius, radius; length = 241)]

    poly!(scene, [curve; reverse(near_half((x, floor), radius))]; color = SOLID)
    circle!(scene, (x, floor), radius)
    conic!(scene, curve)

    return radius
end

"""A spheroid about `center`: tinted, with its equator, and the ellipse that sweeps it out."""
function spheroid!(scene, center, across, up)
    outline = ellipse(center, across, up)

    poly!(scene, outline; color = SOLID)
    circle!(scene, center, across)
    conic!(scene, outline)

    return nothing
end

#####
##### The four of them in a row
#####

const OVER = 36                           # from a solid to the arrow that goes around its axis
const ABOVE = 28                          # how far the axis runs on past that arrow: OVER + ABOVE is 4 dashes and a gap
const PAST = 22                           # how far the axis runs on at its other end: a dash, a gap, and a dash

"""
Draw the four solids with their axes at `centers`, the conoids standing on the plane at the height `floor`.

- `tall`: the height of the right-angled conoid and of the oblong spheroid.
- `paraboloid_radius`: the radius of the right-angled conoid at its base.
- `cone_tall`, `cone_radius`: the height and the radius at the floor of the cone that envelops the obtuse-angled
  conoid. The asymptotes of the hyperbola are the sides of this cone.
- `adjacent`: the line adjacent to the axis, from the vertex of that cone down to the vertex of the conoid.
- `shorter`: the shorter half-axis of the ellipse that sweeps out both spheroids. The longer one is `tall / 2`.
- `turns`: whether the arrow that goes around each axis is `:above` its solid or `:below` it.

Returns the highest point of each solid.
"""
function four_solids!(scene; floor, centers, tall, paraboloid_radius, cone_tall, cone_radius, adjacent, shorter,
                      turns = :above)
    top = floor + tall
    longer = tall / 2
    middle = floor + longer

    # The axis of a solid whose lowest and highest points are at the heights `low` and `high`, and the arrow around it.
    # `gap` is a stretch of the axis to leave out, as (from, to).
    function axis_and_turn!(x, low, high; gap = nothing)
        foot, head = turns == :above ? (low - PAST, high + OVER + ABOVE) : (low - OVER - ABOVE, high + PAST)

        if isnothing(gap)
            axis!(scene, x, foot, head)
        else
            axis!(scene, x, foot, gap[1])
            axis!(scene, x, gap[2], head)
        end
        turn!(scene, (x, turns == :above ? high + OVER : low - OVER))

        return nothing
    end

    # 1. The right-angled conoid: a parabola turned about its axis.
    x = centers[1]
    conoid!(scene, x, floor, top, parabola(tall, paraboloid_radius))
    axis_and_turn!(x, floor - FLATTEN * paraboloid_radius, top)

    # 2. The obtuse-angled conoid: one branch of a hyperbola turned about its axis. The asymptotes turn with it and
    # sweep out the cone that envelops the conoid. The line between the vertex of the cone and the vertex of the
    # conoid is the line adjacent to the axis.
    x = centers[2]
    cone_vertex, conoid_vertex = (x, floor + cone_tall), (x, floor + cone_tall - adjacent)

    poly!(scene, [Point2f[cone_vertex]; reverse(near_half((x, floor), cone_radius))]; color = (BLUE, 0.10))
    circle!(scene, (x, floor), cone_radius; color = BLUE)
    conoid!(scene, x, floor, floor + cone_tall, hyperbola(adjacent, cone_radius / cone_tall))
    for side in (-1, 1)
        lines!(scene, Point2f[cone_vertex, (x + side * cone_radius, floor)]; color = BLUE, linewidth = HAIRLINE + 0.6,
               linecap = :round)
    end
    axis_and_turn!(x, floor - FLATTEN * cone_radius, cone_vertex[2]; gap = (conoid_vertex[2], cone_vertex[2]))
    lines!(scene, Point2f[cone_vertex, conoid_vertex]; color = ORANGE, linewidth = OUTLINE, linecap = :butt)
    dot!(scene, cone_vertex; color = BLUE)
    dot!(scene, conoid_vertex)

    # 3. The oblong spheroid: an ellipse turned about its longer axis.
    x = centers[3]
    spheroid!(scene, (x, middle), shorter, longer)
    axis_and_turn!(x, floor, top)

    # 4. The flat spheroid: the same ellipse, laid on its side, turned about its shorter axis.
    x = centers[4]
    spheroid!(scene, (x, middle), longer, shorter)
    axis_and_turn!(x, middle - shorter, middle + shorter)

    return (Point2f(centers[1], top), Point2f(cone_vertex), Point2f(centers[3], top),
            Point2f(centers[4], middle + shorter))
end
