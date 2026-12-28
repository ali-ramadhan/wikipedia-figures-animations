# A cone and the conic that a plane cuts from it, in the way of the older theory of conics that Archimedes' names come
# from: the plane is at right angles to one side of the cone, and the angle at the vertex of the cone decides the kind
# of conic. A right angle gives a parabola, an obtuse angle a hyperbola, and an acute angle an ellipse (Dijksterhuis
# 1987, p. 57).
#
# The cone is whole, and the plane is a sheet that passes through it. Space is (x, y, z): x across the page, y away
# from the viewer, and z up. The cone has its vertex at the origin and opens downward. A point of its surface is given
# by its distance ρ from the vertex and its bearing θ, in degrees from the x axis toward the y axis, so that 180° is
# the left of the cone and 270° the side nearest the viewer.
#
# The drawing is an oblique projection: what is in the plane of the page is drawn true, and depth is drawn straight up
# the page, shortened by `DEPTH`. The outline of the cone is then a little wider than the cone is in the plane of the
# page, and the two marked angles are drawn within a few degrees of their true sizes.

# The cones are seen from higher up than the solids, so that the cutting plane and the conic on it open out.
const DEPTH = 0.5

# The side that the plane is at right angles to is on the left of the cone, turned away from the viewer by this many
# degrees. With no turn the plane is seen almost edge-on, and the conic on it is squashed. The turn brings the face
# of the plane toward the viewer. It has to leave that side in front of the outline of the cone.
const TURN = 10

const SHEET = (MUTED, 0.20)               # the cutting plane
const FACE = tint(INK, 0.30)              # the section of the cone: the part of the plane inside it
const BEHIND = Linestyle([0, 9, 15] ./ OUTLINE)   # 9 on, 6 off: the part of the conic on the far side of the cone

const LEAD = 26                           # how far the cutting plane is drawn on beyond the cone
const MARGIN = 12                         # and beyond the conic, to either side of it

"""Where the point `(x, y, z)` of space is drawn, from where the origin is drawn."""
flat(point) = Point2f(point[1], point[3] + DEPTH * point[2])

"""
The eccentricity of the conic that a plane at right angles to one side cuts from a right circular cone whose sides
meet at `angle`, in degrees. A plane that makes the angle β with the axis of a cone whose sides make γ with it cuts a
conic of eccentricity cos β / cos γ. Here β = 90° - γ, which leaves tan γ.
"""
eccentricity(angle) = tand(angle / 2)

"""
Draw a cone whose vertex is drawn at `apex`, whose sides meet at `angle` and are `slant` long, cut by a plane at right
angles to one side at the distance `cut` from the vertex along that side.

The cone is tinted and the plane is a gray sheet that passes through it. The section, where the plane is inside the
cone, is darker, and the conic around it is a heavy line, dashed where the cone hides it. The axis of the conic is
dashed along the sheet. A mark at the vertex shows the angle of the cone, and another the right angle between the
plane and the side it meets. Returns the lowest point of the drawing on the axis of the cone.
"""
function cone!(scene, apex, angle, slant, cut)
    apex = Point2f(apex)
    half = angle / 2
    radius, tall = slant * sind(half), slant * cosd(half)

    on_cone(ρ, θ) = ρ .* (sind(half) * cosd(θ), sind(half) * sind(θ), -cosd(half))
    page(point) = apex + flat(point)
    spot(ρ, θ) = page(on_cone(ρ, θ))

    # The outline of the cone is the two lines from the vertex that touch the ellipse of the base. They are sides of
    # the cone a little behind its left and right. The near edge of the base, between them, shows, and the far edge is
    # hidden, like every point of the cone behind those two sides.
    back = asind(DEPTH * tand(half))
    near_edge = [spot(slant, θ) for θ in range(180 - back, 360 + back; length = 181)]
    far_edge = [spot(slant, θ) for θ in range(back, 180 - back; length = 91)]
    hidden(point) = point[2] > hypot(point[1], point[2]) * sind(back) + 1e-4
    toward = 180 - TURN
    toward > 180 - back || error("the side that the plane is at right angles to is behind the outline of the cone")

    # The plane, by distances from the vertex of the conic: `s` along the axis of the conic, into the cone, and `t`
    # level across it, toward the viewer.
    vertex = on_cone(cut, toward)
    along = (-cosd(half) * cosd(toward), -cosd(half) * sind(toward), -sind(half))
    level = (-sind(toward), cosd(toward), 0.0)
    on_plane(s, t) = vertex .+ s .* along .+ t .* level
    spot_on_plane(s, t) = page(on_plane(s, t))

    # How far along its axis the conic goes: to the far side of the cone if it closes, and to the base if not.
    to_base = (tall - cut * cosd(half)) / sind(half)
    closes = half < 45 && cut * tand(2half) < to_base
    span = closes ? cut * tand(2half) : to_base
    steps = closes ? [span * (1 - cosd(θ)) / 2 for θ in 0:2:180] : [span * (i / 120)^2 for i in 0:120]
    count = length(steps)

    # Half the width of the conic at the distance `s` along its axis: half a chord of the circle in which the cone
    # meets the level of that point.
    function half_width(s)
        0 <= s <= span || return 0.0
        x, y, z = on_plane(s, 0)

        return sqrt(max(0.0, (z * tand(half))^2 - x^2 - y^2))
    end

    near_arm = [on_plane(s, half_width(s)) for s in steps]
    far_arm = [on_plane(s, -half_width(s)) for s in steps]

    # The near arm of the conic is on the near side of the cone. The far arm starts there too, goes behind the cone,
    # and if the conic closes comes back to the near side before the two arms meet.
    any(hidden, near_arm) && error("the near arm of the conic goes behind the cone")
    gone = findfirst(hidden, far_arm)                      # the first step of the far arm that is hidden
    back_again = something(findnext(!hidden, far_arm, gone), count + 1)

    # The sheet: a rectangle from a little before the cone to a little beyond the conic, or to the base.
    start, stop = -LEAD, closes ? span + LEAD : span
    wide = maximum(half_width, steps) + MARGIN
    near_side(range) = [spot_on_plane(steps[i], wide) for i in range]
    far_side(range) = [spot_on_plane(steps[i], -wide) for i in range]

    # Behind the cone: the sheet beyond the hidden stretch of the far arm.
    stretch = (gone - 1):min(back_again, count)
    poly!(scene, [far_side(stretch); reverse(page.(far_arm[stretch]))]; color = SHEET)
    lines!(scene, [far_side(stretch); (closes ? Point2f[] : page.(far_arm[end:end]))]; color = MUTED, linewidth = MARK,
           joinstyle = :round)

    # The cone.
    poly!(scene, [Point2f[apex]; near_edge]; color = SOLID)
    lines!(scene, far_edge; color = MUTED, linewidth = HAIRLINE, linestyle = HIDDEN, linecap = :butt)
    lines!(scene, near_edge; color = MUTED, linewidth = HAIRLINE, linecap = :round)
    lines!(scene, Point2f[near_edge[1], apex, near_edge[end]]; color = INK, linewidth = HAIRLINE + 0.6, linecap = :round,
           joinstyle = :round)

    # The section, seen through the cone.
    poly!(scene, [page.(near_arm); reverse(page.(far_arm))]; color = FACE)

    # In front of the cone: the rest of the sheet, in one piece that goes around the section.
    before = [Point2f[spot_on_plane(start, -wide)]; far_side(1:gone-1)]
    after = closes ? [far_side(back_again:count); Point2f[spot_on_plane(stop, -wide), spot_on_plane(stop, wide)]] : Point2f[]
    near = [reverse(near_side(1:count)); Point2f[spot_on_plane(start, wide)]]
    poly!(scene, [before; reverse(page.(far_arm[1:gone-1])); page.(near_arm); reverse(page.(far_arm[back_again:count])); after;
                  near]; color = SHEET)
    lines!(scene, [(closes ? after : page.(near_arm[end:end])); near; before]; color = MUTED, linewidth = MARK,
           joinstyle = :round)

    # The axis of the conic, and where the section meets the base of the cone.
    lines!(scene, [spot_on_plane(start, 0), spot_on_plane(span, 0)]; color = MUTED, linewidth = HAIRLINE, linestyle = HIDDEN,
           linecap = :butt)
    closes || lines!(scene, [page(near_arm[end]), page(far_arm[end])]; color = INK, linewidth = HAIRLINE, linecap = :round)

    # The right angle between the plane and the side it meets: between the side, up to the vertex of the cone, and
    # the axis of the conic, out of the cone.
    up, mark = .-on_cone(1, toward), 13
    lines!(scene, [page(vertex .+ mark .* up), page(vertex .+ mark .* up .- mark .* along), page(vertex .- mark .* along)];
           color = INK, linewidth = MARK, joinstyle = :miter, linecap = :butt)

    # The angle at the vertex of the cone, between the two sides that are its outline.
    left, right = near_edge[1] - apex, near_edge[end] - apex
    if angle == 90
        right_angle!(scene, apex, left, right; size = 15)
    else
        angle!(scene, apex, atand(left[2], left[1]), atand(right[2], right[1]); radius = 22)
    end

    # The conic: dashed where the cone hides it.
    lines!(scene, page.(far_arm[stretch]); color = INK, linewidth = OUTLINE, linestyle = BEHIND, linecap = :butt)
    back_again < count && conic!(scene, page.(far_arm[back_again:count]))
    conic!(scene, [reverse(page.(far_arm[1:gone-1])); page.(near_arm)])

    return Point2f(apex[1], apex[2] - tall - DEPTH * radius)
end
