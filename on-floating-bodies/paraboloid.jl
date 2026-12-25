# The floating paraboloid of Book II of Archimedes' On Floating Bodies: the results of Propositions 1 to 10 in the
# modern form that Heath (1897) gives them, and a direct numerical model of the same solid to check them against.
#
# The solid is a segment of a paraboloid of revolution, cut off by a plane perpendicular to its axis. Lengths are in
# units of the parameter p of the generating parabola, so that the parabola is y² = x, with x along the axis from the
# vertex. The segment has height h, and the ratio of its density to the fluid's is s < 1. It floats with its base
# upward.

#####
##### Archimedes' results, as Heath states them
#####

# In Heath's notation k is the axis of the immersed part and θ the angle between the axis of the solid and the surface
# of the fluid, so the solid is upright at θ = 90°. These hold while the surface does not cut the base.

"""
The length k of the axis of the immersed part. The weight of a floating solid is to that of the same volume of fluid as
its immersed part is to the whole (Prop. 1), and segments of a paraboloid are to each other as the squares of their
axes (On Conoids and Spheroids, Prop. 24), so s = k²/h² (Heath, p. 270).
"""
immersed_axis(h, s) = h * sqrt(s)

"""The least relative density at which a segment of height `h` rests upright (Props. 2 and 4; Heath, pp. 266, 270)."""
upright_threshold(h) = h <= 3 / 4 ? 0.0 : (1 - 3 / 4h)^2

"""
The angle θ between the axis and the surface at which a segment rests when it does not rest upright, from
(1/4) cot²θ = (2/3)(h - k) - 1/2 (Prop. 8; Heath, p. 280).
"""
resting_angle(h, s) = acot(sqrt(8 / 3 * (h - immersed_axis(h, s)) - 2))

"""
The two relative densities at which a segment of height `h` ≥ 15/8 rests with the rim of its base just touching the
surface, from k = (13/25)h - 3/10 ∓ (3/25)√(h(16h - 30)) (Prop. 10; Heath, eq. (6), p. 300). Between them the base is
partly submerged.
"""
function touching_densities(h)
    root = 3 / 25 * sqrt(h * (16h - 30))
    return (((13 / 25 * h - 3 / 10 - root) / h)^2, ((13 / 25 * h - 3 / 10 + root) / h)^2)
end

"""
How a segment of height `h` and relative density `s` comes to rest according to Book II: `:upright`; `:tilted`, with
its base clear of the surface; or `:dipped`, tilted with its base partly submerged (Props. 2, 4, 8, and 10).
"""
function position_of_rest(h, s)
    s >= upright_threshold(h) && return :upright
    h < 15 / 8 && return :tilted
    lower, upper = touching_densities(h)

    return lower < s < upper ? :dipped : :tilted
end

"""Whether the base is clear of the surface at the angle `θ`, from √h ≥ √k + (1/2) cot θ (Heath, p. 274)."""
base_is_clear(h, s, θ) = sqrt(h) >= sqrt(immersed_axis(h, s)) + cot(θ) / 2

"""
How far the vertical through the center of gravity of the immersed part lies from the vertical through that of the
whole solid, on the side away from the vertex: x′ - x = cos θ ((cot²θ + 2)/4 - (2/3)(h - k)) (Heath, p. 266). The
solid turns back toward the upright when this is positive.
"""
righting_lever(h, s, θ) = cos(θ) * ((cot(θ)^2 + 2) / 4 - 2 / 3 * (h - immersed_axis(h, s)))

"""
The points of the section through the axis, lettered as in Heath's figures for Props. 2 and 4 (pp. 265, 268), for a
segment whose axis makes the angle `θ` with the surface. Each is (x, y), with x along the axis from the vertex and y
across it, toward the end B′ of the base that the tilt raises.

A is the vertex and N the middle of the base BB′. The surface cuts the section in QQ′, with middle V, and P is the point
where the tangent is parallel to QQ′, so PV is the axis of the immersed part. C, F, and H are the centers of gravity of
the whole solid, of the immersed part, and of the part above the surface. Each of the first two is two-thirds of the
way along its axis from the vertex (The Method, Prop. 5), and C divides FH in the ratio of the two parts.
"""
function section_points(h, s, θ)
    k = immersed_axis(h, s)
    P = (cot(θ)^2 / 4, -cot(θ) / 2)
    V = P .+ (k, 0.0)
    half_chord = sqrt(k) / sin(θ) .* (cos(θ), -sin(θ))

    C = (2h / 3, 0.0)
    F = P .+ (2k / 3, 0.0)
    H = (C .- s .* F) ./ (1 - s)

    return (; A = (0.0, 0.0), N = (h, 0.0), B = (h, -sqrt(h)), B′ = (h, sqrt(h)), P, V, Q = V .+ half_chord,
            Q′ = V .- half_chord, C, F, H)
end

#####
##### A direct model, for checking
#####

# The same solid without Archimedes' geometry: its volume below a plane, by quadrature. The axis is inclined at the
# angle φ = 90° - θ to the vertical, so that a point (x, y) of the section is at the height x cos φ + y sin φ above the
# vertex, and the surface is at the height c. This also covers the positions in which the surface cuts the base.

"""The height of the point (x, y) of the section above the vertex when the axis is at `φ` to the vertical."""
height((x, y), φ) = x * cos(φ) + y * sin(φ)

"""How far the point (x, y) is to the right of the vertex, on a page where the axis leans to the left."""
across((x, y), φ) = -x * sin(φ) + y * cos(φ)

"""The outline of the section of a segment of height `h`: the parabola from B through the vertex to B′."""
outline(h; n = 240) = [(y^2, y) for y in range(-sqrt(h), sqrt(h); length = n + 1)]

"""
The part of the polygon `points` that is no higher than `c` when the axis is at `φ` to the vertical: the section of the
immersed part, whether or not the surface cuts the base.
"""
function below_surface(points, φ, c)
    clipped = empty(points)

    for (from, to) in zip(points, circshift(points, -1))
        a, b = height(from, φ) - c, height(to, φ) - c
        a <= 0 && push!(clipped, from)
        a * b < 0 && push!(clipped, from .+ (a / (a - b)) .* (to .- from))    # where the edge crosses the surface
    end

    return clipped
end

"""
The area of the part of the circular cross-section of radius √x on which y ≤ `Y`, and the integral of y over it.
"""
function slice(x, Y)
    r = sqrt(x)
    Y <= -r && return (0.0, 0.0)
    Y = min(Y, r)
    root = sqrt(max(x - Y^2, 0.0))

    return (Y * root + x * asin(Y / r) + π * x / 2, -2 / 3 * root^3)
end

"""
The fraction of the solid below the surface at height `c`, and the center of gravity of that part, for an inclination
`φ` < 90°. The cross-sections that are wholly immersed are integrated exactly, and those that the surface cuts by the
midpoint rule over `n` of them.
"""
function immersed_part(h, φ, c; n = 2000)
    # A cross-section at x reaches from the height x cos φ - √x sin φ to x cos φ + √x sin φ. With r = √x these are
    # quadratics in r, and their roots at the height c bound the cross-sections that the surface cuts.
    discriminant = sin(φ)^2 + 4c * cos(φ)
    discriminant <= 0 && return (fraction = 0.0, center = (0.0, 0.0))

    root = sqrt(discriminant)
    last_cut = min(((sin(φ) + root) / 2cos(φ))^2, h)
    first_cut = min(c >= 0 ? ((root - sin(φ)) / 2cos(φ))^2 : ((sin(φ) - root) / 2cos(φ))^2, h)
    whole = c >= 0 ? first_cut : 0.0          # the cross-sections up to here are wholly immersed

    volume, moment_x, moment_y = π * whole^2 / 2, π * whole^3 / 3, 0.0
    step = (last_cut - first_cut) / n

    for i in (step > 0 ? (1:n) : (1:0))       # upright, the surface cuts none of them
        x = first_cut + (i - 0.5) * step
        area, moment = slice(x, (c - x * cos(φ)) / sin(φ))
        volume += area * step
        moment_x += x * area * step
        moment_y += moment * step
    end

    return (fraction = volume / (π * h^2 / 2), center = (moment_x / volume, moment_y / volume))
end

"""The height of the surface at which the fraction `s` of the solid is immersed, by bisection."""
function waterline(h, s, φ)
    low, high = -(h + sqrt(h)), h + sqrt(h)

    for _ in 1:60
        middle = (low + high) / 2
        immersed_part(h, φ, middle).fraction < s ? (low = middle) : (high = middle)
    end

    return (low + high) / 2
end

"""
The height of the center of gravity of the solid above that of its immersed part, at the inclination `φ`. A position
of rest is stable where this is least.
"""
function potential(h, s, φ)
    center = immersed_part(h, φ, waterline(h, s, φ)).center
    return height((2h / 3, 0.0) .- center, φ)
end

"""
The stable position of rest nearest the upright: the inclination φ of the axis to the vertical, the height c of the
surface, and whether the solid is `:upright`, `:tilted` with its base clear, or `:dipped`.

A tall segment of middling density goes on tipping past the horizontal, which this model does not follow. It is then
reported at the last inclination tried, with `settled = false`.
"""
function resting_position(h, s; step = deg2rad(0.25), tolerance = 1e-7)
    grid = 0:step:deg2rad(89.75)
    energy = [potential(h, s, φ) for φ in grid]
    first_minimum = findfirst(i -> energy[i] <= energy[i + 1] && (i == 1 || energy[i] <= energy[i - 1]),
                              1:length(grid) - 1)

    dips(φ, c) = c > height((h, -sqrt(h)), φ) + 1e-6      # the surface is above the lowest point of the base

    if isnothing(first_minimum)
        φ = last(grid)
        c = waterline(h, s, φ)
        return (; φ, c, position = dips(φ, c) ? :dipped : :tilted, settled = false)
    end

    # Golden-section search for the minimum.
    low, high = grid[max(first_minimum - 1, 1)], grid[first_minimum + 1]
    ratio = (sqrt(5) - 1) / 2
    while high - low > tolerance
        a, b = high - ratio * (high - low), low + ratio * (high - low)
        potential(h, s, a) < potential(h, s, b) ? (high = b) : (low = a)
    end

    φ = (low + high) / 2
    φ < 10 * tolerance && return (φ = 0.0, c = waterline(h, s, 0.0), position = :upright, settled = true)
    c = waterline(h, s, φ)

    return (; φ, c, position = dips(φ, c) ? :dipped : :tilted, settled = true)
end
