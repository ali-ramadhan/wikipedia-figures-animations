# Checks of paraboloid.jl: Archimedes' results, as Heath states them, against a direct numerical model of the floating
# solid, and against the numbers in the Wikipedia article. Prints each check and stops at the first failure.
#
#     julia --project verify.jl

include("paraboloid.jl")

using Printf

function check(description, passed)
    println(passed ? "  pass  " : "  FAIL  ", description)
    passed || error("check failed: $description")
    return nothing
end

# Heights, relative densities, and angles between the axis and the surface at which the base is clear of the surface.
cases = [(h, s, θ) for h in (0.6, 1.0, 1.5, 2.5, 3.5) for s in (0.1, 0.3, 0.6) for θ in deg2rad.((50, 65, 80))
         if base_is_clear(h, s, θ)]

#####
##### The geometry Archimedes assumes
#####

println("The immersed part, for $(length(cases)) tilted positions with the base clear of the surface")

function immersed_at(h, s, θ)
    φ = π / 2 - θ
    points = section_points(h, s, θ)
    return points, φ, immersed_part(h, φ, height(points.V, φ))
end

check("its volume is to the whole as k² to h² (On Conoids and Spheroids, Prop. 24)",
      all(isapprox(immersed_at(case...)[3].fraction, case[2]; atol = 1e-5) for case in cases))

check("its center of gravity is two-thirds of the way along its axis PV (The Method, Prop. 5)",
      all(cases) do case
          points, _, part = immersed_at(case...)
          isapprox(collect(part.center), collect(points.F); atol = 1e-4)
      end)

check("the center of gravity of the whole solid is two-thirds of the way along its axis",
      all(isapprox(collect(immersed_part(h, 0.0, 2h).center), [2h / 3, 0.0]; atol = 1e-6) for h in (0.6, 1.5, 3.5)))

check("Q and Q′ are on the parabola and level with V",
      all(cases) do (h, s, θ)
          points = section_points(h, s, θ)
          φ = π / 2 - θ
          all(isapprox(point[2]^2, point[1]; atol = 1e-12) &&
              isapprox(height(point, φ), height(points.V, φ); atol = 1e-12) for point in (points.Q, points.Q′))
      end)

check("the tangent at P is level: P is the lowest point of the section",
      all(cases) do (h, s, θ)
          φ = π / 2 - θ
          P = section_points(h, s, θ).P
          all(height((y^2, y), φ) >= height(P, φ) - 1e-12 for y in range(-sqrt(h), sqrt(h); length = 2001))
      end)

check("the verticals through F and C are x′ - x apart (Heath, p. 266)",
      all(cases) do (h, s, θ)
          points = section_points(h, s, θ)
          φ = π / 2 - θ
          isapprox(across(points.C, φ) - across(points.F, φ), righting_lever(h, s, θ); atol = 1e-12)
      end)

check("the base touches the surface exactly when √h = √k + (1/2) cot θ (Heath, p. 274)",
      all((0.6, 1.0, 1.5, 2.5, 3.5)) do h
          s = 0.3
          θ = acot(2 * (sqrt(h) - sqrt(immersed_axis(h, s))))
          points = section_points(h, s, θ)
          isapprox(collect(points.Q), collect(points.B); atol = 1e-12)
      end)

#####
##### The positions of rest
#####

println("\nPositions of rest, from the least height of the center of gravity above that of the immersed part")

check("a segment with h ≤ 3/4 rests upright at every density (Props. 2 and 3)",
      all(resting_position(h, s).position == :upright for h in (0.3, 0.6, 0.74) for s in (0.02, 0.2, 0.5, 0.9)))

"""The relative density below which the model's segment no longer rests upright, by bisection."""
function upright_threshold_of_model(h)
    low, high = 0.0, 1.0
    for _ in 1:40
        s = (low + high) / 2
        potential(h, s, deg2rad(1)) > potential(h, s, 0.0) ? (high = s) : (low = s)
    end
    return (low + high) / 2
end

check("a taller one rests upright only when s ≥ (h - 3/4)²/h² (Prop. 4)",
      all(isapprox(upright_threshold_of_model(h), upright_threshold(h); atol = 2e-4) for h in (1.0, 1.5, 2.5, 3.5)))

tilted = [(1.0, 0.03), (1.5, 0.05), (1.5, 0.2), (1.8, 0.1), (1.8, 0.3)]
check("below that it rests at the angle of Prop. 8, with its base clear, for h < 15/8",
      all(tilted) do (h, s)
          rest = resting_position(h, s)
          rest.position == :tilted && isapprox(π / 2 - rest.φ, resting_angle(h, s); atol = 1e-4)
      end)

check("at the two densities of Prop. 10 the rim of the base rests on the surface",
      all((2.0, 2.5, 3.5)) do h
          all(touching_densities(h)) do s
              rest = resting_position(h, s)
              abs(rest.c - height((h, -sqrt(h)), rest.φ)) < 1e-3
          end
      end)

check("and the axis is then at the angles U and T₁: 5 cot θ = 4√h ∓ √(16h - 30) (Heath, eq. (5), p. 299)",
      all((2.0, 2.5, 3.5)) do h
          lower, upper = touching_densities(h)
          isapprox(5 * cot(π / 2 - resting_position(h, upper).φ), 4 * sqrt(h) - sqrt(16h - 30); atol = 2e-3) &&
          isapprox(5 * cot(π / 2 - resting_position(h, lower).φ), 4 * sqrt(h) + sqrt(16h - 30); atol = 2e-3)
      end)

heights = (0.5, 1.0, 1.5, 1.8, 2.2, 3.0, 3.8)
densities = (0.004, 0.02, 0.05, 0.15, 0.3, 0.5, 0.7, 0.9)
near_boundary(h, s) = abs(s - upright_threshold(h)) < 0.01 ||
                      (h >= 15 / 8 && any(abs(s - density) < 0.004 for density in touching_densities(h)))
grid = [(h, s) for h in heights for s in densities if !near_boundary(h, s)]

check("the model agrees with Book II at $(length(grid)) points across the chart",
      all(resting_position(h, s).position == position_of_rest(h, s) for (h, s) in grid))

check("the only ones that tip past the horizontal are ones that Book II has dipping",
      all(position_of_rest(h, s) == :dipped for (h, s) in grid if !resting_position(h, s).settled))

for position in (:upright, :tilted, :dipped)
    @printf("          %-8s at %d of them\n", position, count(==(position), position_of_rest(h, s) for (h, s) in grid))
end

check("at h = 3, lowering the density runs through Prop. 10's cases: upright, clear, dipped, clear",
      [resting_position(3.0, s).position for s in (0.6, 0.53, 0.3, 0.01)] == [:upright, :tilted, :dipped, :tilted])

check("and the last of those is nearer the horizontal than the second",
      resting_position(3.0, 0.01).φ > resting_position(3.0, 0.53).φ)

#####
##### Numbers in the article
#####

println("\nNumbers in the Wikipedia article")

check("a segment as tall as its parameter rests upright from s = 1/16, and one half as tall again from 1/4",
      upright_threshold(1.0) ≈ 1 / 16 && upright_threshold(1.5) ≈ 1 / 4)

check("the two curves of Prop. 10 start together at h = 15/8, where k = 0.36h",
      all(isapprox(density, 0.36^2; atol = 1e-12) for density in touching_densities(15 / 8)))

println("\nAll checks passed.")
