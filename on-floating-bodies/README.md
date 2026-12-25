# *On Floating Bodies*

Two figures for the Wikipedia article [*On Floating Bodies*](https://en.wikipedia.org/wiki/On_Floating_Bodies), on the
floating paraboloid of Book II of Archimedes' treatise: a diagram of the solid at a tilt, with its centers of gravity
and the two forces Archimedes compares, and a chart of how the solid comes to rest for each height and density.

- `floating_paraboloid.jl`: the diagram, drawn with CairoMakie in pixel coordinates.
- `stability_regions.jl`: the chart.
- `paraboloid.jl`: Archimedes' results in the modern form that Heath gives them, and a direct numerical model of the
  floating solid.
- `verify.jl`: checks of the first against the second, and against the numbers in the article.
- `plotting.jl`: the colors, the LaTeX typeface, the theme of the axes, the drawing of the floating solid that both
  figures use, and the function that saves a figure.
- `fonts/`: Latin Modern Roman 8, from CTAN (`fonts/lm`), under the GUST Font License.

```sh
julia --project floating_paraboloid.jl
julia --project stability_regions.jl
julia --project verify.jl
```

Outputs go to `output/`, which git ignores, unless `OUTPUT_DIRECTORY` names another directory.

## Notes

- **The solid:** a segment of a paraboloid of revolution, cut off by a plane perpendicular to its axis, floating with
  its base upward. $h$ is its height, $p$ the parameter of the generating parabola, so that the parabola is
  $y^2 = px$ (Heath 1897, pp. 264, 266), and $s$ the ratio of its density to the fluid's. The code takes $p = 1$.
- **The diagram:** $h = p$, $s = 0.35$, and the axis 18° from the vertical. By Proposition 4 this solid rests upright,
  since $s \ge (h - \tfrac{3}{4}p)^2/h^2 = 1/16$, so in the position drawn it is turning back. The surface does not
  cut the base, as Archimedes requires.
- **The letters** are those of Heath's figures for Propositions 2 and 4 (1897, pp. 265, 268): $A$ the vertex, $N$ the
  middle of the base $BB'$, $QQ'$ the surface of the fluid, $P$ the point where the tangent is parallel to it, and $V$
  the middle of $QQ'$, so that $PV$ is the axis of the immersed part. $C$, $F$, and $H$ are the centers of gravity of
  the whole solid, of the immersed part, and of the part above the surface.
- **The forces:** the blue arrow is the upward push on the immersed part, through $F$, and the orange arrow the weight
  of the part above the surface, through $H$. This is how Archimedes divides the forces (Heath 1897, p. 265). The two
  are equal, each the fraction $1 - s$ of the weight of the solid, so the arrows have the same length. They are drawn
  coming from outside the solid and stopping short of their dots, which keeps the space between $F$ and $H$ clear for
  $C$. The curved arrow shows which way the pair turns the solid.
- **The chart:** blue where the solid rests upright, light orange where it rests tilted with its base clear of the
  surface, and darker orange where it rests tilted with its base partly submerged. The heavy curve is
  $s = (h - \tfrac{3}{4}p)^2/h^2$ (Propositions 2 and 4; Heath 1897, pp. 266, 270). The two thin curves are the
  densities at which the rim of the base just touches the surface, $s = k^2/h^2$ with
  $k = \tfrac{13}{25}h - \tfrac{3}{10}p \pm \tfrac{3}{25}\sqrt{h(16h - 30p)}$ (Proposition 10; Heath 1897, eq. (6),
  p. 300). They begin together at $h = \tfrac{15}{8}p$. The dashed lines mark $h = \tfrac{3}{4}p$ and
  $h = \tfrac{15}{8}p$.
- **The small drawings** in the chart are computed, not sketched. Each is the position of rest that the numerical
  model finds for the height and density at the point where the drawing is centered: $(h/p, s) = (1.3, 0.68)$, upright;
  $(1.56, 0.17)$, tilted 33.7° from the vertical; and $(3, 0.27)$, tilted 60.7° with the base partly submerged. They
  are drawn to the same size whatever the height.
- **What the chart leaves out:** the solid floating with its base downward (Propositions 3, 5, 7, and 9), and whatever
  lies beyond Book II. Where Archimedes says only that the solid rests "with its base more submerged", the model finds
  that a tall solid of middling density goes on tipping past the horizontal. The chart shows the position nearest the
  upright.
- **Checks:** `verify.jl` integrates the solid directly, without Archimedes' geometry. It confirms the volume and
  center of gravity of the immersed part, the lever between the two forces (Heath 1897, p. 266), the density above
  which the solid rests upright, the tilted angle of Proposition 8, the two densities and angles of Proposition 10,
  and the region of the chart at 55 points across it.
- **Text:** Latin Modern, to match the article's formulas, drawn as outlines because Wikimedia's SVG renderer doesn't
  have the font. Neither figure has words, so a caption in any language can name the letters, the arrows, and the
  regions.

## References

Dijksterhuis, E. J. (1987). *Archimedes*. Princeton University Press. Chapter XIV derives the results of Book II
analytically; the table on p. 397 lists the cases of Proposition 10 by how many points of the base's rim meet the
surface. [doi:10.1515/9781400858613](https://doi.org/10.1515/9781400858613)

Heath, T. L. (1897). *The Works of Archimedes*. Cambridge University Press. *On Floating Bodies*, Book II, is on
pp. 263–300, with Heath's modern equivalents of the propositions on pp. 266, 270, 274–275, 280, and 298–300.
[archive.org/details/worksofarchimede00arch](https://archive.org/details/worksofarchimede00arch)

Heath, T. L. (1912). *The Method of Archimedes, Recently Discovered by Heiberg*. Cambridge University Press.
Proposition 5 (pp. 25–26) places the center of gravity of a segment of a paraboloid two-thirds of the way along its
axis from the vertex.
[archive.org/details/methodofarchimed00arch](https://archive.org/details/methodofarchimed00arch)
