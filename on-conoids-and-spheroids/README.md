# *On Conoids and Spheroids*

Figures for the Wikipedia article
[*On Conoids and Spheroids*](https://en.wikipedia.org/wiki/On_Conoids_and_Spheroids): the four solids of Archimedes'
treatise, each with the conic that sweeps it out, in two versions; the two stacks of slabs between which he traps a
segment; and the ratio of each segment to its cone.

- `four_solids.jl`: the four solids in a row.
- `cones_and_solids.jl`: the same solids under three cones, each sliced by a plane, which show where each conic comes
  from.
- `stacks.jl`: a segment of a right-angled conoid with its inner stack of slabs, and the outer stack beside it.
- `ratios.jl`: four segments, each with the cone on the same base and axis, and the ratio of the segment to that cone.
- `solids.jl`: the conics and the four solids, as the figures draw them.
- `cones.jl`: a cone cut by a plane at right angles to one side.
- `plotting.jl`: the colors, the strokes, the pieces that the drawings are made of, and the function that saves a
  figure.
- `fonts/`: Latin Modern Roman 8, from CTAN (`fonts/lm`), under the GUST Font License.

```sh
julia --project four_solids.jl
julia --project cones_and_solids.jl
julia --project stacks.jl
julia --project ratios.jl
```

All are drawn with CairoMakie in pixel coordinates. Outputs go to `output/`, which git ignores, unless
`OUTPUT_DIRECTORY` names another directory.

## Notes

- **The solids**, from left to right, by the names Archimedes gives them in the letter that opens the treatise (Heath
  1897, pp. 99–102): the right-angled conoid, which is a paraboloid of revolution; the obtuse-angled conoid, which is
  one sheet of a hyperboloid of two sheets; the oblong spheroid, which is prolate; and the flat spheroid, which is
  oblate. A conoid goes on without end, so each is drawn as the segment that a plane at right angles to its axis cuts
  off, standing on its base with its vertex at the top.
- **For every solid** the heavy line is the conic that sweeps it out, the dashed line is the axis it turns about, and
  the curved arrow shows the turning. The thin ellipses are circles of the solid, the base of a conoid or the equator
  of a spheroid, with the far half dashed.
- **The obtuse-angled conoid:** the blue lines are the asymptotes of the hyperbola, and the blue tint is the cone they
  sweep out, which Archimedes calls the cone enveloping the conoid. The blue dot is the vertex of that cone and the
  black dot the vertex of the conoid. The orange line between them is his line adjacent to the axis (Heath 1897,
  p. 101).
- **The spheroids** are swept out by one ellipse. For the flat spheroid it is laid on its side, so that all four axes
  of revolution are upright.
- **The solids are a schematic, not one projection:** each conic lies in the plane of the page and doubles as the
  outline of its solid, which is how the solid looks from the side. The circles are drawn as ellipses 0.27 times as
  tall as they are wide, as if seen from a little above, so that they read as circles. In a single oblique view with
  that foreshortening the outlines would sit a little outside the conics: by less than 5 px for the conoids and the
  oblong spheroid, and by 8 to 9 px at the top and bottom of the flat spheroid, which is about 190 px tall.
- **No words:** none of the figures has words, so a caption in any language can name the solids and the colors. Only
  `ratios.jl` has text at all: numerals and the letters *h* and *a*, in Latin Modern to match the article's formulas,
  drawn as outlines because Wikimedia's SVG renderer doesn't have the font.

### `cones_and_solids.jl`

- **The cones** follow the older theory of conics, which is where Archimedes' names come from. Each conic was cut from
  its own kind of right circular cone by a plane at right angles to one side: a parabola from a cone with a right angle
  at its vertex, a hyperbola from one with an obtuse angle, and an ellipse from one with an acute angle (Dijksterhuis
  1987, p. 57). Archimedes still calls the curves sections of a right-angled, an obtuse-angled, and an acute-angled
  cone (Heath 1897, p. clxvii). The cones here have angles of 90°, 105°, and 75°.
- **What a cone shows:** the cone is whole and tinted, and the plane is a gray sheet that passes through it. The
  section, where the plane is inside the cone, is darker. The conic is the heavy line around it, dashed where the cone
  hides it, and the dashed line along the sheet is the axis of the conic. A square or an arc at the vertex marks the
  angle of the cone, and a small square where the conic begins marks the right angle between the plane and the side it
  meets. An arrow joins each cone to its solid.
- **The cones are one oblique projection:** what is in the plane of the page is drawn true, and depth is drawn
  straight up the page at half its length. The base of a cone is then an ellipse half as tall as it is wide, a
  higher point of view than for the solids, whose circles are at 0.27. Each cone is also turned 10° about its axis,
  so that the side the plane is at right angles to is 10° behind the plane of the page.
- **Both choices open the plane toward the viewer.** Its face is drawn at 0.48 of its true area for the parabola,
  0.44 for the hyperbola, and 0.50 for the ellipse. Side-on, with depth at 0.27, that would be 0.19, 0.16, and 0.21,
  and the conics would be squashed almost to lines.
- **The sheet** is a rectangle in the cutting plane. It starts 26 px before the cone and ends at the base, or 26 px
  beyond a conic that closes, and it is 12 px wider than the conic on either side.
- **The marked angles are drawn close to true, not true.** The outline of a cone is the two sides that touch the
  ellipse of its base. They are 30°, 41°, and 23° of bearing behind its left and right, so the outlines meet at 98.2°,
  119.6°, and 79.4° where the cones have 90°, 105°, and 75°. The side that the plane is at right angles to is in front
  of the outline, and the right angle is drawn as 89.3°, 90.7°, and 88.1°.
- **Each conic below is the section above, at another scale.** A plane at right angles to a side of a cone whose
  sides make the angle γ with its axis cuts a conic of eccentricity tan γ. So the angles of the cones fix the shapes
  below: the asymptotes of the hyperbola meet at 79.8°, and the half-axes of the ellipse are 150 and 96.2 px. The
  conics below are 0.49 times the size of the section for the parabola, 0.97 for the hyperbola, and 1.87 for the
  ellipse.
- **The arrows that show the turning** are below the solids here, to leave room above for the arrows from the cones.

### `four_solids.jl`

- **The hyperbola is not matched to a cone.** Its asymptotes meet at 47.5°, which makes a taller conoid. In the older
  theory that hyperbola would come from a cone of 95.1°, barely obtuse. Heath remarks that a conoid like this one looks
  more like an acute-angled cone than an obtuse-angled one (1897, p. clxix).
- **The line adjacent to the axis** is half as long as the enveloping cone is tall, which leaves the base of the conoid
  clearly inside the base of the cone: their radii are 114 and 132 px. The ellipse has half-axes of 150 and 92 px.

### `stacks.jl`

- **The segment** is of a right-angled conoid, a paraboloid of revolution, cut off by a plane at right angles to its
  axis and standing on its base. It is 360 px tall and 150 px in radius at the base. Its axis is divided into eight
  equal parts, the number Archimedes takes (Dijksterhuis 1987, p. 246), and a plane parallel to the base goes
  through each point of division (Props. 19 to 22; Heath 1897, pp. 129–133).
- **Left, the inner stack:** under each plane of division hangs a slab, a cylinder that reaches down to the next
  plane. It has the radius of the conoid at its top, so it stays inside. There are seven. The heavy curve is the
  parabola that sweeps out the conoid, and the gray inside it is the segment.
- **Right, the outer stack:** on each plane of division, and on the base, stands a slab that reaches up to the next
  plane. It has the radius of the conoid at its bottom, so it sticks out. There are eight. The heavy curve is the
  conoid inside the stack.
- **The colors make the argument.** The seven blue slabs are the same in both stacks, one step higher on the right,
  because a slab that hangs under a plane and a slab that stands on it have the same radius. So the outer stack is
  larger than the inner by its bottom slab alone, the orange one. That slab is as wide as the cylinder on the same base
  and axis as the segment, which is the faint outline.
- **In numbers:** counting from the vertex, slab k of the outer stack has the radius √(k/8) of the base, and slab k of
  the inner stack √((k − 1)/8). The inner stack is 28/64 of the cylinder, the outer stack 36/64, and the orange slab
  8/64. The segment is half of it.
- **The slabs are drawn like the solids:** their sides are in the plane of the page, and their circles are ellipses
  0.27 times as tall as they are wide. `SLABS` sets the number of parts.

### `ratios.jl`

- **Each panel** is a segment cut off by a plane at right angles to the axis, with the cone on the same base and axis
  inside it in orange. Under it is the ratio of the segment to that cone, with the segment's term in ink and the
  cone's in orange.
- **The four theorems**, from left to right: a segment of a right-angled conoid is to its cone as 3 to 2 (Props. 21
  and 22; Heath 1897, pp. 131–133). A segment of an obtuse-angled conoid is to its cone as h + 3a to h + 2a (Props. 25
  and 26; pp. 136–140). Half a spheroid is to its cone as 2 to 1, and a smaller segment of a spheroid as 3a − h to
  2a − h (Props. 27 to 30; pp. 141–146).
- **The letters:** h is the axis of the segment. For the obtuse-angled conoid a is the line adjacent to the axis, from
  the vertex of the segment up to the point where the asymptotes meet, the blue dot. For the spheroid a is half the
  diameter through the vertex of the segment, from that vertex down to the center, the gray dot. The letters are not a
  source's: Heath writes AD and CA (pp. 136, 141), and Dijksterhuis y₀ and a (1987, pp. 251, 258).
- **The segments drawn:** the obtuse-angled conoid has h = 2a, so its ratio is 5 to 4, and its asymptotes meet at
  47.5°, as in `four_solids.jl`. The spheroid has half-axes of 150 px along its axis and 110 px across, and the smaller
  segment has h = 2a/3, so its ratio is 7 to 4. The faint outline is the rest of the spheroid.
- **The solids are drawn as in the other figures:** each conic lies in the plane of the page, and the circles are
  ellipses 0.27 times as tall as they are wide.

## References

Dijksterhuis, E. J. (1987). *Archimedes*. Princeton University Press. The older way of cutting each conic from its own
kind of cone is on p. 57, the eight parts that Archimedes takes for the paraboloid on p. 246, and the ratios for the
hyperboloid and the spheroid in modern notation on pp. 251 and 258. [doi:10.1515/9781400858613](https://doi.org/10.1515/9781400858613)

Heath, T. L. (1897). *The Works of Archimedes*. Cambridge University Press. The letter to Dositheus that opens *On
Conoids and Spheroids* is on pp. 99–104, with the definitions of the four solids, of the cone enveloping the conoid,
and of the line adjacent to the axis on pp. 99–102. Propositions 19 to 22, on the two stacks and the volume of a
segment of a paraboloid, are on pp. 129–133, Propositions 25 and 26 on pp. 136–140, and Propositions 27 to 30 on
pp. 141–146. Heath discusses the names of the conics and of the solids on pp. clxvii–clxx.
[archive.org/details/worksofarchimede00arch](https://archive.org/details/worksofarchimede00arch)
