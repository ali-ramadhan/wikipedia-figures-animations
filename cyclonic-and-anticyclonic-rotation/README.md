# Cyclonic and anticyclonic rotation

A diagram for the Wikipedia article
[Cyclonic and anticyclonic rotation](https://en.wikipedia.org/wiki/Cyclonic_and_anticyclonic_rotation): the Earth
seen from above each pole, with the sense of its rotation there and, in each hemisphere, a vortex that turns the same
way (cyclonic) and one that turns the opposite way (anticyclonic).

- `polar_views.jl`: the diagram, drawn with CairoMakie in pixel coordinates.
- `plotting.jl`: the colors, the LaTeX typeface, and the function that saves the figure.
- `data/`: Natural Earth's land polygons at 1:110 million, `ne_110m_land.geojson` from version 5.1.2 of
  [natural-earth-vector](https://github.com/nvkelso/natural-earth-vector), unchanged. Natural Earth is in the public
  domain.
- `fonts/`: Latin Modern Roman 8, from CTAN (`fonts/lm`), under the GUST Font License.

```sh
julia --project polar_views.jl
```

Outputs go to `output/`, which git ignores, unless `OUTPUT_DIRECTORY` names another directory.

## Notes

- **Views:** two orthographic projections, from above the North Pole and from above the South Pole, each showing one
  hemisphere with the equator at its edge. Both have 90°E on the right, so the Greenwich meridian runs down the page
  from the North Pole and up the page from the South Pole, as on most polar maps. The circles are the parallels at 30°
  and 60°.
- **Rotation:** the Earth turns toward the east, which is counterclockwise for a viewer above the North Pole and
  clockwise for a viewer above the South Pole. The black arrows around each pole show this. It is the sense of the
  local vertical component of $\boldsymbol{\Omega}$, and so the sign of $f = 2\Omega\sin\varphi$, which the label under
  each globe gives (Gill 1982, pp. 204–205).
- **Vortices:** each is a circle of radius 19° of arc centered at latitude 45°, at 90°W for the cyclonic one and 90°E
  for the anticyclonic one, so they sit left and right of the pole in both views. They are schematic and far larger
  than weather systems. A circle on the sphere is narrower along the meridian in these projections, which is why the
  arrows make ellipses.
- **Colors:** as in the $f$-plane figure, where blue is the vertical component $\Omega\sin\varphi_0$. Here blue turns
  with that component and orange against it.
- **Land:** each polygon is cut at the equator, and the cut follows the equator in steps of 2° so that it lies on the
  edge of the globe. The file has no geometry but polygons, and one of them has a hole, the Caspian Sea, so the script
  reads it with three regular expressions and needs no GeoJSON package.
- **Text:** Latin Modern, to match the article's formulas, drawn as outlines because Wikimedia's SVG renderer doesn't
  have the font. The diagram has no words, so a caption in any language can name the arrows.
- **Shading:** CairoMakie has no radial gradient, so each ocean is a stack of 32 discs and the SVG has no embedded
  image.

## References

Gill, A. E. (1982). *Atmosphere–Ocean Dynamics*. Academic Press. Section 7.4 defines the Coriolis parameter and the
terms cyclonic and anticyclonic. [doi:10.1016/S0074-6142(08)X6002-4](https://doi.org/10.1016/S0074-6142(08)X6002-4)

Wallace, J. M. & Hobbs, P. V. (2006). *Atmospheric Science: An Introductory Survey*, 2nd ed. Academic Press. Fig. 1.14
shows the circulation around highs and lows from above each pole.
[doi:10.1016/C2009-0-00034-8](https://doi.org/10.1016/C2009-0-00034-8)
