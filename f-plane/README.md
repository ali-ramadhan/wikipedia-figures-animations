# *f*-plane

The lead diagram for the Wikipedia article [*f*-plane](https://en.wikipedia.org/wiki/F-plane): a plane tangent to a
rotating sphere at latitude $\varphi_0$, with its local axes and the rotation vector $\boldsymbol{\Omega}$ resolved
into a vertical component $\Omega \sin \varphi_0$ and a northward component $\Omega \cos \varphi_0$.

- `tangent_plane.jl`: the diagram, drawn with CairoMakie in pixel coordinates.
- `plotting.jl`: the colors, the LaTeX typeface, and the function that saves the figure.
- `fonts/`: Latin Modern Roman 8, from CTAN (`fonts/lm`), under the GUST Font License.

```sh
julia --project tangent_plane.jl
```

Outputs go to `output/`, which git ignores, unless `OUTPUT_DIRECTORY` names another directory.

## Notes

- **View:** an orthographic projection from latitude 14°, with the plane tangent at latitude 40°, 55° west of the
  meridian that faces the viewer. That keeps $x$, $y$, and $z$ well apart on the page.
- **Text:** Latin Modern, to match the article's formulas, drawn as outlines because Wikimedia's SVG renderer doesn't
  have the font. The diagram has no words, so a caption in any language can name the arrows.
- **Shading:** CairoMakie has no radial gradient, so the sphere is a stack of 32 discs and the SVG has no embedded
  image.
- **Labels:** Makie sets a LaTeX string 0.29 of the font size above its baseline, and `label!` corrects for this.

## Reference

Vallis, G. K. (2017). *Atmospheric and Oceanic Fluid Dynamics: Fundamentals and Large-Scale Circulation*, 2nd ed.
Cambridge University Press. Fig. 2.4a shows the same decomposition of $\boldsymbol{\Omega}$ in a meridional section.
[doi:10.1017/9781107588417](https://doi.org/10.1017/9781107588417)
