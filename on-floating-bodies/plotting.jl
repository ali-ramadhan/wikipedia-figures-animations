# The colors, the typeface, the theme of the axes, and the pieces that both figures draw. Adapted from `beta-plane` and
# `f-plane`.

using CairoMakie
using CairoMakie.Makie.LaTeXStrings: LaTeXString

#####
##### Colors
#####

const INK = colorant"#0b0b0b"
const MUTED = colorant"#52514e"           # tick labels and construction lines
const FAINT = colorant"#c3c2b7"           # the lines that mark h = 3p/4 and 15p/8
const PAPER = colorant"#ffffff"

const BLUE = colorant"#2a78d6"            # the fluid, and the upward push on the immersed part
const ORANGE = colorant"#eb6834"          # the weight of the part above the surface, and the tilted positions
const SOLID = colorant"#efeee9"           # the solid, where it is above the surface

#####
##### Text
#####

const LATIN_MODERN = joinpath(@__DIR__, "fonts")
const NEW_COMPUTER_MODERN = joinpath(pkgdir(CairoMakie.Makie.MathTeXEngine), "assets", "fonts", "NewComputerModern")

"""
Set LaTeX strings in Latin Modern at its 8-point design size, which is wider and sturdier than the 10-point New
Computer Modern that Makie bundles. Symbols such as the prime still come from New Computer Modern Math.
"""
function use_latin_modern!()
    CairoMakie.Makie.MathTeXEngine.set_texfont_family!(
        regular = joinpath(LATIN_MODERN, "lmroman8-regular.otf"),
        italic = joinpath(LATIN_MODERN, "lmroman8-italic.otf"),
        bold = joinpath(NEW_COMPUTER_MODERN, "NewCM10-Bold.otf"),
        bolditalic = joinpath(NEW_COMPUTER_MODERN, "NewCM10-BoldItalic.otf"),
        math = joinpath(NEW_COMPUTER_MODERN, "NewCMMath-Regular.otf"))

    return nothing
end

#####
##### Theme
#####

# Plain text, such as the tick labels, in the same Latin Modern as the LaTeX strings. Axes with only a left and a bottom
# spine and no grid.
const ARTICLE_THEME = Theme(
    fonts = (; regular = joinpath(LATIN_MODERN, "lmroman8-regular.otf"),
             italic = joinpath(LATIN_MODERN, "lmroman8-italic.otf")),
    backgroundcolor = PAPER,
    Axis = (; xgridvisible = false, ygridvisible = false, topspinevisible = false, rightspinevisible = false,
            xticklabelcolor = MUTED, yticklabelcolor = MUTED, xlabelcolor = INK, ylabelcolor = INK),
)

#####
##### The floating solid
#####

"""
Draw the section of a segment of height `h` whose axis is at `φ` to the vertical, floating in a fluid whose surface is
at the height `c` above its vertex. `pixel` takes a point of the section, as (across, height) from the vertex in units
of the parameter, to the page. The immersed part is tinted and the outline is drawn with a line of `width`. Other
keywords go to each plot.
"""
function floating_section!(scene, pixel, h, φ, c; width, keywords...)
    section = outline(h)
    on_page(points) = [pixel((across(point, φ), height(point, φ))) for point in points]

    poly!(scene, on_page(section); color = SOLID, keywords...)
    poly!(scene, on_page(below_surface(section, φ, c)); color = (BLUE, 0.30), keywords...)
    lines!(scene, on_page([section; section[1]]); color = INK, linewidth = width, joinstyle = :round, linecap = :round,
           keywords...)

    return nothing
end

#####
##### Saving
#####

const OUTPUT_DIRECTORY = mkpath(get(ENV, "OUTPUT_DIRECTORY", joinpath(@__DIR__, "output")))

"""Save `figure` to the output directory as `name.svg` and `name.png`."""
function save_figure(figure, name)
    for format in ("svg", "png")
        path = joinpath(OUTPUT_DIRECTORY, "$name.$format")
        save(path, figure; px_per_unit = 2)
        println("Wrote $path")
    end

    return nothing
end
