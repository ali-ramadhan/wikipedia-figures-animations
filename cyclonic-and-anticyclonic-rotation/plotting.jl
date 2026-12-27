# The colors, the LaTeX typeface, and the function that saves the figure. Adapted from `f-plane`.

using CairoMakie
using CairoMakie.Makie.Colors: weighted_color_mean
using CairoMakie.Makie.GeometryBasics: Polygon
using CairoMakie.Makie.LaTeXStrings: LaTeXString

#####
##### Colors
#####

const INK = colorant"#0b0b0b"             # the rotation of the Earth
const PAPER = colorant"#ffffff"

const BLUE = colorant"#2a78d6"            # cyclonic, as for the vertical component of Ω in the f-plane figure
const ORANGE = colorant"#eb6834"          # anticyclonic

const NEAR = colorant"#8b8a86"            # the edge of each globe, which is the equator
const FAR = colorant"#b4b3ae"             # the parallels
const LAND = colorant"#d3d1ca"
const SHADE = (light = colorant"#fdfdfc", dark = colorant"#e9e8e4")   # the ocean, from its highlight to its far edge

#####
##### Text
#####

const LATIN_MODERN = joinpath(@__DIR__, "fonts")
const NEW_COMPUTER_MODERN = joinpath(pkgdir(CairoMakie.Makie.MathTeXEngine), "assets", "fonts", "NewComputerModern")

# For the vector Ω, set as plain text: MathTeXEngine has no \boldsymbol, and its \mathbf leaves Greek letters alone.
const BOLD = joinpath(NEW_COMPUTER_MODERN, "NewCM10-Bold.otf")

"""
Set LaTeX strings in Latin Modern at its 8-point design size, which is wider and sturdier than the 10-point New
Computer Modern that Makie bundles. Symbols such as Ω still come from New Computer Modern Math.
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
