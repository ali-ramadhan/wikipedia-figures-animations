# The colors and theme shared by the figures and the animations, and the functions that save them to the output
# directory. Adapted from `eno`.

using CairoMakie
using Printf

include("video_encoding.jl")

const OUTPUT_DIRECTORY = mkpath(get(ENV, "OUTPUT_DIRECTORY", joinpath(@__DIR__, "output")))

const INK = colorant"#0b0b0b"
const MUTED = colorant"#52514e"
const FAINT = colorant"#c3c2b7"
const PAPER = colorant"#ffffff"
const BLUE = colorant"#2a78d6"
const ORANGE = colorant"#eb6834"
const AQUA = colorant"#1baf7a"

const ARTICLE_THEME = Theme(
    fonts = (; regular = "DejaVu Sans", bold = "DejaVu Sans Bold", italic = "DejaVu Sans Oblique"),
    backgroundcolor = PAPER,
    Axis = (; xgridvisible = false, ygridvisible = false, topspinevisible = false, rightspinevisible = false,
            xticklabelcolor = MUTED, yticklabelcolor = MUTED, titlefont = :bold, titlealign = :left),
    Legend = (; framevisible = false, labelcolor = INK),
)

italic(s) = rich(s; font = :italic)
sub(s) = subscript(s)

"""Save `figure` to the output directory as `name.format` for each of `formats`, at twice its size."""
function save_figure(figure, name; formats = ("svg", "png"))
    for format in formats
        path = joinpath(OUTPUT_DIRECTORY, "$name.$format")
        save(path, figure; px_per_unit = 2)
        println("Wrote $path")
    end

    return nothing
end

"""
Call `show_frame!(frame)` for each of `frames` to write the lossless master `name.mkv` and the video `name.webm` to
the output directory, at twice the figure's size.
"""
function save_animation(show_frame!, figure, frames, name; framerate)
    master = joinpath(OUTPUT_DIRECTORY, "$name.mkv")
    seconds = @elapsed record_lossless(show_frame!, figure, master, frames; framerate, px_per_unit = 2)
    @printf("Recorded %d frames in %.1f s\n", length(frames), seconds)
    path = encode_webm(master, joinpath(OUTPUT_DIRECTORY, "$name.webm"))
    println("Wrote $path")

    return nothing
end
