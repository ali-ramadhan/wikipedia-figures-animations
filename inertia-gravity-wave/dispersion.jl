# The frequency, phase and group speeds, and ratio of kinetic to potential energy of inertia–gravity waves in a
# rotating layer of fluid, against the horizontal wavenumber K. Writes dispersion.svg and dispersion.png.
#
#     julia --project dispersion.jl

include("plotting.jl")

# From ω² = f² + gHK², with frequencies in units of f, speeds in units of c = √(gH), and K in units of 1/L_R = f/c.
frequency(K) = sqrt(1 + K^2)
phase_speed(K) = frequency(K) / K
group_speed(K) = K / frequency(K)
energy_ratio(K) = 1 + 2 / K^2

K = 10 .^ range(-1, 1; length = 401)

set_theme!(ARTICLE_THEME)
fig = Figure(size = (600, 900), fontsize = 22, figure_padding = (8, 18, 8, 10))

log_ticks = ([0.1, 1, 10], ["0.1", "1", "10"])
panel(row, title, ylabel; kwargs...) = Axis(fig[row, 1]; title, ylabel, xscale = log10, xticks = log_ticks,
                                            limits = (0.1, 10, nothing, nothing), yticklabelspace = 50.0, kwargs...)
dashed = (; color = MUTED, linewidth = 1.5, linestyle = :dash)
divider = (; color = FAINT, linewidth = 1.5)     # at KL_R = 1, where rotation and gravity contribute equally to ω²

ax_a = panel(1, "(a)", rich("Frequency ", italic("ω"), "/", italic("f")); yscale = log10, yticks = log_ticks)
ylims!(ax_a, 0.1, 20)
vlines!(ax_a, 1; divider...)
hlines!(ax_a, 1; dashed...)
lines!(ax_a, K, K; dashed...)
lines!(ax_a, K, frequency.(K); color = BLUE, linewidth = 3)
text!(ax_a, 0.93, 20; text = "rotation dominates", align = (:right, :top), offset = (0, -4), color = MUTED)
text!(ax_a, 1.08, 20; text = "gravity dominates", align = (:left, :top), offset = (0, -4), color = MUTED)

ax_b = panel(2, "(b)", rich("Speed / ", italic("c")); yscale = log10, yticks = log_ticks)
ylims!(ax_b, 0.08, 12)
vlines!(ax_b, 1; divider...)
hlines!(ax_b, 1; dashed...)
lines!(ax_b, K, phase_speed.(K); color = BLUE, linewidth = 3)
lines!(ax_b, K, group_speed.(K); color = ORANGE, linewidth = 3)
text!(ax_b, 0.33, phase_speed(0.33); text = "phase", align = (:left, :bottom), offset = (6, 2), color = INK)
text!(ax_b, 0.33, group_speed(0.33); text = "group", align = (:left, :top), offset = (6, -4), color = INK)
text!(ax_b, 0.12, 1; text = "no rotation", align = (:left, :bottom), offset = (0, 4), color = MUTED)

ax_c = panel(3, "(c)", "KE / PE"; yscale = log10, yticks = ([1, 10, 100], ["1", "10", "100"]),
             xlabel = rich("Wavenumber ", italic("KL"), sub("R")))
ylims!(ax_c, 0.7, 300)
vlines!(ax_c, 1; divider...)
hlines!(ax_c, 1; dashed...)
lines!(ax_c, K, energy_ratio.(K); color = BLUE, linewidth = 3)
text!(ax_c, 0.12, 1; text = "no rotation", align = (:left, :bottom), offset = (0, 4), color = MUTED)

hidexdecorations!(ax_a; ticks = false)
hidexdecorations!(ax_b; ticks = false)
linkxaxes!(ax_a, ax_b, ax_c)
rowgap!(fig.layout, 14)

# Label the line ω = cK along its slope on the screen, which is known only once the layout is done.
Makie.update_state_before_display!(fig)
width, height = ax_a.scene.viewport[].widths
slope = atan((height / log10(20 / 0.1)) / (width / log10(10 / 0.1)))
text!(ax_a, 0.3, 0.3; text = "no rotation", rotation = slope, align = (:center, :top), offset = (12, -6),
      color = MUTED)

save_figure(fig, "dispersion")
