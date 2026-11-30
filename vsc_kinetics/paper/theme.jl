# Shared publication theme for the vsc_kinetics paper figure set.
#
# ACS two-column target: full-width figures 510 pt (7.08 in), single-column
# 246 pt (3.42 in). CairoMakie figure sizes are in pt (pt_per_unit = 1), so
# the PDF output is exact; PNG at ~300 dpi via px_per_unit = 300/72.
#
# Wong colorblind-safe palette, one meaning per color across all figures:
#   COL_ON    vermillion  on-resonance cavity
#   COL_OFF   blue        off-resonance cavity
#   COL_TRUTH black       true kinetics
#   COL_FADE  green       bands that fade with the reactant
#   COL_CONST purple      bands that stay constant
#   COL_ACCENT sky        probe-window highlight
#   COL_GRAY  gray        controls / reference shading

using CairoMakie
CairoMakie.activate!()

const FULLW = 510.0
const COLW = 246.0

const COL_ON = RGBf(0.835, 0.369, 0.0)
const COL_OFF = RGBf(0.0, 0.447, 0.698)
const COL_TRUTH = RGBf(0.0, 0.0, 0.0)
const COL_FADE = RGBf(0.0, 0.62, 0.451)
const COL_CONST = RGBf(0.8, 0.475, 0.655)
const COL_ACCENT = RGBf(0.337, 0.706, 0.914)
const COL_GRAY = RGBf(0.55, 0.55, 0.55)
const COL_DARK = RGBf(0.15, 0.15, 0.15)

paper_theme() = Theme(
    fontsize = 8,
    Axis = (
        xgridvisible = false, ygridvisible = false,
        spinewidth = 0.8,
        xticksize = 3, yticksize = 3,
        xtickalign = 1, ytickalign = 1,
        xtickwidth = 0.8, ytickwidth = 0.8,
        xticklabelsize = 7, yticklabelsize = 7,
        titlevisible = false,
        xlabelpadding = 2, ylabelpadding = 2,
    ),
    Legend = (
        framevisible = false, labelsize = 7,
        padding = (2, 2, 2, 2), patchsize = (11, 6),
        rowgap = 0, patchlabelgap = 3,
    ),
    Lines = (linewidth = 1.3,),
    Scatter = (markersize = 5,),
)

# Bold 9 pt panel label in the top-left corner of a grid cell.
function panel_label!(fig, r, c, s)
    Label(fig[r, c, TopLeft()], s, font = :bold, fontsize = 9,
          halign = :left, valign = :bottom, padding = (0, 6, 3, 0))
end

function save_paper(fig, name)
    figdir = joinpath(@__DIR__, "figures")
    mkpath(figdir)
    save(joinpath(figdir, name * ".pdf"), fig)
    save(joinpath(figdir, name * ".png"), fig; px_per_unit = 300 / 72)
    println("saved paper/figures/$(name).pdf and .png")
end
