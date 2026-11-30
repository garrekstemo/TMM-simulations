# Figure 5 - "How the peaks evolve over time".
#
# Spectral time evolution of the probe window for the measured band set at
# sigma_L = 120 nm (the same cached time series as Figure 3b): (a) on-resonance
# and (b) off-resonance cavity, time versus wavenumber, with the raw-maximum
# tracked position overlaid per time step and the band positions marked on the
# top spine (green fading / purple constant). The drifting physics is the same
# in both cavities; in the on-resonance cavity the fixed dips carved by the
# constant solvent bands split the mode envelope into lobes, and the measured
# peak position advances in jumps between lobes instead of following the
# drift. The off-resonance ridge drifts smoothly.
#
# Two layouts were drafted (heatmap and offset waterfall; set FIG5_MODE=draft
# to regenerate both into the scratch directory). The waterfall is the
# published version: the heatmap's shared color range is dominated by the
# bright high-order mode near 4750 cm-1, which washes out the lobe structure
# at the on-resonance probe, while the waterfall shows the fixed lobes and the
# hopping maximum directly on each trace.
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/paper/fig5.jl
# (single-threaded works once paper/cache/ is populated by compute.jl)

include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "compute.jl"))

s_on = series("measured", "onres")
s_off = series("measured", "offres")
rc_on = argmax_readout(s_on)
rc_off = argmax_readout(s_off)
pos_on = tracked_positions(rc_on)
pos_off = tracked_positions(rc_off)

wmask = 4150.0 .<= NUS_W .<= 4950.0
nz = NUS_W[wmask]
M_on = reduce(hcat, [s_on.spectra[j][wmask] for j in 1:length(TS)])
M_off = reduce(hcat, [s_off.spectra[j][wmask] for j in 1:length(TS)])
crange = (0.0, max(maximum(M_on), maximum(M_off)))

bands_in(bs) = [(b.nu, b.gam) for b in bs if 4150 <= b.nu <= 4950]
dec_w = bands_in(DEC_MEAS)
con_w = bands_in(CON_MEAS)

# --- option A: heatmaps ----------------------------------------------------
function fig5_heatmap()
    fig = Figure(size = (FULLW, 260))
    axs = []
    for (ic, (M, pos, tag)) in enumerate(((M_on, pos_on, "on resonance"),
                                          (M_off, pos_off, "off resonance")))
        ax = Axis(fig[1, ic]; xlabel = "Wavenumber (cm⁻¹)",
                  ylabel = ic == 1 ? "Time (min)" : "",
                  yticklabelsvisible = ic == 1, yticks = 0:10:30)
        hm = heatmap!(ax, nz, TS, M; colormap = :viridis, colorrange = crange)
        scatter!(ax, pos, TS, color = :white, strokecolor = :black,
                 strokewidth = 0.6, markersize = 4)
        # Band-position ticks above the map.
        for (nu, _) in dec_w
            lines!(ax, [nu, nu], [31.4, 33.4], color = COL_FADE, linewidth = 1.4)
        end
        for (nu, _) in con_w
            lines!(ax, [nu, nu], [31.4, 33.4], color = COL_CONST, linewidth = 1.4)
        end
        text!(ax, 4160, 29.6, text = tag, align = (:left, :top), fontsize = 7,
              color = :white)
        ylims!(ax, -0.7, 33.6)
        xlims!(ax, 4150, 4950)
        push!(axs, ax)
        ic == 2 && Colorbar(fig[1, 3], hm; label = "Transmittance", size = 6,
                            ticklabelsize = 6.5, labelsize = 7)
    end
    # Band-tick legend words above the off-res panel's ticks.
    text!(axs[2], 4890, 32.4, text = "fading ", align = (:right, :center),
          fontsize = 6, color = COL_FADE)
    text!(axs[2], 4945, 32.4, text = "constant", align = (:right, :center),
          fontsize = 6, color = COL_CONST)
    # Annotate one lobe-to-lobe hop on the on-res panel (t = 5 and 10 min).
    text!(axs[1], 4520, 5.8, text = "peak hops\nbetween lobes",
          align = (:left, :bottom), fontsize = 6.5, color = :white)
    lines!(axs[1], [4512, 4460], [7.6, 5.4], color = :white, linewidth = 0.7)
    panel_label!(fig, 1, 1, "(a)")
    panel_label!(fig, 1, 2, "(b)")
    colgap!(fig.layout, 8)
    resize_to_layout!(fig)
    fig
end

# --- option B: offset waterfall -------------------------------------------
function fig5_waterfall()
    fig = Figure(size = (FULLW, 260))
    sel = 1:3:31
    dy = 0.55 * crange[2]
    axs = []
    for (ic, (M, pos, tag)) in enumerate(((M_on, pos_on, "on resonance"),
                                          (M_off, pos_off, "off resonance")))
        ax = Axis(fig[1, ic]; xlabel = "Wavenumber (cm⁻¹)",
                  ylabel = ic == 1 ? "Transmittance (offset by time)" : "",
                  yticklabelsvisible = false, yticksvisible = false)
        for (nu, _) in dec_w
            vlines!(ax, [nu], color = (COL_FADE, 0.35), linewidth = 0.6,
                    linestyle = :dash)
        end
        for (nu, _) in con_w
            vlines!(ax, [nu], color = (COL_CONST, 0.35), linewidth = 0.6,
                    linestyle = :dash)
        end
        dots = Point2f[]
        for (k, j) in enumerate(sel)
            off = (k - 1) * dy
            lines!(ax, nz, M[:, j] .+ off, color = COL_DARK, linewidth = 0.8)
            ip = argmin(abs.(nz .- pos[j]))
            push!(dots, Point2f(pos[j], M[ip, j] + off))
        end
        lines!(ax, dots, color = ic == 1 ? COL_ON : COL_OFF, linewidth = 1.2)
        scatter!(ax, dots, color = ic == 1 ? COL_ON : COL_OFF, markersize = 4.5)
        text!(ax, 4162, (length(sel) - 0.15) * dy, text = tag,
              align = (:left, :top), fontsize = 7, color = COL_DARK)
        # Time direction: earliest trace at the bottom.
        text!(ax, 4942, M[end, sel[1]] + 0.012 * dy * length(sel),
              text = "0 min", align = (:right, :bottom), fontsize = 6, color = COL_GRAY)
        text!(ax, 4942, M[end, sel[end]] + (length(sel) - 1) * dy,
              text = "30 min", align = (:right, :bottom), fontsize = 6, color = COL_GRAY)
        xlims!(ax, 4150, 4950)
        push!(axs, ax)
    end
    # Band-color key, top right of panel (b).
    ytop = (length(sel) + 0.55) * dy
    text!(axs[2], 4778, ytop, text = "fading", align = (:right, :top),
          fontsize = 6, color = COL_FADE)
    text!(axs[2], 4942, ytop, text = "constant", align = (:right, :top),
          fontsize = 6, color = COL_CONST)
    # Annotate the first lobe-to-lobe hop (between the t = 3 and t = 6 traces).
    k1, k2 = 2, 3
    xhop = 0.5 * (pos_on[sel[k1]] + pos_on[sel[k2]])
    yhop = (k1 - 0.4) * dy
    text!(axs[1], xhop + 90, yhop - 0.4 * dy, text = "peak hops\nbetween lobes",
          align = (:left, :bottom), fontsize = 6.5, color = COL_ON)
    lines!(axs[1], [xhop + 80, xhop + 15], [yhop - 0.15 * dy, yhop + 0.25 * dy],
           color = COL_ON, linewidth = 0.7)
    panel_label!(fig, 1, 1, "(a)")
    panel_label!(fig, 1, 2, "(b)")
    colgap!(fig.layout, 10)
    resize_to_layout!(fig)
    fig
end

mode = get(ENV, "FIG5_MODE", "final")
with_theme(paper_theme()) do
    if mode == "draft"
        scratch = "/private/tmp/claude-502/-Users-garrek-Developer-TMM-simulations/33f1925b-ebdb-4543-9af0-c38fb8d35869/scratchpad"
        save(joinpath(scratch, "fig5_draft_heatmap.png"), fig5_heatmap(); px_per_unit = 300 / 72)
        save(joinpath(scratch, "fig5_draft_waterfall.png"), fig5_waterfall(); px_per_unit = 300 / 72)
        println("drafts saved to scratchpad")
    else
        save_paper(fig5_waterfall(), "fig5")
    end
end
