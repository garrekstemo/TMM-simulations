# Figure 1 - "The measurement".
#
# Full width (510 pt), two panels:
# (a) cavity schematic (Makie primitives, not to scale): ZnSe | Au 10 nm |
#     reaction mixture ~10.6 um | Au 10 nm | ZnSe, with incident and
#     transmitted IR arrows.
# (b) ideal on-resonance broadband transmittance at t = 0 (recomputed via
#     scripts/model.jl over 1200-5200 cm-1, estimated band set) with the
#     mirror-free 10.6 um film absorbance of the same medium shaded gray on a
#     right axis. Marks: the polariton doublet ("coupled mode <-> C=O"), the
#     C=O position, the tracked probe mode near 4430 cm-1, and the probe
#     window 4200-4900 cm-1.
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/paper/fig1.jl
# (single-threaded works too once paper/cache/ is populated by compute.jl)

include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "compute.jl"))

d = fig1_data()

# Probe mode: the ideal-cavity transmission peak nearest 4600 cm-1 (4430.8).
pks = find_refined(d.nus, d.T; min_prom = MIN_PROM)
nu_probe = nearest_peak(pks, 4600.0).nu
i_probe = argmin(abs.(d.nus .- nu_probe))
println("fig1: probe at $(round(nu_probe, digits = 1)) cm-1 (reference 4430.8)")

with_theme(paper_theme()) do
    fig = Figure(size = (FULLW, 200))

    # ----- (a) schematic --------------------------------------------------
    axa = Axis(fig[1, 1])
    hidedecorations!(axa)
    hidespines!(axa)
    xlims!(axa, 0, 10.6)
    ylims!(axa, 0, 6.4)

    au_col = RGBf(0.855, 0.68, 0.20)
    znse_col = RGBf(0.88, 0.90, 0.93)
    liq_col = (COL_ACCENT, 0.22)
    y0, y1 = 1.35, 4.75
    slab(xl, xr, c) = poly!(axa, Point2f[(xl, y0), (xr, y0), (xr, y1), (xl, y1)],
                            color = c, strokecolor = RGBf(0.45, 0.45, 0.45),
                            strokewidth = 0.5)
    slab(1.5, 3.0, znse_col)
    slab(3.0, 3.22, au_col)
    slab(3.22, 6.78, liq_col)
    slab(6.78, 7.0, au_col)
    slab(7.0, 8.5, znse_col)

    ym = 0.5 * (y0 + y1)
    text!(axa, 2.25, ym, text = "ZnSe", align = (:center, :center), fontsize = 7.5)
    text!(axa, 7.75, ym, text = "ZnSe", align = (:center, :center), fontsize = 7.5)
    text!(axa, 2.25, y0 - 0.25, text = "window", align = (:center, :top),
          fontsize = 6.5, color = COL_GRAY)
    text!(axa, 7.75, y0 - 0.25, text = "window", align = (:center, :top),
          fontsize = 6.5, color = COL_GRAY)
    text!(axa, 5.0, ym + 0.45, text = "reaction mixture", align = (:center, :center),
          fontsize = 6.5)
    text!(axa, 5.0, ym - 0.45, text = "L ≈ 10.6 µm", align = (:center, :center),
          fontsize = 6.5, color = COL_GRAY)

    # Au mirror labels with pointer lines from above.
    for xc in (3.11, 6.89)
        lines!(axa, [xc, xc], [y1 + 0.05, y1 + 0.55], color = COL_GRAY, linewidth = 0.6)
    end
    text!(axa, 3.11, y1 + 0.62, text = "Au 10 nm", align = (:center, :bottom),
          fontsize = 6.5, color = COL_DARK)
    text!(axa, 6.89, y1 + 0.62, text = "Au 10 nm", align = (:center, :bottom),
          fontsize = 6.5, color = COL_DARK)

    # Light path.
    arrows!(axa, [0.15], [ym], [1.0], [0.0], color = COL_DARK,
            linewidth = 1.2, arrowsize = 7)
    text!(axa, 0.65, ym + 0.28, text = "IR in", align = (:center, :bottom),
          fontsize = 6.5, color = COL_DARK)
    arrows!(axa, [8.65], [ym], [1.0], [0.0], color = COL_DARK,
            linewidth = 1.2, arrowsize = 7)
    text!(axa, 10.55, ym + 0.28, text = "transmitted", align = (:right, :bottom),
          fontsize = 6.5, color = COL_DARK)

    text!(axa, 10.5, 0.1, text = "not to scale", align = (:right, :bottom),
          fontsize = 6, color = COL_GRAY)

    # ----- (b) broadband spectrum -----------------------------------------
    axb = Axis(fig[1, 2]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance")
    Tmax = maximum(d.T)
    ylims!(axb, 0, 1.42 * Tmax)
    xlims!(axb, 1200, 5200)

    # Probe window and film absorbance behind the cavity spectrum.
    vspan!(axb, 4200, 4900, color = (COL_ACCENT, 0.13))
    axb2 = Axis(fig[1, 2]; yaxisposition = :right, ylabel = "Absorbance",
                ylabelcolor = COL_GRAY, yticklabelcolor = COL_GRAY)
    hidespines!(axb2)
    hidexdecorations!(axb2)
    linkxaxes!(axb, axb2)
    band!(axb2, d.nus, zeros(length(d.nus)), d.A, color = (COL_GRAY, 0.35))
    ylims!(axb2, 0, 1.45)
    xlims!(axb2, 1200, 5200)

    vlines!(axb, [NU0C], color = (COL_GRAY, 0.9), linewidth = 0.6)
    lines!(axb, d.nus, d.T, color = COL_DARK, linewidth = 0.9)

    # Annotations: polariton doublet, C=O, tracked probe.
    text!(axb, NU0C + 45, 1.40 * Tmax, text = "C=O (1703)", align = (:left, :top),
          fontsize = 6.5, color = COL_GRAY)
    text!(axb, NU0C + 120, 1.06 * Tmax, text = "coupled mode ⇄ C=O",
          align = (:left, :bottom), fontsize = 6.5, color = COL_DARK)
    lines!(axb, [NU0C + 110, NU0C + 30], [1.09 * Tmax, 0.92 * Tmax],
           color = COL_DARK, linewidth = 0.6)

    T_probe = d.T[i_probe]
    arrows!(axb, [nu_probe], [T_probe + 0.34 * Tmax], [0.0], [-0.24 * Tmax],
            color = COL_ON, linewidth = 1.1, arrowsize = 6)
    text!(axb, nu_probe, T_probe + 0.36 * Tmax, text = "tracked probe",
          align = (:center, :bottom), fontsize = 6.5, color = COL_ON)
    text!(axb, 4605, 0.08 * Tmax, text = "probe\nwindow", align = (:center, :bottom),
          fontsize = 6, color = COL_OFF)

    panel_label!(fig, 1, 1, "(a)")
    panel_label!(fig, 1, 2, "(b)")
    colsize!(fig.layout, 1, Relative(0.36))
    colgap!(fig.layout, 10)
    resize_to_layout!(fig)
    save_paper(fig, "fig1")
end
