# Figure 3 - "Weak bands break the readout and flip its sign" (centerpiece).
#
# Caption concept: identical chemistry in every panel - the same second-order
# reaction with the same true rate constant runs in both cavities throughout;
# the only difference between panels (c) and (d) is the assumed positions of
# the weak NIR overtone/combination bands near the tracked probe mode
# (estimated vs literature-measured, shifts of +-30 cm-1). That alone moves
# the on-resonance apparent rate from 3.3x too slow to 4.9x too fast.
#
# Panels (sigma_L = 120 nm broadening - the value that reproduces the
# experimental cavity linewidth Q ~ 32 - scenario S1, raw peak-maximum
# readout, from paper/compute.jl caches):
# (a) probe window at t = 0: broadened on-resonance transmittance (measured
#     band set) over the weak-band film absorbance, fading bands green,
#     constant bands purple, labeled by position.
# (b) tracked probe shift vs time (measured set): the on-resonance trace
#     advances in jumps as the argmax hops between absorption-carved lobes;
#     the off-resonance trace follows the true-proportional reference.
# (c) second-order kinetic plot, estimated band positions: on-res slope below
#     truth (kappa_app/kappa = 0.30), off-res near truth (0.87).
# (d) same with measured band positions: on-res now ABOVE truth (~4.9),
#     off-res unchanged (0.89). Shared y limits with (c).
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/paper/fig3.jl
# (single-threaded works once paper/cache/ is populated; ~4 min to build it)

include(joinpath(@__DIR__, "theme.jl"))
include(joinpath(@__DIR__, "compute.jl"))

s_me_on = series("measured", "onres")
s_me_off = series("measured", "offres")
s_es_on = series("estimated", "onres")
s_es_off = series("estimated", "offres")

rc_me_on = argmax_readout(s_me_on)
rc_me_off = argmax_readout(s_me_off)
rc_es_on = argmax_readout(s_es_on)
rc_es_off = argmax_readout(s_es_off)

for (lab, rc) in (("measured on", rc_me_on), ("measured off", rc_me_off),
                  ("estimated on", rc_es_on), ("estimated off", rc_es_off))
    println("fig3: $(lab) kappa_app/kappa = $(round(rc.kappa_app / KAPPA_TRUE, sigdigits = 4))")
end

# Panel (a) data: window 4150-4950.
wmask = 4150.0 .<= NUS_W .<= 4950.0
nz = NUS_W[wmask]
T0_on = s_me_on.spectra[1][wmask]
A_dec = group_absorbance(nz, DEC_MEAS)
A_con = group_absorbance(nz, CON_MEAS)

with_theme(paper_theme()) do
    fig = Figure(size = (FULLW, 340))

    # ----- (a) probe window at t = 0 --------------------------------------
    ga = GridLayout(fig[1, 1])
    axT = Axis(ga[1, 1]; ylabel = "Transmittance", xticklabelsvisible = false)
    axA = Axis(ga[2, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Absorbance")
    linkxaxes!(axT, axA)
    rowsize!(ga, 1, Relative(0.56))
    rowgap!(ga, 3)

    lines!(axT, nz, T0_on, color = COL_DARK, linewidth = 1.0)
    Tmax = maximum(T0_on)
    ylims!(axT, 0, 1.45 * Tmax)
    xlims!(axT, 4150, 4950)

    # Probe (argmax at t = 0) and the off-resonance probe position.
    nu_p = rc_me_on.nu0
    ip = argmin(abs.(nz .- nu_p))
    scatter!(axT, [nu_p], [T0_on[ip] + 0.10 * Tmax], marker = :dtriangle,
             color = COL_ON, markersize = 6)
    text!(axT, nu_p - 10, T0_on[ip] + 0.22 * Tmax, text = "tracked probe (on-res)",
          align = (:left, :bottom), fontsize = 6.5, color = COL_ON)
    nu_po = rc_me_off.nu0
    lines!(axT, [nu_po, nu_po], [1.22 * Tmax, 1.38 * Tmax], color = COL_OFF,
           linewidth = 1.2)
    text!(axT, nu_po + 12, 1.30 * Tmax, text = "off-res probe",
          align = (:left, :center), fontsize = 6.5, color = COL_OFF)

    Amax = max(maximum(A_dec), maximum(A_con))
    band!(axA, nz, zeros(length(nz)), A_dec, color = (COL_FADE, 0.55))
    band!(axA, nz, zeros(length(nz)), A_con, color = (COL_CONST, 0.55))
    ylims!(axA, 0, 1.75 * Amax)
    xlims!(axA, 4150, 4950)

    # Band labels by position, two staggered rows above the fills.
    rowB = 1.18 * Amax
    rowA = 1.48 * Amax
    for (x, y, s, c) in ((4372, rowB, "4400", COL_FADE),
                         (4430, rowA, "4413/4441", COL_CONST),
                         (4482, rowB, "4485", COL_FADE),
                         (4520, rowA, "4500", COL_FADE),
                         (4648, rowB, "4650 cluster", COL_CONST),
                         (4715, rowA, "4715", COL_FADE),
                         (4800, rowB, "4800", COL_FADE))
        text!(axA, x, y, text = s, align = (:center, :center), fontsize = 6, color = c)
    end
    text!(axA, 4938, rowA, text = "fading", align = (:right, :center),
          fontsize = 6, color = COL_FADE)
    text!(axA, 4938, rowB, text = "constant", align = (:right, :center),
          fontsize = 6, color = COL_CONST)

    # ----- (b) tracked shift vs time (measured set) -----------------------
    axb = Axis(fig[1, 2]; xlabel = "Time (min)", ylabel = "ν₀ − ν(t) (cm⁻¹)")
    # Per-cavity "proportional to true conversion" references, in the cavity
    # color (the two total-shift scales nu0 - nu_inf differ); one shared gray
    # legend entry stands for both.
    for (rc, col) in ((rc_me_on, COL_ON), (rc_me_off, COL_OFF))
        ref = (rc.nu0 - rc.nu_inf) .* x_true.(TS)
        lines!(axb, TS, ref, color = (col, 0.55), linestyle = :dash, linewidth = 0.9)
    end
    sh_on = rc_me_on.x_app .* (rc_me_on.nu0 - rc_me_on.nu_inf)
    sh_off = rc_me_off.x_app .* (rc_me_off.nu0 - rc_me_off.nu_inf)
    stairs!(axb, TS, sh_on, color = COL_ON, linewidth = 1.2, step = :center)
    scatter!(axb, TS, sh_on, color = COL_ON, markersize = 3.5)
    scatterlines!(axb, TS, sh_off, color = COL_OFF, markersize = 3.5, linewidth = 1.2)

    el_on = LineElement(color = COL_ON, linewidth = 1.2)
    el_off = LineElement(color = COL_OFF, linewidth = 1.2)
    el_tr = LineElement(color = COL_GRAY, linestyle = :dash, linewidth = 0.9)
    axislegend(axb, [el_on, el_off, el_tr],
               ["on-res, peak maximum", "off-res, peak maximum", "∝ true conversion"],
               position = :rb)
    text!(axb, 11.5, 47, text = "argmax hops\nbetween lobes", align = (:left, :bottom),
          fontsize = 6.5, color = COL_ON)
    lines!(axb, [11.2, 10.2], [49, 44], color = COL_ON, linewidth = 0.7)

    # ----- (c, d) second-order kinetic plots ------------------------------
    ylo, yhi = 0.95, 2.08
    axc = Axis(fig[2, 1]; xlabel = "Time (min)",
               ylabel = rich("1 / (1 − x", subscript("app"), ")"))
    axd = Axis(fig[2, 2]; xlabel = "Time (min)", yticklabelsvisible = false)
    for (ax, rcs, tag, kons) in
        ((axc, (rc_es_on, rc_es_off), "estimated band positions", ("0.30", "0.87")),
         (axd, (rc_me_on, rc_me_off), "measured band positions", ("≈ 4.9", "0.89")))
        lines!(ax, TS, 1 .+ KAPPA_TRUE .* TS, color = COL_TRUTH, linestyle = :dash,
               linewidth = 1.0)
        for (rc, col) in ((rcs[1], COL_ON), (rcs[2], COL_OFF))
            scatter!(ax, TS, rc.y, color = col, markersize = 3.5)
            lines!(ax, TS, rc.intercept .+ rc.kappa_app .* TS, color = col,
                   linewidth = 1.1)
        end
        ylims!(ax, ylo, yhi)
        text!(ax, 1.0, yhi - 0.03, text = tag, align = (:left, :top),
              fontsize = 7, color = COL_DARK, font = :italic)
    end
    # Slope annotations.
    text!(axc, 29.5, 1.20, text = rich("κ", subscript("app"), "/κ = 0.30"),
          align = (:right, :top),
          fontsize = 6.5, color = COL_ON)
    text!(axc, 12.0, 1.50, text = "0.87", align = (:center, :bottom),
          fontsize = 6.5, color = COL_OFF)
    text!(axc, 29.5, 1.85, text = "true", align = (:right, :bottom),
          fontsize = 6.5, color = COL_TRUTH)
    # Measured on-res exits the shared y range; annotate at the exit.
    t_exit = (yhi - rc_me_on.intercept) / rc_me_on.kappa_app
    text!(axd, t_exit + 1.5, yhi - 0.10,
          text = rich("κ", subscript("app"), "/κ ≈ 4.9 (off scale)"),
          align = (:left, :top), fontsize = 6.5, color = COL_ON)
    text!(axd, 12.0, 1.50, text = "0.89", align = (:center, :bottom),
          fontsize = 6.5, color = COL_OFF)
    text!(axd, 29.5, 1.85, text = "true", align = (:right, :bottom),
          fontsize = 6.5, color = COL_TRUTH)

    panel_label!(fig, 1, 1, "(a)")
    panel_label!(fig, 1, 2, "(b)")
    panel_label!(fig, 2, 1, "(c)")
    panel_label!(fig, 2, 2, "(d)")
    rowgap!(fig.layout, 8)
    colgap!(fig.layout, 14)
    resize_to_layout!(fig)
    save_paper(fig, "fig3")
end
