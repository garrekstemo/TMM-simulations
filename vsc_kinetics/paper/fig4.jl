# Figure 4 - "The action spectrum cannot be faked".
#
# Full width (510 pt), two panels, from data/action_scan_measured.csv (21
# cavity lengths spanning one FSR of mode-5 detuning, full 31-step kinetics
# with the MEASURED band set at each point, sigma_L = 120 nm broadening as in
# Figures 3 and 5, S1; scripts/action_scan_measured.jl). The no-band control
# is reused from data/action_scan.csv (Script 8, flat at every broadening).
# (a) apparent/true rate versus detuning delta - the no-band control is flat,
#     the with-band readouts are strongly modulated, but the structure does
#     not trace the C=O band shape: the argmax spike at delta = 0 (4.9x)
#     repeats at delta = +147 cm-1 (5.5x), impossible for a genuine resonance
#     effect, and the line fit loses the probe (tracking flagged, ill-defined
#     kappa_app) at exactly those two detunings - drawn as open markers pinned
#     at the axis cap.
# (b) the probe the experimenter's rule ("peak nearest 4600 at t = 0") picks
#     at each detuning: it sawtooths across the tracking window as the mode
#     ladder scans, and every large rate deviation occurs where it lands on a
#     band - the rate structure follows band crossings, not delta = 0.
# Band stripes in (b) use the measured band set (the set the scan ran with),
# height = the band's Lorentzian FWHM capped at 50 cm-1 for legibility (the
# 4800 band has Gamma = 200); only bands inside the plotted range are striped.
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/paper/fig4.jl

include(joinpath(@__DIR__, "theme.jl"))

const GAMMA_CO = 30.0

# --- data ------------------------------------------------------------------

recs = NamedTuple[]
for line in eachline(joinpath(@__DIR__, "..", "data", "action_scan_measured.csv"))
    s = split(line, ',')
    (length(s) == 6 && s[1] != "L_um") || continue
    push!(recs, (delta = parse(Float64, s[2]), nu0 = parse(Float64, s[3]),
                 rb = parse(Float64, s[4]), rc = parse(Float64, s[5]),
                 flagged = parse(Float64, s[6]) > 0.5))
end
sort!(recs, by = r -> r.delta)
deltas = [r.delta for r in recs]

# No-band control (argmax readout) from the Script 8 scan, matched by sorted
# delta order (identical L grid and delta computation).
ctrl = NamedTuple[]
for line in eachline(joinpath(@__DIR__, "..", "data", "action_scan.csv"))
    s = split(line, ',')
    (length(s) == 11 && s[1] != "L_um") || continue
    push!(ctrl, (delta = parse(Float64, s[2]), rc_ctrl = parse(Float64, s[9])))
end
sort!(ctrl, by = r -> r.delta)
@assert maximum(abs.([c.delta for c in ctrl] .- deltas)) < 0.5

# Measured band set positions/widths, restricted to the panel (b) y range.
bands_dec = [(4400.0, 30.0), (4500.0, 30.0), (4485.0, 30.0), (4715.0, 35.0), (4800.0, 200.0)]
bands_con = [(4413.0, 40.0), (4441.0, 40.0), (4590.0, 25.0), (4650.0, 25.0), (4680.0, 25.0)]

# --- figure ----------------------------------------------------------------

with_theme(paper_theme()) do
    fig = Figure(size = (FULLW, 190))

    # (a) rate vs detuning
    ycap = 6.3
    axa = Axis(fig[1, 1]; xlabel = "Cavity detuning δ (cm⁻¹)",
               ylabel = "Apparent / true rate constant", yticks = 0:1:6)
    hlines!(axa, [1.0], color = COL_GRAY, linestyle = :dash, linewidth = 0.8)
    vlines!(axa, [0.0], color = (COL_GRAY, 0.6), linewidth = 0.7)

    # C=O absorption profile (Lorentzian, Gamma = 30) as an inverted-cue fill
    # at the bottom: the shape a genuine action spectrum would follow.
    dd = collect(range(minimum(deltas), maximum(deltas), length = 400))
    co = @. 0.55 / (1 + (dd / (GAMMA_CO / 2))^2)
    band!(axa, dd, zeros(length(dd)), co, color = (COL_GRAY, 0.25))
    text!(axa, -102, 0.12, text = "C=O band shape", align = (:left, :bottom),
          fontsize = 6.5, color = COL_GRAY)

    scatterlines!(axa, deltas, [c.rc_ctrl for c in ctrl], color = COL_GRAY,
                  marker = :circle, markersize = 4, linewidth = 0.9,
                  label = "no bands (control)")
    # Line-fit readout: the tracking-flagged points (probe lost mid-run,
    # ill-defined kappa_app) are removed from the trace and pinned as open
    # markers at the axis cap.
    rb_line = [r.flagged ? NaN : r.rb for r in recs]
    scatterlines!(axa, deltas, rb_line, color = (COL_OFF, 0.85),
                  marker = :utriangle, markersize = 4, linewidth = 0.9,
                  label = "with bands, line-fit readout")
    scatterlines!(axa, deltas, [r.rc for r in recs], color = COL_ON,
                  marker = :circle, markersize = 4.5, linewidth = 1.1,
                  label = "with bands, peak-maximum readout")
    d_flag = [r.delta for r in recs if r.flagged]
    scatter!(axa, d_flag, fill(0.965 * ycap, length(d_flag)), marker = :utriangle,
             color = :transparent, strokecolor = COL_OFF, strokewidth = 0.9,
             markersize = 5)
    text!(axa, minimum(deltas), 0.965 * ycap, text = "open: fit loses the probe",
          align = (:left, :center), fontsize = 6, color = COL_OFF)
    ylims!(axa, 0.0, ycap)

    # Twin argmax spikes at delta ~ 0 and ~ +147: same artifact, wrong place.
    i0 = argmin([abs(r.delta) for r in recs])
    i147 = argmin([abs(r.delta - 147.0) for r in recs])
    lines!(axa, [recs[i0].delta + 5, 32], [recs[i0].rc + 0.05, 5.28],
           color = COL_DARK, linewidth = 0.7)
    lines!(axa, [recs[i147].delta - 6, 118], [recs[i147].rc - 0.02, 5.28],
           color = COL_DARK, linewidth = 0.7)
    text!(axa, 74, 5.72, text = "same artifact\nrepeats off-resonance",
          align = (:center, :top), fontsize = 6.5, color = COL_DARK)
    axislegend(axa; position = (:left, :center))

    # (b) chosen probe vs detuning over the band landscape
    axb = Axis(fig[1, 2]; xlabel = "Cavity detuning δ (cm⁻¹)",
               ylabel = "Chosen probe position (cm⁻¹)")
    for (nu, gam) in bands_dec
        hspan!(axb, nu - min(gam, 50) / 2, nu + min(gam, 50) / 2,
               color = (COL_FADE, 0.25))
    end
    for (nu, gam) in bands_con
        hspan!(axb, nu - min(gam, 50) / 2, nu + min(gam, 50) / 2,
               color = (COL_CONST, 0.25))
    end
    vlines!(axb, [0.0], color = (COL_GRAY, 0.6), linewidth = 0.7)
    scatterlines!(axb, deltas, [r.nu0 for r in recs], color = COL_TRUTH,
                  marker = :circle, markersize = 4, linewidth = 0.9)
    ylims!(axb, 4390, 4830)

    # Band labels at the right edge.
    dmax = maximum(deltas)
    for (y, s, c) in ((4396, "4400", COL_FADE), (4430, "4413/4441", COL_CONST),
                      (4492, "4485/4500", COL_FADE), (4635, "4590–4680", COL_CONST),
                      (4715, "4715", COL_FADE), (4800, "4800", COL_FADE))
        text!(axb, dmax + 8, y, text = s, align = (:left, :center),
              fontsize = 6, color = c)
    end
    xlims!(axb, minimum(deltas) - 8, dmax + 78)
    text!(axb, minimum(deltas), 4766, text = "probe hops mode order as L scans",
          align = (:left, :bottom), fontsize = 6.5, color = COL_GRAY)

    panel_label!(fig, 1, 1, "(a)")
    panel_label!(fig, 1, 2, "(b)")
    colgap!(fig.layout, 14)
    resize_to_layout!(fig)
    save_paper(fig, "fig4")
end
