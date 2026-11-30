# Figure 2 - "Faithful far, distorted near".
#
# Single-column (246 pt), two stacked panels sharing the wavenumber axis, all
# from data/mode_map.csv, scenario S2 (oscillator decay only, no index drift):
# (a) apparent/true rate constant per tracked mode; (b) initial sensitivity
# dnu/dx at x = 0 per mode. Far from the C=O band both cavities read the true
# rate; the polariton pair under-reports by ~2.3x and its dnu/dx flips sign
# across the band (level repulsion). In a spectrally empty window the readout
# is faithful beyond ~2 FSR from the band.
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/paper/fig2.jl

include(joinpath(@__DIR__, "theme.jl"))

const NU_CO = 1703.0

# --- data ------------------------------------------------------------------

rows = NamedTuple[]
for line in eachline(joinpath(@__DIR__, "..", "data", "mode_map.csv"))
    s = split(line, ',')
    (length(s) == 8 && s[2] == "S2") || continue
    push!(rows, (cavity = String(s[1]), nu0 = parse(Float64, s[3]),
                 dnudx = parse(Float64, s[6]), ratio = parse(Float64, s[8])))
end

# Polariton pair: the two on-resonance modes nearest 1703 cm-1 at t = 0.
on_nus = sort([r.nu0 for r in rows if r.cavity == "onres"], by = v -> abs(v - NU_CO))
pol_nus = on_nus[1:2]
ispol(r) = r.cavity == "onres" && any(abs(r.nu0 - p) < 1.0 for p in pol_nus)

on_r = [r for r in rows if r.cavity == "onres" && !ispol(r)]
off_r = [r for r in rows if r.cavity == "offres"]
pol_r = [r for r in rows if ispol(r)]

# --- figure ----------------------------------------------------------------

with_theme(paper_theme()) do
    fig = Figure(size = (COLW, 235))

    axa = Axis(fig[1, 1]; ylabel = "Apparent / true\nrate constant",
               xticklabelsvisible = false)
    axb = Axis(fig[2, 1]; xlabel = "Mode position at t = 0 (cm⁻¹)",
               ylabel = "dν/dx at x = 0\n(cm⁻¹)")
    linkxaxes!(axa, axb)

    for ax in (axa, axb)
        vlines!(ax, [NU_CO], color = (COL_GRAY, 0.8), linewidth = 0.7)
    end
    hlines!(axa, [1.0], color = COL_GRAY, linestyle = :dash, linewidth = 0.8)
    hlines!(axb, [0.0], color = COL_GRAY, linestyle = :dash, linewidth = 0.8)

    for (ax, key) in ((axa, :ratio), (axb, :dnudx))
        scatter!(ax, [r.nu0 for r in on_r], [getproperty(r, key) for r in on_r],
                 color = COL_ON, marker = :circle, markersize = 5)
        scatter!(ax, [r.nu0 for r in off_r], [getproperty(r, key) for r in off_r],
                 color = COL_OFF, marker = :rect, markersize = 5)
        scatter!(ax, [r.nu0 for r in pol_r], [getproperty(r, key) for r in pol_r],
                 color = :transparent, strokecolor = COL_ON, strokewidth = 1.0,
                 marker = :diamond, markersize = 6.5)
    end

    ylims!(axa, 0.3, 1.1)
    text!(axa, NU_CO + 60, 0.62, text = "C=O", align = (:left, :center),
          fontsize = 7, color = COL_GRAY)
    text!(axa, pol_nus[2] + 100, 0.445, text = "polaritons",
          align = (:left, :center), fontsize = 7, color = COL_ON)
    text!(axb, pol_nus[2] + 100, 12.0, text = "level repulsion:\nsign flips across band",
          align = (:left, :center), fontsize = 6.5, color = COL_GRAY)

    # Legend built from proxy markers (entries shared by both panels).
    el_on = MarkerElement(color = COL_ON, marker = :circle, markersize = 5)
    el_off = MarkerElement(color = COL_OFF, marker = :rect, markersize = 5)
    el_pol = MarkerElement(color = :transparent, strokecolor = COL_ON,
                           strokewidth = 1.0, marker = :diamond, markersize = 6.5)
    axislegend(axa, [el_on, el_off, el_pol],
               ["on-resonance cavity", "off-resonance cavity", "polariton pair"],
               position = :rb)

    panel_label!(fig, 1, 1, "(a)")
    panel_label!(fig, 2, 1, "(b)")
    rowgap!(fig.layout, 4)
    resize_to_layout!(fig)
    save_paper(fig, "fig2")
end
