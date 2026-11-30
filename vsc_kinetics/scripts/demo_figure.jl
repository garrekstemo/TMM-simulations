# Script 10: self-contained demonstration figure for the headline claim.
#
# Purpose: one two-panel figure a viewer can understand without any other
# context. Configuration: bystander bands x1, scenario S1, sigma_L = 120 nm
# (the value whose broadened bare mode matches the Hirai-observed ~50 cm-1
# linewidth), both cavities, readout (c) - raw argmax on a 1.0 cm-1 grid
# after a 4 cm-1 instrument lineshape, the Hirai tracking method. Panel (a)
# shows WHERE each cavity's probe mode sits relative to the NIR bands; panel
# (b) shows the resulting second-order plots diverging although the true
# kinetics are identical in both cavities.
#
# Key physics fact: the on-resonance cavity geometry places its ~4600 cm-1
# probe mode on the fading 4400-4540 cm-1 band group while the off-resonance
# geometry places its probe in a quiet region; the same linear-optics readout
# then returns different apparent rate constants for identical chemistry.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid + bands, L_on or L_off | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/demo_figure.jl

include(joinpath(@__DIR__, "model.jl"))

using CairoMakie
CairoMakie.activate!()

figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)
datadir = joinpath(@__DIR__, "..", "data")

setup = read_setup(joinpath(datadir, "cavity_setup.csv"))
L_on = setup["L_on_um"]
L_off = setup["L_off_um"]
A0 = setup["A0"]
FSR_on = setup["FSR_on_cm1"]
FSR_off = setup["FSR_off_cm1"]

sigma = 0.120
nus_w = collect(4200.0:0.25:4900.0)
au_w = material_nk(AU, nus_w)
zn_w = material_nk(ZNSE, nus_w)
xs_all = vcat([x_true(t) for t in TS], 1.0)

t_wall = time()

osc(x) = oscillator_set(x, A0)
demo = Dict{String, Any}()
for (cname, L, fsr) in (("onres", L_on, FSR_on), ("offres", L_off, FSR_off))
    broad = [broadened_transmittance_osc(nus_w, osc(x), NBG0 + DNBG * x, L;
                                         sigma, npts = 61, au_nk = au_w, zn_nk = zn_w)
             for x in xs_all]
    ideal0 = transmittance_osc(nus_w, osc(0.0), NBG0, L; au_nk = au_w, zn_nk = zn_w)
    nu_des = nearest_peak(find_refined(nus_w, ideal0; min_prom = MIN_PROM), 4600.0).nu
    rc = argmax_probe(TS, nus_w, broad, nu_des, fsr; dsub = 1.0)
    demo[cname] = (T0 = broad[1], rc = rc)
    println("$(cname) done, $(round(time() - t_wall, digits = 1)) s")
    flush(stdout)
end

k_on = demo["onres"].rc.kappa_app
k_off = demo["offres"].rc.kappa_app
onoff = k_off / k_on
println("kappa_app/kappa: on-res $(round(k_on / KAPPA_TRUE, sigdigits = 5)), " *
        "off-res $(round(k_off / KAPPA_TRUE, sigdigits = 5)), off/on = $(round(onoff, sigdigits = 5))")
println("(bystander_sigma reference at sigma = 120 nm, window 4000-5100: 0.300 / 0.870 -> 2.90)")

set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)
col_dec = RGBf(0.15, 0.55, 0.25)
col_con = RGBf(0.55, 0.35, 0.75)

fig = Figure(size = (1120, 500))
Label(fig[0, :], "Identical chemistry in both cavities - the divergence below is readout artifact only",
      fontsize = 15, font = :bold)

axa = Axis(fig[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance (offset)",
           title = "(a) Where each cavity's probe mode sits")
T_on0 = demo["onres"].T0
T_off0 = demo["offres"].T0
dy = 1.15 * maximum(T_on0)
for b in BANDS_DECAYING
    4200 <= b.nu <= 4900 && vlines!(axa, [b.nu], color = (col_dec, 0.65), linewidth = 1.4)
end
for b in BANDS_CONSTANT
    4200 <= b.nu <= 4900 && vlines!(axa, [b.nu], color = (col_con, 0.55), linestyle = :dash,
                                    linewidth = 1.2)
end
lines!(axa, nus_w, T_on0, color = col_on, linewidth = 1.4, label = "on-res cavity")
lines!(axa, nus_w, T_off0 .+ dy, color = col_off, linewidth = 1.4, label = "off-res cavity (offset)")
for (cname, T, off) in (("onres", T_on0, 0.0), ("offres", T_off0, dy))
    nu_p = demo[cname].rc.nu0
    ip = argmin(abs.(nus_w .- nu_p))
    scatter!(axa, [nu_p], [T[ip] + off], color = :black, markersize = 13, marker = :dtriangle)
    text!(axa, nu_p, T[ip] + off + 0.06 * dy, text = "probe", align = (:center, :bottom),
          fontsize = 11)
end
lines!(axa, [NaN], [NaN], color = col_dec, label = "bands that fade with reactant")
lines!(axa, [NaN], [NaN], color = col_con, linestyle = :dash, label = "bands that stay constant")
axislegend(axa; position = :lt, framevisible = false, labelsize = 10)

axb = Axis(fig[1, 2]; xlabel = "Time (min)", ylabel = "1 / (1 − x_app)",
           title = "(b) Second-order plots from the peak-maximum readout")
for (cname, col, lab) in (("onres", col_on, "on-res"), ("offres", col_off, "off-res"))
    r = demo[cname].rc
    scatterlines!(axb, TS, r.y, color = col, markersize = 7, linewidth = 1.0, label = lab)
    lines!(axb, TS, r.intercept .+ r.kappa_app .* TS, color = col, linewidth = 1.4)
end
lines!(axb, TS, 1 .+ KAPPA_TRUE .* TS, color = :black, linestyle = :dash, linewidth = 1.4,
       label = "true (identical in both cavities)")
text!(axb, 1.0, 1 + KAPPA_TRUE * 30 * 0.92,
      text = "κ_app/κ: on-res $(round(k_on / KAPPA_TRUE, digits = 2)), " *
             "off-res $(round(k_off / KAPPA_TRUE, digits = 2))\n" *
             "apparent off/on ratio $(round(onoff, digits = 2))",
      align = (:left, :top), fontsize = 12)
axislegend(axb; position = :rb, framevisible = false, labelsize = 10)

save(joinpath(figdir, "14_demonstration.png"), fig; px_per_unit = 2)
save(joinpath(figdir, "14_demonstration.pdf"), fig)
println("total wall time: $(round(time() - t_wall, digits = 1)) s")
