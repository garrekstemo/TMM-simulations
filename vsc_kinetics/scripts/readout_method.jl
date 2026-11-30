# Script 5: realistic readout emulation - inhomogeneous broadening and the
# raw-argmax mode tracker.
#
# Purpose: compare three readouts of the ~4600 cm-1 probe mode under scenario
# S1: (a) Lorentzian + baseline fit on the ideal single-gap cavity, (b) the
# same fit on a cavity whose liquid-layer thickness is Gaussian-distributed
# across the FTIR spot (sigma_L = 0.2 um, incoherent intensity average), and
# (c) a Hirai-style emulation - broadened spectrum convolved with a Gaussian
# instrument lineshape and tracked by the raw argmax grid point with no
# interpolation. The papers track "the wavenumber maximum of the kth cavity
# mode" (LabVIEW peak-maximum detection), i.e. readout (c).
#
# Key physics fact: an incoherent average over mirror spacing broadens each
# mode by roughly FWHM = 2.355 * nu * sigma_L / L (width proportional to nu)
# without moving the envelope center of a symmetric distribution, so a
# center-tracking readout is largely insensitive to the broadening; argmax
# tracking adds quantization noise set by the sampling grid.
#
# Assumptions stated: the 4 cm-1 instrument-lineshape FWHM and the 1.0 cm-1
# sampling grid are assumptions; the papers do not state the FTIR resolution.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid, L (Gaussian-distributed for b, c) | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/readout_method.jl
#
# The --gcthreads=1 flag is required: with parallel GC threads (the 1.12
# default) the allocation-heavy threaded thickness sweep crashes inside
# jl_parallel_gc_threadfun. Single-GC-thread runs are stable.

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

const ILS_FWHM = 4.0
nus_probe = collect(4200.0:0.25:5000.0)
nus_coup = collect(1350.0:0.25:2050.0)
scen = "S1"

t_wall = time()

# 1. Broadening verification: bare on-resonance mode at 1703.
T_bare_broad = broadened_transmittance(nus_coup, 0.0, NBG0, L_on)
pkb = find_peaks(nus_coup, T_bare_broad; min_prom = 1e-3)
pk1703 = pkb[argmin(abs.([p.nu for p in pkb] .- NU0C))]
println("broadened bare mode near 1703: nu = $(round(pk1703.nu, digits = 2)) cm-1, " *
        "FWHM = $(round(pk1703.fwhm, digits = 1)) cm-1, Q = $(round(pk1703.nu / pk1703.fwhm, digits = 1))")
println("(Hirai reference: FWHM ~50 cm-1, Q ~30; sigma_L = 0.2 um as specified overshoots that)")

# 2. Time series. Ideal and broadened probe-window spectra for both cavities,
# broadened coupled-window spectra for the on-resonance cavity. Last entry of
# each list is the x = 1 calibration spectrum.
xs_run = [x_true(t) for t in TS]
xs_all = vcat(xs_run, 1.0)

function series_ideal(nus, L)
    [transmittance(nus, A0 * (1 - x), scenario_nbg(scen, x), L) for x in xs_all]
end
function series_broad(nus, L)
    [broadened_transmittance(nus, A0 * (1 - x), scenario_nbg(scen, x), L) for x in xs_all]
end

ideal_p = Dict("onres" => series_ideal(nus_probe, L_on), "offres" => series_ideal(nus_probe, L_off))
broad_p = Dict("onres" => series_broad(nus_probe, L_on), "offres" => series_broad(nus_probe, L_off))
broad_c = series_broad(nus_coup, L_on)
println("spectra done: $(round(time() - t_wall, digits = 1)) s")

# Coupled-region reality check: is the polariton doublet resolved once the
# spot average and the instrument lineshape are applied?
for (label, T) in (("t = 0", broad_c[1]), ("t = 30 min", broad_c[end-1]))
    Tc = convolve_gaussian(nus_coup, T; fwhm = ILS_FWHM)
    pks = [p for p in find_peaks(nus_coup, Tc; min_prom = 1e-4) if 1550 <= p.nu <= 1850]
    println("broadened+ILS coupled region, $(label): $(length(pks)) peak(s) in 1550-1850: " *
            join([string(round(p.nu, digits = 1)) for p in pks], " "))
end

# 3. Readouts. The probe is designated ONCE per cavity as the ideal-cavity
# peak nearest 4600 cm-1 at t = 0; readouts (b) and (c) track the feature
# nearest that designation so all three follow the same physical mode.
function fit_readout(nus, spectra, nu_des)
    run = spectra[1:end-1]
    tr = track_modes(nus, run; min_prom = MIN_PROM)
    labels = tr.positions[1, :]
    jp = argmin(abs.(labels .- nu_des))
    nu_inf = calibration_positions(nus, spectra[end], tr.positions[end, :]; min_prom = MIN_PROM)
    readout(TS, tr.positions[:, jp], nu_inf[jp])
end

# Raw-argmax tracker: convolve with the instrument lineshape, resample on a
# coarse uniform grid, take the argmax grid point within half an FSR of the
# previous position. No interpolation, matching the LabVIEW peak-maximum
# detection.
function argmax_track(nus, spectra, nu_des; dsub = 1.0)
    stride = round(Int, dsub / (nus[2] - nus[1]))
    idx = 1:stride:length(nus)
    nus_r = nus[idx]
    prev = nu_des
    pos = Float64[]
    for T in spectra
        Tc = convolve_gaussian(nus, T; fwhm = ILS_FWHM)[idx]
        sel = findall(v -> abs(v - prev) <= 0.5 * FSR_on, nus_r)
        p = nus_r[sel[argmax(Tc[sel])]]
        push!(pos, p)
        prev = p
    end
    (run = pos[1:end-1], nu_inf = pos[end])
end

function argmax_readout(nus, spectra, nu_des; dsub = 1.0)
    tk = argmax_track(nus, spectra, nu_des; dsub)
    readout(TS, tk.run, tk.nu_inf)
end

rms_resid(r) = sqrt(sum(abs2, r.y .- (r.intercept .+ r.kappa_app .* TS)) / length(TS))

results = Dict{Tuple{String, String}, Any}()
for cname in ("onres", "offres")
    tr0 = find_refined(nus_probe, ideal_p[cname][1]; min_prom = MIN_PROM)
    nu_des = nearest_peak(tr0, 4600.0).nu
    results[(cname, "a_ideal_fit")] = fit_readout(nus_probe, ideal_p[cname], nu_des)
    results[(cname, "b_broad_fit")] = fit_readout(nus_probe, broad_p[cname], nu_des)
    results[(cname, "c_argmax_1.0")] = argmax_readout(nus_probe, broad_p[cname], nu_des; dsub = 1.0)
    results[(cname, "c_argmax_0.5")] = argmax_readout(nus_probe, broad_p[cname], nu_des; dsub = 0.5)
end

readouts = ["a_ideal_fit", "b_broad_fit", "c_argmax_1.0", "c_argmax_0.5"]
println("\nreadout comparison (scenario S1, probe near 4600 cm-1):")
println("cavity   readout        nu0 (cm-1)   nu_inf (cm-1)   kappa_app    kappa_app/kappa   RMS resid")
rows = Vector{Vector{Any}}()
for cname in ("onres", "offres"), rd in readouts
    r = results[(cname, rd)]
    rr = rms_resid(r)
    println("$(rpad(cname, 9))$(rpad(rd, 15))$(rpad(round(r.nu0, digits = 2), 13))" *
            "$(rpad(round(r.nu_inf, digits = 2), 16))$(rpad(round(r.kappa_app, sigdigits = 5), 13))" *
            "$(rpad(round(r.kappa_app / KAPPA_TRUE, sigdigits = 5), 18))$(round(rr, sigdigits = 3))")
    push!(rows, [cname, rd, round(r.nu0, digits = 3), round(r.nu_inf, digits = 3),
                 round(r.kappa_app, sigdigits = 6), round(r.kappa_app / KAPPA_TRUE, sigdigits = 6),
                 round(rr, sigdigits = 4)])
end
for rd in readouts
    ratio = results[("offres", rd)].kappa_app / results[("onres", rd)].kappa_app
    println("$(rd): kappa_app(off)/kappa_app(on) = $(round(ratio, sigdigits = 5))")
    push!(rows, ["ratio_off_over_on", rd, "", "", "", round(ratio, sigdigits = 6), ""])
end
write_csv(joinpath(datadir, "readout_method.csv"),
          "cavity,readout,nu0,nu_inf,kappa_app,kappa_app_over_kappa,rms_resid", rows)

# Checks.
for cname in ("onres", "offres")
    ka = results[(cname, "a_ideal_fit")].kappa_app
    kb = results[(cname, "b_broad_fit")].kappa_app
    println("check: $(cname) broadened-fit vs ideal-fit kappa_app differs by " *
            "$(round(100 * abs(kb - ka) / ka, sigdigits = 3)) %")
end
for cname in ("onres", "offres"), rd in ("c_argmax_1.0", "c_argmax_0.5")
    tk = argmax_track(nus_probe, broad_p[cname],
                      results[(cname, "a_ideal_fit")].nu0; dsub = rd == "c_argmax_1.0" ? 1.0 : 0.5)
    nut = tk.run
    nonmono = count(diff(nut) .> 0)
    println("check: $(cname) $(rd) track: $(nonmono) upward step(s) of $(length(nut) - 1) " *
            "(red drift expected; plateaus allowed)")
end

# Figure 7: the three readouts on the on-resonance cavity.
set_theme!(fontsize = 13)
col_a = RGBf(0.12, 0.47, 0.85)
col_b = RGBf(0.84, 0.13, 0.22)
col_c = RGBf(0.15, 0.55, 0.25)

fig7 = Figure(size = (1000, 440))
ax7a = Axis(fig7[1, 1]; xlabel = "Time (min)", ylabel = "ν(t) − ν₀ (cm⁻¹)",
            title = "Probe-mode tracks, on-res, S1")
for (rd, col, lab) in (("a_ideal_fit", col_a, "(a) ideal, Lorentzian fit"),
                       ("b_broad_fit", col_b, "(b) broadened, Lorentzian fit"))
    r = results[("onres", rd)]
    nut = r.nu0 .- r.x_app .* (r.nu0 - r.nu_inf)
    lines!(ax7a, TS, nut .- r.nu0, color = col, linewidth = 1.6, label = lab)
end
tkc = argmax_track(nus_probe, broad_p["onres"], results[("onres", "a_ideal_fit")].nu0; dsub = 1.0)
stairs!(ax7a, TS, tkc.run .- tkc.run[1], color = col_c, linewidth = 1.4,
        label = "(c) broadened + ILS, argmax on 1 cm⁻¹ grid")
axislegend(ax7a; position = :rt, framevisible = false, labelsize = 10)

ax7b = Axis(fig7[1, 2]; xlabel = "Time (min)", ylabel = "1 / (1 − x_app)",
            title = "Second-order linearization")
for (rd, col, lab) in (("a_ideal_fit", col_a, "(a)"), ("b_broad_fit", col_b, "(b)"),
                       ("c_argmax_1.0", col_c, "(c)"))
    r = results[("onres", rd)]
    scatter!(ax7b, TS, r.y, color = col, markersize = 6, label = lab)
    lines!(ax7b, TS, r.intercept .+ r.kappa_app .* TS, color = col, linewidth = 1.1)
end
lines!(ax7b, TS, 1 .+ KAPPA_TRUE .* TS, color = :black, linestyle = :dash, label = "true")
axislegend(ax7b; position = :lt, framevisible = false, labelsize = 10)
save(joinpath(figdir, "7_readout_methods.png"), fig7; px_per_unit = 2)
save(joinpath(figdir, "7_readout_methods.pdf"), fig7)

# Figure 8: kappa ratio grouped by readout and cavity.
fig8 = Figure(size = (640, 440))
ax8 = Axis(fig8[1, 1]; ylabel = "κ_app / κ_true",
           title = "Readout method vs apparent rate, S1",
           xticks = (1:length(readouts), ["(a) ideal fit", "(b) broad fit",
                                          "(c) argmax 1.0", "(c) argmax 0.5"]))
hlines!(ax8, [1.0], color = :gray, linewidth = 0.8)
for (cname, col, dx) in (("onres", col_a, -0.1), ("offres", col_b, 0.1))
    ys = [results[(cname, rd)].kappa_app / KAPPA_TRUE for rd in readouts]
    scatter!(ax8, (1:length(readouts)) .+ dx, ys, color = col, markersize = 11, label = cname)
end
axislegend(ax8; position = :rt, framevisible = false, labelsize = 11)
save(joinpath(figdir, "8_readout_kappa.png"), fig8; px_per_unit = 2)
save(joinpath(figdir, "8_readout_kappa.pdf"), fig8)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
