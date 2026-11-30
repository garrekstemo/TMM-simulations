# Script 9: sigma_L sensitivity of the bystander-band probe readouts.
#
# Purpose: the sigma_L = 0.2 um spot inhomogeneity used so far comes from
# Hirai's stated +-0.2 um; Michon & Simpkins (JACS 2024, 146, 30596) measured
# the within-spot path-length spread of the same class of screw-clamped cell
# as L_FWHM ~ 90-200 nm, i.e. Gaussian sigma ~ 40-85 nm, so 0.2 um is likely
# 2-4x too broad. This driver reruns the Script 7 readout comparison (band
# set x1, both cavities, readouts (b) broadened line fit and (c) argmax on a
# 1.0 cm-1 grid after the 4 cm-1 instrument lineshape) at sigma_L = 55 nm
# (Michon-grounded) and 120 nm (targeted at the Hirai-observed ~50 cm-1 bare
# mode FWHM); the sigma_L = 200 nm results are reused from
# data/bystander_bands.csv, not recomputed. Readout (a) is sigma-independent.
#
# Key physics fact: the band-pinning artifacts scale with how far the
# broadened mode envelope overlaps neighboring bands, so they grow with
# sigma_L; at the Michon-grounded spread the envelope FWHM at the probe is
# ~3x smaller than at 200 nm and the readout should sit much closer to the
# ideal-cavity values.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid + bands, L_on or L_off | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/bystander_sigma.jl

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

sigmas_new = [0.055, 0.120]
sigma_reuse = 0.200
nus_w = collect(4000.0:0.25:5100.0)
nus_c = collect(1350.0:0.25:2050.0)
au_w = material_nk(AU, nus_w)
zn_w = material_nk(ZNSE, nus_w)
xs_all = vcat([x_true(t) for t in TS], 1.0)

t_wall = time()

# Bare-mode width at 1703 for all three sigmas (cheap; same 61-point method).
function bare_width(sigma)
    T = broadened_transmittance(nus_c, 0.0, NBG0, L_on; sigma, npts = 61)
    pks = find_peaks(nus_c, T; min_prom = 1e-3)
    pk = pks[argmin(abs.([p.nu for p in pks] .- NU0C))]
    (fwhm = pk.fwhm, Q = pk.nu / pk.fwhm)
end
widths = Dict(s => bare_width(s) for s in vcat(sigmas_new, sigma_reuse))
for s in vcat(sigmas_new, sigma_reuse)
    w = widths[s]
    println("sigma_L = $(round(1000 * s, digits = 0)) nm: bare 1703 FWHM = " *
            "$(round(w.fwhm, digits = 1)) cm-1, Q = $(round(w.Q, digits = 1))")
end
flush(stdout)

# New-sigma readouts, band set x1, identical pipeline to bystander_bands.jl.
results = Dict{Tuple{Float64, String, String}, Any}()
for (cname, L, fsr) in (("onres", L_on, FSR_on), ("offres", L_off, FSR_off))
    osc(x) = oscillator_set(x, A0)
    ideal0 = transmittance_osc(nus_w, osc(0.0), NBG0, L; au_nk = au_w, zn_nk = zn_w)
    nu_des = nearest_peak(find_refined(nus_w, ideal0; min_prom = MIN_PROM), 4600.0).nu
    for sigma in sigmas_new
        broad = [broadened_transmittance_osc(nus_w, osc(x), NBG0 + DNBG * x, L;
                                             sigma, npts = 61, au_nk = au_w, zn_nk = zn_w)
                 for x in xs_all]
        rb = fit_readout_probe(TS, nus_w, broad, nu_des; presmooth = 15.0)
        rc = argmax_probe(TS, nus_w, broad, nu_des, fsr; dsub = 1.0)
        results[(sigma, cname, "b")] = rb.ro
        results[(sigma, cname, "c")] = rc
        rb.flagged && println("warning: $(cname) sigma $(sigma) fit tracking flagged")
        println("$(cname) sigma $(sigma) done, $(round(time() - t_wall, digits = 1)) s")
        flush(stdout)
    end
end

# sigma = 0.200 rows reused from the Script 7 output.
for line in readlines(joinpath(datadir, "bystander_bands.csv"))
    s = split(line, ',')
    length(s) == 7 || continue
    s[1] in ("onres", "offres") || continue
    s[2] == "1.0" || continue
    s[3] in ("b", "c") || continue
    results[(sigma_reuse, String(s[1]), String(s[3]))] =
        (nu0 = parse(Float64, s[4]), nu_inf = parse(Float64, s[5]),
         kappa_app = parse(Float64, s[6]))
end

# Table, CSV, off/on ratios.
allsig = vcat(sigmas_new, sigma_reuse)
println("\nsigma_L sensitivity (band set x1), kappa_app/kappa:")
println("sigma (nm)   FWHM@1703   Q      cavity   readout   nu0 (cm-1)   kappa_app/kappa")
rows = Vector{Vector{Any}}()
for sigma in allsig, cname in ("onres", "offres"), rd in ("b", "c")
    r = results[(sigma, cname, rd)]
    ratio = r.kappa_app / KAPPA_TRUE
    w = widths[sigma]
    println("$(rpad(round(1000 * sigma, digits = 0), 13))$(rpad(round(w.fwhm, digits = 1), 12))" *
            "$(rpad(round(w.Q, digits = 1), 7))$(rpad(cname, 9))$(rpad(rd, 10))" *
            "$(rpad(round(r.nu0, digits = 2), 13))$(round(ratio, sigdigits = 5))")
    push!(rows, [round(1000 * sigma, digits = 1), round(w.fwhm, digits = 2),
                 round(w.Q, digits = 1), cname, rd, round(r.nu0, digits = 3),
                 round(r.nu_inf, digits = 3), round(r.kappa_app, sigdigits = 6),
                 round(ratio, sigdigits = 6)])
end
for sigma in allsig, rd in ("b", "c")
    onoff = results[(sigma, "offres", rd)].kappa_app / results[(sigma, "onres", rd)].kappa_app
    println("sigma $(round(1000 * sigma, digits = 0)) nm, readout $(rd): off/on = " *
            "$(round(onoff, sigdigits = 5))")
    push!(rows, [round(1000 * sigma, digits = 1), "", "", "ratio_off_over_on", rd, "", "", "",
                 round(onoff, sigdigits = 6)])
end
write_csv(joinpath(datadir, "bystander_sigma.csv"),
          "sigma_nm,bare_fwhm_1703,bare_Q_1703,cavity,readout,nu0,nu_inf,kappa_app,kappa_app_over_kappa",
          rows)

# Figure 13: kappa ratio vs sigma_L with no-band reference lines.
set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)
ref_noband = Dict(("onres", "b") => 1.0123, ("offres", "b") => 1.0196,
                  ("onres", "c") => 1.0164, ("offres", "c") => 1.0271)

fig13 = Figure(size = (640, 460))
ax13 = Axis(fig13[1, 1]; xlabel = "σ_L (nm)", ylabel = "κ_app / κ_true",
            title = "Band-artifact size vs spot inhomogeneity (×1 bands, S1)",
            xticks = [55, 120, 200])
hlines!(ax13, [1.0], color = :gray, linewidth = 0.8)
for (cname, col) in (("onres", col_on), ("offres", col_off)), (rd, ls, mk) in
    (("b", :solid, :circle), ("c", :dot, :diamond))
    ys = [results[(s, cname, rd)].kappa_app / KAPPA_TRUE for s in allsig]
    scatterlines!(ax13, 1000 .* allsig, ys, color = col, linestyle = ls, marker = mk,
                  markersize = 10, linewidth = 1.4, label = "$(cname), ($(rd))")
    hlines!(ax13, [ref_noband[(cname, rd)]], color = (col, 0.35), linestyle = :dash,
            linewidth = 0.9)
end
lines!(ax13, [NaN], [NaN], color = (:gray, 0.6), linestyle = :dash,
       label = "no-band references (σ = 200 nm)")
axislegend(ax13; position = :lt, framevisible = false, labelsize = 10)
save(joinpath(figdir, "13_sigma_sensitivity.png"), fig13; px_per_unit = 2)
save(joinpath(figdir, "13_sigma_sensitivity.pdf"), fig13)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
