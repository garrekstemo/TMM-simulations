# Script 8: action-spectrum emulation - apparent rate vs cavity tuning.
#
# Purpose: emulate the Hirai Fig. 2g protocol in pure linear optics. The
# cavity length is scanned over L_on * (1 +- 1/10), sweeping the mode-5
# detuning delta = nu_5,bare(L) - 1703 across roughly +-1 FSR of the C=O
# band. At every L the full 31-step S1 kinetics plus x = 1 calibration is run
# with the bystander-band medium, spectra are thickness-broadened
# (sigma_L = 0.2 um), the probe is chosen as the experimenter would (the
# broadened t = 0 transmission peak nearest 4600 cm-1), and kappa_app is
# extracted by (b) Lorentzian fit and (c) 1.0 cm-1 argmax after the 4 cm-1
# instrument lineshape. A no-band control isolates band-induced structure; a
# x3 decaying-amplitude variant bounds the literature intensity uncertainty.
# If kappa_app(delta) traces the C=O absorption profile without any coupling
# physics beyond linear optics, the action-spectrum readout is not specific
# to VSC.
#
# Key physics fact: scanning L moves the whole mode ladder, so the CHOSEN
# probe hops between mode orders and slides across the NIR bystander bands;
# any structure in kappa_app(delta) can therefore come either from the C=O
# detuning itself (at delta = 0) or from probe-band crossings at unrelated
# delta values - Figure 12 separates the two.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid + bands, L scanned | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/action_scan.jl

include(joinpath(@__DIR__, "model.jl"))

using CairoMakie
CairoMakie.activate!()

figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)
datadir = joinpath(@__DIR__, "..", "data")

setup = read_setup(joinpath(datadir, "cavity_setup.csv"))
L_on = setup["L_on_um"]
A0 = setup["A0"]
FSR_on = setup["FSR_on_cm1"]

n_L = 21
Lgrid = collect(L_on .* range(0.9, 1.1, length = n_L))

# Scan-point spectra: 4100-5000 cm-1 at 0.5 cm-1 step (relaxed from 0.25 to
# keep the 21 x 3 x 32 spectra of the scan inside the runtime budget),
# 61-point thickness quadrature. The residual quadrature ripple (~5e-4 on the
# envelope) still exceeds the raw prominence threshold, so peak finding on
# broadened spectra uses a 15 cm-1 Gaussian pre-smoothing (fit still on raw
# data; see find_refined).
nus_s = collect(4100.0:0.5:5000.0)
au_nk = material_nk(AU, nus_s)
zn_nk = material_nk(ZNSE, nus_s)
xs_all = vcat([x_true(t) for t in TS], 1.0)

t_wall = time()

# 1. Detuning per L from the bare ideal cavity (A = 0, no bands, flat n_bg).
nus_d = collect(1400.0:0.25:2000.0)
function delta_of(L)
    T = transmittance(nus_d, 0.0, NBG0, L)
    pred = NU0C * L_on / L
    nearest_peak(find_refined(nus_d, T; min_prom = MIN_PROM), pred).nu - NU0C
end
deltas = [delta_of(L) for L in Lgrid]
println("delta range: $(round(minimum(deltas), digits = 1)) to $(round(maximum(deltas), digits = 1)) cm-1")
flush(stdout)

# 2. Scan.
variants = [(name = "band", bands = true, scale = 1.0),
            (name = "control", bands = false, scale = 1.0),
            (name = "band3", bands = true, scale = 3.0)]

records = Dict{Tuple{Int, String}, Any}()
for (iL, L) in enumerate(Lgrid)
    fsr_L = FSR_on * L_on / L
    for v in variants
        osc(x) = oscillator_set(x, A0; bands = v.bands, scale_dec = v.scale)
        broad = [broadened_transmittance_osc(nus_s, osc(x), NBG0 + DNBG * x, L;
                                             npts = 61, au_nk, zn_nk) for x in xs_all]
        nu_des = nearest_peak(find_refined(nus_s, broad[1]; min_prom = MIN_PROM,
                                           presmooth = 15.0), 4600.0).nu
        rb = fit_readout_probe(TS, nus_s, broad, nu_des; presmooth = 15.0)
        rc = argmax_probe(TS, nus_s, broad, nu_des, fsr_L; dsub = 1.0)
        records[(iL, v.name)] = (nu0 = nu_des, kb = rb.ro.kappa_app, kc = rc.kappa_app,
                                 flagged = rb.flagged)
    end
    println("scan point $(iL)/$(n_L) (delta = $(round(deltas[iL], digits = 1))) done, " *
            "$(round(time() - t_wall, digits = 1)) s")
    flush(stdout)
end

# 3. Console table and CSV.
println("\naction scan (S1, kappa ratios kappa_app/kappa):")
println("L (um)    delta     nu0(band)   b_band    c_band    b_ctrl    c_ctrl    b_band3   c_band3")
rows = Vector{Vector{Any}}()
for iL in 1:n_L
    rb1 = records[(iL, "band")]
    rb0 = records[(iL, "control")]
    rb3 = records[(iL, "band3")]
    vals = [rb1.kb, rb1.kc, rb0.kb, rb0.kc, rb3.kb, rb3.kc] ./ KAPPA_TRUE
    println("$(rpad(round(Lgrid[iL], digits = 3), 10))$(rpad(round(deltas[iL], digits = 1), 10))" *
            "$(rpad(round(rb1.nu0, digits = 1), 12))" *
            join([rpad(round(v, sigdigits = 5), 10) for v in vals]))
    push!(rows, [round(Lgrid[iL], digits = 5), round(deltas[iL], digits = 3),
                 round(rb1.nu0, digits = 2), round(rb0.nu0, digits = 2), round(rb3.nu0, digits = 2),
                 [round(v, sigdigits = 6) for v in vals]...])
end
write_csv(joinpath(datadir, "action_scan.csv"),
          "L_um,delta,nu0_band,nu0_control,nu0_band3," *
          "ratio_b_band,ratio_c_band,ratio_b_control,ratio_c_control,ratio_b_band3,ratio_c_band3",
          rows)

function modulation(name, key)
    vals = [getproperty(records[(iL, name)], key) / KAPPA_TRUE for iL in 1:n_L]
    (lo = minimum(vals), hi = maximum(vals), depth = maximum(vals) / minimum(vals))
end
println("\nmodulation depth max/min of kappa_app(delta):")
for name in ("band", "control", "band3"), (key, lab) in ((:kb, "fit"), (:kc, "argmax"))
    m = modulation(name, key)
    println("  $(rpad(name, 9))$(rpad(lab, 8))min $(round(m.lo, sigdigits = 5))  " *
            "max $(round(m.hi, sigdigits = 5))  depth $(round(m.depth, sigdigits = 4))")
end

i0 = argmin(abs.(deltas))
i155m = argmin(abs.(deltas .+ 155.0))
i155p = argmin(abs.(deltas .- 155.0))
println("\nvalues at delta = $(round(deltas[i0], digits = 1)) / $(round(deltas[i155m], digits = 1)) / " *
        "$(round(deltas[i155p], digits = 1)) cm-1 (band, fit | argmax):")
for i in (i0, i155m, i155p)
    r = records[(i, "band")]
    println("  delta $(round(deltas[i], digits = 1)): $(round(r.kb / KAPPA_TRUE, sigdigits = 5)) | " *
            "$(round(r.kc / KAPPA_TRUE, sigdigits = 5)), probe nu0 = $(round(r.nu0, digits = 1))")
end

# 4. Figures.
set_theme!(fontsize = 13)
col_band = RGBf(0.12, 0.47, 0.85)
col_ctrl = RGBf(0.45, 0.45, 0.45)
col_b3 = RGBf(0.84, 0.13, 0.22)
col_dec = RGBf(0.15, 0.55, 0.25)
col_con = RGBf(0.55, 0.35, 0.75)

lorentz_dip(d, depth) = 1 - depth * (GAMMA / 2)^2 / (d^2 + (GAMMA / 2)^2)

fig11 = Figure(size = (1060, 460))
for (ip, (key, lab)) in enumerate(((:kb, "(b) Lorentzian fit"), (:kc, "(c) argmax 1.0 cm⁻¹")))
    ax = Axis(fig11[1, ip]; xlabel = "Detuning δ = ν₅ − 1703 (cm⁻¹)", ylabel = "κ_app / κ_true",
              title = lab)
    hlines!(ax, [1.0], color = :gray, linewidth = 0.8)
    vlines!(ax, [0.0], color = :gray, linestyle = :dash, linewidth = 0.8)
    for (name, col, mk) in (("control", col_ctrl, :circle), ("band", col_band, :circle),
                            ("band3", col_b3, :diamond))
        ys = [getproperty(records[(iL, name)], key) / KAPPA_TRUE for iL in 1:n_L]
        scatterlines!(ax, deltas, ys, color = col, marker = mk, markersize = 8,
                      linewidth = 1.0, label = name)
    end
    ys1 = [getproperty(records[(iL, "band")], key) / KAPPA_TRUE for iL in 1:n_L]
    dd = collect(range(minimum(deltas), maximum(deltas), length = 300))
    lines!(ax, dd, lorentz_dip.(dd, 1 - minimum(ys1)), color = :black, linestyle = :dash,
           linewidth = 1.0, label = "C=O profile (inverted, scaled)")
    ylims!(ax, -0.5, 3.0)
    axislegend(ax; position = :rb, framevisible = false, labelsize = 9)
end
Label(fig11[0, :], "×3 fit outliers (to ±70, vanishing calibration denominator) are clipped; full values in data/action_scan.csv",
      fontsize = 10, color = :gray)
save(joinpath(figdir, "11_action_scan.png"), fig11; px_per_unit = 2)
save(joinpath(figdir, "11_action_scan.pdf"), fig11)

fig12 = Figure(size = (640, 460))
ax12 = Axis(fig12[1, 1]; xlabel = "Detuning δ (cm⁻¹)", ylabel = "Chosen probe ν₀ at t = 0 (cm⁻¹)",
            title = "Probe choice vs band positions")
for b in BANDS_DECAYING
    4100 <= b.nu <= 5000 && hlines!(ax12, [b.nu], color = (col_dec, 0.6), linewidth = 1.0)
end
for b in BANDS_CONSTANT
    4100 <= b.nu <= 5000 && hlines!(ax12, [b.nu], color = (col_con, 0.6), linestyle = :dash,
                                    linewidth = 1.0)
end
scatterlines!(ax12, deltas, [records[(iL, "band")].nu0 for iL in 1:n_L], color = col_band,
              markersize = 8, linewidth = 1.0, label = "probe (band medium)")
lines!(ax12, [NaN], [NaN], color = col_dec, label = "decaying band")
lines!(ax12, [NaN], [NaN], color = col_con, linestyle = :dash, label = "constant band")
axislegend(ax12; position = :rt, framevisible = false, labelsize = 10)
save(joinpath(figdir, "12_probe_landscape.png"), fig12; px_per_unit = 2)
save(joinpath(figdir, "12_probe_landscape.pdf"), fig12)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
