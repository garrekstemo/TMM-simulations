# Script 12: probe readout with the MEASURED bystander-band positions.
#
# Purpose: newly found measured NIR band positions revise the estimated set in
# model.jl. Decaying: the nu(C=O)+nu(CH) doublet moves 4460/4540 -> 4400/4500
# (A = 36, Gamma = 30 each, unchanged otherwise). Constant: the single DCE CH2
# combination at 4400 (A = 700) becomes a measured doublet 4413 (A = 380) +
# 4441 (A = 420), Gamma = 40 each, and DCE 4200 moves to 4221 (A = 280,
# Gamma = 45). All other bands unchanged. This driver reruns the Script 9
# readout comparison at sigma_L = 120 nm only (the Hirai-linewidth-matched
# spread), scenario S1, both cavities, readouts (b) broadened Lorentzian +
# baseline fit and (c) argmax after the 4 cm-1 instrument lineshape on a
# 1.0 cm-1 grid. Variants: "measured" (the set above),
# "measured+strongvinyl" (vinyl 4485 amplitude 60 -> 120), and "estimated"
# (sigma = 120 rows read from data/bystander_sigma.csv, not recomputed).
#
# Key physics fact: in the measured set the strong CONSTANT DCE component at
# 4441 sits essentially on the on-res probe (~4431-4447 cm-1) while the
# fading nu(C=O)+nu(CH) doublet moves out to its wings at 4400/4500. A
# constant band carves a fixed dip in the broadened envelope (no
# x-dependence); the decaying wings pull the mode x-dependently through
# their dispersion tails. The artifact mix at the on-res probe therefore
# changes even though total band strength is nearly the same.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid + bands, L_on or L_off | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/bystander_measured.jl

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

sigma_L = 0.120
nus_w = collect(4000.0:0.25:5100.0)
au_w = material_nk(AU, nus_w)
zn_w = material_nk(ZNSE, nus_w)
xs_all = vcat([x_true(t) for t in TS], 1.0)

# Measured band set (names carried for the probe-neighborhood tables; the
# oscillator builder strips them).
const DEC_MEAS = [
    (name = "2nu(C=O)", nu = 3390.0, gam = 40.0, amp = 290.0),
    (name = "nu(C=O)+nu(CH)", nu = 4400.0, gam = 30.0, amp = 36.0),
    (name = "nu(C=O)+nu(CH)", nu = 4500.0, gam = 30.0, amp = 36.0),
    (name = "vinyl comb", nu = 4485.0, gam = 30.0, amp = 60.0),
    (name = "vinyl comb", nu = 4715.0, gam = 35.0, amp = 70.0),
    (name = "nu(O-H) consumed", nu = 3340.0, gam = 250.0, amp = 24000.0),
    (name = "nu(O-H) comb", nu = 4800.0, gam = 200.0, amp = 630.0),
]
const CON_MEAS = [
    (name = "DCE CH2 comb", nu = 4413.0, gam = 40.0, amp = 380.0),
    (name = "DCE CH2 comb", nu = 4441.0, gam = 40.0, amp = 420.0),
    (name = "DCE CH2 comb", nu = 4221.0, gam = 45.0, amp = 280.0),
    (name = "aromatic comb", nu = 4065.0, gam = 30.0, amp = 215.0),
    (name = "aromatic comb", nu = 4590.0, gam = 25.0, amp = 25.0),
    (name = "aromatic comb", nu = 4650.0, gam = 25.0, amp = 25.0),
    (name = "aromatic comb", nu = 4680.0, gam = 25.0, amp = 25.0),
    (name = "alkyl comb", nu = 4335.0, gam = 40.0, amp = 290.0),
    (name = "alkyl comb", nu = 4260.0, gam = 40.0, amp = 290.0),
]
const DEC_STRONG = [b.nu == 4485.0 ? (name = b.name, nu = b.nu, gam = b.gam, amp = 120.0) : b
                    for b in DEC_MEAS]

# Estimated set (model.jl BANDS_*) with names, for the neighborhood table of
# the reused sigma = 120 reference rows only.
const DEC_EST = [
    (name = "2nu(C=O)", nu = 3390.0, gam = 40.0, amp = 290.0),
    (name = "nu(C=O)+nu(CH)", nu = 4460.0, gam = 30.0, amp = 36.0),
    (name = "nu(C=O)+nu(CH)", nu = 4540.0, gam = 30.0, amp = 36.0),
    (name = "vinyl comb", nu = 4485.0, gam = 30.0, amp = 60.0),
    (name = "vinyl comb", nu = 4715.0, gam = 35.0, amp = 70.0),
    (name = "nu(O-H) consumed", nu = 3340.0, gam = 250.0, amp = 24000.0),
    (name = "nu(O-H) comb", nu = 4800.0, gam = 200.0, amp = 630.0),
]
const CON_EST = [
    (name = "DCE CH2 comb", nu = 4400.0, gam = 40.0, amp = 700.0),
    (name = "DCE CH2 comb", nu = 4200.0, gam = 45.0, amp = 280.0),
    (name = "aromatic comb", nu = 4065.0, gam = 30.0, amp = 215.0),
    (name = "aromatic comb", nu = 4590.0, gam = 25.0, amp = 25.0),
    (name = "aromatic comb", nu = 4650.0, gam = 25.0, amp = 25.0),
    (name = "aromatic comb", nu = 4680.0, gam = 25.0, amp = 25.0),
    (name = "alkyl comb", nu = 4335.0, gam = 40.0, amp = 290.0),
    (name = "alkyl comb", nu = 4260.0, gam = 40.0, amp = 290.0),
]

# Same construction as oscillator_set in model.jl but with explicit band
# lists: main C=O plus decaying bands scaled by (1 - x) plus constant bands.
function osc_from_bands(x, A0v, dec, con)
    osc = [(nu = NU0C, gam = GAMMA, amp = A0v * (1 - x))]
    for b in dec
        push!(osc, (nu = b.nu, gam = b.gam, amp = b.amp * (1 - x)))
    end
    for b in con
        push!(osc, (nu = b.nu, gam = b.gam, amp = b.amp))
    end
    osc
end

function neighbors(dec, con, nu_probe; win = 60.0)
    out = NamedTuple[]
    for b in dec
        abs(b.nu - nu_probe) <= win &&
            push!(out, (name = b.name, nu = b.nu, dist = b.nu - nu_probe, typ = "decaying"))
    end
    for b in con
        abs(b.nu - nu_probe) <= win &&
            push!(out, (name = b.name, nu = b.nu, dist = b.nu - nu_probe, typ = "constant"))
    end
    sort(out, by = t -> abs(t.dist))
end

t_wall = time()

variants = [("measured", DEC_MEAS, CON_MEAS), ("measured+strongvinyl", DEC_STRONG, CON_MEAS)]
bandsets = Dict("measured" => (DEC_MEAS, CON_MEAS),
                "measured+strongvinyl" => (DEC_STRONG, CON_MEAS),
                "estimated" => (DEC_EST, CON_EST))

results = Dict{Tuple{String, String, String}, Any}()
probes = Dict{Tuple{String, String}, Float64}()
tracks = Dict{String, Vector{Float64}}()

for (vname, dec, con) in variants, (cname, L, fsr) in (("onres", L_on, FSR_on), ("offres", L_off, FSR_off))
    osc(x) = osc_from_bands(x, A0, dec, con)
    ideal0 = transmittance_osc(nus_w, osc(0.0), NBG0, L; au_nk = au_w, zn_nk = zn_w)
    nu_des = nearest_peak(find_refined(nus_w, ideal0; min_prom = MIN_PROM), 4600.0).nu
    probes[(vname, cname)] = nu_des
    broad = [broadened_transmittance_osc(nus_w, osc(x), NBG0 + DNBG * x, L;
                                         sigma = sigma_L, npts = 61, au_nk = au_w, zn_nk = zn_w)
             for x in xs_all]
    rb = fit_readout_probe(TS, nus_w, broad, nu_des; presmooth = 15.0)
    rc = argmax_probe(TS, nus_w, broad, nu_des, fsr; dsub = 1.0)
    results[(vname, cname, "b")] = rb.ro
    results[(vname, cname, "c")] = rc
    vname == "measured" && (tracks[cname] = broad[1])
    rb.flagged && println("warning: $(vname) $(cname) fit tracking flagged")
    println("$(vname) $(cname) done, $(round(time() - t_wall, digits = 1)) s")
    flush(stdout)
end

# "estimated" reference: sigma = 120 rows from the Script 9 output, not
# recomputed.
for line in readlines(joinpath(datadir, "bystander_sigma.csv"))
    s = split(line, ',')
    length(s) == 9 || continue
    s[1] == "120.0" || continue
    s[4] in ("onres", "offres") || continue
    s[5] in ("b", "c") || continue
    results[("estimated", String(s[4]), String(s[5]))] =
        (nu0 = parse(Float64, s[6]), nu_inf = parse(Float64, s[7]),
         kappa_app = parse(Float64, s[8]))
end

# Console tables and CSV.
allv = ["measured", "measured+strongvinyl", "estimated"]
rows = Vector{Vector{Any}}()

println("\nmeasured-band probe readout (S1, sigma_L = 120 nm), kappa_app/kappa:")
println("variant                 cavity   readout   nu0 (cm-1)   nu_inf (cm-1)   kappa_app/kappa")
for vname in allv, cname in ("onres", "offres"), rd in ("b", "c")
    r = results[(vname, cname, rd)]
    ratio = r.kappa_app / KAPPA_TRUE
    println("$(rpad(vname, 24))$(rpad(cname, 9))$(rpad(rd, 10))$(rpad(round(r.nu0, digits = 2), 13))" *
            "$(rpad(round(r.nu_inf, digits = 2), 16))$(round(ratio, sigdigits = 5))")
    push!(rows, [vname, cname, rd, round(r.nu0, digits = 3), round(r.nu_inf, digits = 3),
                 round(r.kappa_app, sigdigits = 6), round(ratio, sigdigits = 6),
                 "", "", "", ""])
end
for vname in allv, rd in ("b", "c")
    onoff = results[(vname, "offres", rd)].kappa_app / results[(vname, "onres", rd)].kappa_app
    println("$(vname), readout $(rd): off/on = $(round(onoff, sigdigits = 5))")
    push!(rows, [vname, "ratio_off_over_on", rd, "", "", "", round(onoff, sigdigits = 6),
                 "", "", "", ""])
end

println("\nbands within +-60 cm-1 of the probe (probe = readout (b) nu0 at t = 0):")
for vname in allv, cname in ("onres", "offres")
    dec, con = bandsets[vname]
    nu_probe = results[(vname, cname, "b")].nu0
    nb = neighbors(dec, con, nu_probe)
    println("$(vname) $(cname): probe $(round(nu_probe, digits = 2))" *
            (isempty(nb) ? " - none" : ""))
    for b in nb
        d = round(b.dist, digits = 1)
        println("    $(rpad(b.name, 18))$(rpad(b.nu, 9))d = $(rpad(d, 9))$(b.typ)")
        push!(rows, [vname, cname, "near_band", round(nu_probe, digits = 3), "", "", "",
                     b.name, b.nu, round(b.dist, digits = 2), b.typ])
    end
end

write_csv(joinpath(datadir, "bystander_measured.csv"),
          "variant,cavity,readout,nu0,nu_inf,kappa_app,kappa_app_over_kappa," *
          "band_name,band_nu,band_dist,band_type",
          rows)

# Figure 16: t = 0 broadened spectra with the measured band positions, and the
# tracked probe traces (measured variant).
set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)
col_dec = RGBf(0.15, 0.55, 0.25)
col_con = RGBf(0.55, 0.35, 0.75)

fig16 = Figure(size = (1060, 440))
axa = Axis(fig16[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance (offset)",
           title = "t = 0 broadened spectra, measured bands (σ_L = 120 nm)")
T_on0 = tracks["onres"]
T_off0 = tracks["offres"]
off16 = 1.1 * maximum(T_on0)
lines!(axa, nus_w, T_on0, color = col_on, linewidth = 1.1, label = "on-res")
lines!(axa, nus_w, T_off0 .+ off16, color = col_off, linewidth = 1.1, label = "off-res (offset)")
for b in DEC_MEAS
    4000 <= b.nu <= 5100 && vlines!(axa, [b.nu], color = (col_dec, 0.6), linewidth = 1.0)
end
for b in CON_MEAS
    4000 <= b.nu <= 5100 && vlines!(axa, [b.nu], color = (col_con, 0.6), linestyle = :dash,
                                    linewidth = 1.0)
end
lines!(axa, [NaN], [NaN], color = col_dec, label = "decaying band")
lines!(axa, [NaN], [NaN], color = col_con, linestyle = :dash, label = "constant band")
axislegend(axa; position = :lt, framevisible = false, labelsize = 10)

axb = Axis(fig16[1, 2]; xlabel = "Time (min)", ylabel = "ν(t) − ν₀ (cm⁻¹)",
           title = "Tracked probe (readouts b and c, measured)")
for (cname, col) in (("onres", col_on), ("offres", col_off))
    rb = results[("measured", cname, "b")]
    nut = rb.nu0 .- rb.x_app .* (rb.nu0 - rb.nu_inf)
    lines!(axb, TS, nut .- rb.nu0, color = col, linewidth = 1.6, label = "$(cname), fit")
    rc = results[("measured", cname, "c")]
    nutc = rc.nu0 .- rc.x_app .* (rc.nu0 - rc.nu_inf)
    stairs!(axb, TS, nutc .- rc.nu0, color = col, linewidth = 1.0, linestyle = :dot,
            label = "$(cname), argmax")
end
axislegend(axb; position = :lb, framevisible = false, labelsize = 10)
save(joinpath(figdir, "16_measured_bands.png"), fig16; px_per_unit = 2)
save(joinpath(figdir, "16_measured_bands.pdf"), fig16)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
