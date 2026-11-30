# Script 13: action-spectrum emulation with the MEASURED bystander-band set.
#
# Purpose: rerun the Script 8 (action_scan.jl) detuning scan with the
# literature-measured band positions from Script 12 (bystander_measured.jl),
# so the paper's action-spectrum figure uses the same band set as its kinetics
# figures. Differences from the estimated set: the decaying nu(C=O)+nu(CH)
# doublet moves 4460/4540 -> 4400/4500 (A = 36, Gamma = 30 each); the single
# constant DCE CH2 combination at 4400 (A = 700, Gamma = 40) becomes the
# measured doublet 4413 (A = 380) + 4441 (A = 420), Gamma = 40 each; and
# constant DCE 4200 (A = 280) moves to 4221 (A = 280, Gamma = 45). All other
# bands unchanged.
#
# Broadening: sigma_L = 120 nm - the value that reproduces the experimental
# cavity linewidth (Q ~ 32) and the value used by the paper's Figure 3 and
# Figure 5 pipelines (paper/compute.jl). Script 8 used sigma_L = 200 nm; the
# no-band control from data/action_scan.csv is reused unchanged (it is flat,
# 1.02-1.09 modulation, and is not recomputed here).
#
# Protocol otherwise identical to Script 8: 21 cavity lengths spanning
# L_on * (1 +- 1/10), at each length the full 31-step S1 kinetics plus x = 1
# calibration, spectra thickness-broadened (61-point quadrature), probe chosen
# as the experimenter would (broadened t = 0 transmission peak nearest
# 4600 cm-1, 15 cm-1 pre-smoothing for peak finding), kappa_app extracted by
# (b) Lorentzian line fit and (c) 1.0 cm-1 argmax after the 4 cm-1 instrument
# lineshape. Output: data/action_scan_measured.csv.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid + measured bands, L scanned | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/action_scan_measured.jl

include(joinpath(@__DIR__, "model.jl"))

datadir = joinpath(@__DIR__, "..", "data")

setup = read_setup(joinpath(datadir, "cavity_setup.csv"))
L_on = setup["L_on_um"]
A0 = setup["A0"]
FSR_on = setup["FSR_on_cm1"]

const SIGMA_MEAS = 0.120

n_L = 21
Lgrid = collect(L_on .* range(0.9, 1.1, length = n_L))

# Measured band set (Script 12 / paper/compute.jl DEC_MEAS, CON_MEAS).
const DEC_MEAS = [
    (nu = 3390.0, gam = 40.0, amp = 290.0),
    (nu = 4400.0, gam = 30.0, amp = 36.0),
    (nu = 4500.0, gam = 30.0, amp = 36.0),
    (nu = 4485.0, gam = 30.0, amp = 60.0),
    (nu = 4715.0, gam = 35.0, amp = 70.0),
    (nu = 3340.0, gam = 250.0, amp = 24000.0),
    (nu = 4800.0, gam = 200.0, amp = 630.0),
]
const CON_MEAS = [
    (nu = 4413.0, gam = 40.0, amp = 380.0),
    (nu = 4441.0, gam = 40.0, amp = 420.0),
    (nu = 4221.0, gam = 45.0, amp = 280.0),
    (nu = 4065.0, gam = 30.0, amp = 215.0),
    (nu = 4590.0, gam = 25.0, amp = 25.0),
    (nu = 4650.0, gam = 25.0, amp = 25.0),
    (nu = 4680.0, gam = 25.0, amp = 25.0),
    (nu = 4335.0, gam = 40.0, amp = 290.0),
    (nu = 4260.0, gam = 40.0, amp = 290.0),
]

function osc_measured(x, A0v)
    osc = [(nu = NU0C, gam = GAMMA, amp = A0v * (1 - x))]
    for b in DEC_MEAS
        push!(osc, (nu = b.nu, gam = b.gam, amp = b.amp * (1 - x)))
    end
    for b in CON_MEAS
        push!(osc, (nu = b.nu, gam = b.gam, amp = b.amp))
    end
    osc
end

# Scan-point spectral grid, thickness quadrature, and time grid as Script 8.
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

# 2. Scan (measured band set only; control reused from action_scan.csv).
records = Vector{Any}(undef, n_L)
for (iL, L) in enumerate(Lgrid)
    fsr_L = FSR_on * L_on / L
    broad = [broadened_transmittance_osc(nus_s, osc_measured(x, A0), NBG0 + DNBG * x, L;
                                         sigma = SIGMA_MEAS, npts = 61, au_nk, zn_nk)
             for x in xs_all]
    nu_des = nearest_peak(find_refined(nus_s, broad[1]; min_prom = MIN_PROM,
                                       presmooth = 15.0), 4600.0).nu
    rb = fit_readout_probe(TS, nus_s, broad, nu_des; presmooth = 15.0)
    rc = argmax_probe(TS, nus_s, broad, nu_des, fsr_L; dsub = 1.0)
    records[iL] = (nu0 = nu_des, kb = rb.ro.kappa_app, kc = rc.kappa_app,
                   flagged = rb.flagged)
    println("scan point $(iL)/$(n_L) (delta = $(round(deltas[iL], digits = 1))) done, " *
            "$(round(time() - t_wall, digits = 1)) s" *
            (rb.flagged ? "  [fit tracking flagged]" : ""))
    flush(stdout)
end

# 3. Console table and CSV.
println("\naction scan, measured band set (S1, sigma_L = 120 nm, kappa_app/kappa):")
println("L (um)    delta     nu0        b_band    c_band    flagged_b")
rows = Vector{Vector{Any}}()
for iL in 1:n_L
    r = records[iL]
    ratio_b = r.kb / KAPPA_TRUE
    ratio_c = r.kc / KAPPA_TRUE
    println("$(rpad(round(Lgrid[iL], digits = 3), 10))$(rpad(round(deltas[iL], digits = 1), 10))" *
            "$(rpad(round(r.nu0, digits = 1), 11))$(rpad(round(ratio_b, sigdigits = 5), 10))" *
            "$(rpad(round(ratio_c, sigdigits = 5), 10))$(r.flagged)")
    push!(rows, [round(Lgrid[iL], digits = 5), round(deltas[iL], digits = 3),
                 round(r.nu0, digits = 2), round(ratio_b, sigdigits = 6),
                 round(ratio_c, sigdigits = 6), r.flagged ? 1 : 0])
end
write_csv(joinpath(datadir, "action_scan_measured.csv"),
          "L_um,delta,nu0,ratio_b,ratio_c,flagged_b", rows)

for (key, lab) in ((:kb, "fit"), (:kc, "argmax"))
    vals = [getproperty(records[iL], key) / KAPPA_TRUE for iL in 1:n_L]
    println("modulation $(lab): min $(round(minimum(vals), sigdigits = 5))  " *
            "max $(round(maximum(vals), sigdigits = 5))  " *
            "depth $(round(maximum(vals) / minimum(vals), sigdigits = 4))")
end

i0 = argmin(abs.(deltas))
println("\nat delta = $(round(deltas[i0], digits = 1)): fit $(round(records[i0].kb / KAPPA_TRUE, sigdigits = 5)), " *
        "argmax $(round(records[i0].kc / KAPPA_TRUE, sigdigits = 5)), probe $(round(records[i0].nu0, digits = 1))")
println("total wall time: $(round(time() - t_wall, digits = 1)) s")
