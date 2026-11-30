# Script 4: numerical checks for the VSC kinetics-readout study.
#
# Purpose: verify that the headline number kappa_app for the designated probe
# mode is converged in spectral step, robust to the Lorentzian fit window, and
# that the sign of the far-mode shift in the amplitude-only scenario matches
# the analytic Lorentz dispersion formula.
#
# Key physics fact: removing a Lorentz oscillator (A -> 0) raises epsilon1 at
# frequencies above the oscillator (delta-eps1 = A (nu0c^2 - nu^2)/(...) < 0 for
# nu > nu0c), so a probe mode above the band must red-shift as the reaction
# consumes the C=O band.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid, L_on | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/scripts/checks.jl

include(joinpath(@__DIR__, "model.jl"))

datadir = joinpath(@__DIR__, "..", "data")
setup = read_setup(joinpath(datadir, "cavity_setup.csv"))
L_on = setup["L_on_um"]
A0 = setup["A0"]

# Windowed probe-mode readout: same emulation as Script 2 restricted to a
# 4100-5100 cm-1 window containing the probe mode (nearest 4600 at t = 0).
function probe_kappa(L, scen; step = 0.25, winfrac = 0.8)
    nus = collect(4100.0:step:5100.0)
    spectra = [transmittance(nus, A0 * (1 - x_true(t)), scenario_nbg(scen, x_true(t)), L)
               for t in TS]
    T_cal = transmittance(nus, 0.0, scenario_nbg(scen, 1.0), L)
    tr = track_modes(nus, spectra; min_prom = MIN_PROM, winfrac = winfrac)
    labels = tr.positions[1, :]
    jp = argmin(abs.(labels .- 4600.0))
    nu_inf = calibration_positions(nus, T_cal, tr.positions[end, :];
                                   min_prom = MIN_PROM, winfrac = winfrac)
    ro = readout(TS, tr.positions[:, jp], nu_inf[jp])
    (kappa = ro.kappa_app, nu0 = ro.nu0, nu_inf = ro.nu_inf)
end

println("check 1: spectral-step convergence (on-res, S1, probe mode)")
steps = [0.25, 0.125, 0.0625, 0.03125]
kprev = probe_kappa(L_on, "S1"; step = steps[1]).kappa
println("  step 0.25 cm-1: kappa_app = $(round(kprev, sigdigits = 6))")
conv_pass = false
for i in 2:length(steps)
    k = probe_kappa(L_on, "S1"; step = steps[i]).kappa
    rel = abs(k - kprev) / kprev
    println("  step $(steps[i]) cm-1: kappa_app = $(round(k, sigdigits = 6)), " *
            "relative change $(round(100 * rel, sigdigits = 3)) %")
    if rel < 0.005
        global conv_pass = true
        break
    end
    global kprev = k
end
println("  convergence: $(conv_pass ? "PASS" : "FAIL") (threshold 0.5 %)")

println("check 2: fit-window robustness (on-res, S1, probe mode)")
k08 = probe_kappa(L_on, "S1"; winfrac = 0.8).kappa
k05 = probe_kappa(L_on, "S1"; winfrac = 0.5).kappa
relw = abs(k05 - k08) / k08
println("  winfrac 0.8: kappa_app = $(round(k08, sigdigits = 6))")
println("  winfrac 0.5: kappa_app = $(round(k05, sigdigits = 6)), " *
        "relative change $(round(100 * relw, sigdigits = 3)) %")
println("  robustness: $(relw < 0.01 ? "PASS" : "FAIL") (threshold 1 %)")

println("check 3: far-mode shift sign vs Lorentz dispersion (on-res, S2)")
p = probe_kappa(L_on, "S2")
shift = p.nu0 - p.nu_inf
deps1 = dielectric_real(p.nu0, A0, NU0C, GAMMA)
println("  probe nu0 = $(round(p.nu0, digits = 2)) cm-1, total shift nu0 - nu_inf = " *
        "$(round(shift, digits = 3)) cm-1")
println("  analytic delta-eps1(nu0) with the full band = $(round(deps1, sigdigits = 3)) " *
        "(negative above the band; removing it raises eps1, so the mode red-shifts)")
sign_ok = deps1 < 0 && shift > 0
mag_ok = 0.05 <= abs(shift) <= 2.0
println("  sign: $(sign_ok ? "PASS" : "FAIL"), magnitude order 0.1-1 cm-1: " *
        "$(mag_ok ? "PASS" : "FAIL")")
