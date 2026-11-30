# Script 6: how the on-resonance condition decays during a static run.
#
# Purpose: in a static (non-flow) run the reacting liquid changes its
# background index, so the cavity mode that was tuned to the C=O band at t = 0
# drifts off resonance while the oscillator amplitude decays. This script
# quantifies (1) the bare-mode detuning delta(t) = nu_5(t) - 1703 for both
# signs of the index change (the 2022 paper reports a ~31 cm-1 BLUE drift for
# a sibling system while a simple density/index increase predicts red - the
# sign is left open here and both are run), and (2) the polariton splitting
# Omega(t) against the pure amplitude reference Omega_0 sqrt(1 - x(t)); the
# gap between them is the detuning contribution.
#
# Key physics fact: with x(30 min) = 0.44 and dn = 0.020 the mode-5 drift is
# |delta| = 1703 * 0.02 * x / 1.445 ~ 10 cm-1, i.e. a static run stays within
# half the C=O linewidth (15 cm-1) for this rate constant, but only just.
#
# Stack (ideal single-gap cavity, fine grid):
#
#     ZnSe window | Au 10 nm | liquid, L_on | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/scripts/drift_dose.jl

include(joinpath(@__DIR__, "model.jl"))

using CairoMakie
CairoMakie.activate!()

figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)
datadir = joinpath(@__DIR__, "..", "data")

setup = read_setup(joinpath(datadir, "cavity_setup.csv"))
L_on = setup["L_on_um"]
A0 = setup["A0"]

nus_c = collect(1350.0:0.25:2050.0)
t_wall = time()

# 1. Bare-mode drift for both index-change signs.
function bare_mode_position(n_bg, prev)
    T = transmittance(nus_c, 0.0, n_bg, L_on)
    pks = find_refined(nus_c, T; min_prom = MIN_PROM)
    nearest_peak(pks, prev).nu
end

delta_plus = Float64[]
delta_minus = Float64[]
prev_p, prev_m = NU0C, NU0C
for t in TS
    x = x_true(t)
    global prev_p = bare_mode_position(NBG0 + DNBG * x, prev_p)
    global prev_m = bare_mode_position(NBG0 - DNBG * x, prev_m)
    push!(delta_plus, prev_p - NU0C)
    push!(delta_minus, prev_m - NU0C)
end

println("bare mode-5 detuning delta(t) = nu_5(t) - 1703 (cm-1):")
println("t (min)   delta, dn = +0.020 x   delta, dn = -0.020 x")
for t in (0, 10, 20, 30)
    i = t + 1
    println("$(rpad(t, 10))$(rpad(round(delta_plus[i], digits = 2), 23))$(round(delta_minus[i], digits = 2))")
end
for (lab, d) in (("+0.020", delta_plus), ("-0.020", delta_minus))
    i15 = findfirst(v -> abs(v) > 15.0, d)
    if isnothing(i15)
        println("dn = $(lab) x: |delta| never exceeds 15 cm-1 in 30 min " *
                "(max |delta| = $(round(maximum(abs.(d)), digits = 2)) cm-1)")
    else
        println("dn = $(lab) x: |delta| > 15 cm-1 first at t = $(TS[i15]) min")
    end
end

# 2. Polariton splitting vs the pure amplitude-decay reference.
function splitting_at(x)
    T = transmittance(nus_c, A0 * (1 - x), scenario_nbg("S1", x), L_on)
    pks = find_refined(nus_c, T; min_prom = MIN_PROM)
    lo = [p for p in pks if 1500.0 < p.nu < NU0C]
    hi = [p for p in pks if NU0C < p.nu < 1900.0]
    lp = lo[argmax([p.prom for p in lo])]
    up = hi[argmax([p.prom for p in hi])]
    up.nu - lp.nu
end

Omega = [splitting_at(x_true(t)) for t in TS]
Omega0 = Omega[1]
Omega_ref = [Omega0 * sqrt(1 - x_true(t)) for t in TS]

println("\npolariton splitting: Omega(0) = $(round(Omega0, digits = 2)) cm-1, " *
        "Omega(30) = $(round(Omega[end], digits = 2)) cm-1, " *
        "reference Omega0 sqrt(1-x) at 30 min = $(round(Omega_ref[end], digits = 2)) cm-1, " *
        "gap = $(round(Omega[end] - Omega_ref[end], digits = 2)) cm-1")
println("max |Omega - Omega_ref| over the run: " *
        "$(round(maximum(abs.(Omega .- Omega_ref)), digits = 2)) cm-1")

# 3. Figure 9 and data file.
set_theme!(fontsize = 13)
col_p = RGBf(0.12, 0.47, 0.85)
col_m = RGBf(0.84, 0.13, 0.22)

fig9 = Figure(size = (1000, 440))
ax9a = Axis(fig9[1, 1]; xlabel = "Time (min)", ylabel = "δ(t) = ν₅(t) − 1703 (cm⁻¹)",
            title = "Bare-mode detuning in a static run")
hspan!(ax9a, -15.0, 15.0, color = (:gray, 0.15))
hlines!(ax9a, [0.0], color = :gray, linewidth = 0.8)
lines!(ax9a, TS, delta_plus, color = col_p, linewidth = 1.6, label = "Δn = +0.020·x")
lines!(ax9a, TS, delta_minus, color = col_m, linewidth = 1.6, label = "Δn = −0.020·x")
axislegend(ax9a; position = :lt, framevisible = false, labelsize = 11)

ax9b = Axis(fig9[1, 2]; xlabel = "Time (min)", ylabel = "Ω (cm⁻¹)",
            title = "Splitting decay vs pure amplitude reference")
lines!(ax9b, TS, Omega, color = col_p, linewidth = 1.6, label = "Ω(t), TMM (S1)")
lines!(ax9b, TS, Omega_ref, color = :black, linestyle = :dash, linewidth = 1.2,
       label = "Ω₀·sqrt(1 − x(t))")
axislegend(ax9b; position = :lb, framevisible = false, labelsize = 11)
save(joinpath(figdir, "9_drift_dose.png"), fig9; px_per_unit = 2)
save(joinpath(figdir, "9_drift_dose.pdf"), fig9)

rows = [[TS[i], round(delta_plus[i], digits = 4), round(delta_minus[i], digits = 4),
         round(Omega[i], digits = 4), round(Omega_ref[i], digits = 4)] for i in eachindex(TS)]
write_csv(joinpath(datadir, "drift_dose.csv"), "t,delta_plus,delta_minus,Omega,Omega_ref", rows)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
