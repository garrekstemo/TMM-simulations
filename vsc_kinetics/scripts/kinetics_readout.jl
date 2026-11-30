# Script 2: emulation of the Hirai probe-mode kinetics readout.
#
# Purpose: run identical second-order kinetics (x_true = kt/(1+kt),
# k = 0.026 min^-1) in the on-resonance and off-resonance cavities, track every
# transmission peak over 31 time steps, and apply the experimental readout to
# the probe mode nearest 4600 cm-1: x_app = (nu0 - nu_t)/(nu0 - nu_inf) with
# nu_inf from an x = 1 calibration spectrum, then fit y = 1/(1 - x_app) = a + b t.
#
# Key physics fact: the probe mode responds to conversion through two channels,
# the background-index drift (linear in x, scenario S1) and the Lorentz
# dispersion tail of the disappearing C=O band (also linear in x far from the
# band, scenario S2); only modes near 1703 cm-1 respond nonlinearly through
# level repulsion.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid, L_on or L_off | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/scripts/kinetics_readout.jl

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

t_wall = time()

function run_combo(L, scen)
    spectra = [transmittance(NUGRID, A0 * (1 - x_true(t)), scenario_nbg(scen, x_true(t)), L)
               for t in TS]
    T_cal = transmittance(NUGRID, 0.0, scenario_nbg(scen, 1.0), L)
    tr = track_modes(NUGRID, spectra; min_prom = MIN_PROM)
    nu_inf = calibration_positions(NUGRID, T_cal, tr.positions[end, :]; min_prom = MIN_PROM)
    (spectra = spectra, T_cal = T_cal, tr = tr, nu_inf = nu_inf)
end

combos = Dict{Tuple{String, String}, Any}()
for (cname, L) in (("onres", L_on), ("offres", L_off)), scen in ("S1", "S2")
    res = run_combo(L, scen)
    combos[(cname, scen)] = res
    write_tracked(joinpath(datadir, "tracked_modes_$(cname)_$(scen).csv"), TS, res.tr, res.nu_inf)
end

runtime_s = time() - t_wall
println("spectra + tracking wall time: $(round(runtime_s, digits = 1)) s")

# Probe-mode readout.
function probe_readout(res)
    labels = res.tr.positions[1, :]
    jp = argmin(abs.(labels .- 4600.0))
    ro = readout(TS, res.tr.positions[:, jp], res.nu_inf[jp])
    dev = maximum(abs.(ro.x_app .- x_true.(TS)))
    (jp = jp, ro = ro, dev = dev)
end

probes = Dict((k => probe_readout(v)) for (k, v) in combos)

println("\nprobe-mode readout (probe = peak nearest 4600 cm-1 at t = 0):")
println("cavity   scen   nu0 (cm-1)   nu_inf (cm-1)   kappa_app (1/min)   kappa_app/kappa   max|x_app - x_true|")
rows = Vector{Vector{Any}}()
for cname in ("onres", "offres"), scen in ("S1", "S2")
    p = probes[(cname, scen)]
    r = p.ro
    ratio = r.kappa_app / KAPPA_TRUE
    println("$(rpad(cname, 9))$(rpad(scen, 7))$(rpad(round(r.nu0, digits = 2), 13))" *
            "$(rpad(round(r.nu_inf, digits = 2), 16))$(rpad(round(r.kappa_app, sigdigits = 5), 20))" *
            "$(rpad(round(ratio, sigdigits = 5), 18))$(round(p.dev, sigdigits = 3))")
    push!(rows, [cname, scen, round(r.nu0, digits = 3), round(r.nu_inf, digits = 3),
                 round(r.kappa_app, sigdigits = 6), round(ratio, sigdigits = 6),
                 round(r.intercept, sigdigits = 6), round(p.dev, sigdigits = 4)])
end
for scen in ("S1", "S2")
    ratio = probes[("offres", scen)].ro.kappa_app / probes[("onres", scen)].ro.kappa_app
    println("$(scen): kappa_app(off)/kappa_app(on) = $(round(ratio, sigdigits = 5))")
    push!(rows, ["ratio_off_over_on", scen, "", "", "", round(ratio, sigdigits = 6), "", ""])
end
write_csv(joinpath(datadir, "kinetics_readout.csv"),
          "cavity,scenario,nu0,nu_inf,kappa_app,kappa_app_over_kappa,intercept,max_xapp_dev", rows)

# Figure 2: probe-region waterfall, on-resonance S1.
set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)

res_ws = combos[("onres", "S1")]
p_ws = probes[("onres", "S1")]
nu0_probe = p_ws.ro.nu0
msk = abs.(NUGRID .- nu0_probe) .<= 150.0
tshow = [0, 10, 20, 30]
dy = 1.1 * maximum(res_ws.spectra[1][msk])

fig2 = Figure(size = (640, 640))
ax2 = Axis(fig2[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance (offset)",
           title = "Probe mode, on-resonance cavity, S1")
for (i, t) in enumerate(tshow)
    it = t + 1
    off = (i - 1) * dy
    lines!(ax2, NUGRID[msk], res_ws.spectra[it][msk] .+ off, color = col_on, linewidth = 1.0)
    nuf = res_ws.tr.positions[it, p_ws.jp]
    ig = argmin(abs.(NUGRID .- nuf))
    scatter!(ax2, [nuf], [res_ws.spectra[it][ig] + off], color = :black, markersize = 8)
    text!(ax2, nu0_probe + 100, off + 0.35 * dy, text = "t = $(t) min", fontsize = 11)
end
save(joinpath(figdir, "2_probe_waterfall.png"), fig2; px_per_unit = 2)
save(joinpath(figdir, "2_probe_waterfall.pdf"), fig2)

# Figure 3: probe shift vs time, both cavities, both scenarios.
fig3 = Figure(size = (1000, 420))
for (ip, scen) in enumerate(("S1", "S2"))
    ax = Axis(fig3[1, ip]; xlabel = "Time (min)", ylabel = "ν₀ − ν(t) (cm⁻¹)",
              title = "Scenario $(scen)")
    for (cname, col) in (("onres", col_on), ("offres", col_off))
        p = probes[(cname, scen)]
        r = p.ro
        nut = combos[(cname, scen)].tr.positions[:, p.jp]
        lines!(ax, TS, r.nu0 .- nut, color = col, linewidth = 1.6, label = cname)
        lines!(ax, TS, x_true.(TS) .* (r.nu0 - r.nu_inf), color = col, linestyle = :dash,
               linewidth = 1.0, label = "$(cname), linear in x_true")
    end
    axislegend(ax; position = :lt, framevisible = false, labelsize = 10)
end
save(joinpath(figdir, "3_shift_vs_time.png"), fig3; px_per_unit = 2)
save(joinpath(figdir, "3_shift_vs_time.pdf"), fig3)

# Figure 4: second-order linearization, scenario S1 (mirrors Hirai Fig. 2d).
fig4 = Figure(size = (640, 520))
ax4 = Axis(fig4[1, 1]; xlabel = "Time (min)", ylabel = "1 / (1 − x)",
           title = "Second-order fit of the emulated readout, S1")
for (cname, col) in (("onres", col_on), ("offres", col_off))
    p = probes[(cname, "S1")]
    r = p.ro
    scatter!(ax4, TS, r.y, color = col, markersize = 7,
             label = "$(cname): κ_app = $(round(r.kappa_app, sigdigits = 4)) min⁻¹")
    lines!(ax4, TS, r.intercept .+ r.kappa_app .* TS, color = col, linewidth = 1.2)
end
lines!(ax4, TS, 1 .+ KAPPA_TRUE .* TS, color = :black, linestyle = :dash,
       label = "true: κ = $(KAPPA_TRUE) min⁻¹")
axislegend(ax4; position = :lt, framevisible = false, labelsize = 11)
save(joinpath(figdir, "4_second_order_fit.png"), fig4; px_per_unit = 2)
save(joinpath(figdir, "4_second_order_fit.pdf"), fig4)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
