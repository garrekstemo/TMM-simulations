# Script 3: rate-artifact map over all tracked modes.
#
# Purpose: apply the same endpoint-calibrated linear readout and second-order
# fit to every tracked transmission peak (1300-5100 cm-1), for both cavities
# and both scenarios, and map the apparent-rate artifact kappa_app/kappa
# against mode position. Also computes the initial sensitivity dnu/dx at x = 0
# by finite difference between the x = 0 and x = 0.02 spectra.
#
# Key physics fact: far from the coupled band a mode position is linear in
# conversion, so the linear readout returns the true rate; the polariton modes
# sit on the strongly curved (level-repulsion) part of the position-vs-amplitude
# relation, so the same readout returns a distorted rate there.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid, L_on or L_off | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/scripts/mode_map.jl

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
L_of = Dict("onres" => L_on, "offres" => L_off)

# Initial sensitivity dnu/dx at x = 0 by finite difference, associating the
# x = 0.02 peaks with the x = 0 peaks by nearest neighbor.
function dnu_dx0(L, scen)
    dx = 0.02
    T0 = transmittance(NUGRID, A0, NBG0, L)
    T1 = transmittance(NUGRID, A0 * (1 - dx), scenario_nbg(scen, dx), L)
    pk0 = find_refined(NUGRID, T0; min_prom = MIN_PROM)
    pk1 = find_refined(NUGRID, T1; min_prom = MIN_PROM)
    pos0 = [p.nu for p in pk0]
    pos1 = [p.nu for p in pk1]
    d = Dict{Float64, Float64}()
    for p0 in pos0
        p1 = pos1[argmin(abs.(pos1 .- p0))]
        d[p0] = (p1 - p0) / dx
    end
    d
end

sens = Dict((cname, scen) => dnu_dx0(L_of[cname], scen)
            for cname in ("onres", "offres"), scen in ("S1", "S2"))

function nearest_key(d, target)
    ks = collect(keys(d))
    ks[argmin(abs.(ks .- target))]
end

# Per-mode readout from the tracked CSVs.
records = NamedTuple[]
for cname in ("onres", "offres"), scen in ("S1", "S2")
    tk = read_tracked(joinpath(datadir, "tracked_modes_$(cname)_$(scen).csv"))
    icalib = findfirst(==(-1.0), tk.ts)
    irun = [i for i in eachindex(tk.ts) if tk.ts[i] >= 0]
    ts = tk.ts[irun]
    for (j, lab) in enumerate(tk.labels)
        (1300.0 <= lab <= 5100.0) || continue
        nut = tk.M[irun, j]
        nu_inf = tk.M[icalib, j]
        (any(isnan, nut) || isnan(nu_inf)) && continue
        ro = readout(ts, nut, nu_inf)
        dv = sens[(cname, scen)][nearest_key(sens[(cname, scen)], lab)]
        push!(records, (cavity = cname, scen = scen, nu0 = ro.nu0, nu_inf = nu_inf,
                        shift = ro.nu0 - nu_inf, dnudx = dv,
                        kappa_app = ro.kappa_app, ratio = ro.kappa_app / KAPPA_TRUE))
    end
end

println("mode map (kappa = $(KAPPA_TRUE) 1/min):")
println("cavity   scen   nu0 (cm-1)   nu_inf (cm-1)   shift (cm-1)   dnu/dx(0)   kappa_app    kappa_app/kappa")
rows = Vector{Vector{Any}}()
for r in records
    println("$(rpad(r.cavity, 9))$(rpad(r.scen, 7))$(rpad(round(r.nu0, digits = 2), 13))" *
            "$(rpad(round(r.nu_inf, digits = 2), 16))$(rpad(round(r.shift, digits = 3), 15))" *
            "$(rpad(round(r.dnudx, digits = 3), 12))$(rpad(round(r.kappa_app, sigdigits = 5), 13))" *
            "$(round(r.ratio, sigdigits = 5))")
    push!(rows, [r.cavity, r.scen, round(r.nu0, digits = 3), round(r.nu_inf, digits = 3),
                 round(r.shift, digits = 4), round(r.dnudx, digits = 4),
                 round(r.kappa_app, sigdigits = 6), round(r.ratio, sigdigits = 6)])
end
write_csv(joinpath(datadir, "mode_map.csv"),
          "cavity,scenario,nu0,nu_inf,total_shift,dnu_dx0,kappa_app,kappa_app_over_kappa", rows)

# The polariton pair: the two on-resonance modes nearest 1703 at t = 0.
on_nu0 = sort([r.nu0 for r in records if r.cavity == "onres" && r.scen == "S1"],
              by = v -> abs(v - NU0C))
polariton_nus = on_nu0[1:2]
ispol(r) = r.cavity == "onres" && any(abs(r.nu0 - p) < 1.0 for p in polariton_nus)

# Figure 5: the artifact map.
set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)

fig5 = Figure(size = (1000, 460))
for (ip, scen) in enumerate(("S1", "S2"))
    ax = Axis(fig5[1, ip]; xlabel = "Mode position at t = 0 (cm⁻¹)",
              ylabel = "κ_app / κ_true", title = "Scenario $(scen)")
    hlines!(ax, [1.0], color = :gray, linewidth = 0.8)
    vlines!(ax, [NU0C], color = :gray, linestyle = :dash, linewidth = 0.8)
    for (cname, col, mk) in (("onres", col_on, :circle), ("offres", col_off, :diamond))
        sel = [r for r in records if r.cavity == cname && r.scen == scen && !ispol(r)]
        scatter!(ax, [r.nu0 for r in sel], [r.ratio for r in sel], color = col,
                 marker = mk, markersize = 10, label = cname)
    end
    pol = [r for r in records if r.scen == scen && ispol(r)]
    scatter!(ax, [r.nu0 for r in pol], [r.ratio for r in pol], color = :transparent,
             strokecolor = col_on, strokewidth = 1.6, marker = :circle, markersize = 12,
             label = "polaritons (on-res)")
    axislegend(ax; position = :rb, framevisible = false, labelsize = 10)
end
save(joinpath(figdir, "5_mode_map.png"), fig5; px_per_unit = 2)
save(joinpath(figdir, "5_mode_map.pdf"), fig5)

# Figure 6: initial sensitivity dnu/dx at x = 0 vs mode position, scenario S2.
fig6 = Figure(size = (640, 460))
ax6 = Axis(fig6[1, 1]; xlabel = "Mode position at t = 0 (cm⁻¹)",
           ylabel = "dν/dx at x = 0 (cm⁻¹)",
           title = "Amplitude-only channel (S2): shift per unit conversion")
hlines!(ax6, [0.0], color = :gray, linewidth = 0.8)
vlines!(ax6, [NU0C], color = :gray, linestyle = :dash, linewidth = 0.8)
for (cname, col, mk) in (("onres", col_on, :circle), ("offres", col_off, :diamond))
    sel = [r for r in records if r.cavity == cname && r.scen == "S2"]
    scatter!(ax6, [r.nu0 for r in sel], [r.dnudx for r in sel], color = col,
             marker = mk, markersize = 10, label = cname)
end
axislegend(ax6; position = :rb, framevisible = false, labelsize = 10)
save(joinpath(figdir, "6_sensitivity_map.png"), fig6; px_per_unit = 2)
save(joinpath(figdir, "6_sensitivity_map.pdf"), fig6)

println("\nwrote $(joinpath(datadir, "mode_map.csv"))")
