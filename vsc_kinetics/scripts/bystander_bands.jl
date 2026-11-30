# Script 7: probe readout with bystander NIR bands in the medium.
#
# Purpose: repeat the ~4600 cm-1 probe readout (scenario S1) with weak
# overtone/combination oscillators added to the liquid - some decaying with
# the reactant, some constant (solvent, persisting groups) - and ask whether
# the extra dispersion changes the apparent rate differently in the on- and
# off-resonance cavities. Three readouts as in readout_method.jl: (a)
# Lorentzian fit on the ideal cavity, (b) the same fit on the sigma_L = 0.2 um
# thickness-broadened cavity, (c) raw argmax after a 4 cm-1 instrument
# lineshape on a 1.0 cm-1 grid. A x3 variant triples all decaying band
# amplitudes (literature intensities are good to about a factor 3).
#
# Key physics fact: a bystander band adds a dispersion kink to n(nu) around
# its center; a probe mode sitting on a DECAYING band inherits extra
# x-dependent shift (its dielectric weight scales with 1 - x), while a
# CONSTANT band only reshapes the static background. The on-res probe
# (4431 cm-1) sits on the DCE 4400 / aldehyde 4460 cm-1 group; the off-res
# probe (4648 cm-1) sits on the weak aromatic cluster - an asymmetry that can
# masquerade as a coupling effect.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid + bands, L_on or L_off | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations -t 8 --gcthreads=1 vsc_kinetics/scripts/bystander_bands.jl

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

nus_w = collect(4000.0:0.25:5100.0)
au_nk = material_nk(AU, nus_w)
zn_nk = material_nk(ZNSE, nus_w)
xs_all = vcat([x_true(t) for t in TS], 1.0)

t_wall = time()

# No-band S1 reference values from readout_method.jl for comparison.
ref_ratio = Dict(("onres", "a") => 1.0138, ("offres", "a") => 1.0138,
                 ("onres", "b") => 1.0123, ("offres", "b") => 1.0196,
                 ("onres", "c") => 1.0164, ("offres", "c") => 1.0271)
ref_onoff = Dict("a" => 1.000, "b" => 1.0072, "c" => 1.0105)

results = Dict{Tuple{String, Float64, String}, Any}()
tracks = Dict{Tuple{String, Float64, String}, Any}()

for (cname, L, fsr) in (("onres", L_on, FSR_on), ("offres", L_off, FSR_off)), scale in (1.0, 3.0)
    osc(x) = oscillator_set(x, A0; scale_dec = scale)
    ideal = [transmittance_osc(nus_w, osc(x), NBG0 + DNBG * x, L; au_nk, zn_nk) for x in xs_all]
    broad = [broadened_transmittance_osc(nus_w, osc(x), NBG0 + DNBG * x, L;
                                         npts = 61, au_nk, zn_nk) for x in xs_all]
    nu_des = nearest_peak(find_refined(nus_w, ideal[1]; min_prom = MIN_PROM), 4600.0).nu
    ra = fit_readout_probe(TS, nus_w, ideal, nu_des)
    rb = fit_readout_probe(TS, nus_w, broad, nu_des; presmooth = 15.0)
    rc = argmax_probe(TS, nus_w, broad, nu_des, fsr; dsub = 1.0)
    results[(cname, scale, "a")] = ra.ro
    results[(cname, scale, "b")] = rb.ro
    results[(cname, scale, "c")] = rc
    tracks[(cname, scale, "broad_t0")] = broad[1]
    (ra.flagged || rb.flagged) && println("warning: $(cname) x$(scale) fit tracking flagged")
    println("$(cname) scale $(scale) done, $(round(time() - t_wall, digits = 1)) s")
    flush(stdout)
end

println("\nbystander-band probe readout (S1), kappa_app/kappa vs no-band reference:")
println("cavity   scale   readout   nu0 (cm-1)   kappa_app/kappa   no-band ref")
rows = Vector{Vector{Any}}()
for cname in ("onres", "offres"), scale in (1.0, 3.0), rd in ("a", "b", "c")
    r = results[(cname, scale, rd)]
    ratio = r.kappa_app / KAPPA_TRUE
    println("$(rpad(cname, 9))$(rpad(scale, 8))$(rpad(rd, 10))$(rpad(round(r.nu0, digits = 2), 13))" *
            "$(rpad(round(ratio, sigdigits = 5), 18))$(ref_ratio[(cname, rd)])")
    push!(rows, [cname, scale, rd, round(r.nu0, digits = 3), round(r.nu_inf, digits = 3),
                 round(r.kappa_app, sigdigits = 6), round(ratio, sigdigits = 6)])
end
for scale in (1.0, 3.0), rd in ("a", "b", "c")
    onoff = results[("offres", scale, rd)].kappa_app / results[("onres", scale, rd)].kappa_app
    println("scale $(scale), readout $(rd): off/on = $(round(onoff, sigdigits = 5)) " *
            "(no-band ref $(ref_onoff[rd]))")
    push!(rows, ["ratio_off_over_on", scale, rd, "", "", "", round(onoff, sigdigits = 6)])
end
write_csv(joinpath(datadir, "bystander_bands.csv"),
          "cavity,scale,readout,nu0,nu_inf,kappa_app,kappa_app_over_kappa", rows)

# Figure 10: t = 0 broadened spectra with band positions, and probe tracks.
set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)
col_dec = RGBf(0.15, 0.55, 0.25)
col_con = RGBf(0.55, 0.35, 0.75)

fig10 = Figure(size = (1060, 440))
axa = Axis(fig10[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance (offset)",
           title = "t = 0 broadened spectra with bystander bands (×1)")
T_on0 = tracks[("onres", 1.0, "broad_t0")]
T_off0 = tracks[("offres", 1.0, "broad_t0")]
off10 = 1.1 * maximum(T_on0)
lines!(axa, nus_w, T_on0, color = col_on, linewidth = 1.1, label = "on-res")
lines!(axa, nus_w, T_off0 .+ off10, color = col_off, linewidth = 1.1, label = "off-res (offset)")
for b in BANDS_DECAYING
    4000 <= b.nu <= 5100 && vlines!(axa, [b.nu], color = (col_dec, 0.6), linewidth = 1.0)
end
for b in BANDS_CONSTANT
    4000 <= b.nu <= 5100 && vlines!(axa, [b.nu], color = (col_con, 0.6), linestyle = :dash,
                                    linewidth = 1.0)
end
lines!(axa, [NaN], [NaN], color = col_dec, label = "decaying band")
lines!(axa, [NaN], [NaN], color = col_con, linestyle = :dash, label = "constant band")
axislegend(axa; position = :lt, framevisible = false, labelsize = 10)

axb = Axis(fig10[1, 2]; xlabel = "Time (min)", ylabel = "ν(t) − ν₀ (cm⁻¹)",
           title = "Tracked probe (readouts b and c, ×1)")
for (cname, col) in (("onres", col_on), ("offres", col_off))
    rb = results[(cname, 1.0, "b")]
    nut = rb.nu0 .- rb.x_app .* (rb.nu0 - rb.nu_inf)
    lines!(axb, TS, nut .- rb.nu0, color = col, linewidth = 1.6, label = "$(cname), fit")
    rc = results[(cname, 1.0, "c")]
    nutc = rc.nu0 .- rc.x_app .* (rc.nu0 - rc.nu_inf)
    stairs!(axb, TS, nutc .- rc.nu0, color = col, linewidth = 1.0, linestyle = :dot,
            label = "$(cname), argmax")
end
axislegend(axb; position = :lb, framevisible = false, labelsize = 10)
save(joinpath(figdir, "10_bystander_probe.png"), fig10; px_per_unit = 2)
save(joinpath(figdir, "10_bystander_probe.pdf"), fig10)

println("total wall time: $(round(time() - t_wall, digits = 1)) s")
