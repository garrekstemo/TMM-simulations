# Script 1: geometry and coupling calibration for the VSC kinetics-readout study.
#
# Purpose: fix the two cavity lengths and the oscillator amplitude used by the
# rest of the study. L_on puts the 5th Fabry-Perot mode of the bare (A = 0)
# liquid on the C=O band at 1703 cm-1; L_off puts 1703 cm-1 halfway between two
# modes; A0 is tuned so the on-resonance polariton doublet splits by 60 cm-1.
#
# Key physics fact: a metal-mirror Fabry-Perot mode sits near m * FSR only up
# to the mirror reflection phase, so lengths are found by iterating the actual
# TMM peak position rather than the ideal-phase formula.
#
# Stack:
#
#     ZnSe window | Au 10 nm | liquid (n_bg 1.445, Lorentz C=O 1703) | Au 10 nm | ZnSe window
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/scripts/cavity_setup.jl

include(joinpath(@__DIR__, "model.jl"))

using CairoMakie
CairoMakie.activate!()

figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)
datadir = joinpath(@__DIR__, "..", "data")
mkpath(datadir)

# 1. On-resonance length: 5th bare-medium mode at 1703 cm-1.
nus_loc = collect(1400.0:0.25:2000.0)
L_on = 5 * 1e4 / (2 * NBG0 * NU0C)
nu_found = NaN
for iter in 1:30
    T = transmittance(nus_loc, 0.0, NBG0, L_on)
    pks = find_refined(nus_loc, T; min_prom = 0.01)
    global nu_found = nearest_peak(pks, NU0C).nu
    abs(nu_found - NU0C) < 0.05 && break
    global L_on *= nu_found / NU0C
end
println("L_on = $(round(L_on, digits = 4)) um, bare mode at $(round(nu_found, digits = 3)) cm-1")

# Mode-order confirmation: count bare-cavity transmission peaks from low
# frequency. The stack itself is used; if the ZnSe dispersion data or the
# numerics fail below ~700 cm-1 the count falls back to a 700 cm-1 start plus
# an FSR-based estimate of the modes below the start.
count_start = 350.0
local_pks = nothing
try
    nus_cnt = collect(count_start:0.5:1900.0)
    T_cnt = transmittance(nus_cnt, 0.0, NBG0, L_on)
    global local_pks = find_refined(nus_cnt, T_cnt; min_prom = 0.005)
catch err
    println("low-frequency count from 350 failed ($(typeof(err))); falling back to 700 cm-1 start")
    global count_start = 700.0
    nus_cnt = collect(count_start:0.5:1900.0)
    T_cnt = transmittance(nus_cnt, 0.0, NBG0, L_on)
    global local_pks = find_refined(nus_cnt, T_cnt; min_prom = 0.005)
end
cnt_pos = sort([p.nu for p in local_pks])
fsr_low = length(cnt_pos) >= 2 ? cnt_pos[2] - cnt_pos[1] : NaN
below = round(Int, cnt_pos[1] / fsr_low) - 1
idx_1703 = findmin(abs.(cnt_pos .- NU0C))[2]
m_count = below + idx_1703
println("mode count: first found peak $(round(cnt_pos[1], digits = 1)) cm-1, " *
        "$(below) modes estimated below $(round(count_start, digits = 0)) cm-1, " *
        "mode order at 1703 = $(m_count)")

# 2. Off-resonance length: 1703 cm-1 midway between two bare modes.
nus_loc2 = collect(1250.0:0.25:2150.0)
L_off = 1.1 * L_on
nu_below, nu_above = NaN, NaN
for iter in 1:30
    T = transmittance(nus_loc2, 0.0, NBG0, L_off)
    pks = find_refined(nus_loc2, T; min_prom = 0.01)
    pos = [p.nu for p in pks]
    global nu_below = maximum(filter(<(NU0C), pos))
    global nu_above = minimum(filter(>(NU0C), pos))
    d_lo = NU0C - nu_below
    d_hi = nu_above - NU0C
    abs(d_lo - d_hi) <= 2.0 && break
    global L_off *= 0.5 * (nu_below + nu_above) / NU0C
end
println("L_off = $(round(L_off, digits = 4)) um, straddling modes at " *
        "$(round(nu_below, digits = 2)) and $(round(nu_above, digits = 2)) cm-1")

# 3. Coupling amplitude: 60 cm-1 polariton splitting on the L_on cavity.
nus_pol = collect(1400.0:0.25:2000.0)
function polariton_splitting(A)
    T = transmittance(nus_pol, A, NBG0, L_on)
    pks = find_refined(nus_pol, T; min_prom = 0.002)
    lo = [p for p in pks if p.nu < NU0C]
    hi = [p for p in pks if p.nu > NU0C]
    lp = lo[argmax([p.prom for p in lo])]
    up = hi[argmax([p.prom for p in hi])]
    up.nu - lp.nu
end

A1, A2 = 5.0e3, 9.0e3
s1 = polariton_splitting(A1)
s2 = polariton_splitting(A2)
A0 = A2
for iter in 1:40
    global A0 = A1 + (60.0 - s1) * (A2 - A1) / (s2 - s1)
    s = polariton_splitting(A0)
    abs(s - 60.0) < 0.5 && break
    global A1, s1 = A2, s2
    global A2, s2 = A0, s
end
split0 = polariton_splitting(A0)
println("A0 = $(round(A0, digits = 1)) cm-2, splitting $(round(split0, digits = 2)) cm-1")

# 4. Bare-mode linewidth at 1703 on the L_on cavity.
T_bare_loc = transmittance(nus_loc, 0.0, NBG0, L_on)
pk_1703 = nearest_peak(find_refined(nus_loc, T_bare_loc; min_prom = 0.01), NU0C)
fwhm_1703 = pk_1703.fwhm
Q_1703 = pk_1703.nu / fwhm_1703

# Full t=0 spectra (full coupling A0) for both cavities and the bare references.
T_on = transmittance(NUGRID, A0, NBG0, L_on)
T_off = transmittance(NUGRID, A0, NBG0, L_off)
T_on_bare = transmittance(NUGRID, 0.0, NBG0, L_on)
T_off_bare = transmittance(NUGRID, 0.0, NBG0, L_off)

pks_on = find_refined(NUGRID, T_on; min_prom = 0.002)
pks_off = find_refined(NUGRID, T_off; min_prom = 0.002)
pks_on_bare = find_refined(NUGRID, T_on_bare; min_prom = 0.002)
pks_off_bare = find_refined(NUGRID, T_off_bare; min_prom = 0.002)

function median_fsr(pks, lo, hi)
    pos = sort([p.nu for p in pks if lo <= p.nu <= hi])
    d = diff(pos)
    isempty(d) && return NaN
    sort(d)[cld(length(d), 2)]
end
FSR_on = median_fsr(pks_on_bare, 1200.0, 5200.0)
FSR_off = median_fsr(pks_off_bare, 1200.0, 5200.0)
finesse_on = FSR_on / fwhm_1703

println("bare mode at 1703: FWHM = $(round(fwhm_1703, digits = 2)) cm-1, " *
        "Q = $(round(Q_1703, digits = 1)), FSR_on = $(round(FSR_on, digits = 2)) cm-1, " *
        "finesse = $(round(finesse_on, digits = 1))")
println("m from FSR: $(round(NU0C / FSR_on, digits = 2)) (rounded $(round(Int, NU0C / FSR_on))), " *
        "m from counting: $(m_count)")

# 5. Figure 1: overview and zoom.
set_theme!(fontsize = 13)
col_on = RGBf(0.12, 0.47, 0.85)
col_off = RGBf(0.84, 0.13, 0.22)

fig1 = Figure(size = (1000, 640))
axa = Axis(fig1[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance (offset)",
           title = "t = 0 spectra, full coupling")
offset = 1.1 * maximum(T_on)
lines!(axa, NUGRID, T_on, color = col_on, linewidth = 0.9, label = "on-resonance")
lines!(axa, NUGRID, T_off .+ offset, color = col_off, linewidth = 0.9, label = "off-resonance (offset)")
vlines!(axa, [NU0C], color = :gray, linestyle = :dash)
axislegend(axa; position = :rt, framevisible = false, labelsize = 11)

axb = Axis(fig1[1, 2]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Normalized transmittance (offset)",
           title = "Polariton doublet vs straddling modes")
mzoom = 1450.0 .<= NUGRID .<= 1950.0
lines!(axb, NUGRID[mzoom], T_on[mzoom] ./ maximum(T_on[mzoom]), color = col_on,
       linewidth = 1.2, label = "on-resonance")
lines!(axb, NUGRID[mzoom], T_off[mzoom] ./ maximum(T_off[mzoom]) .+ 1.1, color = col_off,
       linewidth = 1.2, label = "off-resonance (offset)")
vlines!(axb, [NU0C], color = :gray, linestyle = :dash)
axislegend(axb; position = :rt, framevisible = false, labelsize = 11)

save(joinpath(figdir, "1_cavity_setup.png"), fig1; px_per_unit = 2)
save(joinpath(figdir, "1_cavity_setup.pdf"), fig1)

# 6. Data file and console table.
setup_path = joinpath(datadir, "cavity_setup.csv")
open(setup_path, "w") do io
    println(io, "key,value")
    println(io, "L_on_um,$(L_on)")
    println(io, "L_off_um,$(L_off)")
    println(io, "A0,$(A0)")
    println(io, "splitting_cm1,$(split0)")
    println(io, "FSR_on_cm1,$(FSR_on)")
    println(io, "FSR_off_cm1,$(FSR_off)")
    println(io, "fwhm_1703_cm1,$(fwhm_1703)")
    println(io, "Q_1703,$(Q_1703)")
    println(io, "finesse_on,$(finesse_on)")
    println(io, "mode_order_1703,$(m_count)")
    println(io, "mode_table,cavity/index/nu0/fwhm")
    for (name, pks) in (("onres", pks_on), ("offres", pks_off))
        for (i, p) in enumerate(sort(pks, by = q -> q.nu))
            println(io, "$(name),$(i),$(round(p.nu, digits = 3)),$(round(p.fwhm, digits = 3))")
        end
    end
end

println("\nmode table (t = 0, full coupling):")
println("cavity   index   nu (cm-1)   FWHM (cm-1)")
for (name, pks) in (("onres", pks_on), ("offres", pks_off))
    for (i, p) in enumerate(sort(pks, by = q -> q.nu))
        println("$(rpad(name, 9))$(rpad(i, 8))$(rpad(round(p.nu, digits = 2), 12))$(round(p.fwhm, digits = 2))")
    end
end
println("\nwrote $(setup_path)")
