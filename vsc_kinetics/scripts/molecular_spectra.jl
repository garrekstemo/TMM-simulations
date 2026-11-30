# Script 11: the molecular input spectrum itself, for validation against
# experiment.
#
# Purpose: show the exact absorption spectrum the simulation medium implies -
# no mirrors, no cavity - so anyone with an FTIR spectrum of the real reaction
# mixture can check the model band-by-band. Panel (a): decadic absorbance of a
# bare 10.6 um liquid film, A(nu) = 4 pi nu k(nu) L / ln(10), with k from the
# full model medium (C=O fundamental + all bystander bands, scenario S1) at
# x = 0, 0.5, 1.0, over 1200-5200 cm-1, plus a x20 magnified x = 0 trace of
# the 3200-5200 region so the weak NIR bands are visible. Overlaid where
# available: the digitized Coblentz benzaldehyde-in-CCl4 spectrum (reaches
# 4010 cm-1), scaled to match the model's isolated 2nu(C=O) band. Panel (b):
# zoom on the 4000-5100 cm-1 tracking window at x = 0 and x = 1 with their
# difference offset below, every band labeled with position + assignment,
# decaying vs constant color-coded as in figure 14.
#
# Key physics fact: decadic absorbance of a film of thickness L follows from
# the extinction coefficient as A = 4 pi nu k L / ln(10) (alpha = 4 pi nu k
# is the intensity absorption coefficient in cm-1 for nu in cm-1).
#
# No cavity stack in this script - the medium alone.
#
# Run: julia --project=/Users/garrek/Developer/TMM-simulations vsc_kinetics/scripts/molecular_spectra.jl

include(joinpath(@__DIR__, "model.jl"))

using CairoMakie
using Statistics
CairoMakie.activate!()

figdir = joinpath(@__DIR__, "..", "figures")
mkpath(figdir)
datadir = joinpath(@__DIR__, "..", "data")

setup = read_setup(joinpath(datadir, "cavity_setup.csv"))
A0 = setup["A0"]

L_CM = 10.6e-4          # 10.6 um film, representative of both cavities
MAG = 20.0

absorbance(nus, k) = 4pi .* nus .* k .* L_CM ./ log(10)

function film_absorbance(nus, x)
    nk = medium_nk(nus, oscillator_set(x, A0), NBG0 + DNBG * x)
    absorbance(nus, nk.k)
end

# Isolated single-band peak absorbance at x = 0 (band alone on the background
# index): the number the literature peak-absorbance ratios r were converted to.
function isolated_peak(b)
    nus = collect((b.nu - 5.0):0.5:(b.nu + 5.0))
    nk = medium_nk(nus, [b], NBG0)
    maximum(absorbance(nus, nk.k))
end

# --- band inventory ------------------------------------------------------

ASSIGN = Dict(
    1703.0 => ("nu(C=O) fundamental", "measured (papers)"),
    3390.0 => ("2nu(C=O)", "measured (Coblentz benzaldehyde, 3401 in CCl4)"),
    3340.0 => ("nu(O-H), consumed", "generic (H-bonded O-H)"),
    4460.0 => ("nu(C=O)+nu(CH)", "measured analogue (acetaldehyde 4537/4565)"),
    4540.0 => ("nu(C=O)+nu(CH)", "measured analogue (acetaldehyde 4537/4565)"),
    4485.0 => ("vinyl combination", "estimated (sum - anharmonicity)"),
    4715.0 => ("vinyl combination", "estimated (sum - anharmonicity)"),
    4800.0 => ("nu(O-H) combination", "generic (O-H combination)"),
    4400.0 => ("CH2 combination (solvent)", "generic (solvent DCE)"),
    4200.0 => ("CH2 combination (solvent)", "generic (solvent DCE)"),
    4065.0 => ("aromatic combination", "generic (aromatic)"),
    4590.0 => ("aromatic combination", "generic (aromatic cluster)"),
    4650.0 => ("aromatic combination", "generic (aromatic cluster)"),
    4680.0 => ("aromatic combination", "generic (aromatic cluster)"),
    4335.0 => ("alkyl combination", "generic (alkyl)"),
    4260.0 => ("alkyl combination", "generic (alkyl)"),
)

# --- spectra -------------------------------------------------------------

nus = NUGRID
A_x = Dict(x => film_absorbance(nus, x) for x in (0.0, 0.5, 1.0))
at(nu) = argmin(abs.(nus .- nu))

println("band inventory (film path $(round(L_CM * 1e4, digits = 1)) um, x = 0):")
println(rpad("band", 26) * rpad("nu (cm-1)", 11) * rpad("Gamma", 8) * rpad("A (cm-2)", 10) *
        rpad("A10 peak (isolated)", 21) * rpad("A10(nu0) total", 16) * "status")
co = (nu = NU0C, gam = GAMMA, amp = A0)
for b in vcat([co], BANDS_DECAYING, BANDS_CONSTANT)
    asg, status = ASSIGN[b.nu]
    println(rpad(asg, 26) * rpad(string(b.nu), 11) * rpad(string(b.gam), 8) *
            rpad(string(round(b.amp, digits = 0)), 10) *
            rpad(string(round(isolated_peak(b), digits = 4)), 21) *
            rpad(string(round(A_x[0.0][at(b.nu)], digits = 4)), 16) * status)
end
r2nu = isolated_peak((nu = 3390.0, gam = 40.0, amp = 290.0)) / isolated_peak(co)
println("2nu(C=O)/fundamental peak ratio: $(round(100 * r2nu, digits = 2)) % " *
        "(measured window 1.5-4 %)")

# --- Coblentz overlay (benzaldehyde 1% in CCl4, Coblentz II no. 10623) ----

jcampfile = joinpath("/private/tmp/claude-502/-Users-garrek-Developer-TMM-simulations",
                     "33f1925b-ebdb-4543-9af0-c38fb8d35869/scratchpad/jcamp/C100527_2.jdx")

function read_coblentz(path, peak_target)
    isfile(path) || (println("Coblentz overlay skipped: JCAMP file not found at $(path)"); return nothing)
    try
        dx = 0.0
        xs = Float64[]
        ys = Float64[]
        indata = false
        for line in eachline(path)
            startswith(line, "##DELTAX=") && (dx = parse(Float64, split(line, "=")[2]))
            startswith(line, "##END") && break
            if indata
                tok = split(line)
                length(tok) < 2 && continue
                x0 = parse(Float64, tok[1])
                for (i, t) in enumerate(tok[2:end])
                    push!(xs, x0 + (i - 1) * dx)
                    push!(ys, parse(Float64, t))
                end
            end
            startswith(line, "##XYDATA") && (indata = true)
        end
        Acob = -log10.(clamp.(ys, 1e-4, 1.0))
        keep = 3200.0 .<= xs .<= 4010.0
        xs, Acob = xs[keep], Acob[keep]
        base = median(Acob[3600.0 .<= xs .<= 3800.0])
        net = maximum(Acob[3350.0 .<= xs .<= 3450.0]) - base
        scale = peak_target / net
        nupk = xs[3350.0 .<= xs .<= 3450.0][argmax(Acob[3350.0 .<= xs .<= 3450.0])]
        println("Coblentz overlay: 2nu(C=O) peak at $(round(nupk, digits = 1)) cm-1, " *
                "net A10 = $(round(net, digits = 4)), scale factor $(round(scale, digits = 2))")
        (nu = xs, A = scale .* (Acob .- base))
    catch err
        println("Coblentz overlay skipped: $(err)")
        nothing
    end
end

cob = read_coblentz(jcampfile, MAG * isolated_peak((nu = 3390.0, gam = 40.0, amp = 290.0)))

# --- figure --------------------------------------------------------------

set_theme!(fontsize = 13)
col_dec = RGBf(0.15, 0.55, 0.25)
col_con = RGBf(0.55, 0.35, 0.75)
cx = Dict(0.0 => RGBf(0.12, 0.35, 0.66), 0.5 => RGBf(0.10, 0.62, 0.62),
          1.0 => RGBf(0.86, 0.55, 0.10))

fig = Figure(size = (1080, 780))

axa = Axis(fig[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Decadic absorbance",
           title = "(a) Bare 10.6 µm liquid film implied by the model medium (no mirrors, S1)")
mreg = nus .>= 3200.0
for x in (0.0, 0.5, 1.0)
    lines!(axa, nus, A_x[x], color = cx[x], linewidth = 1.4, label = "x = $(x)")
end
lines!(axa, nus[mreg], MAG .* A_x[0.0][mreg], color = (cx[0.0], 0.55), linestyle = :dash,
       linewidth = 1.2, label = "x = 0, ×20 (3200–5200)")
if cob !== nothing
    # Direct comparison target: the model's 2nu(C=O) band alone (the full x20
    # trace is off scale here - the broad O-H fundamental lies underneath).
    sub = 3200.0 .<= nus .<= 3700.0
    nk2 = medium_nk(nus[sub], [(nu = 3390.0, gam = 40.0, amp = 290.0)], NBG0)
    lines!(axa, nus[sub], MAG .* absorbance(nus[sub], nk2.k), color = :black,
           linestyle = :dot, linewidth = 1.2, label = "model 2ν(C=O) alone, ×20")
    lines!(axa, cob.nu, cob.A, color = (:black, 0.65), linewidth = 0.9,
           label = "digitized Coblentz (partial range, scaled ×20 equiv.)")
end
ymax_a = 1.1 * max(maximum(A_x[0.0]),
                   MAG * maximum(A_x[0.0][nus .>= 3900.0]),
                   cob === nothing ? 0.0 : maximum(cob.A))
ylims!(axa, 0, ymax_a)
text!(axa, 3340, 0.97 * ymax_a, text = "×20 trace off scale:\nν(O–H) 3340",
      align = (:center, :top), fontsize = 10, color = (cx[0.0], 0.8))
axislegend(axa; position = :lt, framevisible = false, labelsize = 10)

axb = Axis(fig[2, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Decadic absorbance",
           title = "(b) Tracking window 4000–5100 cm⁻¹: x = 0, x = 1, and difference")
zreg = 4000.0 .<= nus .<= 5100.0
nz = nus[zreg]
A0z = A_x[0.0][zreg]
A1z = A_x[1.0][zreg]
doff = -0.012
lines!(axb, nz, A0z, color = cx[0.0], linewidth = 1.5, label = "x = 0")
lines!(axb, nz, A1z, color = cx[1.0], linewidth = 1.5, label = "x = 1")
hlines!(axb, [doff], color = (:gray, 0.6), linestyle = :dot, linewidth = 0.8)
lines!(axb, nz, (A1z .- A0z) .+ doff, color = (:black, 0.8), linewidth = 1.2,
       label = "difference (x=1 − x=0), offset")
for b in vcat(BANDS_DECAYING, BANDS_CONSTANT)
    4000.0 <= b.nu <= 5100.0 || continue
    dec = b in BANDS_DECAYING
    col = dec ? col_dec : col_con
    near = abs.(nz .- b.nu) .<= 30.0
    ybase = maximum(A0z[near]) + 0.003
    lines!(axb, [b.nu, b.nu], [ybase - 0.002, ybase + 0.001], color = col, linewidth = 1.4)
    text!(axb, b.nu, ybase + 0.002,
          text = "$(Int(b.nu))  $(replace(ASSIGN[b.nu][1], "nu" => "ν", " (solvent)" => ""))",
          rotation = pi / 2, align = (:left, :center), fontsize = 9.5, color = col)
end
lines!(axb, [NaN], [NaN], color = col_dec, label = "decaying bands (∝ 1−x)")
lines!(axb, [NaN], [NaN], color = col_con, label = "constant bands")
ylims!(axb, doff + minimum(A1z .- A0z) - 0.003, 0.085)
axislegend(axb; position = :rt, framevisible = false, labelsize = 10)

save(joinpath(figdir, "15_molecular_spectra.png"), fig; px_per_unit = 2)
save(joinpath(figdir, "15_molecular_spectra.pdf"), fig)
println("saved figures/15_molecular_spectra.png/.pdf")
