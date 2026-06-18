# Independent verification + figure for the workflow's winning 800 nm BSW design
# (strategy "cappaper"). Reconstruct the exact stack and recompute every metric
# from scratch, then plot the reflectance dip, the field profile, and the
# normal-incidence spectrum (fringes).
#
# Winner: substrate / SiO2 100 / [Ta2O5 118.2 / SiO2 169.57] x5 / SiO2 12 / Ta2O5 48 / air

using RefractiveIndex
using TransferMatrix
using CairoMakie
CairoMakie.activate!()

nm = 1e-3
n_air = RefractiveMaterial("other", "air", "Ciddor")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5r = RefractiveMaterial("main", "Ta2O5", "Bright-amorphous")
n_glass = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
n_ta2o5 = let f = n_ta2o5r; x -> real(f(x)) + 2e-4im; end
lam = 0.800
ns = real(n_glass(lam)); n0 = real(n_air(lam))
k0 = 2π / (lam*1e3)

tH = 118.2; tL = 169.57; spacer = 100.0; capL = 12.0; capH = 48.0; nper = 5
layers = [Layer(n_glass, 0.5), Layer(n_sio2, spacer*nm),
    repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], nper)...,
    Layer(n_sio2, capL*nm), Layer(n_ta2o5, capH*nm), Layer(n_air, 0.5)]

# reflectance dip vs n_eff over the FULL excitable window (find the global min and
# confirm it is the surface mode, not a buried resonance)
nes = collect(range(1.03, 0.997*ns, length = 1200))
Rss = [transfer(lam, layers; θ = asin(ne/ns)).Rss for ne in nes]
imin = argmin(Rss); ne_mode = nes[imin]

# confinement at the dip
function confine(ne)
    fld = efield(lam, layers; θ = asin(ne/ns), dz = 0.0005)
    I = abs2.(fld.s[2, :]); In = I ./ maximum(I)
    zsurf = fld.boundaries[end]; znm = (zsurf .- fld.z) .* 1e3
    (peak_z = znm[argmax(In)], frac = sum(In[(znm .> -150) .& (znm .< 350)]) / sum(In),
     znm = znm, I = In, bnd = (zsurf .- fld.boundaries) .* 1e3, zg = zsurf*1e3)
end
c = confine(ne_mode)

# gap confinement
mir = [Layer(n_glass,0.5), repeat([Layer(n_ta2o5,tH*nm), Layer(n_sio2,tL*nm)],30)..., Layer(n_air,0.5)]
gapR = transfer(lam, mir; θ = asin(ne_mode/ns)).Rss

# normal-incidence spectrum (fringes)
ls = collect(650.0:1.0:950.0)
Tn = [transfer(l*nm, layers; θ = 0.0).Tss for l in ls]
w = 15; nT = length(Tn); sm = similar(Tn)
for i in 1:nT
    a = max(1,i-w); b = min(nT,i+w); sm[i] = sum(@view Tn[a:b])/(b-a+1)
end
fringe = sqrt(sum((Tn .- sm).^2)/nT)

println("=== INDEPENDENT VERIFICATION of winner (cappaper) ===")
println("mode n_eff = $(round(ne_mode, digits=4))  (θ_glass = $(round(rad2deg(asin(ne_mode/ns)), digits=2))°)")
println("Rss_min    = $(round(minimum(Rss), digits=4))")
println("gap_Rss    = $(round(gapR, digits=4))   (>=0.98 gap-confined)")
println("field peak = $(round(c.peak_z, digits=1)) nm,  outer frac = $(round(c.frac, digits=3))")
println("fringe_std = $(round(fringe, digits=4))")
println("GATES: gap=$(gapR>=0.98) surface=$(c.frac>=0.5 && abs(c.peak_z)<=60) " *
        "excitable=$(1.03<=ne_mode<=1.48) dip=$(minimum(Rss)<0.85)")

# ---- figure ----
fig = Figure(size = (1150, 430))
Label(fig[0,1:3], "Optimized 800 nm BSW (cap-bilayer design, workflow winner) — independent check",
      fontsize = 15, font = :bold)

axA = Axis(fig[1,1], xlabel = "n_eff = β/k₀", ylabel = "Rss (from substrate)",
    title = "BSW reflectance dip")
lines!(axA, nes, Rss, color = :royalblue)
scatter!(axA, [ne_mode], [minimum(Rss)], color = :crimson, marker = :dtriangle, markersize = 11)
text!(axA, ne_mode, minimum(Rss), text = "  n_eff=$(round(ne_mode,digits=3))", align=(:left,:bottom), fontsize=10)

axB = Axis(fig[1,2], xlabel = "z from air surface (nm)", ylabel = "|Eᵧ|² (norm.)",
    title = "Field profile (peak $(round(c.peak_z,digits=0)) nm, $(round(c.frac*100,digits=0))% confined)")
for b in c.bnd; vlines!(axB, [b], color=(:gray60,0.3), linewidth=0.5); end
vlines!(axB, [0.0], color=(:black,0.6)); vlines!(axB, [c.zg], color=(:orange,0.7))
lines!(axB, c.znm, c.I, color = :crimson, linewidth = 2)
xlims!(axB, -80, c.zg + 80)

axC = Axis(fig[1,3], xlabel = "Wavelength (nm)", ylabel = "Tss (normal incidence)",
    title = "Spectrum / fringes (std $(round(fringe,digits=3)))")
lines!(axC, ls, Tn, color = :seagreen)
vlines!(axC, [800.0], color = (:black,0.4), linestyle = :dash)

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_winner_800nm.png"), fig, px_per_unit = 2)
println("\nSaved ", joinpath(figdir, "bsw_winner_800nm.png"))
