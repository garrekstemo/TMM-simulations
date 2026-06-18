# Extra views of the 800 nm BSW design study, recomputed live from every team's
# stack so the figures are self-verifying:
#   figure 1 (bsw_team_comparison_800nm.png)
#     A  TE reflectance dips of the three GENUINE designs, overlaid
#     B  field profiles |E_y|^2 of the three genuine designs at their mode
#     C  the cap-free "mode-misidentification" trap: field at the CLAIMED n_eff
#        (buried) vs the TRUE surface mode for a cap-free contrast
#     D  design-space scatter: confinement vs dip depth (size = fringe), all 5
#   figure 2 (bsw_critical_coupling_800nm.png)
#     E  R_min vs number of periods N (under / critical / over coupling)
#     F  angular FWHM vs N

using RefractiveIndex
using TransferMatrix
using CairoMakie
CairoMakie.activate!()

nm = 1e-3
n_air    = RefractiveMaterial("other", "air", "Ciddor")
n_sio2   = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5r = RefractiveMaterial("main", "Ta2O5", "Bright-amorphous")
n_glass  = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
n_ta2o5  = let f = n_ta2o5r; x -> real(f(x)) + 2e-4im; end
lam = 0.800
ns = real(n_glass(lam))

# ---- helpers -------------------------------------------------------------------
function dipscan(layers; lo = 1.03, hi = 0.999*ns, n = 1500)
    nes = collect(range(lo, hi, length = n))
    R = [transfer(lam, layers; θ = asin(ne/ns)).Rss for ne in nes]
    nes, R
end
function fieldprof(layers, ne)
    fld = efield(lam, layers; θ = asin(ne/ns), dz = 0.0005)
    I = abs2.(fld.s[2, :]); I ./= maximum(I)
    zsurf = fld.boundaries[end]; znm = (zsurf .- fld.z) .* 1e3
    frac = sum(I[(znm .> -150) .& (znm .< 350)]) / sum(I)
    (znm = znm, I = I, frac = frac, peak = znm[argmax(I)],
     zg = zsurf*1e3, bnd = (zsurf .- fld.boundaries) .* 1e3)
end
function fringe_std(layers)
    ls = collect(700.0:1.0:900.0)
    T = [transfer(l*nm, layers; θ = 0.0).Tss for l in ls]
    w = 15; n = length(T); sm = similar(T)
    for i in 1:n; a = max(1, i-w); b = min(n, i+w); sm[i] = sum(@view T[a:b])/(b-a+1); end
    sqrt(sum((T .- sm).^2)/n)
end
# refine the dip floor around a coarse minimum (the modes are sharp; a coarse
# common grid under-resolves the deepest ones)
function refine_dip(layers, ne0; span = 0.012, n = 2500)
    nes = collect(range(max(1.001, ne0 - span), ne0 + span, length = n))
    R = [transfer(lam, layers; θ = asin(ne/ns)).Rss for ne in nes]
    i = argmin(R); (nem = nes[i], Rmin = R[i])
end

# ---- the five team stacks (substrate -> air) -----------------------------------
period(tH, tL, n) = repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], n)
cappaper = [Layer(n_glass,0.5), Layer(n_sio2,100*nm), period(118.2,169.57,5)...,
            Layer(n_sio2,12*nm), Layer(n_ta2o5,48*nm), Layer(n_air,0.5)]
uscale   = [Layer(n_glass,0.5), Layer(n_sio2,289*nm), period(132.0,191.2,5)...,
            Layer(n_sio2,17.9*nm), Layer(n_ta2o5,4.9*nm), Layer(n_air,0.5)]
capoptim = [Layer(n_glass,0.5), Layer(n_sio2,60*nm), period(109.48,224.26,4)...,
            Layer(n_sio2,25*nm), Layer(n_ta2o5,60*nm), Layer(n_air,0.5)]
amqwmin  = [Layer(n_glass,0.5), Layer(n_sio2,60*nm), period(115.03,228.66,4)...,
            Layer(n_air,0.5)]
defect   = [Layer(n_glass,0.5), period(117.62,251.32,4)..., Layer(n_ta2o5,117.62*nm),
            Layer(n_sio2,224.0*nm), Layer(n_air,0.5)]

teams = [(name="cappaper", L=cappaper, cap=true,  genuine=true,  col=:crimson),
         (name="uscale",   L=uscale,   cap=true,  genuine=true,  col=:seagreen),
         (name="capoptim", L=capoptim, cap=true,  genuine=true,  col=:royalblue),
         (name="amqwmin",  L=amqwmin,  cap=false, genuine=false, col=:darkorange),
         (name="defect",   L=defect,   cap=false, genuine=false, col=:purple)]

println("team       dip_neff   dip_Rss   conf_frac   peak_nm   fringe")
rows = []
for t in teams
    nes, R = dipscan(t.L)
    nem0 = nes[argmin(R)]
    rf = refine_dip(t.L, nem0)
    fp = fieldprof(t.L, rf.nem)
    fr = fringe_std(t.L)
    push!(rows, (t..., nes = nes, R = R, nem = rf.nem, Rmin = rf.Rmin, fp = fp, fringe = fr))
    println(rpad(t.name,10), "  ", rpad(round(rf.nem,digits=4),9), "  ",
            rpad(round(rf.Rmin,sigdigits=3),9), "  ", rpad(round(fp.frac,digits=3),10), "  ",
            rpad(round(fp.peak,digits=1),8), "  ", round(fr,digits=4))
end

# =================================================================================
# FIGURE 1 — team comparison
fig = Figure(size = (1240, 900))
Label(fig[0, 1:2], "800 nm BSW — design comparison across the five teams (recomputed)", fontsize = 16, font = :bold)

axA = Axis(fig[1,1], title = "A · TE reflectance dips (genuine designs)",
    xlabel = "n_eff = β/k₀", ylabel = "R_ss", titlesize = 13)
for r in rows
    r.genuine || continue
    lines!(axA, r.nes, r.R, color = r.col, linewidth = 1.8,
           label = "$(r.name)  (n_eff $(round(r.nem,digits=3)), R_min $(round(r.Rmin,sigdigits=2)))")
end
axislegend(axA, position = :lb, framevisible = false, labelsize = 9)
xlims!(axA, 1.03, 1.45)

axB = Axis(fig[1,2], title = "B · field profiles at the surface mode (genuine)",
    xlabel = "z from air surface (nm)", ylabel = "|Eᵧ|² (norm.)", titlesize = 13)
for r in rows
    r.genuine || continue
    lines!(axB, r.fp.znm, r.fp.I, color = r.col, linewidth = 2,
           label = "$(r.name)  ($(round(Int,r.fp.frac*100))% conf.)")
end
vlines!(axB, [0.0], color = (:black,0.6))
axislegend(axB, position = :rt, framevisible = false, labelsize = 9)
xlims!(axB, -60, 1300)

# C — cap-free trap, using defect: claimed 1.225 (buried) vs true surface mode
dref = rows[5]                              # defect
fp_claim = fieldprof(defect, 1.225)
fp_true  = dref.fp
axC = Axis(fig[2,1], title = "C · cap-free trap (defect): claimed vs true operating point",
    xlabel = "z from air surface (nm)", ylabel = "|Eᵧ|² (norm.)", titlesize = 13)
vlines!(axC, [0.0], color = (:black,0.6))
vlines!(axC, [fp_true.zg], color = (:orange,0.6))
lines!(axC, fp_claim.znm, fp_claim.I, color = (:purple,0.5), linewidth = 2,
       label = "claimed n_eff=1.225 (peak $(round(Int,fp_claim.peak)) nm, $(round(Int,fp_claim.frac*100))%)")
lines!(axC, fp_true.znm, fp_true.I, color = :purple, linewidth = 2,
       label = "true n_eff=$(round(dref.nem,digits=3)) (peak $(round(Int,fp_true.peak)) nm, $(round(Int,fp_true.frac*100))%)")
text!(axC, fp_true.zg, 0.9, text = " substrate", color = :orange, align = (:left,:center), fontsize = 9)
axislegend(axC, position = :rt, framevisible = false, labelsize = 9)

# D — design-space scatter: confinement vs dip depth (size ∝ fringe)
axD = Axis(fig[2,2], title = "D · design space: confinement vs coupling (size ∝ fringe)",
    xlabel = "surface confinement (energy fraction)", ylabel = "dip R_min  (log, lower = deeper)",
    yscale = log10, titlesize = 13)
for r in rows
    ms = 10 + 600*r.fringe
    scatter!(axD, [r.fp.frac], [max(r.Rmin,1e-3)], color = (r.col, r.genuine ? 1.0 : 0.35),
             marker = r.cap ? :circle : :rect, markersize = ms,
             strokecolor = r.col, strokewidth = r.genuine ? 0 : 2)
    text!(axD, r.fp.frac, max(r.Rmin,1e-3),
          text = "  $(r.name)\n  n_eff $(round(r.nem,digits=2))", align = (:left,:center), fontsize = 8.5)
end
text!(axD, 0.02, 0.02, text = "● capped   ■ cap-free   filled = genuine as submitted\nbigger marker = more fringe",
      space = :relative, align = (:left,:bottom), fontsize = 8.5, color = :gray30)
xlims!(axD, 0.45, 0.92)

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_team_comparison_800nm.png"), fig, px_per_unit = 2)
println("Saved ", joinpath(figdir, "bsw_team_comparison_800nm.png"))

# =================================================================================
# FIGURE 2 — critical-coupling curve on the cappaper family (vary N, spacer 100)
function coupling_metrics(np)
    L = [Layer(n_glass,0.5), Layer(n_sio2,100*nm), period(118.2,169.57,np)...,
         Layer(n_sio2,12*nm), Layer(n_ta2o5,48*nm), Layer(n_air,0.5)]
    nes = collect(range(1.17, 1.23, length = 2400))
    R = [transfer(lam, L; θ = asin(ne/ns)).Rss for ne in nes]
    i = argmin(R); Rmin = R[i]; nem = nes[i]
    half = Rmin + (1 - Rmin)/2
    lo = i; while lo > 1 && R[lo] < half; lo -= 1; end
    hi = i; while hi < length(R) && R[hi] < half; hi += 1; end
    dne = nes[hi] - nes[lo]
    dθ = rad2deg(dne / (ns*cos(asin(nem/ns))))
    (Rmin = Rmin, fwhm = dθ, nem = nem)
end
Ns = 3:7
cm = [coupling_metrics(n) for n in Ns]

fig2 = Figure(size = (1080, 430))
Label(fig2[0, 1:2], "Critical coupling: the number of periods N is the master knob (cappaper family, spacer 100 nm)",
      fontsize = 14, font = :bold)
axE = Axis(fig2[1,1], title = "E · on-resonance dip R_min vs N", xlabel = "number of periods N",
    ylabel = "R_min  (log)", yscale = log10, xticks = collect(Ns), titlesize = 13)
lines!(axE, collect(Ns), [c.Rmin for c in cm], color = :black)
scatter!(axE, collect(Ns), [c.Rmin for c in cm], color = :crimson, markersize = 11)
icrit = argmin([c.Rmin for c in cm])
text!(axE, Ns[icrit], cm[icrit].Rmin, text = " critical\n N=$(Ns[icrit])", color = :crimson, align = (:center,:top), fontsize = 10)
text!(axE, 3.0, 0.5, text = "over-coupled\n(γₑ > γᵢ)", align = (:left,:center), fontsize = 9, color = :gray30)
text!(axE, 7.0, 0.3, text = "under-\ncoupled", align = (:right,:center), fontsize = 9, color = :gray30)

axF = Axis(fig2[1,2], title = "F · angular FWHM vs N", xlabel = "number of periods N",
    ylabel = "FWHM (deg)", xticks = collect(Ns), titlesize = 13)
lines!(axF, collect(Ns), [c.fwhm for c in cm], color = :black)
scatter!(axF, collect(Ns), [c.fwhm for c in cm], color = :royalblue, markersize = 11)
text!(axF, 4.5, maximum(c.fwhm for c in cm)*0.9,
      text = "more periods → slower leak →\nsharper line (higher Q)", align = (:center,:center), fontsize = 9, color = :gray30)

save(joinpath(figdir, "bsw_critical_coupling_800nm.png"), fig2, px_per_unit = 2)
println("Saved ", joinpath(figdir, "bsw_critical_coupling_800nm.png"))

println("\ncoupling sweep:")
for (n,c) in zip(Ns,cm)
    println("  N=$n  R_min=$(round(c.Rmin,sigdigits=3))  FWHM=$(round(c.fwhm,digits=3))°  n_eff=$(round(c.nem,digits=4))")
end
