# Tutorial figure: the 16 coefficients of the 4x4 (Berreman/Passler) transfer
# matrix Gamma, and how the 2x2 Yeh "E" coefficient lives inside it.
#
# For an isotropic, non-magnetic stack Gamma block-diagonalises into a p-pol
# 2x2 (indices 1,2) and an s-pol 2x2 (indices 3,4); the 8 cross elements carry
# s<->p mixing and vanish. From the Γ decomposition inside TransferMatrix.transfer
# (its internal calculate_tr(Γ) step):
#     d   = Γ[1,1]Γ[3,3] - Γ[1,3]Γ[3,1]
#     tss = Γ[1,1]/d  -> 1/Γ[3,3]      rss = (Γ[1,1]Γ[4,3]-Γ[4,1]Γ[1,3])/d -> Γ[4,3]/Γ[3,3]
#     tpp = Γ[3,3]/d  -> 1/Γ[1,1]      rpp = (Γ[2,1]Γ[3,3]-Γ[2,3]Γ[3,1])/d -> Γ[2,1]/Γ[1,1]
# So the TE (s-pol) Yeh matrix [[E,F],[G,H]] = [[Γ[3,3],Γ[3,4]],[Γ[4,3],Γ[4,4]]],
# and the TE surface-mode condition E = 0 is exactly Γ[3,3] = 0.
#
# Computed on the winner stack (cappaper) at 800 nm.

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

tH = 118.2; tL = 169.57; spacer = 100.0; capL = 12.0; capH = 48.0; nper = 5
layers = [Layer(n_glass, 0.5), Layer(n_sio2, spacer*nm),
    repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], nper)...,
    Layer(n_sio2, capL*nm), Layer(n_ta2o5, capH*nm), Layer(n_air, 0.5)]

gammamat(ne) = TransferMatrix.propagate(lam, layers; θ = asin(complex(ne/ns)))[1]

# ---- scan the excitable window -------------------------------------------------
nes = collect(range(1.03, 0.999*ns, length = 1600))
G11 = ComplexF64[]; G33 = ComplexF64[]; G21 = ComplexF64[]; G43 = ComplexF64[]
tss = ComplexF64[]; rss = ComplexF64[]
for ne in nes
    Γ = gammamat(ne)
    push!(G11, Γ[1,1]); push!(G33, Γ[3,3]); push!(G21, Γ[2,1]); push!(G43, Γ[4,3])
    d = Γ[1,1]*Γ[3,3] - Γ[1,3]*Γ[3,1]
    push!(tss, Γ[1,1]/d)
    push!(rss, (Γ[1,1]*Γ[4,3] - Γ[4,1]*Γ[1,3])/d)
end
Rss = abs2.(rss)
imode = argmin(abs.(G33))
ne_mode = nes[imode]
θmode = rad2deg(asin(ne_mode/ns))

# ---- the full 16 at the BSW operating point ------------------------------------
Γm = gammamat(ne_mode)
absG = abs.(Γm)
println("=== Full 4x4 |Γ_ij| at the BSW (n_eff = $(round(ne_mode, digits=4)), θ_glass = $(round(θmode, digits=2))°) ===")
println("rows/cols: 1,2 = p-pol   3,4 = s-pol")
for i in 1:4
    println("  ", join([rpad(round(absG[i,j], sigdigits=3), 12) for j in 1:4]))
end
crossmax = maximum(absG[i,j] for i in 1:4, j in 1:4 if (i<=2)!=(j<=2))
blockmin = minimum(absG[i,j] for i in 1:4, j in 1:4 if (i<=2)==(j<=2))
println("max |cross-pol element| = $(round(crossmax, sigdigits=3))  (should be ~0)")
println("min |in-block element|  = $(round(blockmin, sigdigits=3))")
println("E_s = Γ[3,3] = $(round(Γm[3,3], sigdigits=4))  (TE mode condition: ->0)")
println("E_p = Γ[1,1] = $(round(Γm[1,1], sigdigits=4))  (TM; no mode here)")
println("r_ss = Γ[4,3]/Γ[3,3] = $(round(Γm[4,3]/Γm[3,3], sigdigits=4)),  R_ss = $(round(abs2(Γm[4,3]/Γm[3,3]), sigdigits=4))")

# ---------------------------------------------------------------------------------
fig = Figure(size = (1240, 880))
Label(fig[0, 1:3], "The 16 elements of the 4×4 transfer matrix Γ — and the TE mode element Γ₃₃  (winner stack, 800 nm)",
      fontsize = 15, font = :bold)

# Panel A: 4x4 magnitude map with block structure
axA = Axis(fig[1, 1], title = "|Γ_ij| at the BSW operating point  (log₁₀; cross-pol ≈ 0 blanked)",
    xlabel = "column j  (partial wave)", ylabel = "row i",
    xticks = (1:4, ["1: p", "2: p", "3: s", "4: s"]),
    yticks = (1:4, ["1: p", "2: p", "3: s", "4: s"]),
    yreversed = true, titlesize = 12, aspect = 1)
logA = [absG[i,j] < 1e-12 ? NaN : log10(absG[i,j]) for i in 1:4, j in 1:4]
finite = filter(isfinite, vec(logA))
hmA = heatmap!(axA, 1:4, 1:4, logA', colormap = :viridis, colorrange = (minimum(finite), maximum(finite)))
thr = (minimum(finite) + maximum(finite)) / 2
for i in 1:4, j in 1:4
    v = absG[i,j]
    lbl = v < 1e-6 ? "≈0" : (v >= 100 ? string(round(Int, v)) : string(round(v, sigdigits=2)))
    col = v < 1e-12 ? :gray40 : (log10(v) > thr ? :black : :white)
    text!(axA, j, i, text = lbl, align = (:center, :center), color = col, fontsize = 11)
end
poly!(axA, Point2f[(0.5,0.5),(2.5,0.5),(2.5,2.5),(0.5,2.5)], color = (:white,0), strokecolor = :orange, strokewidth = 2.5)
poly!(axA, Point2f[(2.5,2.5),(4.5,2.5),(4.5,4.5),(2.5,4.5)], color = (:white,0), strokecolor = :crimson, strokewidth = 2.5)
text!(axA, 1.5, 0.62, text = "p-pol block", color = :orange, align = (:center,:center), fontsize = 10, font = :bold)
text!(axA, 3.5, 2.62, text = "s-pol block (TE)", color = :crimson, align = (:center,:center), fontsize = 10, font = :bold)
Colorbar(fig[1, 2], hmA, label = "log₁₀ |Γ_ij|", width = 14)

# Panel B: the two diagonal "E" coefficients vs n_eff (log magnitude)
axB = Axis(fig[1, 3], title = "Mode condition: |Γ₃₃| (TE) and |Γ₁₁| (TM) vs n_eff",
    xlabel = "n_eff = β/k₀", ylabel = "|Γ| (log)", yscale = log10, titlesize = 13)
lines!(axB, nes, abs.(G33), color = :crimson, linewidth = 2, label = "Γ₃₃  =  E_s  (TE)")
lines!(axB, nes, abs.(G11), color = :orange, linewidth = 1.6, label = "Γ₁₁  =  E_p  (TM)")
vlines!(axB, [ne_mode], color = (:crimson, 0.5), linestyle = :dash)
text!(axB, ne_mode, minimum(abs.(G33)), text = " Γ₃₃→0\n BSW", color = :crimson, align = (:left,:bottom), fontsize = 10)
axislegend(axB, position = :rt, framevisible = false, labelsize = 10)

# Panel C: Re and Im of Γ33 near the mode — the E=0 crossing
mask = (nes .> ne_mode - 0.06) .& (nes .< ne_mode + 0.06)
axC = Axis(fig[2, 1], title = "Γ₃₃ = E_s near the mode: real & imaginary parts cross ≈0",
    xlabel = "n_eff", ylabel = "Γ₃₃ (normalised)", titlesize = 13)
g = G33[mask]; gn = g ./ maximum(abs.(g))
lines!(axC, nes[mask], real.(gn), color = :navy, linewidth = 2, label = "Re Γ₃₃")
lines!(axC, nes[mask], imag.(gn), color = :seagreen, linewidth = 2, label = "Im Γ₃₃")
hlines!(axC, [0.0], color = (:black,0.4), linestyle = :dot)
vlines!(axC, [ne_mode], color = (:crimson,0.5), linestyle = :dash)
axislegend(axC, position = :rt, framevisible = false, labelsize = 10)

# Panel D: the observable that Γ33 controls — t_ss pole and R_ss dip
axD = Axis(fig[2, 3], title = "What Γ₃₃ controls: t_ss = 1/Γ₃₃ (pole) and R_ss dip",
    xlabel = "n_eff", ylabel = "R_ss", titlesize = 13)
lines!(axD, nes, Rss, color = :royalblue, linewidth = 2, label = "R_ss = |Γ₄₃/Γ₃₃|²")
scatter!(axD, [ne_mode], [Rss[imode]], color = :crimson, marker = :dtriangle, markersize = 11)
axt = Axis(fig[2, 3], ylabel = "|t_ss| = 1/|Γ₃₃|", yaxisposition = :right, yscale = log10,
    titlesize = 13, ygridvisible = false)
hidexdecorations!(axt); hidespines!(axt)
lines!(axt, nes, abs.(tss), color = (:crimson,0.8), linewidth = 1.6, linestyle = :dash, label = "|t_ss|")
text!(axD, ne_mode, Rss[imode], text = " R_min=$(round(Rss[imode], sigdigits=2))", align = (:left,:center), fontsize = 10, color = :crimson)

colsize!(fig.layout, 1, Auto(1.1)); colsize!(fig.layout, 3, Auto(1.25))

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_coefficients_800nm.png"), fig, px_per_unit = 2)
println("\nSaved ", joinpath(figdir, "bsw_coefficients_800nm.png"))
