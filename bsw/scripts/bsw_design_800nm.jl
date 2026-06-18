# Bloch surface wave DESIGNED for λ = 800 nm.
#
# Companion to bloch_surface_wave_dispersion.jl (which reproduces a colleague's
# 633 nm slides). See bloch_surface_wave_dispersion_analysis.md §5–7 for the why.
#
# Key design fact: a BSW lives at oblique incidence (n_eff>1), where the TE Bragg
# gap blue-shifts. So the colleague's DBR (normal-incidence gap at 800 nm) actually
# hosts its BSW near ~680 nm, NOT 800 nm. Her structure is a *working* surface-mode
# design, so the cleanest fix is to UNIFORMLY SCALE every layer by s = 1.25, which
# slides the same surface-confined mode up to 800 nm. Verified here: the field peaks
# at the air surface and the mode sits inside the (oblique) gap.
#
# Geometry (substrate first; Kretschmann coupling from the soda-lime substrate):
#   soda-lime substrate (semi-∞)
#     SiO2 spacer  a               <- swept; design a0 = 199.6 nm
#     [ Ta2O5 t_H / SiO2 t_L ] × 5 quarter-wave period, scaled
#     SiO2 cap  t_capL
#     Ta2O5 cap t_capH             against air  (the surface-state defect)
#   air (semi-∞)

using RefractiveIndex
using TransferMatrix
using CairoMakie
CairoMakie.activate!()

λ = 0.800                                   # μm  (design wavelength)

# ---- Materials (Ta2O5 carries a small realistic loss so the reflectance dip is
# physical; see analysis §6 — a lossless dip is a numerical artifact). -----------
n_air    = RefractiveMaterial("other", "air",  "Ciddor")
n_sio2   = RefractiveMaterial("main",  "SiO2", "Rodriguez-de_Marcos")
n_ta2o5r = RefractiveMaterial("main",  "Ta2O5", "Bright-amorphous")
n_glass  = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
k_H      = 2e-4                              # Ta2O5 extinction at 800 nm (typical film)
n_ta2o5  = let f = n_ta2o5r; x -> real(f(x)) + k_H*im; end

nH = real(n_ta2o5r(λ)); nL = real(n_sio2(λ)); ns = real(n_glass(λ)); n0 = real(n_air(λ))
k0 = 2π / (λ*1e3)                            # rad/nm
nm = 1e-3

# ---- Scaled layer thicknesses (s = 1.25 × the colleague's working design) -------
s       = 1.25
t_H     = s * 98.5                           # Ta2O5 period
t_L     = t_H * nH / nL                       # SiO2 period (quarter-wave partner)
t_capH  = s * 17.1                            # Ta2O5 cap (against air)
t_capL  = s * 22.3                            # SiO2 cap
a0      = s * 159.7                            # SiO2 spacer (substrate side), design value
nperiods = 5

air   = Layer(n_air, 0.5)
glass = Layer(n_glass, 0.5)

build_stack(a_nm) = [glass, Layer(n_sio2, a_nm*nm),
    repeat([Layer(n_ta2o5, t_H*nm), Layer(n_sio2, t_L*nm)], nperiods)...,
    Layer(n_sio2, t_capL*nm), Layer(n_ta2o5, t_capH*nm), air]

# ---- Locate the surface mode at the design spacer: substrate-side TE dip --------
layers0 = build_stack(a0)
βscan = range(1.01*n0*k0, 0.997*ns*k0, length = 4000)
Rscan = [transfer(λ, layers0; θ = asin((β/k0)/ns)).Rss for β in βscan]
β_mode = βscan[argmin(Rscan)]
ξ_mode = β_mode / k0
θ_mode = asin(ξ_mode / ns)
println("Design (s=$(s)):  Ta2O5 $(round(t_H,digits=1)) / SiO2 $(round(t_L,digits=1)) nm ×$(nperiods)")
println("  caps Ta2O5 $(round(t_capH,digits=1)) / SiO2 $(round(t_capL,digits=1)) nm,  spacer a0 = $(round(a0,digits=1)) nm")
println("  BSW: n_eff = $(round(ξ_mode,digits=4)), θ_glass = $(round(rad2deg(θ_mode),digits=2))°, " *
        "Rss_min = $(round(minimum(Rscan),digits=3))")

# gap confinement check
mir = [glass, repeat([Layer(n_ta2o5, t_H*nm), Layer(n_sio2, t_L*nm)], 30)..., air]
println("  mirror gap at mode: Rss(30 periods) = $(round(transfer(λ, mir; θ=θ_mode).Rss,digits=4))")

# ---- Dispersion-condition map: Re(E)/|E| over the FULL β range -------------------
# Modes are the cyan Re(E)=0 contours. The β axis MUST span the bound region (above
# the substrate light line, β > n_s·k0) to show the guided-mode fan and the forbidden
# zones — clipping to the excitable window (as a reflectance map does) hides them.
as = range(0.0, 500.0, length = 220)
βs = range(0.005, 0.995*nH*k0, length = 320)         # up to the Ta2O5 light line
beta_to_theta(β) = asin(complex(β / k0 / ns))
Z = Matrix{Float64}(undef, length(as), length(βs))
Threads.@threads for i in eachindex(as)
    layers = build_stack(as[i])
    for j in eachindex(βs)
        E = TransferMatrix.propagate(λ, layers; θ = beta_to_theta(βs[j]))[1][3, 3]
        Z[i, j] = real(E) / abs(E)
    end
end

# ---- Field profile at the design mode ------------------------------------------
fld = efield(λ, layers0; θ = θ_mode, dz = 0.0005)
I = abs2.(fld.s[2, :]); I ./= maximum(I)
z_surf = fld.boundaries[end]
z_nm   = (z_surf .- fld.z) .* 1e3
bnd_nm = (z_surf .- fld.boundaries) .* 1e3
z_glass = z_surf * 1e3
conf = sum(I[(z_nm .> -150) .& (z_nm .< 350)]) / sum(I)
println("  field: peak at z = $(round(z_nm[argmax(I)],digits=1)) nm, surface energy fraction = $(round(conf,digits=3))")

# ---- Figure --------------------------------------------------------------------
fig = Figure(size = (1180, 780))
Label(fig[0, 1:3],
      "Bloch surface wave designed for λ = $(round(λ*1e3,digits=0)) nm — Ta₂O₅/SiO₂ truncated DBR · 4×4 TMM · TE",
      fontsize = 17, font = :bold, padding = (0,0,6,0))

axA = Axis(fig[1,1], xlabel = "SiO₂ spacer thickness  a  (nm)",
    ylabel = "Propagation constant  β  (rad/nm)",
    title = "Dispersion condition  Re(E)/|E|  (cyan: |E|=0 modes)", titlesize = 14)
hmA = heatmap!(axA, collect(as), collect(βs), Z, colormap = :RdBu, colorrange = (-1,1))
contour!(axA, collect(as), collect(βs), Z, levels = [0.0], color = :cyan, linewidth = 1.0)
for nref in (n0, nL, ns, nH); hlines!(axA, [nref*k0], color=(:black,0.22), linestyle=:dot, linewidth=0.8); end
hlines!(axA, [β_mode], color = (:black,0.8), linestyle = :dash, linewidth = 1.0)
vlines!(axA, [a0], color = (:black,0.8), linestyle = :dash, linewidth = 1.0)
scatter!(axA, [a0], [β_mode], color = :black, markersize = 11, marker = :cross)
Colorbar(fig[1,2], hmA, label = "Re(E)/|E|")
text!(axA, 0.04, 0.05, text = "design BSW\nn_eff = $(round(ξ_mode,digits=3))\nβ = $(round(β_mode,digits=4))",
      space=:relative, align=(:left,:bottom), fontsize=10.5, color=:black)

axB = Axis(fig[1,3], xlabel = "Position from air surface  z  (nm)",
    ylabel = "|Eᵧ|²  (normalised)", title = "Field profile at a = $(round(a0,digits=1)) nm", titlesize = 14)
for b in bnd_nm; vlines!(axB, [b], color=(:gray55,0.35), linestyle=:dot, linewidth=0.6); end
vlines!(axB, [0.0], color=(:black,0.6), linewidth=1.2)
vlines!(axB, [z_glass], color=(:orange,0.7), linewidth=1.2)
lines!(axB, z_nm, I, color = :crimson, linewidth = 2.0)
xlims!(axB, -60, z_glass + 80)
text!(axB, z_glass, 0.92, text=" substrate", color=:orange, align=(:left,:center), fontsize=10)

axC = Axis(fig[2,1], xlabel = "Propagation constant  β  (rad/nm)",
    ylabel = "Reflectance  Rss", title = "TE reflectance from substrate (physical, k_Ta₂O₅=$(k_H))", titlesize=13)
lines!(axC, collect(βscan), Rscan, color=:royalblue, linewidth=1.6)
scatter!(axC, [β_mode], [minimum(Rscan)], color=:crimson, markersize=11, marker=:dtriangle)
vlines!(axC, [β_mode], color=(:crimson,0.5), linestyle=:dash, linewidth=1.0)

stack_str = """
Structure (substrate → air)   s = $(s)
  soda-lime substrate (n=$(round(ns,digits=3)))
  SiO₂ spacer  a = $(round(a0,digits=1)) nm    ← swept
  [ Ta₂O₅ $(round(t_H,digits=1)) / SiO₂ $(round(t_L,digits=1)) nm ] × $(nperiods)
  SiO₂ cap  $(round(t_capL,digits=1)) nm
  Ta₂O₅ cap  $(round(t_capH,digits=1)) nm
  air (n=$(round(n0,digits=3)))

Indices @ 800 nm
  Ta₂O₅ $(round(nH,digits=3))   SiO₂ $(round(nL,digits=3))

Design TE BSW @ 800 nm
  n_eff = $(round(ξ_mode,digits=3))
  θ(glass) = $(round(rad2deg(θ_mode),digits=1))°
  surface energy frac = $(round(conf,digits=2))
  Rss(min) = $(round(minimum(Rscan),digits=3))
"""
Label(fig[2,3], stack_str, halign=:left, valign=:top, justification=:left,
      fontsize=11, tellwidth=false, tellheight=false)

colsize!(fig.layout, 1, Auto(1.25)); colsize!(fig.layout, 3, Auto(1.0))
rowsize!(fig.layout, 1, Auto(1.4));  rowsize!(fig.layout, 2, Auto(1.0))

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_design_800nm.pdf"), fig)
save(joinpath(figdir, "bsw_design_800nm.png"), fig, px_per_unit = 2)
println("\nSaved ", joinpath(figdir, "bsw_design_800nm.{pdf,png}"))
fig
