# Bloch surface wave (BSW) dispersion via the 4x4 (Berreman) transfer matrix.
#
# Reproduces the "BSW dispersion condition |E| = 0" map and the surface-mode
# electric-field profile, but driven by TransferMatrix.jl's 4x4 method instead
# of a hand-rolled 2x2 characteristic matrix.
#
# Geometry (reconstructed from the device diagram; incidence medium first).
# Light is coupled in from the high-index substrate (Kretschmann), so the
# substrate is the incidence medium and the swept SiO2 spacer `a` sits against
# it — sweeping it tunes the surface mode, and the field peaks there (z≈0):
#   soda-lime substrate (semi-∞)
#     SiO2  spacer (a)          <- swept parameter, design value a0
#     [ Ta2O5 | SiO2 ] × N      quarter-wave Bragg mirror (t_H / t_L)
#     SiO2  cap (t_cap_L)
#     Ta2O5 cap (t_cap_H)       against air
#   air (semi-∞)
#
# Dispersion condition.  For an isotropic, non-magnetic stack the 4x4 system
# matrix Γ block-diagonalises into s and p. From the Γ decomposition inside
# TransferMatrix.transfer (its internal calculate_tr(Γ) step),
# t_ss = 1/Γ[3,3], so a TE bound/surface mode is a pole of t_ss, i.e.
#
#         E(a, β) ≡ Γ[3,3](a, β) = 0       (TE / s-pol dispersion condition)
#
# We sweep the in-plane propagation constant β directly. The 4x4 method is
# parametrised by the angle θ through ξ = n_in sin θ = β/k0 = n_eff, so a given
# β is reached with θ = asin(ξ/n_in) — complex once β exceeds a light line
# (a bound mode), which sin/cos handle natively.

using RefractiveIndex
using TransferMatrix
using CairoMakie
CairoMakie.activate!()

# ---- Operating point ------------------------------------------------------
# λ is not printed on the figures; it is fixed by the β axis: its top edge
# (~0.021 rad/nm) is the Ta2O5 light line n·2π/λ (n≈2.1 ⇒ λ≈628 nm) and the
# design point β≈0.012 ⇒ n_eff≈1.2. Both point to the HeNe line.
λ = 0.633                       # μm

# ---- Materials ------------------------------------------------------------
n_air   = RefractiveMaterial("other", "air",  "Ciddor")
n_sio2  = RefractiveMaterial("main",  "SiO2", "Rodriguez-de_Marcos")
n_ta2o5 = RefractiveMaterial("main",  "Ta2O5", "Bright-amorphous")
n_glass = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]

nH = real(n_ta2o5(λ))
nL = real(n_sio2(λ))
ns = real(n_glass(λ))
n0 = real(n_air(λ))

# ---- Stack parameters (nm; converted to μm for the layers) ----------------
t_cap_H = 17.1                  # Ta2O5 cap, against air
t_cap_L = 22.3                  # SiO2 cap
t_H     = 98.5                  # periodic Ta2O5 (from the diagram)
t_L     = t_H * nH / nL         # periodic SiO2: quarter-wave partner of t_H
nperiods = 5
a0      = 159.7                 # design SiO2 spacer thickness (nm)

nm = 1e-3                       # nm → μm

air   = Layer(n_air, 0.5)
glass = Layer(n_glass, 0.5)

# Build the stack with a given SiO2 spacer thickness a (nm), substrate first.
function build_stack(a_nm)
    return [glass,
            Layer(n_sio2, a_nm * nm),
            repeat([Layer(n_ta2o5, t_H * nm), Layer(n_sio2, t_L * nm)], nperiods)...,
            Layer(n_sio2,  t_cap_L * nm),
            Layer(n_ta2o5, t_cap_H * nm),
            air]
end

# ---- Dispersion function E(a, β) = Γ[3,3] ---------------------------------
k0 = 2π / (λ * 1e3)             # rad/nm  (λ in nm)
n_in = ns                       # incidence medium = substrate (glass)

# ξ = n_eff = β/k0; θ from the incidence medium. Complex θ ⇒ evanescent (bound).
beta_to_theta(β) = asin(complex(β / k0 / n_in))

function dispersion_E(layers, β)
    Γ = TransferMatrix.propagate(λ, layers; θ = beta_to_theta(β))[1]
    return Γ[3, 3]
end

# ---- Sweep grid -----------------------------------------------------------
as = range(0.0, 500.0, length = 220)        # SiO2 termination thickness (nm)
βs = range(0.005, 0.021, length = 300)       # propagation constant (rad/nm)

E = Matrix{ComplexF64}(undef, length(as), length(βs))
Threads.@threads for i in eachindex(as)
    layers = build_stack(as[i])
    for j in eachindex(βs)
        E[i, j] = dispersion_E(layers, βs[j])
    end
end

# Normalised real part ∈ [-1, 1]; cyan zero-contours trace Re(E)=0 (the modes).
Z = real.(E) ./ abs.(E)

# ---- Locate the TE BSW at the design thickness a0 -------------------------
# The mode is excited from the glass at a real angle (n_eff < n_glass): it
# shows up as a TE reflectance dip. We scan the leaky window between the air
# and glass light lines.
layers0 = build_stack(a0)
β_air, β_glass = n0 * k0, ns * k0
βscan = range(1.001 * β_air, 0.999 * β_glass, length = 4000)
Rscan = [transfer(λ, layers0; θ = asin((β / k0) / ns)).Rss for β in βscan]
β_mode = βscan[argmin(Rscan)]
ξ_mode = β_mode / k0
θ_mode = asin(ξ_mode / ns)
println("Design a0 = $(a0) nm")
println("TE BSW: β = $(round(β_mode, digits=5)) rad/nm, n_eff = $(round(ξ_mode, digits=4)), " *
        "θ_glass = $(round(rad2deg(θ_mode), digits=2))°, Rss_min = $(round(minimum(Rscan), sigdigits=3))")

# ---- Electric-field profile at the design mode ----------------------------
# z is referenced to the air surface (z = 0) and increases into the device
# toward the substrate, so the surface mode peaks at z ≈ 0 (as in the figure).
fld = efield(λ, layers0; θ = θ_mode, dz = 0.0005)
I = abs2.(fld.s[2, :]); I ./= maximum(I)
z_surf = fld.boundaries[end]                 # air/cap interface (μm)
z_nm   = (z_surf .- fld.z) .* 1e3            # nm, 0 at air surface
bnd_nm = (z_surf .- fld.boundaries) .* 1e3
z_glass = z_surf * 1e3                        # substrate interface in display coords

# ---- Figure ---------------------------------------------------------------
fig = Figure(size = (1180, 780))

Label(fig[0, 1:3],
      "Bloch surface wave on a Ta₂O₅/SiO₂ truncated DBR — 4×4 (Berreman) TMM · TE · λ = $(round(λ*1e3, digits=1)) nm",
      fontsize = 17, font = :bold, padding = (0, 0, 6, 0))

# Panel A: dispersion condition map
axA = Axis(fig[1, 1],
    xlabel = "SiO₂ spacer thickness  a  (nm)",
    ylabel = "Propagation constant  β  (rad/nm)",
    title  = "BSW dispersion condition  ( |E| = 0 )",
    titlesize = 14)
hmA = heatmap!(axA, collect(as), collect(βs), Z, colormap = :RdBu, colorrange = (-1, 1))
contour!(axA, collect(as), collect(βs), Z, levels = [0.0], color = :cyan, linewidth = 1.3)
for nref in (n0, nL, ns, nH)
    hlines!(axA, [nref * k0], color = (:black, 0.18), linestyle = :dot, linewidth = 0.8)
end
vlines!(axA, [a0], color = :black, linestyle = :dash, linewidth = 1.1)
hlines!(axA, [β_mode], color = :black, linestyle = :dash, linewidth = 1.1)
scatter!(axA, [a0], [β_mode], color = :black, markersize = 9, marker = :cross)
Colorbar(fig[1, 2], hmA, label = "Real(E) / |E|")
text!(axA, 0.035, 0.045,
      text = "design BSW\nn_eff = $(round(ξ_mode, digits=3))\nβ = $(round(β_mode, digits=4)) rad/nm",
      space = :relative, align = (:left, :bottom), fontsize = 10.5, color = :black)

# Panel B: TE field intensity at the design spacer thickness
axB = Axis(fig[1, 3],
    xlabel = "Position from air surface  z  (nm)",
    ylabel = "|Eᵧ|²  (normalised)",
    title  = "Electric field profile at a = $(a0) nm",
    titlesize = 14)
for b in bnd_nm
    vlines!(axB, [b], color = (:gray55, 0.35), linestyle = :dot, linewidth = 0.6)
end
vlines!(axB, [0.0], color = (:black, 0.6), linewidth = 1.2)             # air surface
vlines!(axB, [z_glass], color = (:orange, 0.7), linewidth = 1.2)        # substrate
lines!(axB, z_nm, I, color = :crimson, linewidth = 2.0)
xlims!(axB, -40, z_glass + 80)
text!(axB, z_glass, 0.92, text = " substrate", color = :orange, align = (:left, :center), fontsize = 10)

# Panel C: TE reflectance from the glass side at a0 (the measurable BSW dip)
axC = Axis(fig[2, 1],
    xlabel = "Propagation constant  β  (rad/nm)",
    ylabel = "Reflectance  Rss",
    title  = "TE reflectance from substrate at a = $(a0) nm  (BSW resonance)",
    titlesize = 13)
lines!(axC, collect(βscan), Rscan, color = :royalblue, linewidth = 1.6)
scatter!(axC, [β_mode], [minimum(Rscan)], color = :crimson, markersize = 11, marker = :dtriangle)
vlines!(axC, [β_mode], color = (:crimson, 0.5), linestyle = :dash, linewidth = 1.0)

# Panel D: parameters / stack (report block)
stack_str = """
Structure (substrate → air)
  soda-lime substrate  (n = $(round(ns, digits=3)))
  SiO₂ spacer  a = $(a0) nm        ← swept
  [ Ta₂O₅ $(t_H) nm / SiO₂ $(round(t_L, digits=1)) nm ] × $(nperiods)
  SiO₂ cap  $(t_cap_L) nm
  Ta₂O₅ cap  $(t_cap_H) nm
  air  (n = $(round(n0, digits=3)))

Indices @ $(round(λ*1e3, digits=0)) nm
  Ta₂O₅ $(round(nH, digits=3))   SiO₂ $(round(nL, digits=3))

Design TE BSW
  n_eff = $(round(ξ_mode, digits=3))
  β = $(round(β_mode, digits=4)) rad/nm
  θ(glass) = $(round(rad2deg(θ_mode), digits=1))°
  Rss(min) = $(round(minimum(Rscan), digits=3))
"""
Label(fig[2, 3], stack_str, halign = :left, valign = :top, justification = :left,
      fontsize = 11, font = :regular, tellwidth = false, tellheight = false)

colsize!(fig.layout, 1, Auto(1.25))
colsize!(fig.layout, 3, Auto(1.0))
rowsize!(fig.layout, 1, Auto(1.4))
rowsize!(fig.layout, 2, Auto(1.0))

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bloch_surface_wave_dispersion.pdf"), fig)
save(joinpath(figdir, "bloch_surface_wave_dispersion.png"), fig, px_per_unit = 2)
println("\nSaved ", joinpath(figdir, "bloch_surface_wave_dispersion.{pdf,png}"))
fig
