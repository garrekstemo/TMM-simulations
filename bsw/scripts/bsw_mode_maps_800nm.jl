# Mode maps for the winning 800 nm BSW, in the style of "field vs (wavelength, z)"
# heatmaps (cf. Bhatt, Kaur & George, Nano Lett. SI Fig. S2): the field intensity
# through the whole structure as a function of a scan variable on x and depth on y,
# so the mode shows up as a bright, surface-localized blob at the resonance.
#
# Two scan axes are used, because a BSW is a dispersive surface mode:
#   (i)  wavelength λ at the fixed resonance angle θ_res  (what a spectrometer sees)
#   (ii) effective index n_eff = n_glass sinθ at fixed λ = 800 nm (an angle scan)
# and both |E_y|² and |H̃|² = |H̃_x|²+|H̃_z|² are mapped. Fields are incident-normalised
# (|E_inc|² = 1, H̃ = Z₀H), so the colour is the local enhancement factor.
#
# Stack (workflow winner):
#   soda-lime | SiO2 100 | [Ta2O5 118.2 / SiO2 169.57] x5 | SiO2 12 | Ta2O5 48 | air
#
# Output: figures/bsw_mode_maps_800nm.png
# Run:    julia --project=. bsw/scripts/bsw_mode_maps_800nm.jl   (efield/hfield are serial)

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
lam0 = 0.800
ns = real(n_glass(lam0))

tH = 118.2; tL = 169.57; spacer = 100.0; capL = 12.0; capH = 48.0; N = 5
glass_show = 0.6      # µm of substrate shown below the stack
air_show = 1.0        # µm of air shown above the surface
layers = [Layer(n_glass, glass_show), Layer(n_sio2, spacer*nm),
    repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], N)...,
    Layer(n_sio2, capL*nm), Layer(n_ta2o5, capH*nm), Layer(n_air, air_show)]

# ---- resonance at 800 nm (n_eff of the reflectance dip) ----
nes_c = collect(range(1.10, 1.30, length = 2001))
R_c = [transfer(lam0, layers; θ = asin(ne/ns)).Rss for ne in nes_c]
ne_res = nes_c[argmin(R_c)]; θ_res = asin(ne_res/ns)
println("resonance: n_eff = $(round(ne_res, digits=4)), θ_glass = $(round(rad2deg(θ_res), digits=2))°, Rss_min = $(round(minimum(R_c), digits=4))")

# ---- field sampler: returns z (nm from air surface, +into stack), |Ey|², |H|² ----
dz = 0.001
function sample(λ, θ)
    E = efield(λ, layers; θ = θ, dz = dz)
    H = hfield(λ, layers; θ = θ, dz = dz)
    zsurf = E.boundaries[end]
    (z = (zsurf .- E.z) .* 1e3, Ey2 = abs2.(E.s[2, :]),
     H2 = abs2.(H.s[1, :]) .+ abs2.(H.s[3, :]),
     bnd = (zsurf .- E.boundaries) .* 1e3)
end

# ---- (i) wavelength scan at θ_res ----
s0 = sample(lam0, θ_res); zs = s0.z; bnd = s0.bnd
function lamscan(lams)
    E = Matrix{Float64}(undef, length(lams), length(zs)); H = similar(E)
    R = Vector{Float64}(undef, length(lams))
    for (i, l) in enumerate(lams)
        s = sample(l*nm, θ_res); E[i, :] = s.Ey2; H[i, :] = s.H2
        R[i] = transfer(l*nm, layers; θ = θ_res).Rss
    end
    E, H, R
end
t0 = time()
lams  = collect(740.0:0.25:860.0);  EL, HL, RL = lamscan(lams)     # wide (full-stack panels)
lamsz = collect(790.0:0.04:810.0);  ELz, HLz, RLz = lamscan(lamsz)  # fine (zoom panels)
println("wavelength scans: $(length(lams)) + $(length(lamsz)) points in $(round(time()-t0, digits=1)) s")

# ---- (ii) n_eff scan at 800 nm ----
nes = collect(range(1.192, 1.209, length = 851))
EN = Matrix{Float64}(undef, length(nes), length(zs)); HN = similar(EN)
RN = [transfer(lam0, layers; θ = asin(ne/ns)).Rss for ne in nes]
t0 = time()
for (i, ne) in enumerate(nes)
    s = sample(lam0, asin(ne/ns)); EN[i, :] = s.Ey2; HN[i, :] = s.H2
end
println("n_eff scan: $(length(nes)) points in $(round(time()-t0, digits=1)) s")

# resonance linewidths
function fwhm(x, R)
    i = argmin(R); half = 1 - (1 - R[i])/2
    l = i; while l > 1 && R[l] < half; l -= 1; end
    r = i; while r < length(R) && R[r] < half; r += 1; end
    x[i], x[r] - x[l]
end
λres, Δλ = fwhm(lamsz, RLz); neres, Δne = fwhm(nes, RN)
println("λ-scan dip at $(round(λres,digits=1)) nm, FWHM $(round(Δλ,digits=1)) nm;  n_eff dip at $(round(neres,digits=4)), FWHM $(round(Δne,digits=4))")
println("max |Ey|² = $(round(maximum(ELz),digits=1)) (λ scan), $(round(maximum(EN),digits=1)) (n_eff scan); max |H|² = $(round(maximum(HN),digits=1))")

# ---- figure ----
zg = bnd[1]              # glass/spacer interface depth (nm)
fig = Figure(size = (1500, 1000))
Label(fig[0, 1:6], "Mode maps of the 800 nm BSW  —  soda-lime | SiO₂ 100 | [Ta₂O₅ 118.2 / SiO₂ 169.57]×5 | SiO₂ 12 | Ta₂O₅ 48 | air",
      fontsize = 16, font = :bold)

function panel!(pos, xs, M, xlabel, title; zoom, cmap, label, vline = nothing, logscale = false)
    ax = Axis(fig[pos...], xlabel = xlabel, ylabel = "depth below air surface (nm)",
              title = title, titlesize = 12, yreversed = true)
    zmask = zoom ? (zs .> -300) .& (zs .< 900) : trues(length(zs))
    Mv = M[:, zmask]
    if logscale
        hm = heatmap!(ax, xs, zs[zmask], max.(Mv, 1e-2); colormap = cmap,
                      colorscale = log10, colorrange = (1e-2, maximum(Mv)))
    else
        hm = heatmap!(ax, xs, zs[zmask], Mv; colormap = cmap, colorrange = (0, maximum(Mv)))
    end
    for b in bnd; hlines!(ax, [b], color = (:white, 0.35), linewidth = 0.5); end
    hlines!(ax, [0.0], color = (:white, 0.9), linewidth = 1.2)
    vline === nothing || vlines!(ax, [vline], color = (:white, 0.6), linestyle = :dash, linewidth = 0.8)
    zoom ? ylims!(ax, 900, -300) : ylims!(ax, zg + glass_show*1e3, -air_show*1e3)
    Colorbar(fig[pos[1], pos[2] + 1], hm, label = label)
    text!(ax, xs[1] + 0.02*(xs[end]-xs[1]), zoom ? -280.0 : -air_show*1e3*0.95, text = "air",
          color = :white, fontsize = 10, align = (:left, :top))
    zoom || text!(ax, xs[1] + 0.02*(xs[end]-xs[1]), zg + 15, text = "glass", color = :white, fontsize = 10, align = (:left, :top))
    ax
end

# row 1: E, wavelength scan (full + zoom), n_eff scan (zoom)
panel!((1,1), lams, EL, "wavelength (nm)", "|E_y|²  vs λ at θ = $(round(rad2deg(θ_res),digits=2))°  (full stack, log colour)";
       zoom = false, cmap = :inferno, label = "|E_y|² / |E_inc|²", vline = λres, logscale = true)
panel!((1,3), lamsz, ELz, "wavelength (nm)", "|E_y|²  vs λ  (zoom on the mode)";
       zoom = true, cmap = :inferno, label = "|E_y|² / |E_inc|²", vline = λres)
panel!((1,5), nes, EN, "n_eff = n_glass·sinθ", "|E_y|²  vs n_eff at λ = 800 nm  (zoom)";
       zoom = true, cmap = :inferno, label = "|E_y|² / |E_inc|²", vline = neres)
# row 2: H
panel!((2,1), lams, HL, "wavelength (nm)", "|H̃|² = |H̃_x|²+|H̃_z|²  vs λ  (full stack, log colour)";
       zoom = false, cmap = :viridis, label = "|H̃|² / |E_inc|²", vline = λres, logscale = true)
panel!((2,3), lamsz, HLz, "wavelength (nm)", "|H̃|²  vs λ  (zoom)";
       zoom = true, cmap = :viridis, label = "|H̃|² / |E_inc|²", vline = λres)
panel!((2,5), nes, HN, "n_eff = n_glass·sinθ", "|H̃|²  vs n_eff at λ = 800 nm  (zoom)";
       zoom = true, cmap = :viridis, label = "|H̃|² / |E_inc|²", vline = neres)

# row 3: the reflectance dips that go with the two scans
axr1 = Axis(fig[3, 1:4], xlabel = "wavelength (nm)", ylabel = "Rss", title = "reflectance at θ_res:  dip $(round(λres,digits=1)) nm, FWHM $(round(Δλ,digits=1)) nm", titlesize = 12, height = 130)
lines!(axr1, lamsz, RLz, color = :crimson); ylims!(axr1, 0, 1.02)
axr2 = Axis(fig[3, 5:6], xlabel = "n_eff", ylabel = "Rss", title = "reflectance at 800 nm:  dip $(round(neres,digits=4)), FWHM $(round(Δne,digits=4))", titlesize = 12, height = 130)
lines!(axr2, nes, RN, color = :crimson); ylims!(axr2, 0, 1.02)

Label(fig[4, 1:6], "white lines = layer interfaces (bold = air surface); dashed = resonance. Fields are incident-normalised, so colour = local enhancement over the incident plane wave in glass.",
      fontsize = 11, color = :gray40)

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_mode_maps_800nm.png"), fig, px_per_unit = 2)
println("Saved ", joinpath(figdir, "bsw_mode_maps_800nm.png"))
