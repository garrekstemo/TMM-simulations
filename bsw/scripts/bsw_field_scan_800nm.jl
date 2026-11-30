# Two-parameter scan of the 800 nm BSW (cap-bilayer "cappaper" family) with E- and
# H-field profiles at the resonance of every grid point.
#
#   parameter 1: N     = number of Ta2O5/SiO2 periods  (leakage / coupling knob)
#   parameter 2: capH  = Ta2O5 termination-cap thickness (mode position / confinement knob)
#   grid: N = 2..9, capH = 10..120 nm in 1 nm steps (888 points, ~30 s with -t 8)
#
# Everything else is the workflow winner:
#   soda-lime | SiO2 100 | [Ta2O5 118.2 / SiO2 169.57] xN | SiO2 12 | Ta2O5 capH | air
#
# For each (N, capH): sweep n_eff over the whole excitable window, locate the
# reflectance minimum, then evaluate efield (E_y) and hfield (H_x, H_z; TE wave) at
# that angle. Fields are in the package's incident-normalised units (|E_inc| = 1,
# H̃ = Z0 H), so |E_y|^2 and |H̃|^2 are directly the local enhancement over the
# incident plane wave and can be compared across panels.
#
# Output: figures/bsw_field_scan_maps_800nm.png    (heatmaps over the grid)
#         figures/bsw_field_scan_profiles_800nm.png (E and H profiles, sub-grid)
#
# Run:  julia --project=. -t 8 bsw/scripts/bsw_field_scan_800nm.jl
# (transfer() sweeps are threaded; efield/hfield are called serially - not thread-safe)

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
ns = real(n_glass(lam))

tH = 118.2; tL = 169.57; spacer = 100.0; capL = 12.0

design(N, capH) = [Layer(n_glass, 0.5), Layer(n_sio2, spacer*nm),
    repeat([Layer(n_ta2o5, tH*nm), Layer(n_sio2, tL*nm)], N)...,
    Layer(n_sio2, capL*nm), Layer(n_ta2o5, capH*nm), Layer(n_air, 2.0)]   # 2 µm air: the evanescent tail is long near n_eff ≈ 1

# ---------------------------------------------------------------- scan grid
Ns   = collect(2:9)
capHs = collect(10.0:1.0:120.0)
nes  = collect(range(1.01, 0.997*ns, length = 1000))    # whole excitable window

# Surface fraction of |E_y|^2: everything on the air side plus the top 350 nm of the stack.
function surface_frac(layers, ne; dz = 0.004)
    E = efield(lam, layers; θ = asin(ne/ns), dz = dz)
    znm = (E.boundaries[end] .- E.z) .* 1e3
    I = abs2.(E.s[2, :])
    sum(I[znm .< 350]) / sum(I)            # all of the air side + top 350 nm of the stack
end

# Locate the BSW dip. The global minimum of Rss is NOT always the BSW: when the
# surface mode is under-coupled (large N) its dip is shallow and a buried
# band-edge / guided resonance wins. So take all local minima of Rss and keep the
# one whose field is most surface-confined (mode tracking by confinement).
function dip(layers)
    R = Vector{Float64}(undef, length(nes))
    Threads.@threads for i in eachindex(nes)
        R[i] = transfer(lam, layers; θ = asin(nes[i]/ns)).Rss
    end
    cand = [i for i in 2:length(R)-1 if R[i] < R[i-1] && R[i] <= R[i+1] && R[i] < 0.995 && nes[i] <= 1.48]
    isempty(cand) && (cand = [argmin(R)])
    cand = sort(cand; by = i -> R[i])[1:min(6, length(cand))]     # up to 6 deepest
    fracs = [surface_frac(layers, nes[i]) for i in cand]
    imin = cand[argmax(fracs)]
    # refine on a fine local grid (the coarse step is comparable to the linewidth)
    lo = nes[max(1, imin - 40)]; hi = nes[min(length(nes), imin + 40)]   # ±0.02 covers the broadest (N=2) dips
    nf = collect(range(lo, hi, length = 1601))
    Rf = Vector{Float64}(undef, length(nf))
    Threads.@threads for i in eachindex(nf)
        Rf[i] = transfer(lam, layers; θ = asin(nf[i]/ns)).Rss
    end
    jf = argmin(Rf)
    base = 1.0; half = base - (base - Rf[jf])/2
    l = jf; while l > 1 && Rf[l] < half; l -= 1; end
    r = jf; while r < length(Rf) && Rf[r] < half; r += 1; end
    (ne = nf[jf], Rmin = Rf[jf], fwhm = nf[r] - nf[l], R = R,
     ne_global = nes[argmin(R)])
end

# E and H profiles at angle for n_eff = ne. Returns everything in nm from the air
# surface (positive = into the stack, negative = in air), incident-normalised.
function fields(layers, ne; dz = 0.0005)
    θ = asin(ne/ns)
    E = efield(lam, layers; θ = θ, dz = dz)
    H = hfield(lam, layers; θ = θ, dz = dz)
    zsurf = E.boundaries[end]
    znm = (zsurf .- E.z) .* 1e3
    Ey2 = abs2.(E.s[2, :])
    Hx2 = abs2.(H.s[1, :]); Hz2 = abs2.(H.s[3, :])
    inside = znm .< 350
    (znm = znm, Ey2 = Ey2, Hx2 = Hx2, Hz2 = Hz2,
     bnd = (zsurf .- E.boundaries) .* 1e3, zg = zsurf*1e3,
     Epeak = znm[argmax(Ey2)], Emax = maximum(Ey2), Hmax = maximum(Hx2 .+ Hz2),
     frac = sum(Ey2[inside]) / sum(Ey2))
end

println("2-parameter scan: N = $(Ns), capH = $(first(capHs))..$(last(capHs)) nm  ($(length(Ns)*length(capHs)) points)")
println("threads: $(Threads.nthreads())")

nN, nC = length(Ns), length(capHs)
NE   = zeros(nN, nC); RMIN = zeros(nN, nC); FWHM = zeros(nN, nC)
EPK  = zeros(nN, nC); EMAX = zeros(nN, nC); HMAX = zeros(nN, nC); FRAC = zeros(nN, nC)
dips = Dict{Tuple{Int,Float64},Any}()

t0 = time()
for (i, N) in enumerate(Ns), (j, cH) in enumerate(capHs)
    L = design(N, cH)
    d = dip(L)
    f = fields(L, d.ne; dz = 0.002)          # coarse dz for the maps
    NE[i,j] = d.ne; RMIN[i,j] = d.Rmin; FWHM[i,j] = d.fwhm
    EPK[i,j] = f.Epeak; EMAX[i,j] = f.Emax; HMAX[i,j] = f.Hmax; FRAC[i,j] = f.frac
    dips[(N, cH)] = d
end
println("scan done in $(round(time()-t0, digits=1)) s")

println("\n# N  capH   n_eff   Rss_min  FWHM(ne)  E-peak(nm)  max|Ey|^2  max|H|^2  surf.frac")
for (i, N) in enumerate(Ns), (j, cH) in enumerate(capHs)
    cH % 10 == 0 || continue        # print every 10 nm
    println("  $N  $(rpad(Int(cH),5)) $(rpad(round(NE[i,j],digits=3),7)) $(rpad(round(RMIN[i,j],digits=3),8)) ",
        "$(rpad(round(FWHM[i,j],digits=4),9)) $(rpad(round(EPK[i,j],digits=0),11)) ",
        "$(rpad(round(EMAX[i,j],digits=1),10)) $(rpad(round(HMAX[i,j],digits=1),9)) $(round(FRAC[i,j],digits=2))")
end

# ---------------------------------------------------------------- figure 1: maps
fig = Figure(size = (1800, 720))
Label(fig[0, 1:6], "800 nm BSW, 2-parameter scan: periods N × Ta₂O₅ cap thickness  (spacer 100 nm, SiO₂ cap 12 nm)",
      fontsize = 16, font = :bold)

function drawmap!(pos, Z, title, label; colormap = :viridis, colorrange = nothing, kw...)
    ax = Axis(fig[pos...], xlabel = "Ta₂O₅ cap (nm)", ylabel = "periods N", title = title,
              yticks = Ns, titlesize = 13)
    hm = heatmap!(ax, capHs, Ns, permutedims(Z); colormap = colormap,
                  colorrange = colorrange === nothing ? extrema(Z) : colorrange, kw...)
    contour!(ax, capHs, Ns, permutedims(FRAC); levels = [0.5], color = :white, linestyle = :dash, linewidth = 1.2)
    scatter!(ax, [48.0], [5], color = :white, marker = :cross, markersize = 14)
    Colorbar(fig[pos[1], pos[2] + 1], hm, label = label)
    ax
end
drawmap!((1,1), RMIN, "Reflectance minimum", "Rss_min"; colormap = :inferno, colorrange = (0, 1))
drawmap!((1,3), NE,   "Mode index", "n_eff = β/k₀")
drawmap!((1,5), FRAC, "Surface confinement", "fraction of |E_y|² in air + top 350 nm"; colormap = :viridis, colorrange = (0, 1))
drawmap!((2,1), log10.(EMAX), "E-field enhancement (log₁₀ max |E_y|²)", "log₁₀ max|E_y|²"; colormap = :magma)
drawmap!((2,3), EPK,  "E-peak position", "z_peak from air surface (nm)"; colormap = :viridis, colorrange = (0, 60))
drawmap!((2,5), log10.(FWHM), "Angular linewidth (log₁₀ FWHM in n_eff)", "log₁₀ Δn_eff"; colormap = :cividis, colorrange = (-3, -1.5))
Label(fig[3, 1:6], "white cross = workflow winner (N = 5, cap 48 nm);  white dashed = surface fraction 0.5 (right of it the tracked mode is no longer surface-bound)", fontsize = 11, color = :gray40)

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_field_scan_maps_800nm.png"), fig, px_per_unit = 2)
println("Saved ", joinpath(figdir, "bsw_field_scan_maps_800nm.png"))

# ---------------------------------------------------------------- figure 2: profiles
Nsel  = [3, 5, 7]
cHsel = [28.0, 48.0, 68.0, 88.0]
fig2 = Figure(size = (1500, 900))
Label(fig2[0, 1:length(cHsel)],
      "E and H field profiles at the BSW resonance (incident-normalised; |E_inc|² = 1, H̃ = Z₀H)",
      fontsize = 16, font = :bold)

for (r, N) in enumerate(Nsel), (c, cH) in enumerate(cHsel)
    L = design(N, cH)
    d = dips[(N, cH)]
    f = fields(L, d.ne; dz = 0.0005)
    ax = Axis(fig2[r, c],
        title = "N = $N, cap $(Int(cH)) nm:  n_eff = $(round(d.ne, digits=3)),  Rss_min = $(round(d.Rmin, digits=3))",
        titlesize = 11,
        xlabel = r == length(Nsel) ? "z from air surface (nm)" : "",
        ylabel = c == 1 ? "|field|² / |E_inc|²" : "")
    # shade Ta2O5 layers
    nb = length(f.bnd)
    for k in 1:nb-1
        z1, z2 = f.bnd[k], f.bnd[k+1]          # bnd descends from substrate side to surface
        (iseven(k) || k == nb-1) || continue     # Ta2O5: DBR H layers (even k) + termination cap
        vspan!(ax, min(z1,z2), max(z1,z2), color = (:gray70, 0.25))
    end
    vlines!(ax, [0.0], color = (:black, 0.6))
    vlines!(ax, [f.zg], color = (:orange, 0.7), linestyle = :dash)
    lines!(ax, f.znm, f.Ey2, color = :crimson, linewidth = 2, label = "|E_y|²")
    lines!(ax, f.znm, f.Hx2, color = :royalblue, linewidth = 1.6, label = "|H̃_x|²")
    lines!(ax, f.znm, f.Hz2, color = :seagreen, linewidth = 1.6, label = "|H̃_z|²")
    xlims!(ax, -120, f.zg + 60)
    r == 1 && c == 1 && axislegend(ax, position = :lt, framevisible = false, labelsize = 10)
end
Label(fig2[length(Nsel)+1, 1:length(cHsel)],
      "grey bands = Ta₂O₅ layers; black line = air surface; orange dashed = glass/spacer interface.  " *
      "TE wave: H̃_z ∝ n_eff·E_y (same shape as E), H̃_x ∝ dE_y/dz (nodes where E peaks).",
      fontsize = 11, color = :gray40)
save(joinpath(figdir, "bsw_field_scan_profiles_800nm.png"), fig2, px_per_unit = 2)
println("Saved ", joinpath(figdir, "bsw_field_scan_profiles_800nm.png"))
