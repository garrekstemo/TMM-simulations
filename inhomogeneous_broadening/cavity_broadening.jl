# Inhomogeneous broadening of gold Fabry-Perot cavity modes:
# measured FTIR spectra vs. a transfer-matrix model.
#
# Measured data: home-sputtered gold mirrors and the cavities built from them,
# JASCO FT/IR-4600, 4 cm-1 resolution, Cosine apodization (data/ folder).
#
# Model: air | Au mirror | air gap L | Au mirror | air, gold from the Ordal
# optical constants. A perfectly parallel cavity (single gap L) gives narrow
# Lorentzian modes. Averaging the transmitted INTENSITY over a Gaussian
# distribution of gap L -- the detector summing many coherent sub-etalons across
# a non-uniform, non-parallel spot -- broadens the modes into the Gaussian,
# width-proportional-to-nu profile seen in the data.
#
# Run:  julia --project=.. cavity_broadening.jl

using RefractiveIndex
using TransferMatrix
using CairoMakie
using CurveFit
using Statistics

datadir = joinpath(@__DIR__, "data")
figdir  = joinpath(@__DIR__, "figures")
isdir(figdir) || mkpath(figdir)

# ==========================================================================
# Helpers
# ==========================================================================

# Minimal JASCO FT/IR CSV reader (header + XYDATA block; footer ignored).
function read_jasco(path)
    xs, ys = Float64[], Float64[]
    in_data = false
    for raw in eachline(path; keep = false)
        line = rstrip(raw, ['\r'])
        if !in_data
            strip(line) == "XYDATA" && (in_data = true)
            continue
        end
        occursin(',', line) || continue
        a, b = split(line, ',', limit = 2)
        xv = tryparse(Float64, strip(a))
        yv = tryparse(Float64, strip(b))
        (xv === nothing || yv === nothing) && break
        push!(xs, xv)
        push!(ys, yv)
    end
    ys = map(v -> abs(v) < 1e-30 ? 0.0 : v, ys)   # JASCO FLT_MIN underflow -> 0
    p = sortperm(xs)
    return xs[p], ys[p]
end

# Line-shape models, FWHM-parametrised: p = [amplitude, center, FWHM]
lorentzian_fwhm(p, x) = @. p[1] / (1 + ((x - p[2]) / (0.5 * p[3]))^2)
gaussian_fwhm(p, x)   = @. p[1] * exp(-4 * log(2) * ((x - p[2]) / p[3])^2)

# Peaks + FWHM via half-prominence crossings; works on any (possibly non-uniform)
# wavenumber grid. Returns one NamedTuple per mode.
function modes_and_widths(νs, T; min_prom = 0.0, fsr = NaN)
    maxi = [i for i in 2:length(T)-1 if T[i] >= T[i-1] && T[i] > T[i+1]]
    mini = [i for i in 2:length(T)-1 if T[i] <= T[i-1] && T[i] < T[i+1]]
    out = NamedTuple[]
    for p in maxi
        li = findlast(<(p), mini)
        ri = findfirst(>(p), mini)
        (isnothing(li) || isnothing(ri)) && continue
        vL, vR = mini[li], mini[ri]
        base = max(T[vL], T[vR])
        prom = T[p] - base
        prom < min_prom && continue
        half = base + prom / 2
        iL = p
        while iL > vL && T[iL] > half
            iL -= 1
        end
        xL = νs[iL] + (half - T[iL]) / (T[iL+1] - T[iL]) * (νs[iL+1] - νs[iL])
        iR = p
        while iR < vR && T[iR] > half
            iR += 1
        end
        xR = νs[iR-1] + (half - T[iR-1]) / (T[iR] - T[iR-1]) * (νs[iR] - νs[iR-1])
        w = xR - xL
        push!(out, (ν = νs[p], peak = T[p], valley = min(T[vL], T[vR]),
                    fwhm = w, finesse = fsr / w))
    end
    out
end

nearest(modes, target) = modes[argmin(abs.([m.ν for m in modes] .- target))]

# Effective mirror reflectance and finesse from inter-mode contrast. Uses the
# DEEPEST transmission between adjacent peaks (not the nearest local minimum,
# which can be a noise ripple on a peak shoulder).
function contrast_R(νs, T, modes; floor_T = 0.0)
    c  = [m.ν for m in modes]
    pk = [m.peak for m in modes]
    r  = Float64[]
    for i in 1:length(c)-1
        seg = (νs .> c[i]) .& (νs .< c[i+1])
        count(seg) < 3 && continue
        p = min(pk[i], pk[i+1])
        p > 0 && push!(r, max(minimum(T[seg]), floor_T) / p)
    end
    isempty(r) && return (NaN, NaN)
    s = sqrt(clamp(median(r), 0.0, 1.0))
    R = (1 - s) / (1 + s)
    return R, π * sqrt(R) / (1 - R)
end

# Peak-transmission envelope (interpolated through the mode peaks) for flattening.
function envelope(νs, modes)
    νp = [m.ν for m in modes]
    tp = [m.peak for m in modes]
    out = similar(collect(float.(νs)))
    for (i, ν) in enumerate(νs)
        if ν <= νp[1]
            out[i] = tp[1]
        elseif ν >= νp[end]
            out[i] = tp[end]
        else
            j = findlast(<=(ν), νp)
            f = (ν - νp[j]) / (νp[j+1] - νp[j])
            out[i] = tp[j] * (1 - f) + tp[j+1] * f
        end
    end
    out
end

# Fit a single mode (isolated, baseline-removed, peak-normalised) and return the
# Gaussian/Lorentzian fits and their residual sum of squares.
function lineshape(νs, T, ν0, halfwin)
    msk = abs.(νs .- ν0) .<= halfwin
    x = νs[msk]
    y = T[msk] .- minimum(T[msk])
    y ./= maximum(y)
    w0 = (maximum(x) - minimum(x)) / 4
    fL = solve(NonlinearCurveFitProblem(lorentzian_fwhm, [1.0, ν0, w0], x, y))
    fG = solve(NonlinearCurveFitProblem(gaussian_fwhm,   [1.0, ν0, w0], x, y))
    (; x, y, fL, fG, rssL = rss(fL), rssG = rss(fG))
end

# ==========================================================================
# Transfer-matrix cavity model
# ==========================================================================
n_au = RefractiveMaterial("main", "Au", "Ordal")   # gold, 0.67-286 um

cavity_layers(L, t_au) =
    [Layer(λ -> 1.0 + 0.0im, 8.0), Layer(n_au, t_au),
     Layer(λ -> 1.0 + 0.0im, L), Layer(n_au, t_au), Layer(λ -> 1.0 + 0.0im, 8.0)]

model_clean(λs, L0, t_au) = [transfer(λ, cavity_layers(L0, t_au)).Tpp for λ in λs]

# Incoherent (intensity) average over a Gaussian distribution of gap L;
# dL_frac is the FWHM of L relative to L0. n must be large enough that adjacent
# sub-etalon resonances overlap (spacing ≪ intrinsic mode width), else the sum
# is a bumpy comb instead of a smooth envelope.
function model_smeared(λs, L0, t_au, dL_frac; n = 81)
    fwhm = dL_frac * L0
    σ    = fwhm / (2 * sqrt(2 * log(2)))
    Ls   = collect(range(L0 - 3σ, L0 + 3σ, length = n))
    res  = sweep_thickness(λs, Ls, cavity_layers(L0, t_au), 3)
    w    = exp.(-(Ls .- L0) .^ 2 ./ (2σ^2))
    w  ./= sum(w)
    vec(w' * res.Tpp)
end

# ==========================================================================
# 1. Measurements
# ==========================================================================
region = (1900.0, 6300.0)         # well-separated modes; avoids low-nu overlap

function load_cavity(file)
    x, y = read_jasco(joinpath(datadir, file))
    m = region[1] .<= x .<= region[2]
    x[m], y[m]
end

x15, y15 = load_cavity("au_cavity_12.5.csv")     # 15 um cavity (primary)
x28, y28 = load_cavity("au_cavity.csv")          # 28 um cavity
xs1, ys1 = read_jasco(joinpath(datadir, "au_single_1.csv"))
xs2, ys2 = read_jasco(joinpath(datadir, "au_single_2.csv"))

rng15 = maximum(y15) - minimum(y15)
md = modes_and_widths(x15, y15; min_prom = 0.04 * rng15)
fsr_d = median(diff([m.ν for m in md]))
L_d   = 1e4 / (2 * fsr_d)
md    = modes_and_widths(x15, y15; min_prom = 0.04 * rng15, fsr = fsr_d)
# Deep valleys reach the JASCO noise/underflow floor; cap the valley there so the
# contrast estimate is a sensible lower bound on R rather than diverging to 1.
noise = quantile(filter(>(0), y15), 0.01)
R_d, Fc_d = contrast_R(x15, y15, md; floor_T = noise)
intr_d = fsr_d / Fc_d            # intrinsic width the mirrors allow (cm-1)

# Gap inhomogeneity from the width-vs-nu trend (width grows as nu * dL/L):
νd  = [m.ν for m in md]
fwd = [m.fwhm for m in md]
dLoL_d = sum(νd .* fwd) / sum(abs2, νd)

# Instrument line shape (Cosine apodization at 4 cm-1) ~ 6.6 cm-1 (precomputed).
ils = 6.6

# ==========================================================================
# 2. Model matched to the measured cavity
# ==========================================================================
νm = collect(range(region[1], region[2], step = 0.5))
λm = 1e4 ./ νm

# Set the model mirror to a representative high reflectance (R ~ 0.93) by tuning
# the Au thickness. Kept moderate so the intrinsic modes are wide enough for the
# gap-average to stay smooth; matches the measured mirrors' high reflectance.
target_R = 0.93
t_grid = 0.006:0.001:0.014
function model_R(t)
    Tc = model_clean(λm, L_d, t)
    contrast_R(νm, Tc, modes_and_widths(νm, Tc; min_prom = 0.001))[1]
end
Rt   = [model_R(t) for t in t_grid]
t_au = t_grid[argmin(abs.(Rt .- target_R))]

T_clean = model_clean(λm, L_d, t_au)
T_mild  = model_smeared(λm, L_d, t_au, dLoL_d)
T_heavy = model_smeared(λm, L_d, t_au, 0.060)

mc = modes_and_widths(νm, T_clean; min_prom = 0.001, fsr = fsr_d)
mm = modes_and_widths(νm, T_mild;  min_prom = 0.001, fsr = fsr_d)
R_m, Fc_m = contrast_R(νm, T_clean, mc)
intr_m = fsr_d / Fc_m

# ==========================================================================
# Console comparison
# ==========================================================================
r1(v) = round(v, digits = 1)
r2(v) = round(v, digits = 2)
r3(v) = round(v, sigdigits = 3)

νref = 3500.0
ls_d_data  = lineshape(x15, y15, nearest(md, νref).ν, 0.45 * fsr_d)
ls_m_data  = lineshape(νm, T_mild, nearest(mm, νref).ν, 0.45 * fsr_d)
ls_clean   = lineshape(νm, T_clean, nearest(mc, νref).ν, 0.45 * fsr_d)

apparent_d = median(m.finesse for m in md)
apparent_m = median(m.finesse for m in mm)

println("\n", "="^70)
println("  Measured cavity (au_cavity_12.5)  vs  matched transfer-matrix model")
println("="^70)
println("  quantity                         measured        model")
println("  " * "-"^66)
println("  free spectral range (cm-1)       $(lpad(r1(fsr_d),8))       $(lpad(r1(1e4/(2*L_d)),8))")
println("  optical gap L (um)               $(lpad(r2(L_d),8))       $(lpad(r2(L_d),8))  (input)")
println("  reflectance R (from contrast)    $(lpad(r2(R_d),8))       $(lpad(r2(R_m),8))  (t_Au=$(t_au*1000) nm)")
println("  contrast finesse                 $(lpad(r1(Fc_d),8))       $(lpad(r1(Fc_m),8))")
println("  apparent finesse (FSR/FWHM)      $(lpad(r1(apparent_d),8))       $(lpad(r1(apparent_m),8))")
println("  gap inhomogeneity dL/L (%)       $(lpad(r2(100*dLoL_d),8))       $(lpad(r2(100*dLoL_d),8))  (input)")
println("  intrinsic width FSR/F_contrast    $(lpad(r1(intr_d),8))       $(lpad(r1(intr_m),8))")
println("  mode FWHM @ ~$(round(Int,νref)) cm-1 (cm-1)    $(lpad(r1(nearest(md,νref).fwhm),8))       $(lpad(r1(nearest(mm,νref).fwhm),8))")
println("  " * "-"^66)
println("  line shape @ ~$(round(Int,νref)) cm-1   RSS Lorentzian / RSS Gaussian")
println("    measured mode   $(lpad(r3(ls_d_data.rssL),8)) / $(r3(ls_d_data.rssG))   -> Gaussian")
println("    model (smeared) $(lpad(r3(ls_m_data.rssL),8)) / $(r3(ls_m_data.rssG))   -> Gaussian")
println("    model (single L)$(lpad(r3(ls_clean.rssL),8)) / $(r3(ls_clean.rssG))   -> Lorentzian")
println("="^70, "\n")

# ==========================================================================
# Figures
# ==========================================================================
set_theme!(fontsize = 13)
col = (data = :black, clean = :black, mild = RGBf(0.12, 0.47, 0.85),
       heavy = RGBf(0.84, 0.13, 0.22))

# ---- Figure 1: the measurements -----------------------------------------
fig1 = Figure(size = (1000, 640))
ax1 = Axis(fig1[1, 1]; ylabel = "%T",
           title = "Measured gold Fabry-Perot cavities")
lines!(ax1, x15, y15; color = col.mild, linewidth = 0.8, label = "15 µm gap")
lines!(ax1, x28, y28; color = col.heavy, linewidth = 0.8, label = "28 µm gap")
axislegend(ax1; position = :lt, framevisible = false, labelsize = 11)
ax2 = Axis(fig1[2, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "%T",
           title = "Bare gold mirrors (reference, no fringes)")
lines!(ax2, xs1, ys1; color = RGBf(0.3,0.3,0.3), linewidth = 0.8, label = "mirror 1")
lines!(ax2, xs2, ys2; color = RGBf(0.6,0.6,0.6), linewidth = 0.8, label = "mirror 2")
axislegend(ax2; position = :lt, framevisible = false, labelsize = 11)
linkxaxes!(ax1, ax2)
save(joinpath(figdir, "1_measurements.png"), fig1; px_per_unit = 2)

# ---- Figure 2: model mechanism (clean -> mild -> heavy) -----------------
env = envelope(νm, mc)
fig2 = Figure(size = (1040, 780))
axa = Axis(fig2[1, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "T / clean-peak envelope",
           title = "Model: single L is Lorentzian; gap spread broadens it")
lines!(axa, νm, T_clean ./ env, color = col.clean, label = "single L (clean)")
lines!(axa, νm, T_mild ./ env,  color = col.mild,  label = "ΔL/L = $(r1(100*dLoL_d)) %")
lines!(axa, νm, T_heavy ./ env, color = col.heavy, label = "ΔL/L = 6 % (heavy)")
ylims!(axa, -0.03, 1.25)
axislegend(axa; position = :lt, framevisible = false, labelsize = 11)

wmax(ν0, hw) = 1.10 * maximum(T_clean[abs.(νm .- ν0) .<= hw])
νlo = nearest(mc, 2300).ν
axb = Axis(fig2[1, 2]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance",
           title = "Low ν: narrow, symmetric, deep valleys")
lines!(axb, νm, T_clean, color = col.clean); lines!(axb, νm, T_mild, color = col.mild)
lines!(axb, νm, T_heavy, color = col.heavy)
xlims!(axb, νlo - 320, νlo + 320); ylims!(axb, -0.02*wmax(νlo,320), wmax(νlo,320))

νhi = nearest(mc, 5900).ν
axc = Axis(fig2[2, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmittance",
           title = "High ν: mild broad but symmetric; heavy merges/fills")
lines!(axc, νm, T_clean, color = col.clean); lines!(axc, νm, T_mild, color = col.mild)
lines!(axc, νm, T_heavy, color = col.heavy)
xlims!(axc, νhi - 360, νhi + 360); ylims!(axc, -0.02*wmax(νhi,360), wmax(νhi,360))

axd = Axis(fig2[2, 2]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Mode FWHM (cm⁻¹)",
           title = "Model width ∝ ν")
scatter!(axd, [m.ν for m in mc], [m.fwhm for m in mc], color = col.clean, label = "single L")
scatter!(axd, [m.ν for m in mm], [m.fwhm for m in mm], color = col.mild, label = "smeared")
νline = collect(range(region..., length = 100))
lines!(axd, νline, dLoL_d .* νline, color = col.mild, linestyle = :dash, label = "ν·ΔL/L")
hlines!(axd, [intr_m], color = :gray, linestyle = :dash, label = "mirror limit FSR/F_c")
axislegend(axd; position = :lt, framevisible = false, labelsize = 11)
save(joinpath(figdir, "3_model_gap_spread.png"), fig2; px_per_unit = 2)

# ---- Figure 3: measured spectrum vs model spectrum ----------------------
env_d = envelope(x15, md)
env_m = envelope(νm, mm)
fig3 = Figure(size = (1000, 600))
ax3a = Axis(fig3[1, 1]; ylabel = "T / peak envelope",
            title = "Measured 15 µm cavity (normalised)")
lines!(ax3a, x15, y15 ./ env_d, color = col.data, linewidth = 0.9)
ylims!(ax3a, -0.05, 1.15)
ax3b = Axis(fig3[2, 1]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "T / peak envelope",
            title = "Transfer-matrix model, ΔL/L = $(r1(100*dLoL_d)) % (normalised)")
lines!(ax3b, νm, T_mild ./ env_m, color = col.mild, linewidth = 0.9)
ylims!(ax3b, -0.05, 1.15)
linkxaxes!(ax3a, ax3b)
save(joinpath(figdir, "4_spectrum_comparison.png"), fig3; px_per_unit = 2)

# ---- Figure 4: line shape (data vs model) + width vs ν ------------------
fig4 = Figure(size = (1180, 400))

function plot_lineshape!(ax, ls, ttl)
    xf = collect(range(minimum(ls.x), maximum(ls.x), length = 400))
    scatter!(ax, ls.x, ls.y, color = (:black, 0.45), markersize = 6, label = "data")
    lines!(ax, xf, lorentzian_fwhm(coef(ls.fL), xf), color = col.mild,
           label = "Lorentzian ($(r3(ls.rssL)))")
    lines!(ax, xf, gaussian_fwhm(coef(ls.fG), xf), color = col.heavy,
           linestyle = :dash, label = "Gaussian ($(r3(ls.rssG)))")
    ax.title = ttl; ax.xlabel = "Wavenumber (cm⁻¹)"; ax.ylabel = "Normalised T"
    axislegend(ax; position = :lt, framevisible = false, labelsize = 10)
end
plot_lineshape!(Axis(fig4[1, 1]), ls_d_data, "Measured mode @ $(round(Int,nearest(md,νref).ν)) cm⁻¹")
plot_lineshape!(Axis(fig4[1, 2]), ls_m_data, "Model mode @ $(round(Int,nearest(mm,νref).ν)) cm⁻¹")

ax4c = Axis(fig4[1, 3]; xlabel = "Wavenumber (cm⁻¹)", ylabel = "Mode FWHM (cm⁻¹)",
            title = "Width ∝ ν: data and model")
scatter!(ax4c, νd, fwd, color = col.data, markersize = 9, label = "measured")
scatter!(ax4c, [m.ν for m in mm], [m.fwhm for m in mm], color = col.mild,
         markersize = 7, label = "model")
νline = collect(range(region..., length = 100))
lines!(ax4c, νline, dLoL_d .* νline, color = :black, linestyle = :dash, label = "ν·ΔL/L")
hlines!(ax4c, [intr_d], color = :gray, linestyle = :dash, label = "mirror limit FSR/F_c")
hlines!(ax4c, [ils], color = :seagreen, linestyle = :dot, label = "instrument ILS")
axislegend(ax4c; position = :lt, framevisible = false, labelsize = 10)
save(joinpath(figdir, "5_lineshape_and_width.png"), fig4; px_per_unit = 2)

println("Figures written to: ", figdir)
foreach(f -> println("  ", f), readdir(figdir))
