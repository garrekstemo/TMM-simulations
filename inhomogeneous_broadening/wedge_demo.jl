# Wedge broadening of a Fabry–Pérot cavity mode / 楔形ギャップによるファブリ・ペロー共振器モードの広がり
#
# Transmission near mode m = 4 of a Au cavity with gap L(x) = L0 + α·x, for a Gaussian and a flat beam.
# Each position x is a parallel cavity computed by transfer matrix, and the spectra are averaged with weight I(x).
# Because ν_m(x) ≈ ν0·(1 − α·x/L0), the line shape is the beam profile mapped onto wavenumber.
# FWHM: Gaussian beam 27.5 cm⁻¹ (analytic 26.0), flat beam 44.0 cm⁻¹ (analytic 44.1), parallel mirrors 3.2 cm⁻¹.
#
# ギャップ L(x) = L0 + α·x の Au 共振器の m = 4 モード付近の透過率を、ガウスビームと平坦なビームで計算する。
# 各位置 x を平行共振器として転送行列法で計算し、ビーム強度 I(x) で重み付けして平均する。
# ν_m(x) ≈ ν0·(1 − α·x/L0) なので、線形はビーム形状を波数軸に写したものになる。
# 半値全幅：ガウスビーム 27.5 cm⁻¹（解析値 26.0）、平坦なビーム 44.0 cm⁻¹（解析値 44.1）、平行ミラー 3.2 cm⁻¹。
#
# Run / 実行:  julia --project=.. wedge_demo.jl   → figures/2_wedge_mechanism.png
using TransferMatrix, GLMakie

# --- Cavity / 共振器 ----------------------------------------------------------------------
# CaF2 | Au | air gap | Au | CaF2. ν in cm⁻¹, lengths in µm. / ν は cm⁻¹、長さは µm。
au   = drude(72800 / 8065.54, 215 / 8065.54)        # Drude (Ordal), eV
caf2 = λ -> 1.42 + 0im
air  = λ -> 1.0 + 0im
d, L0 = 0.019, 8.9                                  # Au 19 nm, L0 = 8.9 µm
cavity(L) = [Layer(caf2, 0.0), Layer(au, d), Layer(air, L), Layer(au, d), Layer(caf2, 0.0)]

# Parallel cavity, s/p average / 平行共振器、s・p 偏光の平均
T(ν, L) = (r = transfer(1e4 / ν, cavity(L)); (r.Tpp + r.Tss) / 2)

# --- Wedge and beam / 楔とビーム ----------------------------------------------------------
w  = 1000.0                       # 1/e² beam radius (µm) / ビーム半径
α  = 0.088 / w                    # 88 nm per beam radius / ビーム半径あたり 88 nm
xs = range(-2w, 2w, length=401)

# I(x) / ビーム強度
beams = ["Gaussian beam" => exp.(-2 .* xs .^ 2 ./ w^2),
         "flat beam, |x| ≤ w" => Float64.(abs.(xs) .<= w)]

# --- Spectra near mode m = 4 / モード m = 4 付近のスペクトル ------------------------------
νs = range(2160, 2300, length=561)
intrinsic = [T(ν, L0) for ν in νs]                  # no wedge / 楔なし
ν0 = νs[argmax(intrinsic)]

# I(x)-weighted average of the local spectra. Physics and assumptions: README section 4.
# 各位置のスペクトルを I(x) で重み付けした平均。物理と仮定は README の 4 節を参照。
spectrum(I) = [sum(I[i] * T(ν, L0 + α * xs[i]) for i in eachindex(xs)) / sum(I) for ν in νs]

function fwhm(ν, S)
    above = findall(S .>= maximum(S) / 2)
    ν[last(above)] - ν[first(above)]
end

# --- Plot / 描画 ----------------------------------------------------------------------------
# (a) beam intensity above a to-scale cross-section of the cavity (Au lines drawn thicker than 19 nm).
# (b) I(x) plotted at the local mode wavenumber ν_m(x) of each position. (c) beam-averaged spectra.
# (a) ビーム強度と共振器の断面（実寸、Au 線は 19 nm より太く描画）。(b) 各位置の局所モード波数 ν_m(x) に
# 対する I(x)。(c) ビームで平均したスペクトル。
xmm, Lx, n = xs ./ 1000, L0 .+ α .* xs, length(xs)
fig = Figure(size=(1250, 560), fontsize=14)
axI = Axis(fig[1, 1], ylabel="I(x) / I(0)", title="(a) Beam on the wedged cavity")
axC = Axis(fig[2, 1], xlabel="position x along the tilt (mm)", ylabel="height (µm)")
linkxaxes!(axI, axC); hidexdecorations!(axI, grid=false)
axP = Axis(fig[1:2, 2], xlabel="local mode wavenumber ν_m(x) (cm⁻¹)", ylabel="I(x) / I(0)",
           title="(b) Mode wavenumber of each position,\nweighted by beam intensity")
axT = Axis(fig[1:2, 3], xlabel="wavenumber (cm⁻¹)", ylabel="T / Tmax",
           title="(c) Transmission averaged over the beam,\nm = 4")
rowsize!(fig.layout, 1, Relative(0.3))

band!(axC, xmm, fill(-2.5, n), zeros(n), color=(:lightblue, 0.5))         # lower CaF2 window
band!(axC, xmm, Lx, fill(L0 + 2.5, n), color=(:lightblue, 0.5))           # upper CaF2 window
lines!(axC, xmm, zeros(n), color=:goldenrod, linewidth=4)                 # lower Au mirror
lines!(axC, xmm, Lx, color=:goldenrod, linewidth=4)                       # upper Au mirror
text!(axC, 0, -1.25, text="CaF2 + Au", align=(:center, :center))
text!(axC, 0, L0 + 1.25, text="Au + CaF2", align=(:center, :center))
text!(axC, 1.0, 2.0, text="air", align=(:center, :center))

# Variable labels / 変数の表示
varrow!(ax, x, y1, y2) = (lines!(ax, [x, x], [y1, y2], color=:black);
    scatter!(ax, [x, x], [y1, y2], marker=[:dtriangle, :utriangle], color=:black, markersize=9))
varrow!(axC, 0.0, 0.0, L0)
text!(axC, 0.05, L0 / 2, text="L0 = $(L0) µm", align=(:left, :center))
x1 = -1.5                                                 # mm
varrow!(axC, x1, 0.0, L0 + α * x1 * 1000)
text!(axC, x1 + 0.05, 0.7L0, text="L(x) = L0 + αx", align=(:left, :center))
text!(axC, 0.1, L0 - 0.8, text="slope α = $(round(Int, α * 1e6)) nm/mm", align=(:left, :center))
y_w = exp(-2)                                             # 1/e² level / 1/e² の強度
lines!(axI, [0, w / 1000], [y_w, y_w], color=:black)
scatter!(axI, [0, w / 1000], [y_w, y_w], marker=[:ltriangle, :rtriangle], color=:black, markersize=9)
text!(axI, w / 2000, y_w, text="w", align=(:center, :bottom))
ylims!(axC, -2.5, L0 + 2.5)

vlines!(axP, [ν0], color=:gray, linestyle=:dot)
text!(axP, ν0, 1.01, text=" ν0 (x = 0)", align=(:left, :bottom), color=:gray)
text!(axP, ν0, -0.12, text="ν_m(x) ≈ ν0·(1 − αx/L0)", align=(:center, :center))
ylims!(axP, -0.2, 1.12)
lines!(axT, νs, intrinsic ./ maximum(intrinsic), color=:gray, linestyle=:dash, label="parallel mirrors")
for ((name, I), c) in zip(beams, (:crimson, :steelblue))
    lines!(axI, xmm, I ./ maximum(I), color=c, linewidth=2)
    lines!(axP, ν0 .* (1 .- α .* xs ./ L0), I ./ maximum(I), color=c, linewidth=2)
    S = spectrum(I)
    lines!(axT, νs, S ./ maximum(S), color=c, linewidth=2, label=name)
    println(rpad(name, 20), " FWHM = ", round(fwhm(νs, S), digits=1), " cm⁻¹")
end

println("parallel mirrors     FWHM = ", round(fwhm(νs, intrinsic), digits=1), " cm⁻¹")
println("analytic: Gaussian FWHM = 2.355·ν0·αw/(2L0) = ", round(2.355 * ν0 * α * w / (2L0), digits=1),
        " cm⁻¹;  flat box width = 2·ν0·αw/L0 = ", round(2 * ν0 * α * w / L0, digits=1), " cm⁻¹")
Legend(fig[3, 1:3], axT, orientation=:horizontal, framevisible=false)
save(joinpath(@__DIR__, "figures", "2_wedge_mechanism.png"), fig, px_per_unit=2)
