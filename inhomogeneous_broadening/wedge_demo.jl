# Wedge broadening of a Fabry–Pérot cavity mode / 楔形ギャップによるファブリ・ペロー共振器モードの広がり
#
# Transmission near mode m = 4 of an ideal-mirror cavity with gap L(x) = L0 + α·x, for a Gaussian and a flat beam.
# Each position x is a parallel cavity computed by transfer matrix, and the spectra are averaged with weight I(x).
# Because ν_m(x) ≈ ν0·(1 − α·x/L0), the line shape is the beam profile mapped onto wavenumber.
# FWHM: Gaussian beam 28.0 cm⁻¹ (analytic 25.6), flat beam 43.9 cm⁻¹ (analytic 43.5), parallel mirrors 4.3 cm⁻¹.
# Gold mirrors make the line slightly asymmetric: wedge_dispersive_mirrors.jl.
#
# ギャップ L(x) = L0 + α·x の理想ミラー共振器の m = 4 モード付近の透過率を、ガウスビームと平坦なビームで計算する。
# 各位置 x を平行共振器として転送行列法で計算し、ビーム強度 I(x) で重み付けして平均する。
# ν_m(x) ≈ ν0·(1 − α·x/L0) なので、線形はビーム形状を波数軸に写したものになる。
# 半値全幅：ガウスビーム 28.0 cm⁻¹（解析値 25.6）、平坦なビーム 43.9 cm⁻¹（解析値 43.5）、平行ミラー 4.3 cm⁻¹。
# 金ミラーでは線形がわずかに非対称になる：wedge_dispersive_mirrors.jl を参照。
#
# Run / 実行:  julia --project=.. wedge_demo.jl   → figures/2_wedge_mechanism.png
using TransferMatrix, GLMakie
include("wedge_helpers.jl")

# --- Cavity / 共振器 ----------------------------------------------------------------------
# CaF2 | mirror | air gap | mirror | CaF2. ν in cm⁻¹, lengths in µm. / ν は cm⁻¹、長さは µm。
# Ideal mirror: lossless 19 nm sheet with ε = 1 − Cλ, so its reflectance and phase do not depend on ν.
# 理想ミラー：ε = 1 − Cλ の無損失の 19 nm 膜。反射率と位相が ν に依存しない。
mirror = λ -> sqrt(complex(1 - 120 * λ))            # C = 120 µm⁻¹
caf2   = λ -> 1.42 + 0im
air    = λ -> 1.0 + 0im
d, L0  = 0.019, 8.9                                 # mirror 19 nm, L0 = 8.9 µm
cavity(L) = [Layer(caf2, 0.0), Layer(mirror, d), Layer(air, L), Layer(mirror, d), Layer(caf2, 0.0)]
T(ν, L) = (r = transfer(1e4 / ν, cavity(L)); (r.Tpp + r.Tss) / 2)    # s/p average / s・p 偏光の平均

# --- Wedge and beams / 楔とビーム ---------------------------------------------------------
w  = 1000.0                       # 1/e² beam radius (µm) / ビーム半径
α  = deg2rad(5.0) / w             # tilt 5 mdeg: 87 nm per beam radius / 傾き 5 mdeg：ビーム半径あたり 87 nm
xs = range(-2w, 2w, length=401)
beams = ["Gaussian beam" => exp.(-2 .* xs .^ 2 ./ w^2),
         "flat beam, |x| ≤ w" => Float64.(abs.(xs) .<= w)]

# --- Spectra near mode m = 4 / モード m = 4 付近のスペクトル ------------------------------
νs = range(2160, 2300, length=1401)
intrinsic = [T(ν, L0) for ν in νs]                  # no wedge / 楔なし
ν0 = peakposition(νs, intrinsic)                    # mode at x = 0 / x = 0 のモード

# I(x)-weighted average of the local spectra. Physics and assumptions: README section 4.
# 各位置のスペクトルを I(x) で重み付けした平均。物理と仮定は README の 4 節を参照。
spectrum(I) = [sum(I[i] * T(ν, L0 + α * xs[i]) for i in eachindex(xs)) / sum(I) for ν in νs]

# --- Plot / 描画 ----------------------------------------------------------------------------
# (a) beam and to-scale cavity cross-section. (b) I(x) at the local mode wavenumber ν_m(x).
# (c) beam-averaged spectra. (d) each line minus its mirror image about ν0.
# (a) ビームと共振器の実寸断面。(b) 局所モード波数 ν_m(x) に対する I(x)。(c) ビームで平均したスペクトル。
# (d) 各線形から ν0 で折り返した線形を引いたもの。
fig = Figure(size=(1250, 600), fontsize=14)
left  = fig[1, 1] = GridLayout()
right = fig[1, 3] = GridLayout()
axI = Axis(left[1, 1], ylabel="I(x) / I(0)", title="(a) Beam on the wedged cavity")
axC = Axis(left[2, 1], xlabel="position x along the tilt (mm)", ylabel="height (µm)")
axP = Axis(fig[1, 2], xlabel="local mode wavenumber ν_m(x) (cm⁻¹)", ylabel="I(x) / I(0)",
           title="(b) Mode wavenumber of each position,\nweighted by beam intensity")
axT = Axis(right[1, 1], ylabel="T / Tmax", title="(c) Transmission averaged over the beam, m = 4")
axR = Axis(right[2, 1], xlabel="wavenumber (cm⁻¹)", ylabel="S(ν) − S(2ν0 − ν)",
           title="(d) Line minus its mirror image about ν0")
linkxaxes!(axI, axC); hidexdecorations!(axI, grid=false)
linkxaxes!(axT, axR); hidexdecorations!(axT, grid=false)
rowsize!(left, 1, Relative(0.3)); rowsize!(right, 2, Relative(0.35))
draw_cavity!(axI, axC, xs, L0, α, w)
vlines!(axP, [ν0], color=:gray, linestyle=:dot)
text!(axP, ν0, 1.01, text=" ν0 (x = 0)", align=(:left, :bottom), color=:gray)
text!(axP, ν0, -0.12, text="ν_m(x) ≈ ν0·(1 − αx/L0)", align=(:center, :center))
ylims!(axP, -0.2, 1.12)

lines!(axT, νs, intrinsic ./ maximum(intrinsic), color=:gray, linestyle=:dash, label="parallel mirrors")
for ((name, I), c) in zip(beams, (:crimson, :steelblue))
    S = spectrum(I); S = S ./ maximum(S)
    lines!(axI, xs ./ 1000, I, color=c, linewidth=2)
    lines!(axP, ν0 .* (1 .- α .* xs ./ L0), I, color=c, linewidth=2)
    lines!(axT, νs, S, color=c, linewidth=2, label=name)
    lines!(axR, νs, S .- reflect(νs, S, ν0), color=c, linewidth=2)
    report(name, νs, S, ν0)
end
report("parallel mirrors", νs, intrinsic, ν0)
println("analytic: Gaussian FWHM = 2.355·ν0·αw/(2L0) = ", round(2.355 * ν0 * α * w / (2L0), digits=1),
        " cm⁻¹;  flat box width = 2·ν0·αw/L0 = ", round(2 * ν0 * α * w / L0, digits=1), " cm⁻¹")
Legend(fig[2, 1:3], axT, orientation=:horizontal, framevisible=false)
save(joinpath(@__DIR__, "figures", "2_wedge_mechanism.png"), fig, px_per_unit=2)
