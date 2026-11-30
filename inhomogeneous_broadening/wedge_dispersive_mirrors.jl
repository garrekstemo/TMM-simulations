# Wedge broadening with gold mirrors compared with ideal mirrors / 金ミラーと理想ミラーでの楔形ギャップによる広がりの比較
#
# Same wedged cavity and Gaussian beam as wedge_demo.jl, computed with Drude gold mirrors and with ideal mirrors.
# The gold reflectance depends on ν, so the local mode is stronger on the thin-gap side, and the
# beam-averaged line is wider above ν0 than below. Measured about ν0, high/low half-width: gold 1.034, ideal 1.002.
#
# wedge_demo.jl と同じ楔形共振器とガウスビームを、Drude 金ミラーと理想ミラーで計算する。金の反射率は ν に
# 依存するため、ギャップの薄い側で局所モードが強くなり、ビームで平均した線形は ν0 より高波数側が広くなる。
# ν0 から測った高波数側／低波数側の半値半幅の比：金 1.034、理想 1.002。
#
# Run / 実行:  julia --project=.. wedge_dispersive_mirrors.jl   → figures/2b_dispersive_mirrors.png
using TransferMatrix, GLMakie
include("wedge_helpers.jl")

# --- Cavity, wedge and beam, as in wedge_demo.jl / 共振器、楔、ビーム（wedge_demo.jl と同じ） ------
mirrors = ["gold"  => drude(72800 / 8065.54, 215 / 8065.54),    # Au, Drude (Ordal), eV
           "ideal" => λ -> sqrt(complex(1 - 120 * λ))]          # lossless sheet, ε = 1 − Cλ / 無損失の膜
caf2  = λ -> 1.42 + 0im
air   = λ -> 1.0 + 0im
d, L0 = 0.019, 8.9
cavity(mirror, L) = [Layer(caf2, 0.0), Layer(mirror, d), Layer(air, L), Layer(mirror, d), Layer(caf2, 0.0)]
T(mirror, ν, L) = (r = transfer(1e4 / ν, cavity(mirror, L)); (r.Tpp + r.Tss) / 2)

w  = 1000.0
α  = deg2rad(5.0) / w
xs = range(-2w, 2w, length=401)
I  = exp.(-2 .* xs .^ 2 ./ w^2)                     # Gaussian beam / ガウスビーム
νs = range(2160, 2300, length=1401)

# --- Compute and plot / 計算と描画 ------------------------------------------------------------
# (a) peak transmission of the local cavity as a function of x. (b) beam-averaged lines.
# (c) each line minus its mirror image about ν0.
# (a) 位置 x の関数としての局所共振器のピーク透過率。(b) ビームで平均した線形。
# (c) 各線形から ν0 で折り返した線形を引いたもの。
fig = Figure(size=(1200, 420), fontsize=14)
axL = Axis(fig[1, 1], xlabel="position x (mm)", ylabel="local peak T / local peak T at x = 0",
           title="(a) Local mode strength")
axS = Axis(fig[1, 2], xlabel="ν − ν0 (cm⁻¹)", ylabel="T / Tmax", title="(b) Gaussian beam, m = 4")
axR = Axis(fig[1, 3], xlabel="ν − ν0 (cm⁻¹)", ylabel="S(ν) − S(2ν0 − ν)",
           title="(c) Line minus its mirror image about ν0")

xloc = range(-2w, 2w, length=21)
for ((name, mirror), c) in zip(mirrors, (:goldenrod, :gray30))
    localpeak(x) = maximum(T(mirror, ν, L0 + α * x) for ν in νs)
    ν0 = peakposition(νs, [T(mirror, ν, L0) for ν in νs])
    S = [sum(I[i] * T(mirror, ν, L0 + α * xs[i]) for i in eachindex(xs)) for ν in νs]; S = S ./ maximum(S)

    lines!(axL, xloc ./ 1000, localpeak.(xloc) ./ localpeak(0.0), color=c, linewidth=2, label=name)
    lines!(axS, νs .- ν0, S, color=c, linewidth=2)
    lines!(axR, νs .- ν0, S .- reflect(νs, S, ν0), color=c, linewidth=2)
    println(name, ": local peak T = ", round(localpeak(-w), digits=4), " (x = −w), ", round(localpeak(w), digits=4), " (x = +w)")
    report(name, νs, S, ν0)
end
xlims!(axS, -40, 40); xlims!(axR, -40, 40)
axislegend(axL, position=:rt)
save(joinpath(@__DIR__, "figures", "2b_dispersive_mirrors.png"), fig, px_per_unit=2)
