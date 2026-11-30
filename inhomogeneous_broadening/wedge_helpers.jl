# Helpers for wedge_demo.jl and wedge_dispersive_mirrors.jl: line-shape measures and figure drawing.
# wedge_demo.jl と wedge_dispersive_mirrors.jl 用の補助関数：線形の評価と図の描画。

# Peak position refined by a parabola through the three highest points.
# 上位 3 点を通る放物線で補正したピーク位置。
function peakposition(ν, S)
    k = argmax(S)
    ν[k] + step(ν) / 2 * (S[k-1] - S[k+1]) / (S[k-1] - 2S[k] + S[k+1])
end

# Half widths at half maximum below and above νc, with linear interpolation.
# νc から測った低波数側と高波数側の半値半幅（線形補間）。
function halfwidths(ν, S, νc)
    S = S ./ maximum(S); k = argmax(S)
    i = findlast(<(0.5), S[1:k]); j = k - 1 + findfirst(<(0.5), S[k:end])
    lo = νc - (ν[i] + (0.5 - S[i]) / (S[i+1] - S[i]) * (ν[i+1] - ν[i]))
    hi = ν[j-1] + (0.5 - S[j-1]) / (S[j] - S[j-1]) * (ν[j] - ν[j-1]) - νc
    lo, hi
end

function report(name, ν, S, νc)
    lo, hi = halfwidths(ν, S, νc)
    println(rpad(name, 20), " FWHM = ", round(lo + hi, digits=1), " cm⁻¹,  high/low half-width = ", round(hi / lo, digits=3))
end

# S(2νc − ν): the line mirrored about νc (linear interpolation, NaN outside the grid).
# νc で折り返した線形 S(2νc − ν)（線形補間、範囲外は NaN）。
function reflect(ν, S, νc)
    map(ν) do νi
        νr = 2νc - νi
        first(ν) <= νr <= last(ν) || return NaN
        j = clamp(searchsortedlast(ν, νr), 1, length(ν) - 1)
        t = (νr - ν[j]) / (ν[j+1] - ν[j])
        (1 - t) * S[j] + t * S[j+1]
    end
end

# To-scale cross-section of the wedged cavity in axC, with w marked on the beam axis axI.
# 楔形共振器の実寸断面を axC に描き、ビームの軸 axI に w を示す。
function draw_cavity!(axI, axC, xs, L0, α, w)
    xmm, Lx, n = xs ./ 1000, L0 .+ α .* xs, length(xs)
    band!(axC, xmm, fill(-2.5, n), zeros(n), color=(:lightblue, 0.5))
    band!(axC, xmm, Lx, fill(L0 + 2.5, n), color=(:lightblue, 0.5))
    lines!(axC, xmm, zeros(n), color=:gray30, linewidth=4)
    lines!(axC, xmm, Lx, color=:gray30, linewidth=4)
    text!(axC, 0, -1.25, text="CaF2 + mirror", align=(:center, :center))
    text!(axC, 0, L0 + 1.25, text="mirror + CaF2", align=(:center, :center))
    text!(axC, 1.0, 2.0, text="air", align=(:center, :center))
    ylims!(axC, -2.5, L0 + 2.5)

    arrow!(ax, xy1, xy2, m1, m2) = (lines!(ax, [xy1[1], xy2[1]], [xy1[2], xy2[2]], color=:black);
        scatter!(ax, [xy1[1], xy2[1]], [xy1[2], xy2[2]], marker=[m1, m2], color=:black, markersize=9))
    arrow!(axC, (0, 0), (0, L0), :dtriangle, :utriangle)
    text!(axC, 0.05, L0 / 2, text="L0 = $(L0) µm", align=(:left, :center))
    x1 = -1.5                                         # mm
    arrow!(axC, (x1, 0), (x1, L0 + α * x1 * 1000), :dtriangle, :utriangle)
    text!(axC, x1 + 0.05, 0.7L0, text="L(x) = L0 + αx", align=(:left, :center))
    text!(axC, 0.1, L0 - 0.8, text="slope α = $(round(Int, α * 1e6)) nm/mm", align=(:left, :center))
    arrow!(axI, (0, exp(-2)), (w / 1000, exp(-2)), :ltriangle, :rtriangle)
    text!(axI, w / 2000, exp(-2), text="w", align=(:center, :bottom))
end
