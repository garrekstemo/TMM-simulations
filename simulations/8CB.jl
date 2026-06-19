using Peaks
using RefractiveIndex
using TransferMatrix
using GLMakie
include("../src/functions.jl")

n_caf2 = RefractiveMaterial("main", "CaF2", "Malitson")
n_au = RefractiveMaterial("main", "Au", "Rakic-LD")

caf2 = Layer(n_caf2, 1.0)
au = Layer(n_au, 0.01)

absorption(νs, ε1, ε2) = @. 4 * π * νs * sqrt(0.5 * (-ε1 + sqrt(ε1^2 + ε2^2)))
refraction(ε1, ε2) = @. sqrt(0.5 * (ε1 + sqrt(ε1^2 + ε2^2)))

function refractive_index(νs, p)
    n_eff, ν_0, A, Γ = p
    ε1 = n_eff^2 .+ dielectric_real(νs, [A, ν_0, Γ])
    ε2 = dielectric_imag(νs, [A, ν_0, Γ])
    n = reverse(refraction(ε1, ε2))
    α = absorption(νs, ε1, ε2)
    κ = reverse(α ./ (νs .* 4π))
    return n, κ
end


ν_0 = 2226
λ_0 = 10^4 / ν_0
νs = range(2110, 2300, length = 300)
λs = reverse(10^4 ./ νs)
ωs = 2π * 3e8 ./ λs
l_cav = 24.99

p_iso = [1.61, ν_0, 1880.0, 10.0]
p_para = [1.73, ν_0, 4520.0, 10.0]
p_perp = [1.56, ν_0, 710.0, 10.0]
n_iso, κ_iso = refractive_index(νs, p_iso)
n_para, κ_para = refractive_index(νs, p_para)
n_perp, κ_perp = refractive_index(νs, p_perp)

iso = Layer(λs, n_iso, κ_iso, l_cav)
para = Layer(λs, n_para, κ_para, l_cav)
perp = Layer(λs, n_perp, κ_perp, l_cav)


layers_iso = [caf2, iso, caf2]
layers_para = [caf2, para, caf2]
layers_perp = [caf2, perp, caf2]

Tpp_iso = []
Tpp_para = []
Tpp_perp = []
for λ in λs
    tr_layers_iso = transfer(λ, layers_iso)
    Tpp_, Tss_, Rpp_, Rss_ = tr_layers_iso.Tpp, tr_layers_iso.Tss, tr_layers_iso.Rpp, tr_layers_iso.Rss
    push!(Tpp_iso, Tpp_)

    tr_layers_para = transfer(λ, layers_para)
    Tpp_, Tss_, Rpp_, Rss_ = tr_layers_para.Tpp, tr_layers_para.Tss, tr_layers_para.Rpp, tr_layers_para.Rss
    push!(Tpp_para, Tpp_)

    tr_layers_perp = transfer(λ, layers_perp)
    Tpp_, Tss_, Rpp_, Rss_ = tr_layers_perp.Tpp, tr_layers_perp.Tss, tr_layers_perp.Rpp, tr_layers_perp.Rss
    push!(Tpp_perp, Tpp_)
end

abs_iso = -log10.(Tpp_iso)
abs_para = -log10.(Tpp_para)
abs_perp = -log10.(Tpp_perp)
A_para = maximum(abs_para)
A_perp = maximum(abs_perp)
println("Absorbance ratio")
println("A_para / A_perp = \n", sqrt(A_para / A_perp))
println("")


# Need to change cavity length slightly for each case
para = Layer(λs, n_para, κ_para, 25.85)
perp = Layer(λs, n_perp, κ_perp, 25.79)

cav_iso = [caf2, au, iso, au, caf2]
cav_para = [caf2, au, para, au, caf2]
cav_perp = [caf2, au, perp, au, caf2]

Tpp_iso_cav = []
Tpp_para_cav = []
Tpp_perp_cav = []
for λ in λs
    tr_cav_iso = transfer(λ, cav_iso)
    Tpp_, Tss_, Rpp_, Rss_ = tr_cav_iso.Tpp, tr_cav_iso.Tss, tr_cav_iso.Rpp, tr_cav_iso.Rss
    push!(Tpp_iso_cav, Tpp_)

    tr_cav_para = transfer(λ, cav_para)
    Tpp_, Tss_, Rpp_, Rss_ = tr_cav_para.Tpp, tr_cav_para.Tss, tr_cav_para.Rpp, tr_cav_para.Rss
    push!(Tpp_para_cav, Tpp_)

    tr_cav_perp = transfer(λ, cav_perp)
    Tpp_, Tss_, Rpp_, Rss_ = tr_cav_perp.Tpp, tr_cav_perp.Tss, tr_cav_perp.Rpp, tr_cav_perp.Rss
    push!(Tpp_perp_cav, Tpp_)
end

i_iso, hts_iso = findmaxima(Tpp_iso_cav)
i_para, hts_para = findmaxima(Tpp_para_cav)
i_perp, hts_perp = findmaxima(Tpp_perp_cav)

println("Rabi splitting ratio for parallel and perpendicular:")
Ω_para = (νs[i_para[2]] - νs[i_para[1]])
Ω_perp = (νs[i_perp[2]] - νs[i_perp[1]])
println(Ω_para / Ω_perp)
println("")

println("Difference in ratios")
println((Ω_para / Ω_perp) / sqrt(A_para / A_perp))
println("")


fig = Figure(size = (1000, 500))
DataInspector()
ax = Axis(fig[1, 1], ylabel = "Absorbance")
lines!(νs, abs_iso)
lines!(νs, abs_para)
lines!(νs, abs_perp)

ax2 = Axis(fig[1, 2], ylabel = "Transmittance")
lines!(νs, Tpp_iso_cav)
lines!(νs, Tpp_para_cav)
lines!(νs, Tpp_perp_cav)
scatter!(νs[i_iso], hts_iso, color = :red)
scatter!(νs[i_para], hts_para, color = :red)
scatter!(νs[i_perp], hts_perp, color = :red)

fig
