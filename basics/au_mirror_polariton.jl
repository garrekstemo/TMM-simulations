using RefractiveIndex
using TransferMatrix
using GLMakie
include("../src/functions.jl")

n_au = RefractiveMaterial("main", "Au", "Rakic-LD")

λs = range(4.0, 6.0, length = 500)
νs = 10^4 ./ λs

n_bg = 1.518
A0 = 4000.0
ν0 = 10^4 / 4.48
Γ0 = 8.7

ε1 = dielectric_real.(νs, A0, ν0, Γ0) .+ n_bg^2
ε2 = dielectric_imag.(νs, A0, ν0, Γ0)
n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)

t_cav = 11.68

air = Layer(λs, ones(length(λs)), zeros(length(λs)), t_cav)
au = Layer(n_au, 0.01)
medium = Layer(λs, n, k, t_cav)

layers = [air, au, medium, au, air]
# layers = [air, medium, air]

Tp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tp_, Ts_, Rp_, Rs_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tp, Tp_)
end
fig = Figure(size = (900, 700))
DataInspector()
ax1 = Axis(fig[1, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tp, label = "3 periods")

ax2 = Axis(fig[2, 1], ylabel = "Refractive index", xlabel = "Frequency (cm⁻¹)", xticks = LinearTicks(7))
lines!(νs, n, label = "n")
# lines!(νs, k, label = "k")

fig