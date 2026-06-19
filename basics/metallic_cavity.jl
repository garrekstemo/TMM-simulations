using RefractiveIndex
using TransferMatrix
using GLMakie

λ_center = 5.0
λs = range(2.2, 6.1, length = 10000)
νs = 10^4 ./ λs
n_medium = 1.0
t_au = 0.015
air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 8.0)
n_au = RefractiveMaterial("main", "Au", "Rakic-LD")
au = Layer(n_au, t_au)

fig = Figure(size = (900, 700))
DataInspector()

t_cav = 0.5 * λ_center
medium = Layer(λs, ones(length(λs)), zeros(length(λs)), t_cav)
layers = [air, au, medium, au, air]

Tp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tp_, Ts_, Rp_, Rs_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tp, Tp_)
end

λ_min = findfirst(λs .> 4.9)
λ_max = findfirst(λs .> 5.5)
peak = findmax(Tp[λ_min:λ_max])[2] + λ_min - 1
field = efield(λs[peak], layers)

ax1 = Axis(fig[1, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tp, label = "3 periods")
# scatter!(λs[peak], Tp[peak], label = "Peak", color = :black)

ax2 = Axis(fig[2, 1], ylabel = "Photon field", xlabel = "Distance (μm)", xticks = LinearTicks(5))
lines!(field.z, real(field.p[1, :]))
hlines!(0, color = :black, linestyle = :dash)
vlines!(0, color = :black)
vlines!(t_cav, color = :black)

t_cav = 1 * λ_center
medium = Layer(λs, ones(length(λs)), zeros(length(λs)), t_cav)
layers = [air, au, medium, au, air]
Tp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tp_, Ts_, Rp_, Rs_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tp, Tp_)
end

λ_min = findfirst(λs .> 4.9)
λ_max = findfirst(λs .> 5.5)
peak = findmax(Tp[λ_min:λ_max])[2] + λ_min - 1
field = efield(λs[peak], layers)

ax3 = Axis(fig[1, 2], xlabel = "Frequency (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tp, label = "3 periods")

ax4 = Axis(fig[2, 2], ylabel = "Photon field", xlabel = "Distance (μm)", xticks = LinearTicks(5))
lines!(field.z, real(field.p[1, :]))
hlines!(0, color = :black, linestyle = :dash)
vlines!(0, color = :black)
vlines!(t_cav, color = :black)

fig
