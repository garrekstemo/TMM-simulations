using TransferMatrix
using RefractiveIndex
using GLMakie

gauss(x, A, μ, σ) = A * exp(-((x - μ)^2) / (2 * σ^2))

n_sio2 = RefractiveMaterial("main", "SiO2", "Malitson")
n_caf2 = RefractiveMaterial("main", "CaF2", "Malitson")
n_au = RefractiveMaterial("main", "Au", "Rakic-LD")
n_tio2 = RefractiveMaterial("main", "TiO2", "Kischkat")
n_ge = RefractiveMaterial("main", "Ge", "Amotchkina")

λs = range(3.5, 7.5, length = 2000)
λ_center = 4.8
t_center = 30.0
t_tio2 = λ_center / (4 * n_tio2(λ_center))
t_ge = λ_center / (4 * n_ge(λ_center))


sio2 = Layer(n_sio2, t_center)
tio2 = Layer(n_tio2, t_tio2)
ge = Layer(n_ge, t_ge)
air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), t_center)
au = Layer(n_au, 0.014)
caf2 = Layer(n_caf2, 0.5)

periods = 3
unit = [tio2, ge]

# layers = [caf2, au, quartz, au, caf2]
layers = [caf2, repeat(unit, periods)..., air, reverse(repeat(unit, periods))..., caf2]


Tp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tp_, Ts_, Rp_, Rs_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tp, Tp_)
end

fig = Figure()
DataInspector()
ax = Axis(fig[1, 1], xlabel = "Wavelength (μm)", ylabel = "Transmittance")
lines!(λs, Tp)
lines!(λs, gauss.(λs, 0.8, 4.8, 0.2))

fig