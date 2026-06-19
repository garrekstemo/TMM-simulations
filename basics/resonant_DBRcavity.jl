using TransferMatrix
using RefractiveIndex
using GLMakie
include("../src/functions.jl")

λs = range(0.3, 0.8, length = 1000)
νs = 10^4 ./ λs
λ_0 = 0.4
ν_0 = 10^4 / λ_0

n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5 = RefractiveMaterial("main", "Ta2O5", "Rodriguez-de_Marcos")
n_caf2 = RefractiveMaterial("main", "CaF2", "Li")

# Make absorber layer
n_absorber = 1.3
ν01 = [1e7, ν_0, 1000.0]
ε1 = n_absorber^2 .+ dielectric_real.(νs, ν01...)
ε2 = dielectric_imag.(νs, ν01...)
n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)

t_ta2o5 = λ_0 / (4 * n_ta2o5(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_absorber = λ_0 / (2 * n_absorber)  # λ/2 cavity

absorber = Layer(λs, n, k, t_absorber)
ta2o5 = Layer(n_ta2o5, t_ta2o5)
sio2 = Layer(n_sio2, t_sio2)
caf2 = Layer(n_caf2, 0.1)
vacant = Layer(λs, fill(n_absorber, length(λs)), zeros(length(λs)), t_absorber)

unit = [ta2o5, sio2]
n_periods = 4
layers = [caf2, repeat(unit, n_periods)..., absorber, reverse(repeat(unit, n_periods))..., caf2]

Tp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tp_, Ts, Rp, Rs = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tp, Tp_)
end



fig = Figure()
DataInspector()
ax = Axis(fig[1, 1], xlabel = "Wavenumber (cm⁻¹)", ylabel = "Transmission")
lines!(νs, Tp)
# lines!(νs, k)
# scatter!(0.8, Tp_, color = :blue)

fig