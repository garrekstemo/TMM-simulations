using TransferMatrix
using RefractiveIndex
using GLMakie
using Optim
include("../src/functions.jl")

# Simulate and fit a dielectric mirror using Transfer Matrix Method
λs = range(0.4, 1.0, length = 500)
νs = 10^4 ./ λs
λ0 = 0.63

n_tio2 = RefractiveMaterial("main", "TiO2", "Sarkar")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_caf2 = RefractiveMaterial("main", "CaF2", "Li")

t_tio2 = λ0 / (4 * n_tio2(λ0))
t_sio2 = λ0 / (4 * n_sio2(λ0))

tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)
caf2 = Layer(n_caf2, 0.1)
air = Layer(λs, ones(length(λs)), zeros(length(λs)), 0.5)

unit = [tio2, sio2]
n_periods = 3
layers = [caf2, repeat(unit, n_periods)..., air]

Tp = []
for λ in λs
    tr_layers = transfer(λ, layers)
    Tp_, Ts, Rp, Rs = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tp, Tp_)
end

Tdata = Tp .+ 0.003 .* randn(length(Tp))


# Fit to fake data

function errorf(λ, p)
    t_tio2, t_sio2 = p
    tio2 = Layer(n_tio2, t_tio2)
    sio2 = Layer(n_sio2, t_sio2)
    unit = [tio2, sio2]
    layers = [caf2, repeat(unit, n_periods)..., air]

    tr_layers = transfer(λ, layers)
    Tp, Ts, Rp, Rs = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    return Tp
end


p0 = [0.07, 0.1]
guess = [errorf(λ, p0) for λ in λs]

result = optimize(b -> squared_errors(b, errorf, λs, Tdata), p0)
params = Optim.minimizer(result)
fit = [errorf(λ, params) for λ in λs]


##
fig = Figure()
DataInspector()

ax = Axis(fig[1, 1], xlabel = "Wavenumber", ylabel = "Transmittance", title = "Fitting To Au Transfer Matrix")

lines!(λs, Tdata, label = "fake data")
lines!(λs, guess, label = "guess")
# lines!(λs, fit, label = "fit", color = :orangered)
text!(0.5, 0.8, text = "t(TiO2) = $(round(params[1], digits=3)) μm", space = :relative)
text!(0.5, 0.70, text = "t(SiO2) = $(round(params[2], digits=3)) μm", space = :relative)
axislegend(ax)

fig