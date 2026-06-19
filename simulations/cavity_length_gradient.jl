using TransferMatrix
using GLMakie
include("../src/functions.jl")

f(x) = x^2
Δx = f.(range(0.0, 0.6, length = 100))

# Units in μm
λ_center = 5.0
ν_center = 10^4 / λ_center
λs = range(4.8, 5.2, length = 500)
νs = 10^4 ./ λs
n_tio2 = 2.13
n_sio2 = 1.46
p0 = [5000.0, ν_center, 5]
n_bg = 1.5

ε1 = dielectric_real(νs, p0) .+ n_bg^2
ε2 = dielectric_imag(νs, p0)
n_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
k_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)

t_tio2 = λ_center / (4 * n_tio2[1])
t_sio2 = λ_center / (4 * n_sio2[1])

# Change cavity length (λ/2, λ, 2λ)
t_cav = 1 * λ_center  / (2 * n_bg)
thicknesses = t_cav .+ Δx
# thicknesses = t_cav .+ range(-1, 1, length = 100)

air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 0.5)
tio2 = Layer(λs, fill(n_tio2, length(λs)), zeros(length(λs)), t_tio2)
sio2 = Layer(λs, fill(n_sio2, length(λs)), zeros(length(λs)), t_sio2)
medium_abs = Layer(λs, n_medium, k_medium, t_cav)
medium_empty = Layer(λs, fill(n_bg, length(λs)), zeros(length(λs)), t_cav)

nperiods = 6
unit = [tio2, sio2]

layers_empty = [air, repeat(unit, nperiods)..., medium_empty, repeat(reverse(unit), nperiods)..., air]
layers_abs = [air, repeat(unit, nperiods)..., medium_abs, repeat(reverse(unit), nperiods)..., air]

res = sweep_thickness(λs, thicknesses, layers_abs, 8)
propertynames(res)


fig = Figure()
DataInspector()
ax = Axis(fig[1, 1], title="Cavity mode", xlabel = "thickness (μm)", ylabel = "Wavenumber (cm⁻¹)")
heatmap!(thicknesses, νs, res.Tpp, colormap = :deep)

fig
