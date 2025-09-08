using TransferMatrix
using GLMakie

function dielectric_real(ν, p)
    A, ν₀, Γ = p
    return @. A * (ν₀^2 - ν^2) / ((ν^2 - ν₀^2)^2 + Γ^2 * ν^2)
end
function dielectric_imag(ν, p)
    A, ν₀, Γ = p
    return @. A * Γ * ν / ((ν^2 - ν₀^2)^2 + Γ^2 * ν^2)
end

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

air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 0.5)
tio2 = Layer(λs, fill(n_tio2, length(λs)), zeros(length(λs)), t_tio2)
sio2 = Layer(λs, fill(n_sio2, length(λs)), zeros(length(λs)), t_sio2)
medium_abs = Layer(λs, n_medium, k_medium, t_cav)
medium_empty = Layer(λs, fill(n_bg, length(λs)), zeros(length(λs)), t_cav)

nperiods = 6
unit = [tio2, sio2]

layers_empty = [air, repeat(unit, nperiods)..., medium_empty, repeat(reverse(unit), nperiods)..., air]
layers_abs = [air, repeat(unit, nperiods)..., medium_abs, repeat(reverse(unit), nperiods)..., air]

Tp_empty = []
Tp_abs = []
for λ in λs
    Tp_, Ts_, Rp_, Rs_ = calculate_tr(λ, layers_empty)
    push!(Tp_empty, Tp_)

    Tp_, Ts_, Rp_, Rs_ = calculate_tr(λ, layers_abs)
    push!(Tp_abs, Tp_)
end

field = electric_field(λ_center, layers_empty, 0.0)


# Make the figure
fig = Figure(size = (600, 1200))
DataInspector()

ax1 = Axis(fig[1, 1], title="Cavity mode", xlabel = "Wavenumber  (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tp_empty, label = "Cavity")


ax2 = Axis(fig[2, 1], xlabel ="Length (μm)", ylabel = "Electric field")
lines!(field.z, real(field.p[1, :]))

# Make cavity boundary
length_mirror = (t_sio2 + t_tio2) * nperiods
cavity_boundary = length_mirror + t_cav
vlines!(length_mirror, color = :black, linestyle = :dash)
vlines!(cavity_boundary, color = :black, linestyle = :dash)


ax3 = Axis(fig[3, 1], title="Coupled oscillators", xlabel = "Wavenumber  (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, 4π .* k_medium .* νs ./ 3e4, color = :firebrick3, linestyle = :dash, label = "Absorption")
lines!(νs, Tp_abs, label = "Cavity + absorber")

axislegend(ax3)
fig
