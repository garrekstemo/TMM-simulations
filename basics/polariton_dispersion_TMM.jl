using TransferMatrix
using LsqFit
using Peaks
using GLMakie
include("../src/functions.jl")

function model(X, p)
    E_0, E_v, n, Ω = p
    lp = polariton_branches(X, E_0, E_v, n, Ω, -1)
    up = polariton_branches(X, E_0, E_v, n, Ω, 1)
    vcat(lp, up)
end

λ_center = 5.0
λs = range(4.8, 5.2, length = 300)
θs = range(-30, 30, length = 300)  # degrees
νs = 10^4 ./ λs
n1 = 2.1
n2 = 1.6
n_bg = 1.4  # Background refractive index

# Layer thicknesses
t1 = λ_center / (4 * n1[1])
t2 = λ_center / (4 * n2[1])
t_cav = 1 * λ_center  / n_bg + 0.08
A_0 = 3000.0
ω_0 = 10^4 / λ_center
Γ_0 = 5.0
p0 = [A_0, ω_0, Γ_0]
ε1 = dielectric_real(νs, p0) .+ n_bg^2
ε2 = dielectric_imag(νs, p0)
n_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
k_medium = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)

air = Layer(λs, ones(length(λs)), zeros(length(λs)), 0.5)
l1 = Layer(λs, fill(n1, length(λs)), zeros(length(λs)), t1)
l2 = Layer(λs, fill(n2, length(λs)), zeros(length(λs)), t2)
lorentzian = Layer(λs, n_medium, k_medium, t_cav)
nperiods = 6
unit = [l1, l2]
layers = [air, repeat(unit, nperiods)..., lorentzian, repeat(reverse(unit), nperiods)..., air]

res = angle_resolved(λs, deg2rad.(θs), layers)

##
fig = Figure(size = (500, 600), )#backgroundcolor = :transparent)
DataInspector()
# ax1 = Axis(fig[1, 1], xlabel = "Frequency  (cm⁻¹)", ylabel = "Transmittance", backgroundcolor = :transparent)

LP = Float64[]
UP = Float64[]
θ_plot = Float64[]
offset = 0.7
interval = round(Int, length(θs) / 6)
count = 1
for i in 1:size(res.Tpp, 1)
    if mod(i, interval) == 0 && θs[i] < 23
        peaks, vals = findmaxima(res.Tpp[i, :])
        up_i, lp_i = 10^4 ./ (λs[peaks])
        push!(LP, lp_i)
        push!(UP, up_i)
        push!(θ_plot, θs[i])
        # lines!(10^4 ./ (λs), res.Tpp[i, :] .+ count * offset, color = :indigo, label = "θ = $(θs[i])°")
        # text!(1920, count * offset + 0.05, text="θ ≈ $(round(Int, θs[i]))°", 8)
        count += 1
    end
end

p0 = [1950, 1990, 1.0, 100.0]
fit = curve_fit(model, deg2rad.(θ_plot), vcat(LP, UP), p0)
pars = fit.param
cavity = cavity_mode_energy(deg2rad.(θs), pars[1], pars[3])
lp = polariton_branches(deg2rad.(θs), pars..., -1)
up = polariton_branches(deg2rad.(θs), pars..., 1)

ax2 = Axis(fig[1, 1], xlabel = L"k_∥")

# heatmap!(θs, νs, res.Tpp, colormap = :deep)
# heatmap!(θs, νs, res.Tpp, colormap = :davos)
# heatmap!(θs, νs, res.Tpp, colormap = :matter)
heatmap!(θs, νs, res.Tpp, colormap = :tempo)
vlines!(0, color = :black)
hlines!(10^4 / λ_center, color = :firebrick3, linestyle = :dash, linewidth = 3)
lines!(θs, cavity, color = :deepskyblue3, linestyle = :dash, linewidth = 3)


# text!(ax2, -0.5, 2050, text = "Energy", rotation = π/2, color = :black, fontsize = 25)
# text!(ax2, 22, 2015, text = "Photon", rotation = deg2rad(75), color = :deepskyblue3, fontsize = 25)
# text!(ax2, 16, 2000, text = "Molecule", color = :firebrick3, fontsize = 25)
# text!(ax2, 7, 2050, text = "Upper\npolariton", color = :black, fontsize = 25)
# text!(ax2, 15, 1975, text = "Lower\npolariton", color = :black, fontsize = 25)

ylims!(ax2, 1965, 2070)
resize_to_layout!(fig)

hidedecorations!(ax2)
# hidexdecorations!(ax2, label = false)
# hidespines!(ax2, :t, :r, :l)
hidespines!(ax2)
fig

##
save("../../Graphics/Assets/polariton_dispersion_no_labels.pdf", fig, backend = CairoMakie)
