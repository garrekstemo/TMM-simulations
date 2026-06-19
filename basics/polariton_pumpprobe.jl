using TransferMatrix
using RefractiveIndex
using GLMakie
include("../src/functions.jl")

function groundstate(X, A₀, ω₀, Γ, n_bg)
    ε1 = dielectric_real.(X, A₀, ω₀, Γ) .+ n_bg^2
    ε2 = dielectric_imag.(X, A₀, ω₀, Γ)
    n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
    k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)
    return n, k
end

function excitedstate(X, As, ωs, Γs, n_bg)
    ε1 = fill(n_bg^2, length(X))
    ε2 = zeros(length(X))
    for i in eachindex(As)
        ε1 .+= dielectric_real.(X, As[i], ωs[i], Γs[i])
        ε2 .+= dielectric_imag.(X, As[i], ωs[i], Γs[i])
    end
    n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
    k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)
    return n, k
end

λ_0 = 5.0
λs = range(4.7, 5.3, length = 200)
νs = 1e4 ./ λs

A01 = 1e4
A01_reduced = 0.9 * A01
A12 = A01 - A01_reduced
# A12 = 0.0
ω₀₁ = 1e4 / λ_0
ω₁₂ = ω₀₁ - 20
Γ₀₁ = 11
Γ₁₂ = 14
n_bg = 1.3

n1 = 1.5
n2 = 2.3
t1 = λ_0 / (4 * n1)
t2 = λ_0 / (4 * n2)
t_cav = λ_0 / (2 * n_bg)
layer1 = Layer(λs, fill(n1, length(λs)), zeros(length(λs)), t1)
layer2 = Layer(λs, fill(n2, length(λs)), zeros(length(λs)), t2)
air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 1.0)
n_ground, k_ground = groundstate(νs, A01, ω₀₁, Γ₀₁, n_bg)
n_excited, k_excited = excitedstate(νs, [A01_reduced, A12], [ω₀₁, ω₁₂], [Γ₀₁, Γ₁₂], n_bg)

ground = Layer(λs, n_ground, k_ground, t_cav)
excited = Layer(λs, n_excited, k_excited, t_cav)
nperiods = 5
unit = [layer1, layer2]

cavity = [air, repeat(unit, nperiods)..., Layer(λs, fill(n_bg, length(λs)), zeros(length(λs)), t_cav), repeat(reverse(unit), nperiods)..., air]
probe = [air, repeat(unit, nperiods)..., ground, repeat(reverse(unit), nperiods)..., air]
pump = [air, repeat(unit, nperiods)..., excited, repeat(reverse(unit), nperiods)..., air]

Tpp = []
Tpp_excited = []
Tpp_cav = []
pumpprobe = []
for λ in λs
    tr_probe = transfer(λ, probe)
    Tpp_, Tss_, Rpp_, Rss_ = tr_probe.Tpp, tr_probe.Tss, tr_probe.Rpp, tr_probe.Rss
    tr_pump = transfer(λ, pump)
    Tpp_ex, Tss_ex, Rpp_ex, Rss_ex = tr_pump.Tpp, tr_pump.Tss, tr_pump.Rpp, tr_pump.Rss
    tr_cavity = transfer(λ, cavity)
    Tpp_c, Tss_c, Rpp_c, Rss_c = tr_cavity.Tpp, tr_cavity.Tss, tr_cavity.Rpp, tr_cavity.Rss
    diff = Tpp_ex .- Tpp_
    push!(Tpp, Tpp_)
    push!(Tpp_excited, Tpp_ex)
    push!(pumpprobe, diff)
    push!(Tpp_cav, Tpp_c)
end


fig = Figure(size = (500, 800))
DataInspector()

ax = Axis(fig[1, 1], xlabel = "Probe frequency  (cm⁻¹)", ylabel = "ΔT × 100")
lines!(νs, pumpprobe * 100)

text!(0.5, 0.2, text="Population of 1st excited state\n $(round(A12 / A01 * 100, digits=1))%", space = :relative)

xlims!(1930, 2060)

ax2 = Axis(fig[2, 1], xlabel = "Probe Frequency  (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tpp_cav ./ 10, linestyle = :dash, label = "Cavity")
lines!(νs, Tpp, label = "Pump off")
lines!(νs, Tpp_excited, label = "Pump on")

axislegend(ax2)
fig

##
# save("../Assets/tmm_polariton_pumpprobe_reversed.pdf", fig, backend = CairoMakie)
# save("../../Dissertation/dissertation/figures/tmm_polariton_pumpprobe.pdf", fig, backend = CairoMakie)