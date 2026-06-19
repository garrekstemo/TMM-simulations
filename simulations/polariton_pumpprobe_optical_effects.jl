using TransferMatrix
using RefractiveIndex
using GLMakie
include("../src/functions.jl")


function groundstate(X, A₀, ω₀, Γ, n_bg)
    ε1 = dielectric_real(X, [A₀, ω₀, Γ]) .+ n_bg^2
    ε2 = dielectric_imag(X, [A₀, ω₀, Γ])
    n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
    k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)
    return n, k
end

function excitedstate(X, As, ωs, Γs, n_bg)
    ε1 = fill(n_bg^2, length(X))
    ε2 = zeros(length(X))
    for i in eachindex(As)
        ε1 .+= dielectric_real(X, [As[i], ωs[i], Γs[i]])
        ε2 .+= dielectric_imag(X, [As[i], ωs[i], Γs[i]])
    end
    n = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) + ε1) / 2)
    k = @. sqrt((sqrt(abs2(ε1) + abs2(ε2)) - ε1) / 2)
    return n, k
end

λ_0 = 5.0
λs = range(4.8, 5.2, length = 100)
νs = 1e4 ./ λs

A01 = 9000.0
A01_reduced = 0.99 * A01
A12 = A01 - A01_reduced
ω₀₁ = 1e4 / λ_0
ω₁₂ = 1990
Γ₀₁ = 15
Γ₁₂ = 18
n_bg = 1.3
n_caf2 = RefractiveMaterial("main", "CaF2", "Li")
n_zns = RefractiveMaterial("main", "ZnS", "Amotchkina")[1]
n_ge = RefractiveMaterial("main", "Ge", "Amotchkina")

zns_n = [dispersion(n_zns, λ) for λ in λs]
zns_k = zeros(length(λs))
ge_n = [dispersion(n_ge, λ) for λ in λs]
ge_k = [extinction(n_ge, λ) for λ in λs]

t_zns = λ_0 / (4 * n_zns(λ_0))
t_ge = λ_0 / (4 * n_ge(λ_0))
t_cav = 3 * λ_0 / n_bg

n_ground, k_ground = groundstate(νs, A01, ω₀₁, Γ₀₁, n_bg)
n_excited, k_excited = excitedstate(νs, [A01_reduced, A12], [ω₀₁, ω₁₂], [Γ₀₁, Γ₁₂], n_bg)

dbr_change = 1 - 0.00001
middle_change = 1 - 0.00005
# zns = Layer(n_zns, t_zns)
# ge = Layer(n_ge, t_ge)
zns = Layer(λs, zns_n, zns_k, t_zns)
ge = Layer(λs, ge_n, ge_k, t_ge)
zns_heat = Layer(λs, zns_n .* dbr_change, zns_k, t_zns)
ge_heat = Layer(λs, ge_n .* dbr_change, ge_k, t_ge)
caf2 = Layer(n_caf2, 0.1)
ground = Layer(λs, n_ground, k_ground, t_cav)
excited = Layer(λs, n_excited .* middle_change, k_excited .* middle_change, t_cav)
nperiods = 4
unit = [zns, ge]
unit_heat = [zns_heat, ge_heat]

cavity = [caf2, repeat(unit, nperiods)..., Layer(λs, fill(n_bg, length(λs)), zeros(length(λs)), t_cav), repeat(reverse(unit), nperiods)..., caf2]
probe = [caf2, repeat(unit, nperiods)..., ground, repeat(reverse(unit), nperiods)..., caf2]
pump = [caf2, repeat(unit_heat, nperiods)..., excited, repeat(reverse(unit_heat), nperiods)..., caf2]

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
    diff = Tpp_ .- Tpp_ex
    push!(Tpp, Tpp_)
    push!(Tpp_excited, Tpp_ex)
    push!(pumpprobe, diff)
    push!(Tpp_cav, Tpp_c)
end


fig = Figure(size = (500, 800))
DataInspector()
ax = Axis(fig[1, 1], xlabel = "Probe frequency  (cm⁻¹)", ylabel = "ΔT = (off − on)")
lines!(νs, pumpprobe, label = "Cavity")
# lines!(νs, pumpprobe ./ Tpp, label = "Cavity")

ax2 = Axis(fig[2, 1], xlabel = "Probe Frequency  (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tpp_cav ./ 10, linestyle = :dash, label = "Cavity")
lines!(νs, Tpp, label = "Pump off")
lines!(νs, Tpp_excited, label = "Pump on")
axislegend(ax2)

fig