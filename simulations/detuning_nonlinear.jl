using TransferMatrix
using RefractiveIndex
using GLMakie
using Optimization
using OptimizationOptimJL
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

λ_0 = 4.85
λs = range(4.65, 5.05, length = 200)
νs = 1e4 ./ λs

A01 = 3e4
A01_reduced = 0.98 * A01
A12 = A01 - A01_reduced
# A12 = 0.0
ω₀₁ = 1e4 / λ_0
ω₁₂ = ω₀₁ - 20
Γ₀₁ = 40
Γ₁₂ = 50
n_bg = 1.3

n1 = 1.5
n2 = 2.3
t1 = λ_0 / (4 * n1)
t2 = λ_0 / (4 * n2)
t_cav_base = λ_0 / (2 * n_bg)

# Detuning values to loop over
detunings = [0.03, 0.0, -0.03]

# Storage for results from each detuning
results = Dict()

for δ in detunings
    t_cav = t_cav_base + δ

    layer1 = Layer(λs, fill(n1, length(λs)), zeros(length(λs)), t1)
    layer2 = Layer(λs, fill(n2, length(λs)), zeros(length(λs)), t2)
    air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 1.0)
    n_ground, k_ground = groundstate(νs, A01, ω₀₁, Γ₀₁, n_bg)
    n_excited, k_excited = excitedstate(νs, [A01_reduced, A12], [ω₀₁, ω₁₂], [Γ₀₁, Γ₁₂], n_bg)

    ground = Layer(λs, n_ground, k_ground, t_cav)
    excited = Layer(λs, n_excited, k_excited, t_cav)
    nperiods = 6
    unit = [layer1, layer2]

    cavity = [air, repeat(unit, nperiods)..., Layer(λs, fill(n_bg, length(λs)), zeros(length(λs)), t_cav), repeat(reverse(unit), nperiods)..., air]
    probe = [air, repeat(unit, nperiods)..., ground, repeat(reverse(unit), nperiods)..., air]
    pump = [air, repeat(unit, nperiods)..., excited, repeat(reverse(unit), nperiods)..., air]

    Tpp = []
    Tpp_excited = []
    Tpp_cav = []
    pumpprobe = []
    Tpp_nocav = []
    Tpp_nocav_excited = []
    pumpprobe_nocav = []

    # Create non-cavity structures (just the active layer between air)
    nocav_probe = [air, ground, air]
    nocav_pump = [air, excited, air]

    for λ in λs
        tr_probe = transfer(λ, probe)
        Tpp_, Tss_, Rpp_, Rss_ = tr_probe.Tpp, tr_probe.Tss, tr_probe.Rpp, tr_probe.Rss
        tr_pump = transfer(λ, pump)
        Tpp_ex, Tss_ex, Rpp_ex, Rss_ex = tr_pump.Tpp, tr_pump.Tss, tr_pump.Rpp, tr_pump.Rss
        tr_cavity = transfer(λ, cavity)
        Tpp_c, Tss_c, Rpp_c, Rss_c = tr_cavity.Tpp, tr_cavity.Tss, tr_cavity.Rpp, tr_cavity.Rss

        # Calculate non-cavity transmission
        tr_nocav_probe = transfer(λ, nocav_probe)
        Tpp_nc, Tss_nc, Rpp_nc, Rss_nc = tr_nocav_probe.Tpp, tr_nocav_probe.Tss, tr_nocav_probe.Rpp, tr_nocav_probe.Rss
        tr_nocav_pump = transfer(λ, nocav_pump)
        Tpp_nc_ex, Tss_nc_ex, Rpp_nc_ex, Rss_nc_ex = tr_nocav_pump.Tpp, tr_nocav_pump.Tss, tr_nocav_pump.Rpp, tr_nocav_pump.Rss

        diff = Tpp_ex .- Tpp_
        diff_nc = Tpp_nc_ex .- Tpp_nc

        push!(Tpp, Tpp_)
        push!(Tpp_excited, Tpp_ex)
        push!(pumpprobe, diff)
        push!(Tpp_cav, Tpp_c)
        push!(Tpp_nocav, Tpp_nc)
        push!(Tpp_nocav_excited, Tpp_nc_ex)
        push!(pumpprobe_nocav, diff_nc)
    end

    # Store results
    results[δ] = (
        Tpp = Tpp,
        Tpp_excited = Tpp_excited,
        Tpp_cav = Tpp_cav,
        pumpprobe = pumpprobe,
        pumpprobe_nocav = pumpprobe_nocav
    )
end



fig = Figure(size = (1400, 900), fontsize = 22)
DataInspector()

ax_top = [Axis(fig[1, i], xlabel = "Probe frequency (cm⁻¹)", ylabel = "−ΔT (normalized)", title = "δ = $(δ) μm") for (i, δ) in enumerate(detunings)]

# Add parameter text box at the top
param_text = "A₀₁ = $(A01/1e3) × 10³ cm⁻²  |  ω₀₁ = $(round(ω₀₁, digits=1)) cm⁻¹  |  ω₁₂ = $(round(ω₁₂, digits=1)) cm⁻¹  |  Γ₀₁ = $(Γ₀₁) cm⁻¹  |  Γ₁₂ = $(Γ₁₂) cm⁻¹
n_bg = $(n_bg)  |  n₁/n₂ = $(n1)/$(n2)  |  Periods = $(nperiods)  |  Excited state pop. = $(round(A12 / A01 * 100, digits=1))%"

# Label(fig[0, :], param_text, fontsize = 16)

for (i, δ) in enumerate(detunings)
    res = results[δ]

    # Top row: pump-probe signal
    pumpprobe_norm = -res.pumpprobe ./ maximum(abs.(-res.Tpp))
    lines!(ax_top[i], νs, pumpprobe_norm, label = "Polariton")

    if i == 1
        axislegend(ax_top[i], position = :rt)
    end

    # Bottom row: transmittance
    ax2 = Axis(fig[2, i],
        xlabel = "Probe Frequency (cm⁻¹)",
        ylabel = "Intensity"
    )

    lines!(ax2, νs, res.Tpp_cav ./ 10, color = :black, label = "Cavity")
    lines!(ax2, νs, res.Tpp, label = "Pump off")
    # lines!(ax2, νs, res.Tpp_excited, label = "Pump on")

    # if i == 1
    #     axislegend(ax2)
    # end
end
linkyaxes!(ax_top...)

fig
##
save("figures/TMM_detuning_nonlinear.png", fig)