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

excited_state_fraction = 0.98  # Fraction of A01 remaining in excited state
ω₀₁ = 1e4 / λ_0
ω₁₂ = ω₀₁ - 20
Γ₀₁_base = 40
Γ₁₂_base = 50
n_bg = 1.3

n1 = 1.5
n2 = 2.3
t1 = λ_0 / (4 * n1)
t2 = λ_0 / (4 * n2)
t_cav = λ_0 / (2 * n_bg)

# Different A01 values to loop over (molecular concentrations)
A01_values = [0.8, 2, 4] * 1e4  # in cm⁻²

# Broadening increases with concentration
Γ₀₁_values = [Γ₀₁_base, 45, 50]  # cm⁻¹, increases with concentration
Γ₁₂_values = [Γ₁₂_base, 55, 60]  # cm⁻¹, increases with concentration
# Γ₀₁_values = fill(Γ₀₁_base, 3)  # no broadening
# Γ₁₂_values = fill(Γ₁₂_base, 3)  # no broadening

# Storage for results from each concentration
results = Dict()

for (idx, A01) in enumerate(A01_values)
    A01_reduced = excited_state_fraction * A01
    A12 = A01 - A01_reduced
    Γ₀₁ = Γ₀₁_values[idx]
    Γ₁₂ = Γ₁₂_values[idx]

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
    results[A01] = (
        Tpp = Tpp,
        Tpp_excited = Tpp_excited,
        Tpp_cav = Tpp_cav,
        pumpprobe = pumpprobe,
        pumpprobe_nocav = pumpprobe_nocav,
        Γ₀₁ = Γ₀₁,
        Γ₁₂ = Γ₁₂
    )
end



fig = Figure(size = (1400, 900), fontsize = 22)
DataInspector()

ax_top = [Axis(fig[1, i], xlabel = "Probe frequency (cm⁻¹)", ylabel = "−ΔT (normalized)", title = "A₀₁ = $(A/1e3) × 10³ cm⁻²") for (i, A) in enumerate(A01_values)]

# Add parameter text box at the top
param_text = """λ₀ = $(λ_0) μm  |  ω₀₁ = $(round(ω₀₁, digits=1)) cm⁻¹  |  ω₁₂ = $(round(ω₁₂, digits=1)) cm⁻¹  |  Γ₀₁ = $(Γ₀₁_values[1])-$(Γ₀₁_values[end]) cm⁻¹  |  Γ₁₂ = $(Γ₁₂_values[1])-$(Γ₁₂_values[end]) cm⁻¹
n_bg = $(n_bg)  |  n₁/n₂ = $(n1)/$(n2)  |  Periods = $(nperiods)  |  Excited state pop. = $(round((1 - excited_state_fraction) * 100, digits=1))%"""

Label(fig[0, :], param_text, fontsize = 16, tellwidth = false)

for (i, A01) in enumerate(A01_values)
    res = results[A01]

    # Top row: pump-probe signal
    pumpprobe_norm = -res.pumpprobe ./ maximum(abs.(-res.Tpp))
    lines!(ax_top[i], νs, pumpprobe_norm, label = "Polariton")

    # Bottom row: transmittance
    ax2 = Axis(fig[2, i],
        xlabel = "Probe Frequency (cm⁻¹)",
        ylabel = "Intensity"
    )

    # Find polariton peaks in unpumped spectrum
    # Look for local maxima in the transmission spectrum
    Tpp_vec = collect(res.Tpp)

    # Find all local maxima
    peak_indices = Int[]
    for j in 2:(length(Tpp_vec)-1)
        if Tpp_vec[j] > Tpp_vec[j-1] && Tpp_vec[j] > Tpp_vec[j+1]
            push!(peak_indices, j)
        end
    end

    # Sort peaks by intensity and take the two strongest
    peak_intensities = [Tpp_vec[idx] for idx in peak_indices]
    sorted_indices = sortperm(peak_intensities, rev=true)

    if length(peak_indices) >= 2
        # Get the two strongest peaks
        top_two_indices = peak_indices[sorted_indices[1:2]]
        # Sort by frequency (lower to upper)
        sort!(top_two_indices)

        lower_polariton_freq = νs[top_two_indices[1]]
        upper_polariton_freq = νs[top_two_indices[2]]
        rabi_splitting = abs(upper_polariton_freq - lower_polariton_freq)
    else
        rabi_splitting = NaN
    end

    # Add Lorentzian absorption (0→1 transition) scaled to fit
    lorentzian_01 = dielectric_imag.(νs, A01, ω₀₁, res.Γ₀₁)
    lorentzian_scaled = lorentzian_01 ./ maximum(lorentzian_01) .* 0.1  # Scale for visibility

    lines!(ax2, νs, lorentzian_scaled, color = :gray, linewidth = 2, linestyle = :dot, label = "0→1 Lorentzian")
    # lines!(ax2, νs, res.Tpp_cav ./ 10, linestyle = :dash, label = "Cavity")
    lines!(ax2, νs, res.Tpp, label = "Pump off")
    lines!(ax2, νs, res.Tpp_excited, label = "Pump on")

    # Display Rabi splitting and broadening on the plot
    if !isnan(rabi_splitting)
        text!(ax2, 0.98, 0.95,
            text = string("ΩR = ", round(rabi_splitting, digits=1), " cm⁻¹\nΓ₀₁ = ", round(res.Γ₀₁, digits=1), " cm⁻¹"),
            align = (:right, :top),
            space = :relative,
            fontsize = 18
        )
    else
        text!(ax2, 0.98, 0.95,
            text = string("Γ₀₁ = ", round(res.Γ₀₁, digits=1), " cm⁻¹"),
            align = (:right, :top),
            space = :relative,
            fontsize = 18
        )
    end

    # if i == 1
    #     axislegend(ax2)
    # end
end
linkyaxes!(ax_top...)

fig
##
save("figures/TMM_splitting_nonlinear_with_broadening.png", fig)