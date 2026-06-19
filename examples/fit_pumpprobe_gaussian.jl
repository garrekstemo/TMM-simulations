using TransferMatrix
using RefractiveIndex
using GLMakie
using Optim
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

# Setup parameters (example from polariton_pumpprobe.jl)
λ_0 = 5.0
λs = range(4.7, 5.3, length = 200)
νs = 1e4 ./ λs

A01 = 1e4
A01_reduced = 0.9 * A01
A12 = A01 - A01_reduced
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

probe = [air, repeat(unit, nperiods)..., ground, repeat(reverse(unit), nperiods)..., air]
pump = [air, repeat(unit, nperiods)..., excited, repeat(reverse(unit), nperiods)..., air]

# Calculate pump-probe signal
Tpp = []
Tpp_excited = []
pumpprobe = []
for λ in λs
    tr_probe = transfer(λ, probe)
    Tpp_, Tss_, Rpp_, Rss_ = tr_probe.Tpp, tr_probe.Tss, tr_probe.Rpp, tr_probe.Rss
    tr_pump = transfer(λ, pump)
    Tpp_ex, Tss_ex, Rpp_ex, Rss_ex = tr_pump.Tpp, tr_pump.Tss, tr_pump.Rpp, tr_pump.Rss
    diff = Tpp_ex .- Tpp_
    push!(Tpp, Tpp_)
    push!(Tpp_excited, Tpp_ex)
    push!(pumpprobe, diff)
end

## Fit Gaussian to feature around 2040 cm⁻¹

# Define fitting region
center_freq = 2040.0  # cm⁻¹
window = 30.0  # ±30 cm⁻¹ around center

# Get initial guess and fitting data
p0, ν_fit, pp_fit, objective = fit_gaussian_region(νs, pumpprobe, center_freq, window)

# Perform optimization using Optim.jl
result = optimize(objective, p0, BFGS())
p_opt = Optim.minimizer(result)

# Extract fitted parameters
A_fit, μ_fit, σ_fit, y₀_fit = p_opt

# Generate fitted curve
ν_smooth = range(center_freq - window, center_freq + window, length=100)
pp_gaussian = gaussian.(ν_smooth, Ref(p_opt))

# Print results
println("=" ^ 60)
println("Gaussian Fit Results for Feature at 2040 cm⁻¹")
println("=" ^ 60)
println("Amplitude (A):     ", round(A_fit, sigdigits=4))
println("Center (μ):        ", round(μ_fit, sigdigits=6), " cm⁻¹")
println("Width (σ):         ", round(σ_fit, sigdigits=4), " cm⁻¹")
println("FWHM:              ", round(2.355 * σ_fit, sigdigits=4), " cm⁻¹")
println("Offset (y₀):       ", round(y₀_fit, sigdigits=4))
println("Fit converged:     ", Optim.converged(result))
println("Final error:       ", round(Optim.minimum(result), sigdigits=4))
println("=" ^ 60)

## Plotting

fig = Figure(size = (800, 600))

# Main plot with fit
ax = Axis(fig[1, 1],
    xlabel = "Probe frequency (cm⁻¹)",
    ylabel = "ΔT × 100",
    title = "Pump-Probe Signal with Gaussian Fit"
)

# Plot full pump-probe spectrum
lines!(ax, νs, pumpprobe .* 100, label = "Pump-probe data", linewidth=2)

# Plot fitted region data points
scatter!(ax, ν_fit, pp_fit .* 100,
    color = :red,
    markersize = 8,
    label = "Fit region"
)

# Plot Gaussian fit
lines!(ax, ν_smooth, pp_gaussian .* 100,
    color = :green,
    linewidth = 2.5,
    linestyle = :dash,
    label = "Gaussian fit"
)

# Add text box with fit parameters
text_str = string(
    "Center: ", round(μ_fit, digits=1), " cm⁻¹\n",
    "FWHM: ", round(2.355 * σ_fit, digits=1), " cm⁻¹\n",
    "Amplitude: ", round(A_fit, sigdigits=3)
)
text!(ax, 0.05, 0.95,
    text = text_str,
    align = (:left, :top),
    space = :relative,
    fontsize = 12
)

axislegend(ax, position = :rb)
xlims!(ax, 1930, 2060)

fig
