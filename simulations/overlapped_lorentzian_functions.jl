using GLMakie
using Optimization
using OptimizationOptimJL
include("../src/functions.jl")

function lorentzian(x, A, x0, γ)
    return A * (0.5 * γ)^2 ./ ((x .- x0).^2 .+ (0.5 * γ)^2)
end

xs = 2000:0.1:2100
A1 = 1.0
x1 = 2052.0
γ1 = 25.1

A2 = 0.94
x2 = 2052.0
γ2 = 25.9

l1 = lorentzian.(xs, A1, x1, γ1)
l2 = lorentzian.(xs, A2, x2, γ2)
diff = (l1 .- l2) .* 100

μ = 2053.0  # cm⁻¹
σ = 50.0

# Fit Gaussian
p0, x_fit, diff_fit, objective_func = fit_gaussian_region(xs, diff, μ, σ)
optf = OptimizationFunction((u, p) -> objective_func(u), Optimization.AutoForwardDiff())
prob = OptimizationProblem(optf, p0)
result = solve(prob, BFGS())
p_opt = result.u
A_fit, μ_fit, σ_fit = p_opt

# Generate fitted curve
x_smooth = range(μ - σ, μ + σ, length=100)
diff_gaussian = gaussian.(x_smooth, Ref(p_opt))

# Fit Gaussian second derivative
p0_d2, x_fit_d2, diff_fit_d2, objective_func_d2 = fit_gaussian_second_derivative_region(xs, diff, μ, σ)

optf_d2 = OptimizationFunction((u, p) -> objective_func_d2(u), Optimization.AutoForwardDiff())
prob_d2 = OptimizationProblem(optf_d2, p0_d2)
result_d2 = solve(prob_d2, BFGS())
p_opt_d2 = result_d2.u

# Extract fitted parameters for second derivative
A_fit_d2, μ_fit_d2, σ_fit_d2 = p_opt_d2

# Generate second derivative fitted curve
diff_gaussian_d2 = gaussian_second_derivative.(x_smooth, Ref(p_opt_d2))

# Print results
println("=" ^ 60)
println("Gaussian Fit Results")
println("=" ^ 60)
println("Amplitude (A):     ", round(A_fit, sigdigits=4))
println("Center (μ):        ", round(μ_fit, sigdigits=6), " cm⁻¹")
println("Width (σ):         ", round(σ_fit, sigdigits=4), " cm⁻¹")
println("FWHM:              ", round(2.355 * σ_fit, sigdigits=4), " cm⁻¹")
println("Fit error (SSE):   ", round(result.objective, sigdigits=4))
println("RMSE:              ", round(sqrt(result.objective / length(x_fit)), sigdigits=4))
println("Converged:         ", SciMLBase.successful_retcode(result))
println()
println("Gaussian Second Derivative Fit Results")
println("=" ^ 60)
println("Amplitude (A):     ", round(A_fit_d2, sigdigits=4))
println("Center (μ):        ", round(μ_fit_d2, sigdigits=6), " cm⁻¹")
println("Width (σ):         ", round(σ_fit_d2, sigdigits=4), " cm⁻¹")
println("FWHM:              ", round(2.355 * σ_fit_d2, sigdigits=4), " cm⁻¹")
println("Fit error (SSE):   ", round(result_d2.objective, sigdigits=4))
println("RMSE:              ", round(sqrt(result_d2.objective / length(x_fit_d2)), sigdigits=4))
println("Converged:         ", SciMLBase.successful_retcode(result_d2))
println("=" ^ 60)

# Calculate residuals for both fits
fit_values = gaussian.(x_fit, Ref(p_opt))
residuals = diff_fit .- fit_values

fit_values_d2 = gaussian_second_derivative.(x_fit_d2, Ref(p_opt_d2))
residuals_d2 = diff_fit_d2 .- fit_values_d2

fig = Figure(size = (600, 1200))
ax = Axis(fig[1, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Amplitude")

lines!(ax, xs, l1, label = "Lorentzian 1")
lines!(ax, xs, l2, label = "Lorentzian 2")
axislegend(ax)

ax2 = Axis(fig[2, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Difference × 100")
lines!(ax2, xs, diff, label = "Data", linewidth = 2)

# Plot Gaussian fit
lines!(ax2, x_smooth, diff_gaussian,
    color = :green,
    linewidth = 2.5,
    linestyle = :dash,
    label = "Gaussian fit"
)

# Plot Gaussian second derivative fit
lines!(ax2, x_smooth, diff_gaussian_d2, color = :purple, linewidth = 2.5, linestyle = :dashdot, label = "Gaussian 2nd deriv fit")
lines!(ax2, x_smooth, gaussian_second_derivative.(x_smooth, Ref([-1e3, 2053, 20])), color = :orange, linewidth = 2.5, linestyle = :dot, label = "Gaussian 2nd deriv curve")
# Add fit parameters text with error
fit_text = string(
    "Gaussian:\n",
    "  Center: ", round(μ_fit, digits=1), " cm⁻¹\n",
    "  FWHM: ", round(2.355 * σ_fit, digits=1), " cm⁻¹\n",
    "  RMSE: ", round(sqrt(result.objective / length(x_fit)), sigdigits=3), "\n",
    "2nd Derivative:\n",
    "  Center: ", round(μ_fit_d2, digits=1), " cm⁻¹\n",
    "  FWHM: ", round(2.355 * σ_fit_d2, digits=1), " cm⁻¹\n",
    "  RMSE: ", round(sqrt(result_d2.objective / length(x_fit_d2)), sigdigits=3)
)
text!(ax2, 0.05, 0.95,
    text = fit_text,
    align = (:left, :top),
    space = :relative,
    fontsize = 10
)

axislegend(ax2, position = :rt)

# Residuals plot for Gaussian
ax3 = Axis(fig[3, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Residuals (Gaussian)")
scatter!(ax3, x_fit, residuals,
    color = :green,
    markersize = 6
)
hlines!(ax3, [0], color = :gray, linestyle = :dash)

# Residuals plot for Gaussian second derivative
ax4 = Axis(fig[4, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Residuals (2nd Deriv)")
scatter!(ax4, x_fit_d2, residuals_d2,
    color = :purple,
    markersize = 6
)
hlines!(ax4, [0], color = :gray, linestyle = :dash)

fig