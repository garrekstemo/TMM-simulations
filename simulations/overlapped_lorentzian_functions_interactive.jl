using GLMakie
using Optimization
using OptimizationOptimJL
include("../src/functions.jl")

function lorentzian(x, A, x0, γ)
    return A * (0.5 * γ)^2 ./ ((x .- x0).^2 .+ (0.5 * γ)^2)
end

xs = 2020:0.1:2100
A1 = 1.0
x1 = 2060.0
γ1 = 25.1

# Initial values for Lorentzian 2 (these will be controlled by sliders)
A2_init = 0.95
x2_init = 2060.0
γ2_init = 25.9

# Fitting parameters
μ = 2060.0  # cm⁻¹
σ = 30.0

# Create figure with sliders
fig = Figure(size = (800, 1000))

# Create sliders
sg = SliderGrid(fig[4, 1],
    (label = "A₂", range = 0.5:0.005:1.0, startvalue = A2_init, format = "{:.2f}"),
    (label = "x₂ (cm⁻¹)", range = 2040.0:0.5:2080.0, startvalue = x2_init, format = "{:.1f}"),
    (label = "γ₂ (cm⁻¹)", range = 10.0:0.5:40.0, startvalue = γ2_init, format = "{:.1f}"),
    width = 600,
    tellheight = true
)

# Extract observables from sliders
A2_obs = sg.sliders[1].value
x2_obs = sg.sliders[2].value
γ2_obs = sg.sliders[3].value

# Create axes
ax = Axis(fig[1, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Amplitude")
ax2 = Axis(fig[2, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Difference × 100")
ax3 = Axis(fig[3, 1], xlabel = "Frequency (cm⁻¹)", ylabel = "Residuals")

# Compute initial Lorentzian 1 (constant)
l1 = lorentzian.(xs, A1, x1, γ1)

# Create observables for computed values
l2_obs = Observable(lorentzian.(xs, A2_init, x2_init, γ2_init))
diff_obs = Observable((l1 .- l2_obs[]) .* 100)
x_smooth_obs = Observable(range(μ - σ, μ + σ, length=100))
diff_gaussian_obs = Observable(zeros(100))
x_fit_obs = Observable(Float64[])
residuals_obs = Observable(Float64[])
fit_text_obs = Observable("")

# Function to update everything when sliders change
function update_plots(A2, x2, γ2)
    # Calculate new Lorentzian 2
    l2 = lorentzian.(xs, A2, x2, γ2)
    l2_obs[] = l2

    # Calculate difference
    diff = (l1 .- l2) .* 100
    diff_obs[] = diff

    # Perform Gaussian fit
    p0, x_fit, diff_fit, objective_func = fit_gaussian_region(xs, diff, μ, σ)

    optf = OptimizationFunction((u, p) -> objective_func(u), Optimization.AutoForwardDiff())
    prob = OptimizationProblem(optf, p0)
    result = solve(prob, BFGS())
    p_opt = result.u

    # Extract fitted parameters
    A_fit, μ_fit, σ_fit = p_opt

    # Generate fitted curve
    x_smooth = range(μ - σ, μ + σ, length=100)
    diff_gaussian = gaussian.(x_smooth, Ref(p_opt))

    x_smooth_obs[] = x_smooth
    diff_gaussian_obs[] = diff_gaussian

    # Calculate residuals
    fit_values = gaussian.(x_fit, Ref(p_opt))
    residuals = diff_fit .- fit_values
    x_fit_obs[] = x_fit
    residuals_obs[] = residuals

    # Update fit text
    rmse = sqrt(result.objective / length(x_fit))
    fit_text_obs[] = string(
        "Center: ", round(μ_fit, digits=1), " cm⁻¹\n",
        "FWHM: ", round(2.355 * σ_fit, digits=1), " cm⁻¹\n",
        "RMSE: ", round(rmse, sigdigits=3)
    )

    # Reset axis limits to fit new data
    autolimits!(ax)
    autolimits!(ax2)
    autolimits!(ax3)

    # Print results to console
    println("=" ^ 60)
    println("Gaussian Fit Results (A₂=$A2, x₂=$x2, γ₂=$γ2)")
    println("=" ^ 60)
    println("Amplitude (A):     ", round(A_fit, sigdigits=4))
    println("Center (μ):        ", round(μ_fit, sigdigits=6), " cm⁻¹")
    println("Width (σ):         ", round(σ_fit, sigdigits=4), " cm⁻¹")
    println("FWHM:              ", round(2.355 * σ_fit, sigdigits=4), " cm⁻¹")
    println("Fit error (SSE):   ", round(result.objective, sigdigits=4))
    println("RMSE:              ", round(rmse, sigdigits=4))
    println("Converged:         ", SciMLBase.successful_retcode(result))
    println("=" ^ 60)
end

# Connect slider changes to update function
on(A2_obs) do val
    update_plots(val, x2_obs[], γ2_obs[])
end

on(x2_obs) do val
    update_plots(A2_obs[], val, γ2_obs[])
end

on(γ2_obs) do val
    update_plots(A2_obs[], x2_obs[], val)
end

# Plot Axis 1: Lorentzian functions
lines!(ax, xs, l1, label = "Lorentzian 1", linewidth = 2)
lines!(ax, xs, l2_obs, label = "Lorentzian 2", linewidth = 2)
axislegend(ax)

# Plot Axis 2: Difference with Gaussian fit
lines!(ax2, xs, diff_obs, label = "Data", linewidth = 2)
lines!(ax2, x_smooth_obs, diff_gaussian_obs,
    color = :green,
    linewidth = 2.5,
    linestyle = :dash,
    label = "Gaussian fit"
)

# Add fit parameters text
text!(ax2, 0.05, 0.95,
    text = fit_text_obs,
    align = (:left, :top),
    space = :relative,
    fontsize = 11
)

axislegend(ax2, position = :rb)

# Plot Axis 3: Residuals
scatter!(ax3, x_fit_obs, residuals_obs,
    color = :black,
    markersize = 6
)
hlines!(ax3, [0], color = :gray, linestyle = :dash)

# Initial update to populate all plots
update_plots(A2_init, x2_init, γ2_init)

fig
