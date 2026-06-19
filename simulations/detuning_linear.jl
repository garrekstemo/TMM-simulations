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

λ_0 = 4.85
λs = range(4.65, 5.05, length = 200)
νs = 1e4 ./ λs

A01 = 2.5e3
ω₀₁ = 1e4 / λ_0
Γ₀₁ = 10
n_bg = 1.3

n1 = 1.5
n2 = 2.3
t1 = λ_0 / (4 * n1)
t2 = λ_0 / (4 * n2)
t_cav_base = λ_0 / (2 * n_bg)

# Detuning values: positive, resonant, and negative
detunings = [0.03, 0.0, -0.03]

# Storage for results from each detuning
results = Dict()

for δ in detunings
    t_cav = t_cav_base + δ

    layer1 = Layer(λs, fill(n1, length(λs)), zeros(length(λs)), t1)
    layer2 = Layer(λs, fill(n2, length(λs)), zeros(length(λs)), t2)
    air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), 1.0)
    n_ground, k_ground = groundstate(νs, A01, ω₀₁, Γ₀₁, n_bg)

    ground = Layer(λs, n_ground, k_ground, t_cav)
    nperiods = 6
    unit = [layer1, layer2]

    cavity = [air, repeat(unit, nperiods)..., Layer(λs, fill(n_bg, length(λs)), zeros(length(λs)), t_cav), repeat(reverse(unit), nperiods)..., air]
    probe = [air, repeat(unit, nperiods)..., ground, repeat(reverse(unit), nperiods)..., air]
    molecule = [air, ground, air]

    Tpp = []
    Tpp_cav = []
    Tpp_mol = []

    for λ in λs
        tr_probe = transfer(λ, probe)
        Tpp_, Tss_, Rpp_, Rss_ = tr_probe.Tpp, tr_probe.Tss, tr_probe.Rpp, tr_probe.Rss
        tr_cavity = transfer(λ, cavity)
        Tpp_c, Tss_c, Rpp_c, Rss_c = tr_cavity.Tpp, tr_cavity.Tss, tr_cavity.Rpp, tr_cavity.Rss
        tr_molecule = transfer(λ, molecule)
        Tpp_m, Tss_m, Rpp_m, Rss_m = tr_molecule.Tpp, tr_molecule.Tss, tr_molecule.Rpp, tr_molecule.Rss

        push!(Tpp, Tpp_)
        push!(Tpp_cav, Tpp_c)
        push!(Tpp_mol, Tpp_m)
    end

    # Store results
    results[δ] = (
        Tpp = Tpp,
        Tpp_cav = Tpp_cav,
        Tpp_mol = Tpp_mol
    )
end


fig = Figure(size = (300, 450), fontsize = 22)
DataInspector()

# Stack vertically in rows
for (i, δ) in enumerate(detunings)
    res = results[δ]

    ax = Axis(fig[i, 1],
        xgridvisible = false,
        ygridvisible = false,
        xticksvisible = false,
        yticksvisible = false,
        xticklabelsvisible = false,
        yticklabelsvisible = false,
        leftspinevisible = true,
        rightspinevisible = true,
        topspinevisible = true,
        bottomspinevisible = true
    )

    lines!(ax, νs, res.Tpp_mol .* 1.3, color = :firebrick, linewidth = 3, label = "Molecule")
    lines!(ax, νs, res.Tpp_cav ./ 2, color = :dodgerblue3, linestyle = :dash, linewidth = 3, label = "Cavity")
    lines!(ax, νs, res.Tpp .* 2, color = :purple, linewidth = 3, label = "Polariton")
    xlims!(ax, 2010, 2120)

    ax.ylabel = "Transmission"
    if i == 3
        ax.xlabel = "Frequency (cm⁻¹)"
    end
end

fig
##
save("figures/TMM_detuning_linear_stacked.png", fig)
