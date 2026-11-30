using RefractiveIndex
using TransferMatrix
using CairoMakie
using GLMakie
GLMakie.activate!()

n_caf2 = RefractiveMaterial("main", "CaF2", "Li")
n_zns = RefractiveMaterial("main", "ZnS", "Amotchkina")[1]
n_ge = RefractiveMaterial("main", "Ge", "Amotchkina")
n_air = RefractiveMaterial("other", "air", "Ciddor")

λ_0 = 5.0
λs = range(3.0, 9.3, length = 500)
νs = 10^4 ./ λs
t_ge = λ_0 / (4 * n_ge(λ_0))
t_zns = λ_0 / (4 * n_zns(λ_0))
t_middle = 5λ_0 / 2

caf2 = Layer(n_caf2, 1.0)
zns = Layer(n_zns, t_zns)
ge = Layer(n_ge, t_ge)
material = Layer(λs, fill(1.47, length(λs)), zeros(length(λs)), t_middle)
air = Layer(n_air, t_middle)
nperiods = 4
unit = [zns, ge]

layers = [caf2, repeat(unit, nperiods)..., air, reverse(repeat(unit, nperiods))..., caf2]
Tpp = []
Rpp = []
for λ in λs
    tr_layers = transfer(λ, layers; θ=0.0)
    Tpp_, Tss_, Rpp_, Rss_ = tr_layers.Tpp, tr_layers.Tss, tr_layers.Rpp, tr_layers.Rss
    push!(Tpp, Tpp_)
    push!(Rpp, Rpp_)
end

fig = Figure(size = (900, 900), fontsize = 20)
DataInspector()
ax = Axis(fig[1, 1],
    ylabel = "Transmittance",
    xlabel = "Wavenumber (cm⁻¹)",
    xticks = LinearTicks(7),
    yticks = LinearTicks(7),
    )


max_index = argmax(Rpp)
R_max = round(Rpp[max_index], digits=2)
λ_max = λs[max_index]
lines!(νs, Tpp)


fig

##
save("figures/ge_zns_glass_mirror_air_500nm.pdf", fig, backend=CairoMakie)
