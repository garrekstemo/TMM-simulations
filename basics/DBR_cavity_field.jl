using TransferMatrix
using CairoMakie
using GLMakie
GLMakie.activate!()

λ_center = 5.0
ν_center = 10^4 / λ_center
λs = range(4.1, 6.1, length = 200)
νs = 10^4 ./ λs

n1 = 2.13
n2 = 1.46
t1 = λ_center / (4 * n1)
t2 = λ_center / (4 * n2)
t_cav = 2 * λ_center / 2

air = Layer(λs, fill(1.0, length(λs)), zeros(length(λs)), t_cav)
l1 = Layer(λs, fill(n1, length(λs)), zeros(length(λs)), t1)
l2 = Layer(λs, fill(n2, length(λs)), zeros(length(λs)), t2)

nperiods = 4
unit = [l1, l2]
layers = [air, repeat(unit, nperiods)..., air, repeat(reverse(unit), nperiods)..., air]

Tp = []
for λ in λs
    Tp_, Ts_, Rp_, Rs_ = calculate_tr(λ, layers)
    push!(Tp, Tp_)
end
# field = electric_field(λ_center, layers)
field = electric_field(10^4 / 1678, layers)
layers[1].dispersion(4.5)

function get_refractive_indices(λ, layers)
    n = [real(layer.dispersion(λ)) for layer in layers]
    t = [layer.thickness for layer in layers]
    return n, t
end

fig = Figure(size = (500, 800))
DataInspector()

ax1 = Axis(fig[1, 1], xlabel = "Frequency  (cm⁻¹)", ylabel = "Transmittance")
lines!(νs, Tp, label = "3 periods")


ax2 = Axis(fig[2, 1], ylabel = "Photon field")
# lines!(field.z, abs2.(field.p[1, :]), color = :black)
lines!(field.z, real(field.p[1, :]), color = :orangered3)
text!(-5, 2.1, text="ν = $(Int(ν_center)) cm⁻¹")


ns = [real(layer.dispersion(λ_center)) for layer in layers]
bounds = [-layers[1].thickness, field.boundaries..., field.boundaries[end] + layers[end].thickness]
pushfirst!(ns, 1)

ax3 = Axis(fig[3, 1],
    xlabel = "Position (μm)",
    yticks = unique(ns))

stairs!(bounds, ns, color = :gray40)

hidexdecorations!(ax3, ticks = false, ticklabels = false, label = false)
hideydecorations!(ax3, ticks = false, ticklabels = false)

fig

##
# save("../Assets/DBR_photon_λ.pdf", fig, backend = CairoMakie)