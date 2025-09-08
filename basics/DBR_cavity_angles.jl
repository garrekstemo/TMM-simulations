# DBR cavity example

using RefractiveIndex
using TransferMatrix
using GLMakie

n_air = RefractiveMaterial("other", "air", "Ciddor")
n_tio2 = RefractiveMaterial("main", "TiO2", "Sarkar")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")

λ_0 = 1.0   # μm
nperiods = 5
t_tio2 = λ_0 / (4 * n_tio2(λ_0))
t_sio2 = λ_0 / (4 * n_sio2(λ_0))
t_middle = λ_0 / 2

air = Layer(n_air, t_middle)
tio2 = Layer(n_tio2, t_tio2)
sio2 = Layer(n_sio2, t_sio2)
dbr_unit = [tio2, sio2]
layers = [air, repeat(dbr_unit, nperiods)..., air, repeat(reverse(dbr_unit), nperiods)..., air];
mirror = [air, repeat(dbr_unit, nperiods)..., air]

λs = 0.78:0.001:1.3
νs = 10^4 ./ λs
θs = [0, 20]
res = angle_resolved(λs, deg2rad.(θs), layers)
mirror_res = angle_resolved(λs, deg2rad.(θs), mirror)



fig = Figure(size = (800, 900))
DataInspector()

ax1 = Axis(fig[1, 1],
    title = "ZnS / MgF₂ quarter-wave stack", xlabel = "Wavelength (μm)", ylabel = "Transmittance / Reflectance",
    yticks = LinearTicks(5), 
    xticks = LinearTicks(10)
    )
ax2 = Axis(fig[2, 1],
    title = "Mirror",
    xlabel = "Wavelength (μm)",
    ylabel = "Transmittance / Reflectance"
    )

for i in zip(θs, eachrow(res.Rpp), eachrow(mirror_res.Rpp))
    lines!(ax1, λs, i[2], label = "θ = $(i[1])°")
    lines!(ax2, λs, i[3], label = "θ = $(i[1])°")
end

axislegend(ax1)
fig
