# Two operating regimes of the optimized 800 nm BSW (cap-bilayer "cappaper" family):
#
#   DEEP & NARROW  - critically coupled: nearly all power absorbed on resonance
#                    (Rss -> 0), very narrow angular width -> high sensitivity,
#                    tight alignment. Use more periods (weak leakage), tuned to
#                    critical coupling with the substrate spacer.
#   FORGIVING      - over-coupled: fewer periods (strong leakage) -> broad, shallow
#                    dip -> easy alignment, robust, at the cost of depth/Q.
#
# Both share the same period and cap bilayer; only the number of periods N and the
# substrate-side spacer change. The script (1) sweeps N and spacer to map the
# coupling, (2) locks a critically coupled "deep" design and an over-coupled
# "forgiving" design, (3) reports FWHM / angular tolerance / Q, (4) plots both.
#
# Physics: single-port coupled-mode theory. With intrinsic (absorption) rate γ_i
# and radiative (leak-to-substrate) rate γ_e,
#     R_min = ((γ_i - γ_e)/(γ_i + γ_e))^2 ,   FWHM(in ω) = 2(γ_i + γ_e).
# γ_e falls ~exponentially with the number of periods N (tunneling through the gap),
# so N is the master knob: N large -> γ_e small -> narrow; tune to γ_e = γ_i for the
# deep dip. See simulations/bsw_coupling_pedagogy.md.

using RefractiveIndex
using TransferMatrix
using CairoMakie
CairoMakie.activate!()

nm = 1e-3
n_air = RefractiveMaterial("other", "air", "Ciddor")
n_sio2 = RefractiveMaterial("main", "SiO2", "Rodriguez-de_Marcos")
n_ta2o5r = RefractiveMaterial("main", "Ta2O5", "Bright-amorphous")
n_glass = RefractiveMaterial("glass", "soda-lime", "Rubin-clear")[1]
n_ta2o5 = let f = n_ta2o5r; x -> real(f(x)) + 2e-4im; end
lam = 0.800
ns = real(n_glass(lam)); n0 = real(n_air(lam))
k0 = 2π / (lam*1e3)

tH = 118.2; tL = 169.57; capL = 12.0; capH = 48.0          # fixed period + cap bilayer

design(N, spacer) = [Layer(n_glass,0.5), Layer(n_sio2, spacer*nm),
    repeat([Layer(n_ta2o5,tH*nm), Layer(n_sio2,tL*nm)], N)...,
    Layer(n_sio2, capL*nm), Layer(n_ta2o5, capH*nm), Layer(n_air,0.5)]

function dipscan(layers; lo=1.14, hi=1.27, npts=700)
    nes = collect(range(lo, hi, length=npts))
    R = [transfer(lam, layers; θ=asin(ne/ns)).Rss for ne in nes]
    nes, R
end

function metrics(nes, R)
    imin = argmin(R); Rmin = R[imin]; ne0 = nes[imin]
    base = max(R[1], R[end])                                  # local off-resonance level
    half = base - (base - Rmin)/2
    l = imin; while l > 1 && R[l] < half; l -= 1; end
    r = imin; while r < length(R) && R[r] < half; r += 1; end
    fwhm_ne = nes[r] - nes[l]
    θl = rad2deg(asin(nes[l]/ns)); θr = rad2deg(asin(nes[r]/ns))
    (ne0=ne0, Rmin=Rmin, fwhm_ne=fwhm_ne, fwhm_deg=θr-θl, Q=ne0/fwhm_ne)
end

function confine(layers, ne)
    fld = efield(lam, layers; θ=asin(ne/ns), dz=0.0005)
    I = abs2.(fld.s[2,:]); In = I ./ maximum(I)
    zsurf = fld.boundaries[end]; znm = (zsurf .- fld.z).*1e3
    (peak_z=znm[argmax(In)], frac=sum(In[(znm.>-150).&(znm.<350)])/sum(In),
     znm=znm, I=In, zg=zsurf*1e3, bnd=(zsurf .- fld.boundaries).*1e3)
end

function fringe_std(layers)
    ls = collect(700.0:1.0:900.0)
    T = [transfer(l*nm, layers; θ=0.0).Tss for l in ls]
    w=15; nT=length(T); sm=similar(T)
    for i in 1:nT; a=max(1,i-w); b=min(nT,i+w); sm[i]=sum(@view T[a:b])/(b-a+1); end
    sqrt(sum((T.-sm).^2)/nT)
end

gapRss(ne) = transfer(lam,
    [Layer(n_glass,0.5), repeat([Layer(n_ta2o5,tH*nm),Layer(n_sio2,tL*nm)],30)..., Layer(n_air,0.5)];
    θ=asin(ne/ns)).Rss

println("Coupling sweep (cap-bilayer family): Rss_min and angular width vs N, spacer")
println("# N  spacer   n_eff    Rss_min   FWHM(deg)   Q")
for N in 3:6
    for sp in 60.0:40.0:180.0
        nes, R = dipscan(design(N, sp); npts=350)
        m = metrics(nes, R)
        println("  $(N)   $(rpad(Int(sp),5))  $(rpad(round(m.ne0,digits=3),7)) ",
                "$(rpad(round(m.Rmin,digits=4),9)) $(rpad(round(m.fwhm_deg,digits=3),10)) $(round(m.Q,digits=0))")
    end
end

# ---- lock the two designs ----
# deep & narrow: refine spacer at the N giving the deepest dip
function best_spacer(N; sps=70.0:5.0:160.0)
    bsp=first(sps); bR=2.0
    for sp in sps
        nes,R = dipscan(design(N,sp); npts=500)
        rmin = minimum(R)
        rmin < bR && (bR=rmin; bsp=sp)
    end
    bsp
end
N_deep = 5;  sp_deep = best_spacer(N_deep)
N_forg = 3;  sp_forg = 100.0                       # fewer periods -> over-coupled, broad

L_deep = design(N_deep, sp_deep)
L_forg = design(N_forg, sp_forg)
nesD, RD = dipscan(L_deep; npts=1400); mD = metrics(nesD, RD); cD = confine(L_deep, mD.ne0)
nesF, RF = dipscan(L_forg; npts=1400); mF = metrics(nesF, RF); cF = confine(L_forg, mF.ne0)

for (nm_, m, c, L, N, sp) in (("DEEP & NARROW", mD, cD, L_deep, N_deep, sp_deep),
                              ("FORGIVING",     mF, cF, L_forg, N_forg, sp_forg))
    println("\n=== $(nm_) :  N=$(N) periods, spacer=$(round(sp,digits=0)) nm ===")
    println("  n_eff = $(round(m.ne0,digits=4))  (θ_glass = $(round(rad2deg(asin(m.ne0/ns)),digits=2))°)")
    println("  Rss_min = $(round(m.Rmin,digits=4))   gap_Rss = $(round(gapRss(m.ne0),digits=4))")
    println("  angular FWHM = $(round(m.fwhm_deg,digits=3))°   Q(=n_eff/Δn_eff) = $(round(m.Q,digits=0))")
    println("  field peak = $(round(c.peak_z,digits=1)) nm,  surface frac = $(round(c.frac,digits=3))")
    println("  fringe_std = $(round(fringe_std(L),digits=4))")
end

# ---- comparison figure ----
fig = Figure(size = (1180, 430))
Label(fig[0,1:3], "Two coupling regimes of the 800 nm BSW (same period + cap bilayer; N and spacer differ)",
      fontsize=15, font=:bold)

ax1 = Axis(fig[1,1], xlabel="n_eff = β/k₀", ylabel="Rss (from substrate)", title="Reflectance dip: depth vs width")
lines!(ax1, nesD, RD, color=:crimson, linewidth=2,
       label="deep & narrow (N=$(N_deep)): Rmin=$(round(mD.Rmin,digits=2)), Δθ=$(round(mD.fwhm_deg,digits=2))°")
lines!(ax1, nesF, RF, color=:royalblue, linewidth=2,
       label="forgiving (N=$(N_forg)): Rmin=$(round(mF.Rmin,digits=2)), Δθ=$(round(mF.fwhm_deg,digits=2))°")
axislegend(ax1, position=:rb, framevisible=false, labelsize=9)

ax2 = Axis(fig[1,2], xlabel="z from air surface (nm)", ylabel="|Eᵧ|² (norm.)", title="Field confinement")
lines!(ax2, cD.znm, cD.I, color=:crimson, linewidth=2, label="deep ($(round(Int,cD.frac*100))%)")
lines!(ax2, cF.znm, cF.I, color=:royalblue, linewidth=2, label="forgiving ($(round(Int,cF.frac*100))%)")
vlines!(ax2, [0.0], color=(:black,0.5)); xlims!(ax2, -80, max(cD.zg,cF.zg)+60)
axislegend(ax2, position=:rt, framevisible=false, labelsize=9)

ax3 = Axis(fig[1,3], xlabel="Wavelength (nm)", ylabel="Tss (normal incidence)", title="Spectrum / fringes")
lsp = collect(650.0:1.0:950.0)
lines!(ax3, lsp, [transfer(l*nm, L_deep; θ=0.0).Tss for l in lsp], color=:crimson, label="deep")
lines!(ax3, lsp, [transfer(l*nm, L_forg; θ=0.0).Tss for l in lsp], color=:royalblue, label="forgiving")
vlines!(ax3, [800.0], color=(:black,0.4), linestyle=:dash)
axislegend(ax3, position=:rt, framevisible=false, labelsize=9)

figdir = joinpath(@__DIR__, "..", "figures"); mkpath(figdir)
save(joinpath(figdir, "bsw_two_regimes_800nm.png"), fig, px_per_unit=2)
println("\nSaved ", joinpath(figdir, "bsw_two_regimes_800nm.png"))

# ---- polished 4-panel design figure for the DEEP & NARROW winner ----
as = range(0.0, 400.0, length=160)
βs = range(0.005, 0.995*real(n_ta2o5r(lam))*k0, length=240)
beta_to_theta(β) = asin(complex(β/k0/ns))
Z = Matrix{Float64}(undef, length(as), length(βs))
Threads.@threads for i in eachindex(as)
    lay = [Layer(n_glass,0.5), Layer(n_sio2, as[i]*nm),
           repeat([Layer(n_ta2o5,tH*nm), Layer(n_sio2,tL*nm)], N_deep)...,
           Layer(n_sio2, capL*nm), Layer(n_ta2o5, capH*nm), Layer(n_air,0.5)]
    for j in eachindex(βs)
        E = TransferMatrix.propagate(lam, lay; θ=beta_to_theta(βs[j]))[1][3,3]
        Z[i,j] = real(E)/abs(E)
    end
end
β_mode = mD.ne0 * k0

fig2 = Figure(size=(1180, 780))
Label(fig2[0,1:3], "Critically-coupled 800 nm BSW (deep & narrow) — N=$(N_deep), spacer=$(round(Int,sp_deep)) nm",
      fontsize=17, font=:bold)
axA = Axis(fig2[1,1], xlabel="SiO₂ spacer a (nm)", ylabel="β (rad/nm)",
    title="Dispersion condition Re(E)/|E| (cyan: |E|=0)", titlesize=14)
hmA = heatmap!(axA, collect(as), collect(βs), Z, colormap=:RdBu, colorrange=(-1,1))
contour!(axA, collect(as), collect(βs), Z, levels=[0.0], color=:cyan, linewidth=1.0)
for nref in (n0, real(n_sio2(lam)), ns, real(n_ta2o5r(lam))); hlines!(axA,[nref*k0],color=(:black,0.2),linestyle=:dot); end
hlines!(axA,[β_mode],color=(:black,0.8),linestyle=:dash); vlines!(axA,[sp_deep],color=(:black,0.8),linestyle=:dash)
scatter!(axA,[sp_deep],[β_mode],color=:black,marker=:cross,markersize=11)
Colorbar(fig2[1,2], hmA, label="Re(E)/|E|")

axB = Axis(fig2[1,3], xlabel="z from air surface (nm)", ylabel="|Eᵧ|² (norm.)",
    title="Field profile (peak $(round(cD.peak_z,digits=0)) nm, $(round(Int,cD.frac*100))% confined)", titlesize=14)
for b in cD.bnd; vlines!(axB,[b],color=(:gray60,0.3),linewidth=0.5); end
vlines!(axB,[0.0],color=(:black,0.6)); vlines!(axB,[cD.zg],color=(:orange,0.7))
lines!(axB, cD.znm, cD.I, color=:crimson, linewidth=2); xlims!(axB,-80,cD.zg+80)

axC = Axis(fig2[2,1], xlabel="n_eff = β/k₀", ylabel="Rss", title="Critically-coupled reflectance dip", titlesize=13)
lines!(axC, nesD, RD, color=:royalblue, linewidth=1.8)
scatter!(axC,[mD.ne0],[mD.Rmin],color=:crimson,marker=:dtriangle,markersize=11)

txt = """
Deep & narrow (critically coupled)
  [ Ta₂O₅ $(round(tH,digits=1)) / SiO₂ $(round(tL,digits=1)) ] × $(N_deep)
  SiO₂ spacer $(round(Int,sp_deep)) nm,  caps SiO₂ $(round(Int,capL)) / Ta₂O₅ $(round(Int,capH)) nm
  n_eff = $(round(mD.ne0,digits=3))   θ_glass = $(round(rad2deg(asin(mD.ne0/ns)),digits=1))°
  Rss_min = $(round(mD.Rmin,digits=3))   gap_Rss = $(round(gapRss(mD.ne0),digits=3))
  angular FWHM = $(round(mD.fwhm_deg,digits=3))°   Q = $(round(Int,mD.Q))
  surface frac = $(round(cD.frac,digits=2))   fringe_std = $(round(fringe_std(L_deep),digits=3))

Forgiving (over-coupled), for contrast
  same period+caps, N = $(N_forg), spacer $(round(Int,sp_forg)) nm
  Rss_min = $(round(mF.Rmin,digits=3))   angular FWHM = $(round(mF.fwhm_deg,digits=2))°
  Q = $(round(Int,mF.Q))   surface frac = $(round(cF.frac,digits=2))
"""
Label(fig2[2,3], txt, halign=:left, valign=:top, justification=:left, fontsize=11, tellwidth=false, tellheight=false)
colsize!(fig2.layout,1,Auto(1.25)); rowsize!(fig2.layout,1,Auto(1.4))
save(joinpath(figdir, "bsw_deepnarrow_800nm.png"), fig2, px_per_unit=2)
println("Saved ", joinpath(figdir, "bsw_deepnarrow_800nm.png"))
