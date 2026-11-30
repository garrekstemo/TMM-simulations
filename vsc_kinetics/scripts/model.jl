# Shared model code for the VSC kinetics-readout study.
#
# Physics: a Fabry-Perot microcavity filled with a Lorentz-oscillator liquid
# (benzaldehyde C=O at 1703 cm-1 in DCE, n_bg = 1.445). Mode positions near the
# oscillator are nonlinear in the oscillator amplitude A (level repulsion);
# far from it they respond only through the weak dispersion tail and the
# background index. The Hirai-style probe-mode readout maps mode shift to
# conversion linearly, so any nonlinearity here distorts apparent kinetics.
#
# Stack (first and last layers semi-infinite):
#
#     ZnSe window | Au 10 nm | liquid, thickness L | Au 10 nm | ZnSe window
#
# Units: wavelength and thickness in micrometers, spectra on wavenumber grids
# in cm-1 with lambda = 1e4 / nu.

include(joinpath(@__DIR__, "..", "..", "src", "functions.jl"))

using RefractiveIndex
using TransferMatrix
using CurveFit

const NU0C = 1703.0
const GAMMA = 30.0
const NBG0 = 1.445
const DNBG = 0.020
const T_AU = 0.010
const T_WIN = 2.0
const KAPPA_TRUE = 0.026
const TS = collect(0.0:1.0:30.0)
const NUGRID = collect(1200.0:0.25:5200.0)

const AU = RefractiveMaterial("main", "Au", "Ordal")
const ZNSE = RefractiveMaterial("main", "ZnSe", "Connolly")
const MIN_PROM = 0.002
const SIGMA_L = 0.2
const NPTS_L = 121

x_true(t) = KAPPA_TRUE * t / (1 + KAPPA_TRUE * t)

# Same as extinction_coeff in src/functions.jl but clamped at zero: for A = 0
# the float expression -e1 + sqrt(e1^2) can round to a tiny negative number and
# sqrt would throw a DomainError.
ext_coeff_safe(e1, e2) = sqrt(max(0.0, 0.5 * (-e1 + sqrt(e1^2 + e2^2))))

# Active-liquid layer on the nu grid. Layer knots must be ascending in lambda,
# so the tabulated vectors are reversed relative to the ascending-nu grid.
function medium_layer(nus, A, n_bg, L)
    e1 = [n_bg^2 + dielectric_real(nu, A, NU0C, GAMMA) for nu in nus]
    e2 = [dielectric_imag(nu, A, NU0C, GAMMA) for nu in nus]
    n = refractive_index.(e1, e2)
    k = ext_coeff_safe.(e1, e2)
    lams = 1e4 ./ nus
    Layer(reverse(lams), reverse(n), reverse(k), L)
end

function cavity_stack(nus, A, n_bg, L)
    med = medium_layer(nus, A, n_bg, L)
    [Layer(ZNSE, T_WIN), Layer(AU, T_AU), med, Layer(AU, T_AU), Layer(ZNSE, T_WIN)]
end

function transmittance(nus, A, n_bg, L)
    layers = cavity_stack(nus, A, n_bg, L)
    lams = 1e4 ./ nus
    [real(transfer(lam, layers).Tpp) for lam in lams]
end

# Bystander bands for scripts 7-8: weak NIR overtone/combination oscillators
# added to the medium, amplitudes A = r * A0 * (Gamma_band / Gamma_CO) from
# literature peak-absorbance ratios r. Decaying bands scale with (1 - x)
# (reactant consumed); constant bands persist (solvent and surviving groups).
const BANDS_DECAYING = [
    (nu = 3390.0, gam = 40.0, amp = 290.0),
    (nu = 4460.0, gam = 30.0, amp = 36.0),
    (nu = 4540.0, gam = 30.0, amp = 36.0),
    (nu = 4485.0, gam = 30.0, amp = 60.0),
    (nu = 4715.0, gam = 35.0, amp = 70.0),
    (nu = 3340.0, gam = 250.0, amp = 24000.0),
    (nu = 4800.0, gam = 200.0, amp = 630.0),
]
const BANDS_CONSTANT = [
    (nu = 4400.0, gam = 40.0, amp = 700.0),
    (nu = 4200.0, gam = 45.0, amp = 280.0),
    (nu = 4065.0, gam = 30.0, amp = 215.0),
    (nu = 4590.0, gam = 25.0, amp = 25.0),
    (nu = 4650.0, gam = 25.0, amp = 25.0),
    (nu = 4680.0, gam = 25.0, amp = 25.0),
    (nu = 4335.0, gam = 40.0, amp = 290.0),
    (nu = 4260.0, gam = 40.0, amp = 290.0),
]

# Full oscillator list at conversion x: the main C=O plus (optionally) the
# bystander bands, decaying amplitudes scaled by scale_dec for the sensitivity
# variant. Dielectric contributions are additive in epsilon.
function oscillator_set(x, A0; bands = true, scale_dec = 1.0)
    osc = [(nu = NU0C, gam = GAMMA, amp = A0 * (1 - x))]
    if bands
        for b in BANDS_DECAYING
            push!(osc, (nu = b.nu, gam = b.gam, amp = scale_dec * b.amp * (1 - x)))
        end
        append!(osc, BANDS_CONSTANT)
    end
    osc
end

function medium_nk(nus, oscillators, n_bg)
    e1 = [n_bg^2 + sum(dielectric_real(nu, o.amp, o.nu, o.gam) for o in oscillators) for nu in nus]
    e2 = [sum(dielectric_imag(nu, o.amp, o.nu, o.gam) for o in oscillators) for nu in nus]
    (n = refractive_index.(e1, e2), k = ext_coeff_safe.(e1, e2))
end

# Evaluate a RefractiveMaterial onto a wavenumber grid once, serially. The
# tabulated materials (Au Ordal) carry a BasicInterpolators object that caches
# its last bracket index in mutable state, so a shared RefractiveMaterial must
# never be evaluated from several threads at once (it segfaults); all threaded
# code below works from these plain vectors instead.
function material_nk(mat, nus)
    lams = 1e4 ./ nus
    n = [RefractiveIndex.dispersion(mat, lam) for lam in lams]
    k = try
        [RefractiveIndex.extinction(mat, lam) for lam in lams]
    catch
        zeros(length(nus))
    end
    (n = n, k = k)
end

# Stack built entirely from tabulated vectors: every Layer constructed here
# owns a fresh private interpolant, so a stack built inside a threaded task is
# safe to evaluate concurrently with stacks in other tasks.
function cavity_stack_tab(nus, au_nk, zn_nk, A, n_bg, L)
    lams_r = reverse(1e4 ./ nus)
    med = medium_layer(nus, A, n_bg, L)
    au = Layer(lams_r, reverse(au_nk.n), reverse(au_nk.k), T_AU)
    zn = Layer(lams_r, reverse(zn_nk.n), reverse(zn_nk.k), T_WIN)
    [zn, au, med, au, zn]
end

# Stack built from precomputed n,k vectors for all three materials; every
# Layer owns a fresh private interpolant, so stacks built inside threaded
# tasks are safe to evaluate concurrently.
function stack_from_nk(nus, au_nk, zn_nk, med_nk, L)
    lams_r = reverse(1e4 ./ nus)
    zn = Layer(lams_r, reverse(zn_nk.n), reverse(zn_nk.k), T_WIN)
    au = Layer(lams_r, reverse(au_nk.n), reverse(au_nk.k), T_AU)
    med = Layer(lams_r, reverse(med_nk.n), reverse(med_nk.k), L)
    [zn, au, med, au, zn]
end

function transmittance_osc(nus, oscillators, n_bg, L;
                           au_nk = material_nk(AU, nus), zn_nk = material_nk(ZNSE, nus))
    med_nk = medium_nk(nus, oscillators, n_bg)
    layers = stack_from_nk(nus, au_nk, zn_nk, med_nk, L)
    [real(transfer(lam, layers).Tpp) for lam in 1e4 ./ nus]
end

function broadened_transmittance_osc(nus, oscillators, n_bg, L0; sigma = SIGMA_L, npts = NPTS_L,
                                     au_nk = material_nk(AU, nus), zn_nk = material_nk(ZNSE, nus))
    lams = 1e4 ./ nus
    med_nk = medium_nk(nus, oscillators, n_bg)
    Ls = collect(range(L0 - 3 * sigma, L0 + 3 * sigma, length = npts))
    w = exp.(-(Ls .- L0) .^ 2 ./ (2 * sigma^2))
    w ./= sum(w)
    rows = zeros(npts, length(nus))
    Threads.@threads for i in eachindex(Ls)
        layers = stack_from_nk(nus, au_nk, zn_nk, med_nk, Ls[i])
        for (j, lam) in enumerate(lams)
            rows[i, j] = real(transfer(lam, layers).Tpp)
        end
    end
    vec(transpose(w) * rows)
end

# Probe readouts shared by scripts 7-8. spectra = 31 run spectra plus the
# x = 1 calibration spectrum last; nu_des designates the probe at t = 0.
function fit_readout_probe(ts, nus, spectra, nu_des; min_prom = MIN_PROM, presmooth = 0.0)
    run = spectra[1:end-1]
    tr = track_modes(nus, run; min_prom, presmooth)
    labels = tr.positions[1, :]
    jp = argmin(abs.(labels .- nu_des))
    nu_inf = calibration_positions(nus, spectra[end], tr.positions[end, :]; min_prom, presmooth)
    (ro = readout(ts, tr.positions[:, jp], nu_inf[jp]), flagged = tr.flags[jp])
end

function argmax_probe(ts, nus, spectra, nu_des, fsr; dsub = 1.0, ils_fwhm = 4.0)
    stride = round(Int, dsub / (nus[2] - nus[1]))
    idx = 1:stride:length(nus)
    nus_r = nus[idx]
    prev = nu_des
    pos = Float64[]
    for T in spectra
        Tc = convolve_gaussian(nus, T; fwhm = ils_fwhm)[idx]
        sel = findall(v -> abs(v - prev) <= 0.5 * fsr, nus_r)
        p = nus_r[sel[argmax(Tc[sel])]]
        push!(pos, p)
        prev = p
    end
    readout(ts, pos[1:end-1], pos[end])
end

# Incoherent (intensity) average of the transmittance over a Gaussian
# distribution of the liquid-layer thickness, standard deviation sigma, +-3
# sigma range. Emulates the FTIR detector summing sub-etalons across a spot
# with non-uniform mirror spacing. The quadrature needs the per-point mode hop
# nu * dL / L to stay well below the intrinsic mode width, or the sum is a
# sub-etalon comb instead of a smooth envelope; 121 points over +-0.6 um keeps
# the hop at the 4600 cm-1 probe to ~4.6 cm-1 against a 27 cm-1 width. The
# loop is hand-threaded over thickness because TransferMatrix.sweep_thickness
# is pathologically slow with this tabulated-dispersion stack.
function broadened_transmittance(nus, A, n_bg, L0; sigma = SIGMA_L, npts = NPTS_L)
    lams = 1e4 ./ nus
    au_nk = material_nk(AU, nus)
    zn_nk = material_nk(ZNSE, nus)
    Ls = collect(range(L0 - 3 * sigma, L0 + 3 * sigma, length = npts))
    w = exp.(-(Ls .- L0) .^ 2 ./ (2 * sigma^2))
    w ./= sum(w)
    rows = zeros(npts, length(nus))
    Threads.@threads for i in eachindex(Ls)
        layers = cavity_stack_tab(nus, au_nk, zn_nk, A, n_bg, Ls[i])
        for (j, lam) in enumerate(lams)
            rows[i, j] = real(transfer(lam, layers).Tpp)
        end
    end
    vec(transpose(w) * rows)
end

# Gaussian instrument-lineshape convolution on a uniform wavenumber grid, with
# edge truncation and kernel renormalization.
function convolve_gaussian(nus, T; fwhm = 4.0)
    step = nus[2] - nus[1]
    sig = fwhm / (2 * sqrt(2 * log(2)))
    nk = ceil(Int, 4 * sig / step)
    g = [exp(-0.5 * (i * step / sig)^2) for i in -nk:nk]
    out = similar(T)
    for i in eachindex(T)
        lo = max(1, i - nk)
        hi = min(length(T), i + nk)
        acc = 0.0
        wsum = 0.0
        for j in lo:hi
            wgt = g[j - i + nk + 1]
            acc += wgt * T[j]
            wsum += wgt
        end
        out[i] = acc / wsum
    end
    out
end

# Prominence-based peak finder with half-prominence FWHM, adapted from
# inhomogeneous_broadening/cavity_broadening.jl (modes_and_widths). The grid
# endpoints are treated as virtual valleys so a mode whose flank runs
# monotonically off the grid edge is still found.
function find_peaks(nus, T; min_prom = 0.005)
    maxi = [i for i in 2:length(T)-1 if T[i] >= T[i-1] && T[i] > T[i+1]]
    mini = [i for i in 2:length(T)-1 if T[i] <= T[i-1] && T[i] < T[i+1]]
    mini = [1; mini; length(T)]
    out = NamedTuple[]
    for p in maxi
        li = findlast(<(p), mini)
        ri = findfirst(>(p), mini)
        (isnothing(li) || isnothing(ri)) && continue
        vL, vR = mini[li], mini[ri]
        base = max(T[vL], T[vR])
        prom = T[p] - base
        prom < min_prom && continue
        half = base + prom / 2
        iL = p
        while iL > vL && T[iL] > half
            iL -= 1
        end
        xL = nus[iL] + (half - T[iL]) / (T[iL+1] - T[iL]) * (nus[iL+1] - nus[iL])
        iR = p
        while iR < vR && T[iR] > half
            iR += 1
        end
        xR = nus[iR-1] + (half - T[iR-1]) / (T[iR] - T[iR-1]) * (nus[iR] - nus[iR-1])
        push!(out, (nu = nus[p], i = p, peak = T[p], prom = prom, fwhm = xR - xL))
    end
    out
end

# Lorentzian + linear baseline, p = [amplitude, center, FWHM, base, slope];
# the slope is referenced to the fixed window center x0 to decouple it from
# the fitted center.
function make_lorlin(x0)
    (p, x) -> @. p[1] / (1 + ((x - p[2]) / (0.5 * p[3]))^2) + p[4] + p[5] * (x - x0)
end

# Refine one raw peak with a Lorentzian + linear-baseline fit in a window of
# +/- winfrac * FWHM around the maximum. Falls back to the raw grid position if
# the fit runs away by more than one FWHM.
function refine_peak(nus, T, pk; winfrac = 0.8)
    hw = winfrac * pk.fwhm
    msk = abs.(nus .- pk.nu) .<= hw
    x = nus[msk]
    y = T[msk]
    if length(x) < 8
        return (nu = pk.nu, fwhm = pk.fwhm, peak = pk.peak, prom = pk.prom)
    end
    model = make_lorlin(pk.nu)
    p0 = [pk.prom, pk.nu, pk.fwhm, minimum(y), 0.0]
    local pars
    try
        fit = solve(NonlinearCurveFitProblem(model, p0, x, y))
        pars = coef(fit)
    catch
        return (nu = pk.nu, fwhm = pk.fwhm, peak = pk.peak, prom = pk.prom)
    end
    center = pars[2]
    width = abs(pars[3])
    if abs(center - pk.nu) > pk.fwhm || !isfinite(center)
        return (nu = pk.nu, fwhm = pk.fwhm, peak = pk.peak, prom = pk.prom)
    end
    (nu = center, fwhm = width, peak = pk.peak, prom = pk.prom)
end

# presmooth (a Gaussian FWHM in cm-1, 0 = off) applies only to peak FINDING:
# residual thickness-quadrature ripple on a broad envelope otherwise truncates
# the measured prominence at the ripple amplitude (the finder measures peak to
# nearest valley) and real humps get rejected. The Lorentzian refinement still
# fits the raw data.
function find_refined(nus, T; min_prom = 0.005, winfrac = 0.8, presmooth = 0.0)
    Ts = presmooth > 0 ? convolve_gaussian(nus, T; fwhm = presmooth) : T
    [refine_peak(nus, T, pk; winfrac) for pk in find_peaks(nus, Ts; min_prom)]
end

nearest_peak(pks, target) = pks[argmin(abs.([p.nu for p in pks] .- target))]

# Track modes across a time series of spectra by nearest-neighbor association
# to the previous step. Returns the position matrix (nt x nm), the t=0 FWHMs,
# per-mode local FSR (nearest-neighbor spacing at t=0), and unreliable flags
# (any association jump larger than half the local FSR).
function track_modes(nus, spectra; min_prom = 0.005, winfrac = 0.8, presmooth = 0.0)
    pk0 = find_refined(nus, spectra[1]; min_prom, winfrac, presmooth)
    pos0 = [p.nu for p in pk0]
    fwhm0 = [p.fwhm for p in pk0]
    nm = length(pos0)
    nt = length(spectra)
    fsr_local = fill(NaN, nm)
    for j in 1:nm
        ds = [abs(pos0[j] - pos0[i]) for i in 1:nm if i != j]
        fsr_local[j] = isempty(ds) ? NaN : minimum(ds)
    end
    M = fill(NaN, nt, nm)
    M[1, :] = pos0
    flags = falses(nm)
    for it in 2:nt
        pk = find_refined(nus, spectra[it]; min_prom, winfrac, presmooth)
        pos = [p.nu for p in pk]
        isempty(pos) && continue
        for j in 1:nm
            prev = M[it-1, j]
            isnan(prev) && continue
            i = argmin(abs.(pos .- prev))
            M[it, j] = pos[i]
            if abs(pos[i] - prev) > 0.5 * fsr_local[j]
                flags[j] = true
            end
        end
    end
    (positions = M, fwhm0 = fwhm0, fsr_local = fsr_local, flags = flags)
end

# nu_inf per mode: nearest refined peak in the x = 1 calibration spectrum to the
# mode's last tracked position.
function calibration_positions(nus, T_calib, last_positions; min_prom = 0.005, winfrac = 0.8,
                               presmooth = 0.0)
    pk = find_refined(nus, T_calib; min_prom, winfrac, presmooth)
    pos = [p.nu for p in pk]
    [isnan(lp) ? NaN : pos[argmin(abs.(pos .- lp))] for lp in last_positions]
end

# Emulated Hirai readout for one tracked mode: linear shift-to-conversion map
# with endpoint calibration, then second-order linearization y = 1/(1 - x_app)
# fitted as y = a + b t (b is kappa_app).
function readout(ts, nut, nu_inf)
    nu0 = nut[1]
    xa = (nu0 .- nut) ./ (nu0 - nu_inf)
    y = 1.0 ./ (1.0 .- xa)
    n = length(ts)
    st = sum(ts)
    sy = sum(y)
    stt = sum(abs2, ts)
    sty = sum(ts .* y)
    b = (n * sty - st * sy) / (n * stt - st^2)
    a = (sy - b * st) / n
    (kappa_app = b, intercept = a, x_app = xa, y = y, nu0 = nu0, nu_inf = nu_inf)
end

scenario_nbg(scenario, x) = scenario == "S1" ? NBG0 + DNBG * x : NBG0

# Plain-text CSV helpers (DelimitedFiles is not in the project environment).
function write_csv(path, header, rows)
    open(path, "w") do io
        println(io, header)
        for r in rows
            println(io, join(r, ","))
        end
    end
end

function read_setup(path)
    d = Dict{String, Float64}()
    for line in eachline(path)
        s = split(strip(line), ',')
        length(s) == 2 || continue
        v = tryparse(Float64, s[2])
        v === nothing && continue
        d[String(s[1])] = v
    end
    d
end

function write_tracked(path, ts, tr, nu_inf)
    labels = tr.positions[1, :]
    open(path, "w") do io
        println(io, "# tracked transmission-peak positions (cm-1); t in minutes")
        println(io, "# t=-1 row is the x=1 calibration spectrum (nu_inf per mode)")
        flagged = [string(round(labels[j], digits = 2)) for j in eachindex(labels) if tr.flags[j]]
        println(io, "# unreliable (association jump > half local FSR): " *
                    (isempty(flagged) ? "none" : join(flagged, " ")))
        println(io, "t," * join(["m$(round(l, digits = 2))" for l in labels], ","))
        for (i, t) in enumerate(ts)
            println(io, "$(t)," * join(string.(tr.positions[i, :]), ","))
        end
        println(io, "-1.0," * join(string.(nu_inf), ","))
    end
end

# Tracked-mode CSV: comment lines start with '#', header is t,m<pos>,...;
# the t = -1 row is the x = 1 calibration (nu_inf per mode).
function read_tracked(path)
    lines = [l for l in eachline(path) if !startswith(l, "#") && !isempty(strip(l))]
    hdr = split(lines[1], ',')
    labels = [parse(Float64, h[2:end]) for h in hdr[2:end]]
    ts = Float64[]
    rows = Vector{Float64}[]
    for l in lines[2:end]
        vals = parse.(Float64, split(l, ','))
        push!(ts, vals[1])
        push!(rows, vals[2:end])
    end
    M = reduce(vcat, [permutedims(r) for r in rows])
    (labels = labels, ts = ts, M = M)
end
