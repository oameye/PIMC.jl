# The figures of the thesis reproduction: each function reads the committed data in
# `thesis_data/` (written by the `thesis_*.jl` scripts) and draws the new result beside the
# figure of the thesis (`thesis_data/thesis/*.png`, 80 dpi renderings of the thesis figures),
# saves it in `thesis_figures/` and returns it. Nothing is run: the notebook
# `thesis_reproduction.ipynb` calls them and shows the tables of the summaries.
using DelimitedFiles, PIMC, Plots, PNGFiles, Printf

const DATA = joinpath(@__DIR__, "thesis_data")
const FIGURES = joinpath(@__DIR__, "thesis_figures")
gr(; fmt = :png, dpi = 70)
default(; framestyle = :box, grid = false, legendfontsize = 7, guidefontsize = 9, tickfontsize = 7, titlefontsize = 9)

"""A table of `thesis_data/name.csv` as a vector of named tuples (numbers parsed, other cells kept as strings)."""
function read_table(name)
    raw, header = readdlm(joinpath(DATA, name), ','; header = true)
    cols = Symbol.(vec(header))
    return [NamedTuple{Tuple(cols)}(Tuple(raw[i, :])) for i in axes(raw, 1)]
end

"""The thesis figure `name` as a plot panel."""
thesis_panel(name; title = "thesis") = plot(PNGFiles.load(joinpath(DATA, "thesis", "$name.png")); axis = nothing, framestyle = :none, title, aspect_ratio = :equal)

function save_figure(name, p)
    mkpath(FIGURES)
    savefig(p, joinpath(FIGURES, "$name.png"))
    return p
end

const COLORS = (:red, :blue, :green, :purple, :orange, :black)

"""Figures "Energy_trapped_boson" and "Energy_virial_trapped_boson": one boson in the trap, E against J and the pulls of both estimators from the exact finite-J energy."""
function figure_energy_trapped_boson()
    t = read_table("energy_trapped_boson.csv")
    Ts = sort(unique(r.T for r in t))
    left = plot(; xlabel = "J", ylabel = "E", title = "now: virial (•), thermodynamic (◦), exact finite J (dashed)", yscale = :log10, legend = :right)
    pulls = plot(; xlabel = "J", ylabel = "(E - exact)/error", title = "now: pulls, virial (•), thermodynamic (◦)", legend = false)
    for (i, T) in enumerate(Ts)
        rows = sort(filter(r -> r.T == T, t); by = r -> r.J)
        J = [r.J for r in rows]
        c = COLORS[i]
        plot!(left, J, [r.exact_finite_J for r in rows]; color = :black, ls = :dash, label = nothing)
        scatter!(left, J, [r.virial for r in rows]; yerror = [r.virial_error for r in rows], color = c, label = "T = $T", ms = 3)
        scatter!(left, J, [r.thermodynamic for r in rows]; yerror = [r.thermodynamic_error for r in rows], color = c, label = nothing, ms = 3, markershape = :circle, markerstrokecolor = c, markercolor = :white)
        scatter!(pulls, J, [(r.virial - r.exact_finite_J) / r.virial_error for r in rows]; color = c, ms = 3)
        scatter!(pulls, J, [(r.thermodynamic - r.exact_finite_J) / r.thermodynamic_error for r in rows]; color = c, ms = 3, markercolor = :white, markerstrokecolor = c)
    end
    hline!(pulls, [0.0]; color = :black, lw = 0.5)
    p = plot(thesis_panel("energy_virial"), left, pulls; layout = (1, 3), size = (1500, 380))
    return save_figure("energy_trapped_boson", p)
end

"""Figure "Energy_trapped_boson_varying_T": E of 2 to 5 bosons against T and the difference of the two estimators (the inset of the thesis)."""
function figure_energy_trapped_bosons_temperature()
    t = read_table("energy_trapped_bosons_temperature.csv")
    left = plot(; xscale = :log10, yscale = :log10, xlabel = "T", ylabel = "E", title = "now: virial (markers), exact finite J (lines)", legend = :topleft)
    diff = plot(; xscale = :log10, xlabel = "T", ylabel = "(E_thermodynamic - E_virial)", title = "now: estimator difference (errors added in quadrature)", legend = false)
    for (i, N) in enumerate(sort(unique(r.N for r in t)))
        rows = sort(filter(r -> r.N == N, t); by = r -> r.T)
        T = [r.T for r in rows]
        plot!(left, T, [r.exact_finite_J for r in rows]; color = COLORS[i], ls = :dash, label = nothing)
        scatter!(left, T, [r.virial for r in rows]; yerror = [r.virial_error for r in rows], color = COLORS[i], label = "N = $(Int(N))", ms = 3)
        scatter!(diff, T, [r.difference for r in rows]; yerror = [r.difference_error for r in rows], color = COLORS[i], ms = 3)
    end
    hline!(diff, [0.0]; color = :black, lw = 0.5)
    p = plot(thesis_panel("energy_varying_T"), left, diff; layout = (1, 3), size = (1500, 380))
    return save_figure("energy_trapped_bosons_temperature", p)
end

"""Figure "ground_state_density": the x-marginal of the density of five bosons at T = 0.03, the Gaussian fit and the ground state."""
function figure_ground_state_density()
    P = readdlm(joinpath(DATA, "ground_state_density_profile.csv"), ',')
    f = read_table("ground_state_density.csv")
    a, b = sum(r.a for r in f) / length(f), sum(r.b for r in f) / length(f)
    new = plot(P[:, 1], P[:, 2]; ribbon = P[:, 3], xlims = (-3, 3), label = "measured (8 seeds)", xlabel = "x", ylabel = "n", title = "now: a = $(round(a; digits = 4)), b = $(round(b; digits = 4))")
    plot!(new, x -> a * exp(-b * x^2), -3, 3; color = :red, label = "fit")
    plot!(new, x -> exp(-x^2) / sqrt(π), -3, 3; color = :black, ls = :dash, label = "ground state")
    p = plot(thesis_panel("ground_state_density"), new; layout = (1, 2), size = (1100, 380))
    return save_figure("ground_state_density", p)
end

"""Figure "log_Nz-Ng_plot_box": N_G/N_Z against the sector weight, for open/close at four temperatures (a) and insert/remove in four boxes (b)."""
function figure_sector_ratio()
    t = read_table("sector_ratio.csv")
    panels = []
    for (panel, label, title) in (("a", "T", "(a) open and close"), ("b", "L", "(b) insert and remove"))
        pl = plot(; xscale = :log10, yscale = :log10, xlabel = "sector weight w", ylabel = "N_G/N_Z", title, legend = :topleft)
        rows = filter(r -> r.panel == panel, t)
        for (i, v) in enumerate(sort(unique(r.parameter for r in rows)))
            r = sort(filter(x -> x.parameter == v, rows); by = x -> x.w)
            plot!(pl, [x.w for x in r], [x.predicted for x in r]; color = COLORS[i], label = nothing)
            scatter!(pl, [x.w for x in r], [x.ratio for x in r]; yerror = [x.ratio_error for x in r], color = COLORS[i], label = "$label = $v", ms = 3)
        end
        push!(panels, pl)
    end
    p = plot(thesis_panel("log_Nz_Ng"), panels...; layout = @layout([a; b c]), size = (1000, 900))
    return save_figure("sector_ratio", p)
end

"""Slope of log(N_G/N_Z) against log w, for each parameter of panel `panel`."""
function sector_slopes(panel)
    t = filter(r -> r.panel == panel, read_table("sector_ratio.csv"))
    return map(sort(unique(r.parameter for r in t))) do v
        r = filter(x -> x.parameter == v && x.ratio > 0, t)
        x, y = log.([q.w for q in r]), log.([q.ratio for q in r])
        mx, my = sum(x) / length(x), sum(y) / length(y)
        (; parameter = v, slope = sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2))
    end
end

"""Figure "energy_histogram_better": distribution of the thermodynamic energy of a free worldline under three move sets."""
function figure_energy_histogram()
    t = read_table("energy_histogram.csv")
    new = plot(; xlabel = "thermodynamic energy estimator", ylabel = "normalised frequency", title = "now", xlims = (-40, 40))
    for (i, m) in enumerate(unique(r.moves for r in t))
        r = filter(x -> x.moves == m, t)
        plot!(new, [(x.bin_low + x.bin_high) / 2 for x in r], [x.frequency for x in r]; color = COLORS[i], label = m)
    end
    p = plot(thesis_panel("energy_histogram"), new; layout = (1, 2), size = (1100, 380))
    return save_figure("energy_histogram", p)
end

"""Figure "diagonal_propagator": ρ_rel(r, r; τ) over its free value for the zero-range and the hard-disk model."""
function figure_diagonal_propagator()
    t = read_table("diagonal_propagator.csv")
    new = plot(; xlabel = "r", ylabel = "ρ_rel(r,r,τ)/ρ_rel,0", title = "now (τ = 0.1)", ylims = (0, 1.1), legend = :bottomright)
    for (i, g) in enumerate(sort(unique(r.g for r in t))), (model, ls) in (("contact", :solid), ("hard_disk", :dash))
        r = filter(x -> x.g == g && x.model == model, t)
        isempty(r) && continue
        plot!(new, [x.r for x in r], [x.ratio for x in r]; color = COLORS[i], ls, label = "g̃ = $g, $model")
    end
    p = plot(thesis_panel("diagonal_propagator"), new; layout = (1, 2), size = (1100, 380))
    return save_figure("diagonal_propagator", p)
end

"""Figure "Nheatmap": N along the chain at three couplings (a) and the mean N against μ and g̃ (b)."""
function figure_particle_number()
    tr = readdlm(joinpath(DATA, "particle_number_trace.csv"), ','; header = true)[1]
    a = plot(; xlabel = "N_MC", ylabel = "N", title = "(a) now, μ = 3", legend = :bottomright)
    for (i, g) in enumerate(sort(unique(tr[:, 1])))
        r = tr[tr[:, 1] .== g, :]
        plot!(a, r[:, 2], r[:, 3]; color = COLORS[i], label = "g̃ = $g")
    end
    t = read_table("particle_number.csv")
    gs, mus = sort(unique(r.g for r in t)), sort(unique(r.mu for r in t))
    H = [only(x.N for x in t if x.g == g && x.mu == μ) for g in gs, μ in mus]
    b = heatmap(mus, gs, H; colorbar_title = "N", xlabel = "μ", ylabel = "g̃", title = "(b) now, mean N (capacity 400)", color = :viridis, zscale = :log10)
    p = plot(thesis_panel("Nheatmap"), a, b; layout = @layout([a; b c]), size = (1000, 900))
    return save_figure("particle_number", p)
end

"""Figures "densityl25" and "densityl65": density maps at both couplings and three depths, thesis on the left. The new maps show the square root of the density, so that the rings stay visible next to the peaks."""
function figure_density(n; beta = 5, M = 40)
    box = n == 25 ? 20.0 : 2 * sqrt(65)
    panels = []
    for V in (10, 6, 4), (g, model) in ((2, "contact"), (20, "hard"))
        ρ = vec(readdlm(joinpath(DATA, "densityl$(n)_maps", "g$(g)_$(model)_beta$(beta)_M$(M)_V$(V)_rho.csv"), ','))
        nb = isqrt(length(ρ))
        Δ = box / nb
        x = range(-box / 2 + Δ / 2; step = Δ, length = nb)
        push!(panels, heatmap(x, x, permutedims(reshape(sqrt.(ρ), nb, nb)); aspect_ratio = 1, colorbar = false, color = :inferno, title = "√n, g̃ = $g ($model), V₀ = $V", xlims = (-8, 8), ylims = (-8, 8), titlefontsize = 7))
    end
    new = plot(panels...; layout = (3, 2))
    p = plot(thesis_panel("densityl$n"), new; layout = (1, 2), size = (1300, 900))
    return save_figure("densityl$n", p)
end

"""Local superfluid fraction map of the cold chains (β = 40) of the lattice of norm 65, with the density, for the depths and couplings run."""
function figure_local_superfluid(; n = 65, beta = 40, M = 320)
    box = 2 * sqrt(65)
    panels = []
    for V in (6, 4), (g, model) in ((2, "contact"), (20, "hard")), kind in ("rho", "sf")
        v = vec(readdlm(joinpath(DATA, "densityl$(n)_maps", "g$(g)_$(model)_beta$(beta)_M$(M)_V$(V)_$kind.csv"), ','))
        nb = isqrt(length(v))
        Δ = box / nb
        x = range(-box / 2 + Δ / 2; step = Δ, length = nb)
        push!(panels, heatmap(x, x, permutedims(reshape(v, nb, nb)); aspect_ratio = 1, color = kind == "rho" ? :inferno : :viridis, title = (kind == "rho" ? "n" : "ρ_s/ρ") * ", g̃ = $g, V₀ = $V", xlims = (-6, 6), ylims = (-6, 6), titlefontsize = 7))
    end
    p = plot(panels...; layout = (2, 4), size = (1500, 700))
    return save_figure("local_superfluid", p)
end

# ----- tables -------------------------------------------------------------------------

"""Markdown table from column names and rows (vectors of cells)."""
function markdown_table(header, rows)
    cell(x) = x isa AbstractFloat ? string(round(x; sigdigits = 4)) : string(x)
    lines = ["| " * join(header, " | ") * " |", "|" * join(fill("---", length(header)), "|") * "|"]
    append!(lines, ["| " * join(cell.(r), " | ") * " |" for r in rows])
    return join(lines, "\n")
end

"""Show a Markdown string as rich output."""
show_markdown(s) = display("text/markdown", s)

"""Value ± error as one cell, with the error to two significant digits in the last places of the value."""
function pm(value, error)
    (isnan(error) || error == 0) && return string(round(value; sigdigits = 4))
    d = max(0, 1 - floor(Int, log10(abs(error))))
    return Printf.format(Printf.Format("%." * string(d) * "f"), value) * "(" * string(round(Int, error * 10^d)) * ")"
end

"""Pulls (value - reference)/error of the energy tables: the number of points, the largest |pull|, and how many exceed two."""
function pull_summary(rows, value, error, reference)
    p = [(getproperty(r, value) - getproperty(r, reference)) / getproperty(r, error) for r in rows]
    return (; n = length(p), mean = sum(p) / length(p), max = maximum(abs, p), over2 = count(>(2), abs.(p)))
end

"""Summary table of the ring lattice of norm `n` from `thesis_data/densityl<n>_summary.csv`, for the cases of the list `which` of `(g, hard_core, beta, M)`."""
function density_table(n, which)
    t = read_table("densityl$(n)_summary.csv")
    rows = []
    for (g, hard, beta, M) in which, V in (10, 6, 4)
        r = filter(x -> x.g == g && x.hard_core == hard && x.beta == beta && x.M == M && x.V0 == V, t)
        isempty(r) && continue
        r = only(r)
        sf = r.superfluid_bound isa Number ? "< $(round(r.superfluid_bound; sigdigits = 2))" : pm(r.superfluid, max(r.superfluid_error, r.superfluid_binned_error))
        push!(rows, [Int(g), hard ? "hard disk" : "contact", Int(beta), Int(M), V, Int(r.seeds), pm(r.sites, r.sites_error), pm(r.rings, r.rings_error), pm(r.elsewhere, r.elsewhere_error), pm(r.leakage, r.leakage_error), pm(r.exchange, r.exchange_error), pm(r.energy_per_atom, r.energy_per_atom_error), sf])
    end
    return markdown_table(["g̃", "model", "β", "M", "V₀", "seeds", "sites", "rings", "elsewhere", "leakage", "exchange", "E/N", "ρ_s/ρ"], rows)
end

"""Figure "SRCfromto" (Ch. 3): the intensity of the optical lattices of the field norms 5, 13, 25 and 65, I = -V/V₀ of `OpticalLattice`, over [-10, 10]² in units of the wavelength."""
function figure_lattices()
    x = range(-10, 10; length = 301)
    panels = map((5, 13, 25, 65)) do n
        V = PIMC.OpticalLattice(-1.0, PIMC.lattice_angles(n))
        I = [-PIMC.potential(V, [xi, yi]) for yi in x, xi in x]
        heatmap(x, x, I; aspect_ratio = 1, color = :Greens, colorbar = false, title = "n = $n", xlims = (-10, 10), ylims = (-10, 10))
    end
    p = plot(thesis_panel("lattices"), plot(panels...; layout = (2, 2)); layout = (1, 2), size = (1300, 600))
    return save_figure("lattices", p)
end
