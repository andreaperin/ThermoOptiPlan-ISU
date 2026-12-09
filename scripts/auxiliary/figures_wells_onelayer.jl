# Well time series of one run of the 1-layer sensitivity campaign: production temperature T_prod(t) with the
# crossing year marked, and the pressure difference Δp(t) = p_inj − p_prod between the wells.
# The run shown is the one whose crossing year is closest to the median of the campaign.
#
#   julia --project=. scripts/auxiliary/figures_wells_onelayer.jl
#
# Saves FIGURES_DIR/<dataset>_wells_{T_prod,dp}.pdf

using JLD2, DataFrames, Statistics, Printf
using PGFPlotsX, LaTeXStrings

include(joinpath(@__DIR__, "..", "..", "src", "paths.jl"))

const DATASET = "2026_12_08_11_25_onelayer_constVisc_v3uniform_lhs_160"
const SECONDS_PER_YEAR = 365 * 24 * 60 * 60

samples = load(joinpath(DATASETS_DIR, DATASET * ".jld2"), "samples")
samples = samples[samples.complete, :]
k = argmin(abs.(samples.crossing_year .- median(samples.crossing_year)))
w, tc = samples.wells[k], samples.crossing_year[k]
println(@sprintf("run %d: crossing year %.1f y, net energy gain %.0f GWh", samples.sample_id[k], tc, samples.net_energy_gain[k]))

t = w.t ./ SECONDS_PER_YEAR
T0 = w.T_prod[1]
Δp = (w.p_inj .- w.p_prod) ./ 1e5

fig_T = @pgf Axis(
    {grid = "major", width = "7.5cm", height = "4.6cm", xmin = 0, xmax = 75, xlabel = "time [y]", ylabel = L"T_{prod}" * " [°C]", legend_pos = "south west", legend_style = "font=\\footnotesize"},
    Plot({thick, color = "red"}, Coordinates(t, w.T_prod)),
    LegendEntry(L"T_{prod}"),
    Plot({dashed, color = "black"}, Coordinates([0, 75], [T0 - 1, T0 - 1])),
    LegendEntry(L"T_{prod}(0) - 1\,\mathrm{K}"),
    Plot({only_marks, mark = "*", color = "black"}, Coordinates([tc], [T0 - 1])),
    LegendEntry(@sprintf("\$t_c = %.1f\$ y", tc)),
)

fig_dp = @pgf Axis(
    {grid = "major", width = "7.5cm", height = "4.6cm", xmin = 0, xmax = 75, xlabel = "time [y]", ylabel = L"\Delta p" * " [bar]", ymin = 0, ymax = 1.2 * maximum(Δp)},
    Plot({thick, color = "blue"}, Coordinates(t, Δp)),
)

mkpath(FIGURES_DIR)
for (name, fig) in (("T_prod", fig_T), ("dp", fig_dp))
    path = joinpath(FIGURES_DIR, "$(DATASET)_wells_$(name).pdf")
    PGFPlotsX.save(path, fig)
    println("saved ", path)
end
