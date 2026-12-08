# Scatterplots of the 1-layer sensitivity campaign (160 constVisc runs, inputs uniform on the supports of
# inputs_v3()): every output against every input, one row of 5 panels per output.
#
#   julia --project=. scripts/sensitivity/scatter_onelayer.jl
#
# Saves FIGURES_DIR/<dataset>_scatter_<output>.pdf

using JLD2, DataFrames
using PGFPlotsX, LaTeXStrings

include(joinpath(@__DIR__, "..", "..", "src", "paths.jl"))

const DATASET = "2026_12_08_11_25_onelayer_constVisc_v3uniform_lhs_160"

const OUTPUTS = [
    (:crossing_year, "crossing year (\$\\Delta T\$ = 1 K) [y]"),
    (:net_energy_gain, "net energy gain [GWh]"),
    (:thermal_energy, "thermal energy [GWh]"),
    (:pump_energy, "pump energy [GWh]"),
]

# name, axis label, scale factor for plotting
const INPUTS = [
    (:thermal_conductivity_sandstone2, "\$\\lambda_s\$ [W/(m K)]", 1.0),
    (:specific_heat_capacity_sandstone2, "\$c_p\$ [J/(kg K)]", 1.0),
    (:density_sandstone2, "\$\\rho_s\$ [kg/m\$^3\$]", 1.0),
    (:sandstone_porosity_parameter_3, "\$\\phi\$ [-]", 1.0),
    (:kappa_Sandstone_3, "\$\\kappa\$ [mD]", 1 / 9.869233e-16),  # m² → mD
]

data = load(joinpath(DATASETS_DIR, DATASET * ".jld2"), "data")
println(nrow(data), " runs from ", DATASET)

mkpath(FIGURES_DIR)
for (output, ylabel) in OUTPUTS
    panels = map(enumerate(INPUTS)) do (i, (input, xlabel, scale))
        @pgf Axis(
            {
                xlabel = xlabel,
                ylabel = i == 1 ? ylabel : "",
                grid = "major",
                width = "5.2cm",
                height = "5.2cm",
                scaled_x_ticks = false,
                xticklabel_style = "/pgf/number format/fixed",
            },
            Plot({only_marks, mark_size = "0.6pt", color = "blue", opacity = 0.6},
                Coordinates(scale .* data[!, input], data[!, output])),
        )
    end
    fig = @pgf GroupPlot({group_style = {group_size = "5 by 1", horizontal_sep = "1.2cm"}}, panels...)
    path = joinpath(FIGURES_DIR, "$(DATASET)_scatter_$(output).pdf")
    PGFPlotsX.save(path, fig)
    println("saved ", path)
end
