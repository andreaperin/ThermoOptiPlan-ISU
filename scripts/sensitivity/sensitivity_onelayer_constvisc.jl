# Scatterplots of the 1-layer sensitivity campaign (160 constVisc runs, inputs uniform on the supports of
# inputs_v3()): every output against every input, one plot (one PDF) per input and output, and
# sensitivity measures computed from the same runs:
#   Pearson   linear correlation of input and output
#   Spearman  correlation of the ranks: also catches monotone nonlinear effects
#   SRC²      squared standardized regression coefficient of a linear fit of the output on all inputs;
#             a share of the output variance only if the fit's R² ≈ 1
#   SRRC²     the same on ranks (with the rank fit's R²): use it when the linear R² is low
# The inputs are sampled uniformly on their supports, so the measures describe each input over its whole
# range, not under the v3 distributions.
#
#   julia --project=. scripts/sensitivity/sensitivity_onelayer_constvisc.jl
#
# Saves FIGURES_DIR/<dataset>_scatter/<output>_vs_<input>.pdf (4 outputs × 5 inputs = 20 files) and
#       SENSITIVITY_DIR/<dataset>_measures.jld2 (table `measures`)

using JLD2, DataFrames, Statistics, Printf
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

ranks(x) = invperm(sortperm(x))   # continuous values: no ties
spearman(x, y) = cor(ranks(x), ranks(y))

# standardized regression coefficients of y on all columns of X, and the R² of the fit
function src(X, y)
    Z = (X .- mean(X; dims=1)) ./ std(X; dims=1)
    A = [ones(size(Z, 1)) Z]
    β = A \ y
    r2 = 1 - sum((y .- A * β) .^ 2) / sum((y .- mean(y)) .^ 2)
    return β[2:end] ./ std(y), r2
end

input_names = first.(INPUTS)
X = Matrix(data[:, input_names])
Xr = mapslices(ranks, X; dims=1)

measures = DataFrame()
for (output, _) in OUTPUTS
    y = data[!, output]
    s, r2 = src(X, y)
    sr, r2_rank = src(Xr, Float64.(ranks(y)))
    for (i, input) in enumerate(input_names)
        push!(measures, (output=output, input=input, pearson=cor(X[:, i], y), spearman=spearman(X[:, i], y),
            SRC=s[i], SRC2=s[i]^2, R2=r2, SRRC=sr[i], SRRC2=sr[i]^2, R2_rank=r2_rank))
    end
end

for (output, _) in OUTPUTS
    m = measures[measures.output.==output, :]
    @printf("\n%s   (R² = %.4f, Σ SRC² = %.3f;  rank R² = %.4f, Σ SRRC² = %.3f)\n",
        output, m.R2[1], sum(m.SRC2), m.R2_rank[1], sum(m.SRRC2))
    @printf("  %-36s %9s %9s %9s %9s\n", "input", "Pearson", "Spearman", "SRC²", "SRRC²")
    for r in eachrow(sort(m, :SRC2; rev=true))
        @printf("  %-36s %9.3f %9.3f %9.3f %9.3f\n", r.input, r.pearson, r.spearman, r.SRC2, r.SRRC2)
    end
end

mkpath(SENSITIVITY_DIR)
jldsave(joinpath(SENSITIVITY_DIR, "$(DATASET)_measures.jld2"); measures)
println("\nsaved ", joinpath(SENSITIVITY_DIR, "$(DATASET)_measures.jld2"))

out_dir = joinpath(FIGURES_DIR, "$(DATASET)_scatter")
mkpath(out_dir)
for (output, ylabel) in OUTPUTS, (input, xlabel, scale) in INPUTS
    fig = @pgf Axis(
        {
            xlabel = xlabel,
            ylabel = ylabel,
            grid = "major",
            width = "7cm",
            height = "6cm",
            scaled_x_ticks = false,
            xticklabel_style = "/pgf/number format/fixed, /pgf/number format/1000 sep={}",
            yticklabel_style = "/pgf/number format/1000 sep={}",
        },
        Plot({only_marks, mark_size = "0.8pt", color = "blue", opacity = 0.6},
            Coordinates(scale .* data[!, input], data[!, output])),
    )
    path = joinpath(out_dir, "$(output)_vs_$(input).pdf")
    PGFPlotsX.save(path, fig)
    println("saved ", path)
end
