# Plots of the Gaussian processes fitted by scripts/surrogates/gp.jl (run that first).
# Dataset, output and test split come from scripts/surrogates/settings.jl, as for the fit.

using UncertaintyQuantification
using PGFPlotsX, LaTeXStrings
using Printf

include(joinpath(@__DIR__, "..", "surrogates", "settings.jl")) # DATASET, OUTPUT, TEST_PERCENT, TAG

"""
    plot_gp(file; name)

Parity and error plots of the GP saved in `file` (with `test`, `ŷ`, `σ̂`, `rmse`, `r2`, `coverage2σ`).
Both show the GP uncertainty as ± 2σ̂ error bars. `name` goes in the titles. The PDFs are saved in
FIGURES_DIR as `<file name>_<plot>.pdf`.
"""
function plot_gp(file::String; name::String)
    res = load(file)
    gp, test, ŷ, σ̂ = res["gp"], res["test"], res["ŷ"], res["σ̂"]
    prefix = joinpath(FIGURES_DIR, splitext(basename(file))[1])
    mkpath(FIGURES_DIR)

    y = test[!, gp.output]
    err = ŷ .- y

    # 1. Parity plot: OGS value vs GP mean, with ± 2σ̂ error bars
    lo_, hi_ = minimum([ŷ .- 2σ̂; y]), maximum([ŷ .+ 2σ̂; y])
    pad = 0.02 * (hi_ - lo_) # margin around the points
    ymin, ymax = lo_ - pad, hi_ + pad
    p_parity = @pgf Axis(
        {
            title = "GP $name - RMSE $(@sprintf("%.3g", res["rmse"])) $OUTPUT_UNIT, \$R^2\$ $(round(res["r2"], digits = 6))",
            xlabel = "$OUTPUT_NAME OGS [$OUTPUT_UNIT]",
            ylabel = "$OUTPUT_NAME GP [$OUTPUT_UNIT]",
            grid = "major",
            xticklabel_style = "/pgf/number format/1000 sep={}",
            yticklabel_style = "/pgf/number format/1000 sep={}",
            xmin = ymin, xmax = ymax, ymin = ymin, ymax = ymax,
        },
        Plot(
            {only_marks, mark_size = "1pt", color = "blue", "error bars/y dir" = "both", "error bars/y explicit"},
            Coordinates(y, ŷ; yerror = 2 .* σ̂),
        ),
        Plot({dashed, color = "black"}, Coordinates([(ymin, ymin), (ymax, ymax)])),
    )
    PGFPlotsX.save(prefix * "_parity.pdf", p_parity)

    # 2. Error (GP - OGS) with ± 2σ̂, test points sorted by OGS value (same x axis as the other surrogates)
    order = sortperm(y)
    k = 1:length(y)
    p_err = @pgf Axis(
        {
            title = "GP $name: prediction minus OGS value, $(round(Int, 100 * res["coverage2σ"]))\\% of the test points within \$\\pm 2\\hat\\sigma\$",
            xlabel = "test sample (sorted by OGS value)",
            ylabel = "GP - OGS [$OUTPUT_UNIT]",
            grid = "major",
            xticklabel_style = "/pgf/number format/1000 sep={}",
            yticklabel_style = "/pgf/number format/1000 sep={}",
            legend_pos = "outer north east",
        },
        Plot(
            {only_marks, mark_size = "1pt", color = "blue", "error bars/y dir" = "both", "error bars/y explicit"},
            Coordinates(k, err[order]; yerror = 2 .* σ̂[order]),
        ),
        LegendEntry(L"test points $\pm 2\hat\sigma$"),
        Plot({thick, color = "black"}, Coordinates([1, length(y)], [0, 0])),
        LegendEntry("OGS value"),
        Plot({dashed, color = "red"}, Coordinates([1, length(y)], [res["rmse"], res["rmse"]])),
        LegendEntry(L"\pm \mathrm{RMSE}"),
        Plot({dashed, color = "red", forget_plot}, Coordinates([1, length(y)], [-res["rmse"], -res["rmse"]])),
    )
    PGFPlotsX.save(prefix * "_error.pdf", p_err)

    return println("saved ", prefix, "_{parity,error}.pdf")
end

for file in filter(f -> startswith(f, "gp_") && endswith(f, "_$(TAG).jld2"), readdir(SURROGATES_DIR))
    variant = replace(file, "gp_" => "", "_$(TAG).jld2" => "")
    plot_gp(joinpath(SURROGATES_DIR, file); name = "$(replace(variant, "_" => " ")), $(replace(DATASET, "_" => " ")), test $(TEST_PERCENT)\\%")
end
