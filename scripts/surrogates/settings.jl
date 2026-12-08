# Settings shared by ipm.jl, lbfm.jl, spline.jl and the figures in scripts/auxiliary:
# change them here, rerun the fit, then the figures.

using JLD2, DataFrames, Random

include(joinpath(@__DIR__, "..", "..", "src", "paths.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "inputs.jl")) # inputs_v1(), inputs_v2(), inputs_v3()

# Datasets of the 1-layer model: short name => file in data/datasets (table `data`, 5 inputs + 4 outputs).
# Any other name is a 3-layer dataset: data/datasets/dataset_3layers_<DATASET>.jld2 (table `df`).
const ONELAYER_FILES = Dict(
    "onelayer_constVisc_160" => "2026_12_08_11_25_onelayer_constVisc_v3uniform_lhs_160.jld2",
)

DATASET = "onelayer_constVisc_160" # 1-layer: a key of ONELAYER_FILES; 3-layer: v1_969, v1_pce, v2_123, v2_128
OUTPUT = Symbol(get(ENV, "OUTPUT", "crossing_year")) # or OUTPUT=net_energy_gain julia ...; 1-layer: crossing_year, net_energy_gain, thermal_energy, pump_energy; 3-layer: crossing_year
TEST_PERCENT = 20  # % of the runs kept for testing
SEED = 1           # same seed -> same train/test split for every surrogate

is_onelayer() = haskey(ONELAYER_FILES, DATASET)

# name and unit of each output, for printed errors and axis labels
const OUTPUT_LABELS = Dict(
    :crossing_year => ("crossing year", "y"),
    :net_energy_gain => ("net energy gain", "GWh"),
    :thermal_energy => ("thermal energy", "GWh"),
    :pump_energy => ("pump energy", "GWh"),
)
OUTPUT_NAME, OUTPUT_UNIT = OUTPUT_LABELS[OUTPUT]

# in the names of the saved surrogates and figures (3-layer: as before, they have only crossing_year)
TAG = is_onelayer() ? "$(DATASET)_$(OUTPUT)_test$(TEST_PERCENT)" : "$(DATASET)_test$(TEST_PERCENT)"

"""
    load_dataset()

The runs of `DATASET` as a table of the input columns and the column `OUTPUT` only, so the surrogate
scripts can take every column except the output as an input.
"""
function load_dataset()
    if is_onelayer()
        data = load(joinpath(DATASETS_DIR, ONELAYER_FILES[DATASET]), "data")
        return data[:, [string.(getfield.(input_distributions(), :name)); string(OUTPUT)]]
    end
    OUTPUT == :crossing_year || error("3-layer datasets have only crossing_year, not $OUTPUT")
    return load(joinpath(DATASETS_DIR, "dataset_3layers_$(DATASET).jld2"), "df")
end

"""
    train_test_split()

Load the dataset `DATASET` (inputs and `OUTPUT`) and return `(train, test)`, with `TEST_PERCENT` % of the runs in `test`.
"""
function train_test_split()
    df = load_dataset()
    Random.seed!(SEED)
    idx = shuffle(1:size(df, 1))
    ntest = round(Int, TEST_PERCENT / 100 * size(df, 1))
    return df[idx[(ntest + 1):end], :], df[idx[1:ntest], :]
end

function scaler(train, inputs)
    lo = Dict(c => minimum(train[!, c]) for c in inputs)
    hi = Dict(c => maximum(train[!, c]) for c in inputs)
    function scale(d)
        s = copy(d)
        for c in inputs
            s[!, c] = 2 .* (d[!, c] .- lo[c]) ./ (hi[c] .- lo[c]) .- 1
        end
        return s
    end
    return scale, lo, hi
end

"""
    input_distributions()

The input random variables the dataset `DATASET` was sampled from: for the 1-layer datasets uniform on the
supports of `inputs_v3()` (5 inputs); for the 3-layer ones `inputs_v1()` (v1) or `inputs_v2()` (v2), 15 inputs.
"""
function input_distributions()
    is_onelayer() && return uniform_on_support(inputs_v3())
    return startswith(DATASET, "v1") ? inputs_v1() : inputs_v2()
end
