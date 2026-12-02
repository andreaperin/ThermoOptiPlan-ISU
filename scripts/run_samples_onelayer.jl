# Run the 1-layer OGS model on N Sobol samples (on SLURM) and save inputs + outputs.
# Outputs: crossing_year [y], thermal_energy, pump_energy, net_energy_gain [GWh]. The raw well
# series (`wells`: t, T_prod, p_prod, p_inj) are kept, so the performances can be recomputed later
# (e.g. another η_pump or time horizon) without rerunning OGS.

using Dates
using JLD2
using DataFrames
using UncertaintyQuantification

include(joinpath(@__DIR__, "..", "src", "model_onelayer.jl"))

const N_SAMPLES = 128
const cleanup = true   # false keeps the raw .vtu files

const WORK_DIR = joinpath(RUNS_DIR, "onelayer_irz")

options = Dict(
    "job-name" => "run_samples_onelayer",
    "account" => "andrea.perin",
    "ntasks" => "1",
    "cpus-per-task" => "1",
    "mem-per-cpu" => "2G"
)

slurm = SlurmInterface(
    options;
    throttle=29,
    extras=["module load OpenGeoSys", "export OMP_NUM_THREADS=1"],
)

ext = ogs_model(WORK_DIR; cleanup=cleanup, scheduler=slurm)
models = [ext; postprocessing_models]

samples = sample(inputs, SobolSampling(N_SAMPLES))
@time evaluate!(models, samples)

input_names = [string(rv.name) for rv in inputs]
outputs = ["crossing_year", "thermal_energy", "pump_energy", "net_energy_gain"]
data = samples[.!isnan.(samples.net_energy_gain), [input_names; outputs]]

mkpath(DATASETS_DIR)
name = Dates.format(now(), "yyyy_mm_dd_HH_MM") * "_onelayer_" * VISCOSITY * "_sobol_" * string(N_SAMPLES) * ".jld2"
jldsave(joinpath(DATASETS_DIR, name); samples, data)
println(size(data, 1), " / ", N_SAMPLES, " complete runs saved to ", joinpath(DATASETS_DIR, name))
