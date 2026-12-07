# Sensitivity campaign of the 1-layer model on SLURM: N OGS runs (constant viscosity) with the inputs
# sampled UNIFORMLY on the support of inputs_v3() (Latin hypercube), so every input range, and the whole
# envelope of the c_p and φ p-boxes, is covered evenly. For scatterplots and correlation measures
# (scripts/sensitivity/scatter_onelayer.jl), not for statistics of the outputs.
#
# Submit from the repository root: sbatch scripts/run_sensitivity_onelayer.sh
#
# Saves to data/datasets/<date>_onelayer_constVisc_v3uniform_lhs_<N>.jld2:
#   samples  inputs, `wells` (t, T_prod, p_prod, p_inj time series), outputs, `complete`, `Δp_end_bar`
#   data     inputs + crossing_year, thermal_energy, pump_energy, net_energy_gain, complete runs only

using Dates
using JLD2
using DataFrames
using UncertaintyQuantification

include(joinpath(@__DIR__, "..", "src", "model_onelayer.jl"))

const N_SAMPLES = 500
const VISC = "constVisc"
const cleanup = true   # false keeps the raw .vtu files (~650 MB per run)

const WORK_DIR = joinpath(RUNS_DIR, "onelayer_sensitivity_$(VISC)")

options = Dict(
    "job-name" => "sensitivity_onelayer",
    "account" => "andrea.perin",
    "ntasks" => "1",
    "cpus-per-task" => "1",
    "mem-per-cpu" => "2G",
)

slurm = SlurmInterface(
    options;
    throttle=29,
    extras=["module load OpenGeoSys", "export OMP_NUM_THREADS=1"],
)

ext = ogs_model(WORK_DIR; viscosity=VISC, cleanup=cleanup, scheduler=slurm)
models = [ext; postprocessing_models]

sampling_inputs = uniform_on_support(inputs_v3())
samples = sample(sampling_inputs, LatinHypercubeSampling(N_SAMPLES))
@time evaluate!(models, samples)

samples.complete = is_complete.(samples.wells)
samples.Δp_end_bar = [(w.p_inj[end] - w.p_prod[end]) / 1e5 for w in samples.wells]

input_names = [string(rv.name) for rv in sampling_inputs]
outputs = ["crossing_year", "thermal_energy", "pump_energy", "net_energy_gain"]
data = samples[samples.complete, [input_names; outputs]]

mkpath(DATASETS_DIR)
name = Dates.format(now(), "yyyy_mm_dd_HH_MM") * "_onelayer_$(VISC)_v3uniform_lhs_$(N_SAMPLES).jld2"
jldsave(joinpath(DATASETS_DIR, name); samples, data)
println(size(data, 1), " / ", N_SAMPLES, " complete runs saved to ", joinpath(DATASETS_DIR, name))
println("runs that never drop 1 K within 75 y (crossing_year = 75): ",
    count(>=(t_end / SECONDS_PER_YEAR - 1e-6), data.crossing_year))
