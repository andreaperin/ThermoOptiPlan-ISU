# Local run of the 1-layer model on N Sobol samples of the v2 inputs (middle layer, inputs_onelayer()),
# several OGS runs in parallel (one Julia worker per run). For a first overview of the outputs,
# default constant viscosity (constVisc, ~27 min per run on one core vs ~100 min for tempVisc).
#
#   N=32 WORKERS=8 julia --project=. scripts/run_local_onelayer.jl
#
# Settings (environment variables, all optional):
#   N          number of samples (a power of 2 for Sobol)  default 32
#   WORKERS    OGS runs at the same time                 default 8
#   VISCOSITY  constVisc or tempVisc                     default constVisc
#   OGS        path of the ogs binary                    default `ogs` on the PATH
#
# Saves to data/datasets/<date>_onelayer_<viscosity>_local_sobol_<N>.jld2:
#   samples  inputs, `wells` (t, T_prod, p_prod, p_inj time series) and the 4 outputs, all rows
#   data     inputs + crossing_year, thermal_energy, pump_energy, net_energy_gain, complete runs only

using Distributed

const N = parse(Int, get(ENV, "N", "32"))
const WORKERS = parse(Int, get(ENV, "WORKERS", "8"))
const VISC = get(ENV, "VISCOSITY", "constVisc")

ENV["OMP_NUM_THREADS"] = "1"   # one core per OGS run; inherited by the workers
addprocs(WORKERS; exeflags="--project=$(Base.active_project())")

const MODEL_FILE = joinpath(@__DIR__, "..", "src", "model_onelayer.jl")
@everywhere using UncertaintyQuantification
@everywhere include($MODEL_FILE)

using Dates, DataFrames, JLD2, Statistics

ext = ogs_model(joinpath(RUNS_DIR, "onelayer_local_$(VISC)"); viscosity=VISC, cleanup=true)
models = [ext; postprocessing_models]

samples = sample(inputs, SobolSampling(N))
println("$N samples, $VISC, $WORKERS runs in parallel, ogs = $OGS_CMD")
t = @elapsed evaluate!(models, samples)
println("done in ", round(t / 60, digits=1), " min")

input_names = [string(rv.name) for rv in inputs]
outputs = ["crossing_year", "thermal_energy", "pump_energy", "net_energy_gain"]
samples.complete = is_complete.(samples.wells)
samples.Δp_end_bar = [(w.p_inj[end] - w.p_prod[end]) / 1e5 for w in samples.wells]
data = samples[samples.complete, [input_names; outputs]]

println(size(data, 1), " / ", N, " runs complete")
println(describe(samples[samples.complete, [outputs; "Δp_end_bar"]], :mean, :std, :min, :max))
println("runs that never drop 1 K within 75 y: ", count(>=(t_end / SECONDS_PER_YEAR - 1e-6), data.crossing_year))

mkpath(DATASETS_DIR)
name = Dates.format(now(), "yyyy_mm_dd_HH_MM") * "_onelayer_$(VISC)_local_sobol_$(N).jld2"
jldsave(joinpath(DATASETS_DIR, name); samples, data)
println("saved to ", joinpath(DATASETS_DIR, name))
