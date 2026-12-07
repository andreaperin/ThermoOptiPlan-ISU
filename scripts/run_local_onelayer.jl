# Local run of the 1-layer model: N OGS runs, several in parallel (one Julia worker per run), in chunks.
# The design (all N input samples) is drawn once and saved; every chunk is saved when it is done, so the
# script can be stopped and started again: finished chunks are skipped. At the end all chunks are
# combined into one dataset.
#
#   N=500 WORKERS=10 julia --project=. scripts/run_local_onelayer.jl
#
# Settings (environment variables, all optional):
#   INPUTS     v3uniform: uniform on the supports of inputs_v3(), Latin hypercube (the sensitivity
#                         campaign, same as scripts/run_sensitivity_onelayer.jl on the cluster)
#              v2:        inputs_onelayer() (v2 middle layer), Sobol           default v3uniform
#   N          number of samples                                               default 500
#   WORKERS    OGS runs at the same time (≤ 12 physical cores)                 default 8
#   CHUNK      runs per saved chunk                                            default 4 × WORKERS
#   VISCOSITY  constVisc or tempVisc                                           default constVisc
#   OGS        path of the ogs binary                                          default `ogs` on the PATH
#
# Files: data/runs/onelayer_local_<viscosity>_<inputs>_<N>/ design.jld2 and chunk_<k>.jld2 (kept, for
# restarts); at the end data/datasets/<date>_onelayer_<viscosity>_<inputs>_<sampling>_<N>.jld2 with
#   samples  inputs, `wells` (t, T_prod, p_prod, p_inj time series), the 4 outputs, `complete`, `Δp_end_bar`
#   data     inputs + crossing_year, thermal_energy, pump_energy, net_energy_gain, complete runs only

using Distributed

const N = parse(Int, get(ENV, "N", "500"))
const WORKERS = parse(Int, get(ENV, "WORKERS", "8"))
const CHUNK = parse(Int, get(ENV, "CHUNK", string(4 * WORKERS)))
const VISC = get(ENV, "VISCOSITY", "constVisc")
const INPUTS = get(ENV, "INPUTS", "v3uniform")
INPUTS in ("v3uniform", "v2") || error("INPUTS must be v3uniform or v2, not $INPUTS")

ENV["OMP_NUM_THREADS"] = "1"   # one core per OGS run; inherited by the workers
addprocs(WORKERS; exeflags="--project=$(Base.active_project())")

const MODEL_FILE = joinpath(@__DIR__, "..", "src", "model_onelayer.jl")
@everywhere using UncertaintyQuantification
@everywhere include($MODEL_FILE)

using Dates, DataFrames, JLD2, Random, Statistics

const SAMPLING = INPUTS == "v3uniform" ? "lhs" : "sobol"
const RUN_DIR = joinpath(RUNS_DIR, "onelayer_local_$(VISC)_$(INPUTS)_$(N)")
mkpath(RUN_DIR)

# 1. design: drawn once, reused on restart
design_file = joinpath(RUN_DIR, "design.jld2")
if isfile(design_file)
    design = load(design_file, "design")
    println("design loaded from $design_file")
else
    Random.seed!(2026)
    design = INPUTS == "v3uniform" ?
             sample(uniform_on_support(inputs_v3()), LatinHypercubeSampling(N)) :
             sample(inputs_onelayer(), SobolSampling(N))
    jldsave(design_file; design)
    println("design of $N samples saved to $design_file")
end
input_names = names(design)

# 2. chunks: skip the ones already saved
ext = ogs_model(joinpath(RUN_DIR, "ogs"); viscosity=VISC, cleanup=true)
models = [ext; postprocessing_models]
ranges = [i:min(i + CHUNK - 1, N) for i in 1:CHUNK:N]
chunk_file(k) = joinpath(RUN_DIR, "chunk_$(lpad(k, 3, '0')).jld2")

println("$N samples ($INPUTS, $SAMPLING), $VISC, $WORKERS runs in parallel, $(length(ranges)) chunks of ≤ $CHUNK, ogs = $OGS_CMD")
for (k, r) in enumerate(ranges)
    if isfile(chunk_file(k))
        println("chunk $k/$(length(ranges)) (samples $(first(r))–$(last(r))): already done")
        continue
    end
    part = design[r, :]
    t = @elapsed evaluate!(models, part)
    part.sample_id = collect(r)
    jldsave(chunk_file(k); part)
    println(Dates.format(now(), "dd.mm. HH:MM"), "  chunk $k/$(length(ranges)) (samples $(first(r))–$(last(r))) done in ",
        round(t / 60, digits=1), " min, $(count(is_complete, part.wells)) / $(length(r)) complete")
end

# 3. combine
samples = reduce(vcat, [load(chunk_file(k), "part") for k in eachindex(ranges)])
samples.complete = is_complete.(samples.wells)
samples.Δp_end_bar = [(w.p_inj[end] - w.p_prod[end]) / 1e5 for w in samples.wells]
outputs = ["crossing_year", "thermal_energy", "pump_energy", "net_energy_gain"]
data = samples[samples.complete, [input_names; outputs]]

println(size(data, 1), " / ", N, " runs complete")
println(describe(samples[samples.complete, [outputs; "Δp_end_bar"]], :mean, :std, :min, :max))
println("runs that never drop 1 K within 75 y: ", count(>=(t_end / SECONDS_PER_YEAR - 1e-6), data.crossing_year))

mkpath(DATASETS_DIR)
name = Dates.format(now(), "yyyy_mm_dd_HH_MM") * "_onelayer_$(VISC)_$(INPUTS)_$(SAMPLING)_$(N).jld2"
jldsave(joinpath(DATASETS_DIR, name); samples, data)
println("saved to ", joinpath(DATASETS_DIR, name))
