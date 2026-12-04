# Local timing run of the 1-layer model: N samples from the v2 input distributions (middle layer,
# inputs_onelayer()), the same samples for both viscosity variants, one OGS run after the other.
# Prints and saves the wall time of every run and its outputs.
#   OGS=/path/to/ogs N=2 julia --project=. scripts/run_timing_onelayer.jl
# (OGS defaults to `ogs` on the PATH, N to 2)

using DataFrames, JLD2, Random, Statistics

include(joinpath(@__DIR__, "..", "src", "model_onelayer.jl"))

const N = parse(Int, get(ENV, "N", "2"))
const VARIANTS = ["tempVisc", "constVisc"]
const WORK_DIR = joinpath(RUNS_DIR, "onelayer_timing")

ENV["OMP_NUM_THREADS"] = "1"   # as on the cluster

Random.seed!(1)
samples = sample(inputs, N)
input_names = [rv.name for rv in inputs]

results = DataFrame()
for v in VARIANTS, i in 1:N
    row = samples[i:i, input_names]
    models = [ogs_model(joinpath(WORK_DIR, v); viscosity=v, cleanup=true); postprocessing_models]
    t = @elapsed evaluate!(models, row)
    w = row.wells[1]
    push!(results, (viscosity=v, sample=i, minutes=t / 60, complete=is_complete(w),
        crossing_year=row.crossing_year[1], thermal_energy=row.thermal_energy[1],
        pump_energy=row.pump_energy[1], net_energy_gain=row.net_energy_gain[1],
        Δp_end_bar=(w.p_inj[end] - w.p_prod[end]) / 1e5, wells=w); promote=true)
    println(v, " sample ", i, ": ", round(t / 60, digits=1), " min, crossing year ",
        round(row.crossing_year[1], digits=1), ", E_net ", round(row.net_energy_gain[1], digits=1), " GWh")
end

println()
println(samples[:, input_names])
println(results[:, Not(:wells)])
println(combine(groupby(results, :viscosity), :minutes => mean => :mean_minutes))

mkpath(WORK_DIR)
jldsave(joinpath(WORK_DIR, "timing_N$(N).jld2"); samples, results)
