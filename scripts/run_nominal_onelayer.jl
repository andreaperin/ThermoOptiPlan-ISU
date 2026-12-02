# Smoke test of the 1-layer model: one OGS run with the nominal values (μ of the RVs) through the
# full UQ.jl chain (template -> OGS -> well series -> crossing year and energy balance).
# Needs a working `ogs` on the PATH. Run from the repository root:
#   julia --project=. scripts/run_nominal_onelayer.jl

using DataFrames, JLD2

include(joinpath(@__DIR__, "..", "src", "model_onelayer.jl"))

const WORK_DIR = joinpath(RUNS_DIR, "onelayer_irz_nominal")

nominal = DataFrame([rv.name => [rv.dist.untruncated.μ] for rv in inputs])
models = [ogs_model(WORK_DIR; cleanup=false); postprocessing_models]

@time evaluate!(models, nominal)

w = nominal.wells[1]
println("output times: ", length(w.t), ", last t = ", w.t[end] / SECONDS_PER_YEAR, " y (complete: ", is_complete(w), ")")
println("T_prod: ", round(w.T_prod[1], digits=2), " -> ", round(w.T_prod[end], digits=2), " °C")
println("Δp = p_inj - p_prod at the end: ", round((w.p_inj[end] - w.p_prod[end]) / 1e5, digits=1), " bar")
println("crossing year:   ", nominal.crossing_year[1])
println("thermal energy:  ", nominal.thermal_energy[1], " GWh")
println("pump energy:     ", nominal.pump_energy[1], " GWh")
println("net energy gain: ", nominal.net_energy_gain[1], " GWh")

jldsave(joinpath(WORK_DIR, "nominal_result.jld2"); nominal)
