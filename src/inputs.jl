# The 15 random inputs of the 3-layer model, one function per version of the distributions.
# Order and names match the dataset columns (see models/README.md for the layer naming).

using UncertaintyQuantification

"""
    inputs_v2()

Current per-layer distributions, used by scripts/3layers/run_samples.jl and for the v2 datasets (v2_128, v2_123).
"""
function inputs_v2()
    # Normal with σ = 10% of the nominal value, truncated at ±20% around it
    layer(nominal) = Truncated(Normal(nominal, 0.1 * nominal), 0.8 * nominal, 1.2 * nominal)

    λ = Truncated(Normal(2.38, 0.25), 0.75 * 2.38, 1.25 * 2.38) # ±25% window
    cp = Truncated(Normal(820, 80), 615, 1025)                 # ±25% window
    ρ = Truncated(Normal(2690, 100), 2400, 2800)               # ~±10% window

    return [
        RandomVariable(λ, :thermal_conductivity_sandstone1),
        RandomVariable(λ, :thermal_conductivity_sandstone2),
        RandomVariable(λ, :thermal_conductivity_sandstone3),
        RandomVariable(cp, :specific_heat_capacity_sandstone1),
        RandomVariable(cp, :specific_heat_capacity_sandstone2),
        RandomVariable(cp, :specific_heat_capacity_sandstone3),
        RandomVariable(ρ, :density_sandstone1),
        RandomVariable(ρ, :density_sandstone2),
        RandomVariable(ρ, :density_sandstone3),
        RandomVariable(layer(0.19), :sandstone_porosity_parameter_2),
        RandomVariable(layer(0.2), :sandstone_porosity_parameter_3),
        RandomVariable(layer(0.22), :sandstone_porosity_parameter_4),
        RandomVariable(layer(1.56e-13), :kappa_Sandstone_2),
        RandomVariable(layer(2.39e-13), :kappa_Sandstone_3),
        RandomVariable(layer(4.97e-13), :kappa_Sandstone_4),
    ]
end

"""
    inputs_onelayer()

The 5 random inputs of the 1-layer model (models/new_model): its sandstone is the middle layer of the 3-layer model (Sand_3), so these are the middle-layer RVs of `inputs_v2()`, same names.
"""
function inputs_onelayer()
    middle = (
        :thermal_conductivity_sandstone2, :specific_heat_capacity_sandstone2, :density_sandstone2,
        :sandstone_porosity_parameter_3, :kappa_Sandstone_3,
    )
    return filter(rv -> rv.name in middle, inputs_v2())
end

"""
    inputs_v3()

The 5 random inputs of the 1-layer model with Felix's data (decided 2026-12-07, see docs/onelayer_plan.md):
λ_s and κ as v2 (`inputs_onelayer()`), ρ_s narrower (GeneSys 2.69 ± 0.05 g/cm³), c_p and φ as p-boxes
(normal with an interval on the mean): c_p between the lab value at 20 °C (GeneSys, ≈ 740) and an in-situ
value at 70 °C (≈ 830), φ between GeneSys sidewall cores (17 %) and Kim / Burgwedel (20 %).
"""
function inputs_v3()
    v2 = Dict(rv.name => rv for rv in inputs_onelayer())
    return [
        v2[:thermal_conductivity_sandstone2],
        RandomVariable(ProbabilityBox{Normal}(Dict(:μ => Interval(740, 830), :σ => 40), 620, 950),
            :specific_heat_capacity_sandstone2),
        RandomVariable(Truncated(Normal(2690, 50), 2540, 2840), :density_sandstone2),
        RandomVariable(ProbabilityBox{Normal}(Dict(:μ => Interval(0.17, 0.20), :σ => 0.02), 0.11, 0.26),
            :sandstone_porosity_parameter_3),
        v2[:kappa_Sandstone_3],
    ]
end

# Support [lower, upper] of a random input: the truncation bounds of a truncated distribution, the
# bounds of a p-box.
support_bounds(rv::RandomVariable{<:ProbabilityBox}) = (rv.dist.lb, rv.dist.ub)
support_bounds(rv::RandomVariable) = (minimum(rv.dist), maximum(rv.dist))

"""
    uniform_on_support(inputs)

Same names, each input replaced by a uniform distribution on its support (`support_bounds`). Used to sample
the OGS runs for a sensitivity study: the whole range of every input is covered evenly, including the
whole envelope of the p-boxes, so any distribution inside the bounds can be evaluated afterwards.
"""
uniform_on_support(inputs) = [RandomVariable(Uniform(support_bounds(rv)...), rv.name) for rv in inputs]

"""
    inputs_v1()

Old distributions (before commit 6865b24), used for the v1 datasets (v1_969, v1_pce). Porosity and permeability share one window for all layers, with σ much larger than the window, so they are almost uniform; κ of the top and bottom layers has its nominal value outside the window.
"""
function inputs_v1()
    λ = Truncated(Normal(2.38, 0.25), 1.5675, 2.6125)
    cp = Truncated(Normal(820, 80), 615, 1025)
    ρ = Truncated(Normal(2690, 100), 2400, 2800)
    φ(nominal) = Truncated(Normal(nominal, 0.05), 0.18, 0.23)
    κ(nominal) = Truncated(Normal(nominal, 2.868e-13), 1.912e-13, 2.868e-13)

    return [
        RandomVariable(λ, :thermal_conductivity_sandstone1),
        RandomVariable(λ, :thermal_conductivity_sandstone2),
        RandomVariable(λ, :thermal_conductivity_sandstone3),
        RandomVariable(cp, :specific_heat_capacity_sandstone1),
        RandomVariable(cp, :specific_heat_capacity_sandstone2),
        RandomVariable(cp, :specific_heat_capacity_sandstone3),
        RandomVariable(ρ, :density_sandstone1),
        RandomVariable(ρ, :density_sandstone2),
        RandomVariable(ρ, :density_sandstone3),
        RandomVariable(φ(0.19), :sandstone_porosity_parameter_2),
        RandomVariable(φ(0.2), :sandstone_porosity_parameter_3),
        RandomVariable(φ(0.22), :sandstone_porosity_parameter_4),
        RandomVariable(κ(1.56e-13), :kappa_Sandstone_2),
        RandomVariable(κ(2.39e-13), :kappa_Sandstone_3),
        RandomVariable(κ(4.97e-13), :kappa_Sandstone_4),
    ]
end
