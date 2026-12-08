using UncertaintyQuantification

include(joinpath(@__DIR__, "settings.jl")) # DATASET, TEST_PERCENT, TAG, train_test_split, scaler

train, test = train_test_split()

output = OUTPUT # set in settings.jl
inputs = Symbol.(names(train, Not(output)))

# IPM not SCALED

@time ipm_not_scaled = IntervalPredictorModel(train, output, MonomialBasis(length(inputs), 1), inputs)
pred_ns = copy(test)
@time evaluate!(ipm_not_scaled, pred_ns)
lb, ub = getproperty.(pred_ns[!, output], :lb), getproperty.(pred_ns[!, output], :ub)
y = test[!, output]
inside = lb .<= y .<= ub

println("test coverage: ", mean(inside))
println("mean width:    ", mean(ub .- lb), " ", OUTPUT_UNIT)
println("β for ≥90% coverage: ", reliability(ipm_not_scaled, 0.1))

mkpath(SURROGATES_DIR)
jldsave(joinpath(SURROGATES_DIR, "ipm_not_scaled_$(TAG).jld2"); ipm_not_scaled, test, lb, ub)

# IPM scaled

# scale into [-1,1] all the inputs (min/max of the training set)
scale, lo, hi = scaler(train, inputs)

@time ipm_scaled = IntervalPredictorModel(scale(train), output, MonomialBasis(length(inputs), 1), inputs)

pred = scale(test)
@time evaluate!(ipm_scaled, pred)
lb, ub = getproperty.(pred[!, output], :lb), getproperty.(pred[!, output], :ub)
y = test[!, output]
inside = lb .<= y .<= ub

println("test coverage: ", mean(inside))
println("mean width:    ", mean(ub .- lb), " ", OUTPUT_UNIT)
println("β for ≥90% coverage: ", reliability(ipm_scaled, 0.1))

mkpath(SURROGATES_DIR)
jldsave(joinpath(SURROGATES_DIR, "ipm_scaled_$(TAG).jld2"); ipm_scaled, lo, hi, test, lb, ub)
