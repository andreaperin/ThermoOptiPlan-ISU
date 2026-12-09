using UncertaintyQuantification
using Statistics

include(joinpath(@__DIR__, "settings.jl")) # DATASET, OUTPUT, TEST_PERCENT, TAG, train_test_split

# Gaussian process regression (UncertaintyQuantification.jl development version, AbstractGPs):
#   prior mean   constant c (tuned)
#   kernel       σ_f² · squared exponential with one length scale per input (ARD), all tuned
#   noise        σ² fixed at 1e-6 · var(y) (nugget for numerical stability; OGS is deterministic). Tuning it
#                fails for the crossing year: the function is almost linear, the length scales grow, σ² → 0
#                and the covariance matrix is no longer positive definite.
# Inputs standardized with the training mean and std (normalize = true); hyperparameters by maximum
# likelihood (LBFGS, 5 random restarts).
VARIANT = "sqexp_ard" # name of the variant in the file names

train, test = train_test_split()

output = OUTPUT # set in settings.jl
inputs = Symbol.(names(train, Not(output)))

y_train = train[!, output]
mean_prior = ConstMean(mean(y_train))
kernel = var(y_train) * with_lengthscale(SqExponentialKernel(), ones(length(inputs)))

println("GP ($VARIANT) on $DATASET, output $output: $(nrow(train)) training points, $(length(inputs)) inputs")
@time gp = GaussianProcess(train, output, inputs; mean=mean_prior, kernel=kernel,
    normalize=true, σ²=1.0e-6 * var(y_train), learn_noise=false)
println(gp)

# predict the test set: mean and variance in the columns <output>_mean, <output>_var
pred = test[:, inputs]
evaluate!(gp, pred; mean=true, variance=true)
ŷ = pred[!, Symbol(output, "_mean")]
σ̂ = sqrt.(pred[!, Symbol(output, "_var")])
y = test[!, output]

# errors on the test set [OUTPUT_UNIT]
err = ŷ .- y
rmse = sqrt(mean(err .^ 2))
maxerr = maximum(abs.(err))
r2 = 1 - sum(err .^ 2) / sum((y .- mean(y)) .^ 2)
# the GP also gives an uncertainty: fraction of test points inside ŷ ± 2σ̂ (≈ 95 % if it is calibrated)
coverage2σ = mean(abs.(err) .<= 2 .* σ̂)

println("test RMSE:      ", rmse, " ", OUTPUT_UNIT)
println("test max error: ", maxerr, " ", OUTPUT_UNIT)
println("test R²:        ", r2)
println("test points in ŷ ± 2σ: ", coverage2σ, " (mean σ = ", mean(σ̂), " ", OUTPUT_UNIT, ")")

mkpath(SURROGATES_DIR)
jldsave(joinpath(SURROGATES_DIR, "gp_$(VARIANT)_$(TAG).jld2"); gp, test, ŷ, σ̂, rmse, maxerr, r2, coverage2σ)
