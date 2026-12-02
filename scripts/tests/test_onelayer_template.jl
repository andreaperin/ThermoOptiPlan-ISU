# Checks the 1-layer OGS template (models/new_model) without running OGS:
#   1. rendering it with the nominal values (μ of the RVs) puts Kim's original values back
#      (up to number formatting, 820 vs 820.0); the full diff against Kim's file is in git;
#   2. rendering it with random samples leaves no placeholder and puts each sample value
#      in the right XML element.
# Rendering uses UQ.jl's own makedirectory, i.e. the same code path as a real ExternalModel run.

using UncertaintyQuantification, DataFrames, Random, Test

include(joinpath(@__DIR__, "..", "..", "src", "paths.jl"))
include(joinpath(@__DIR__, "..", "..", "src", "inputs.jl"))

const TEMPLATE_DIR = joinpath(MODELS_DIR, "new_model")
# Kim's values in the original .prj files (2026-11), i.e. what the placeholders replaced
const KIM = Dict(:thermal_conductivity_sandstone2 => 2.38, :specific_heat_capacity_sandstone2 => 820.0,
    :density_sandstone2 => 2690.0, :sandstone_porosity_parameter_3 => 0.2, :kappa_Sandstone_3 => 2.39e-13)
const VARIANTS = ["tempVisc", "constVisc"]

inputs = inputs_onelayer()
names_in = [rv.name for rv in inputs]

# render `prj` from the template with the values in `row` into a temporary folder
function render(prj, row)
    m = ExternalModel(TEMPLATE_DIR, prj, Extractor(_ -> 0.0, :dummy), Solver("ogs", prj))
    dir = mktempdir()
    UncertaintyQuantification.makedirectory(m, row, dir)
    return read(joinpath(dir, prj), String)
end

numbers(line) = [parse(Float64, m.match) for m in eachmatch(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", line)]

@testset "1-layer template" begin
    @test length(inputs) == 5
    @test Set(names_in) == Set([:thermal_conductivity_sandstone2, :specific_heat_capacity_sandstone2,
        :density_sandstone2, :sandstone_porosity_parameter_3, :kappa_Sandstone_3])

    nominal = DataFrame([rv.name => [rv.dist.untruncated.μ] for rv in inputs])

    for v in VARIANTS
        prj = "BW_One_Andrea_$(v).prj"
        template = read(joinpath(TEMPLATE_DIR, prj), String)
        @testset "$v: placeholders" begin
            found = Set(Symbol(m.captures[1]) for m in eachmatch(r"\{\{\{ :(\w+) \}\}\}", template))
            @test found == Set(names_in)
            @test count("{{{", template) == 5
        end

        @testset "$v: nominal render == Kim's values" begin
            @test Dict(r => nominal[1, r] for r in names_in) == KIM
            rendered = split(render(prj, nominal[1, :]), '\n')
            lines = split(template, '\n')
            @test length(rendered) == length(lines)
            # every placeholder line gets Kim's value, every other line is unchanged
            for (i, l) in enumerate(lines)
                m = match(r"\{\{\{ :(\w+) \}\}\}", l)
                if m === nothing
                    @test rendered[i] == l
                else
                    @test numbers(rendered[i]) ≈ [KIM[Symbol(m.captures[1])]]
                end
            end
            @test isascii(template)
        end

        @testset "$v: random samples" begin
            Random.seed!(1)
            samples = sample(inputs, 3)
            for r in eachrow(samples)
                s = render(prj, r)
                @test !occursin("{{{", s)
                @test occursin("<values>$(r.kappa_Sandstone_3)</values>", s)
                @test occursin("<value>$(r.sandstone_porosity_parameter_3)</value>", s)
                for n in (:thermal_conductivity_sandstone2, :specific_heat_capacity_sandstone2, :density_sandstone2)
                    @test occursin("<value>$(r[n])</value>", s)
                end
            end
        end
    end
end
