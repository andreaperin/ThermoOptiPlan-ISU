using UncertaintyQuantification

include(joinpath(@__DIR__, "paths.jl"))
include(joinpath(@__DIR__, "extractor.jl"))
include(joinpath(@__DIR__, "inputs.jl"))
include(joinpath(@__DIR__, "performance.jl"))

# 1-layer OGS model (Kim, 2026-11): the middle sandstone of the 3-layer model (Sand_3) between two
# clay layers. Template in models/new_model, 5 random inputs (inputs_onelayer()).
# Two variants of the brine viscosity: temperature dependent (tempVisc) or constant 5.99e-4 Pa·s.

const OGS_CMD = get(ENV, "OGS", "ogs")   # path of the ogs binary, e.g. OGS=/path/to/ogs julia ...
const SOURCE_DIR = joinpath(MODELS_DIR, "new_model")
const VISCOSITY = "tempVisc" # or "constVisc"
prjfile(viscosity) = "BW_One_Andrea_$(viscosity).prj"
const sourcefile = prjfile(VISCOSITY)

const extrafiles = [
    "One_BW_line_domain_ini.vtu",
    "One_BW_line_domain.vtu",
    "One_BW_line.geo",
    "One_BW_line.msh",
    "One_BW_line_physical_group_boundary_ini.vtu",
    "One_BW_line_physical_group_boundary.vtu",
    "One_BW_line_physical_group_bottom.vtu",
    "One_BW_line_physical_group_Clay_1.vtu",
    "One_BW_line_physical_group_Clay_2.vtu",
    "One_BW_line_physical_group_Inj_line_3.vtu",
    "One_BW_line_physical_group_Pump_line_3.vtu",
    "One_BW_line_physical_group_Sand_3.vtu",
]

inputs = inputs_onelayer()

# Wells (half domain, symmetry plane y = 0): injection at x = 1500 m, production at x = 2500 m,
# both along the whole sandstone, z = -1338.0 … -1309.1 m (28.9 m).
const prod_ids = line_node_ids(joinpath(SOURCE_DIR, "One_BW_line_physical_group_Pump_line_3.vtu"))
const inj_ids = line_node_ids(joinpath(SOURCE_DIR, "One_BW_line_physical_group_Inj_line_3.vtu"))

# Energy balance data, as in the .prj: brine ρ_w, c_w, T_inj; Line source Inj_3 = 3.717e-4 m³/(s·m)
const well_length = 1338.0 - 1309.1
const doublet = Doublet(ρ_w=1139.0, c_w=3461.0, T_inj=30.0, Q=3.717e-4 * well_length)

# A run without any output (OGS failed at the start) gives a NaN series instead of an error, so it
# does not stop the other runs; is_complete is false for it and all outputs are NaN.
function wells_or_nan(dir)
    try
        return well_series_fast(dir, prod_ids, inj_ids)
    catch err
        @warn "no well series in $dir" exception = err
        return (t=[0.0], T_prod=[NaN], p_prod=[NaN], p_inj=[NaN])
    end
end

extractor = Extractor(wells_or_nan, :wells)

function ogs_model(workdir::String; viscosity::String=VISCOSITY, cleanup::Bool=false, scheduler=nothing)
    prj = prjfile(viscosity)
    return ExternalModel(SOURCE_DIR, prj, extractor, Solver(OGS_CMD, prj; args="");
        workdir=workdir, extras=extrafiles, cleanup=cleanup, scheduler=scheduler)
end

# End of the simulation (t_end in the .prj)
const t_end = 2365200000.0
is_complete(w) = w.t[end] >= t_end - 1

# Performance functions (NaN for a crashed / incomplete OGS run)
crossing_year_of(w) = is_complete(w) ? crossing_year(w.t, w.T_prod) : NaN
energy_of(w) = is_complete(w) ? energy_balance(w.t, w.T_prod, w.p_prod, w.p_inj, doublet) :
               (thermal=NaN, pump=NaN, net=NaN)

postprocessing_models = [
    Model(df -> crossing_year_of.(df.wells), :crossing_year),
    Model(df -> getproperty.(energy_of.(df.wells), :thermal), :thermal_energy),  # GWh
    Model(df -> getproperty.(energy_of.(df.wells), :pump), :pump_energy),        # GWh
    Model(df -> getproperty.(energy_of.(df.wells), :net), :net_energy_gain),     # GWh
]
