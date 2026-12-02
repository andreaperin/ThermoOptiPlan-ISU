# End-to-end check of the 1-layer post-processing without running OGS: writes synthetic OGS output
# (real 1-layer mesh, OGS file names and VTU encoding) with fields that are linear in time on the
# wells, then checks well_series_fast, crossing_year and energy_balance against the exact values.

using Test, Random, Printf, DataFrames

include(joinpath(@__DIR__, "..", "..", "src", "model_onelayer.jl"))

vtk = pyimport("vtk")

# write one file the way OGS does: appended data, base64, zlib, UInt64 headers
function write_ogs_vtu(file, grid, T, p)
    g = grid.copy()
    g.point_data.set_array(T, "T")
    g.point_data.set_array(p, "pressure")
    w = vtk.vtkXMLUnstructuredGridWriter()
    w.SetFileName(file)
    w.SetInputData(g)
    w.SetDataModeToAppended()
    w.EncodeAppendedDataOn()
    w.SetCompressorTypeToZLib()
    w.SetHeaderTypeToUInt64()
    w.Write()
end

@testset "1-layer post-processing" begin
    grid = pv.read(joinpath(SOURCE_DIR, "One_BW_line_domain_ini.vtu"))
    T_ini = Vector{Float64}(grid.point_data.get_array("T_ini"))
    p_ini = Vector{Float64}(grid.point_data.get_array("pressure_ini"))

    @test length(prod_ids) == 241 && length(inj_ids) == 241
    @test isempty(intersect(prod_ids, inj_ids))

    # synthetic run: T_prod falls linearly 80 -> 70 °C; ±Δ(t) on the two wells, Δ = 1e5 (1 + t/t_end) Pa
    times = [0.0, 60.0, 3600.0, 0.05t_end, 0.1t_end, 0.3t_end, 0.6t_end, t_end]
    T_prod(t) = 80 - 10 * t / t_end
    Δ(t) = 1e5 * (1 + t / t_end)

    dir = mktempdir()
    for (k, t) in shuffle(collect(enumerate(times)))   # written in random order: reader must sort
        T = copy(T_ini); T[prod_ids] .= T_prod(t)
        p = copy(p_ini); p[inj_ids] .+= Δ(t); p[prod_ids] .-= Δ(t)
        write_ogs_vtu(joinpath(dir, @sprintf("BW_Sand3_Andrea_tempVisc_ts_%d_t_%.6f.vtu", k - 1, t)), grid, T, p)
    end
    cp(joinpath(SOURCE_DIR, "One_BW_line_domain.vtu"), joinpath(dir, "One_BW_line_domain.vtu")) # extras must be ignored

    w = well_series_fast(dir, prod_ids, inj_ids)
    @test w.t ≈ times
    @test w.T_prod ≈ T_prod.(times)
    dp0 = mean(p_ini[inj_ids]) - mean(p_ini[prod_ids])           # initial difference (hydrostatic, same depths)
    @test abs(dp0) < 1.0
    @test (w.p_inj .- w.p_prod) ≈ dp0 .+ 2 .* Δ.(times)
    @test is_complete(w)

    # crossing year: 79 °C is reached at t = t_end / 10
    @test crossing_year_of(w) ≈ t_end / 10 / SECONDS_PER_YEAR

    # energies, exact for linear-in-time fields (trapezoid rule is exact)
    Q = doublet.Q * doublet.symmetry
    E_th = doublet.ρ_w * doublet.c_w * Q * (50 * t_end - 5 * t_end) / J_PER_GWH  # ∫ (T_prod - 30) dt
    E_pump = Q * (dp0 * t_end + 2 * 1e5 * 1.5 * t_end) / doublet.η_pump / J_PER_GWH
    e = energy_of(w)
    @test e.thermal ≈ E_th
    @test e.pump ≈ E_pump
    @test e.net ≈ E_th - E_pump

    # incomplete run -> NaN
    short = (t=w.t[1:end-1], T_prod=w.T_prod[1:end-1], p_prod=w.p_prod[1:end-1], p_inj=w.p_inj[1:end-1])
    @test isnan(crossing_year_of(short)) && isnan(energy_of(short).net)

    # post-processing models on a DataFrame, as UQ.jl runs them
    df = DataFrame(wells=[w, short])
    for m in postprocessing_models
        evaluate!(m, df)
    end
    @test df.net_energy_gain[1] ≈ E_th - E_pump && isnan(df.net_energy_gain[2])

    println("Q (full doublet) = $(round(Q * 1000, digits=2)) L/s")
    println("synthetic run: E_th = $(round(e.thermal, digits=1)) GWh, E_pump = $(round(e.pump, digits=3)) GWh")
end
