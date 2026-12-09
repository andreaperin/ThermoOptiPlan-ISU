using Pkg

if Sys.islinux()
    osrelease = "/etc/os-release"
    data = read(osrelease, String)
    if occursin("Solus", data) || occursin("Ubuntu", data)
        ENV["PYTHON"] = normpath(joinpath(@__DIR__, "..", ".venv", "bin", "python"))
    elseif occursin("NixOS", data)
        ENV["PYTHON"] = "/home/lau/python_venv/bin/python"
    end
end

# Rebuild PyCall only if it was built for another python or its libpython is gone
function pycall_needs_build(python::String)
    depfile = joinpath(dirname(Base.find_package("PyCall")), "..", "deps", "deps.jl")
    isfile(depfile) || return true
    deps = read(depfile, String)
    built_python = match(r"const python = \"(.*)\"", deps)
    libpython = match(r"const libpython = \"(.*)\"", deps)
    (built_python === nothing || libpython === nothing) && return true
    return built_python.captures[1] != python || !isfile(libpython.captures[1])
end

if haskey(ENV, "PYTHON") && pycall_needs_build(ENV["PYTHON"])
    Pkg.build("PyCall")
end

using PyCall
using Statistics
using Base64
using CodecZlib
# pyvista is only needed by the old 3-layer readers (pv.read below); the 1-layer pipeline
# (read_vtu_array, line_node_ids, well_series_fast) is pure Julia and runs without it.
pv = try
    pyimport("pyvista")
catch err
    @warn "pyvista not available in $(PyCall.python): only the pure-Julia .vtu readers work" exception = err
    nothing
end

function _average_extraction_temperature(outputfile::String, mask)
    mesh = pv.read(outputfile)
    T_data = mesh.point_data.get_array("T")

    Ts_extraction = T_data[mask]
    time_regex = r"t_(\d+(?:\.\d+)?)\.vtu"

    m = match(time_regex, outputfile)
    number_str = m.captures[1]
    number = parse(Float64, number_str)
    Δyear = number / 365 / 24 / 60 / 60
    return [mean(Ts_extraction), Δyear]
end

function extraction_temperatures_over_time(output_path::String, x::Float64, y::Float64, Δz::Vector{Tuple{Float64,Float64}}; tol_xy::Real=0.5)
    vtu_files = filter(f -> endswith(f, "000.vtu"), readdir(output_path))

    first_mesh = pv.read(joinpath(output_path, vtu_files[1]))
    points_coords = first_mesh.points

    # build masks for each layer
    masks = [
        map(row -> abs(row[1] - x) < tol_xy &&
                       abs(row[2] - y) < tol_xy &&
                       zmin ≤ row[3] ≤ zmax,
            eachrow(points_coords))
        for (zmin, zmax) in Δz
    ]
    results = map(vtu_file -> begin
            mesh = pv.read(joinpath(output_path, vtu_file))
            T_data = mesh.point_data.get_array("T")

            # compute mean T for each layer
            T_means = [mean(T_data[mask]) for mask in masks]

            # extract time
            time_regex = r"t_(\d+(?:\.\d+)?)\.vtu"
            m = match(time_regex, vtu_file)
            number = parse(Float64, m.captures[1])
            Δyear = number / 365 / 24 / 60 / 60

            return vcat(T_means, Δyear)
        end, vtu_files)

    return sort(results, by=x -> x[end])
end

# Fast variant: reads only the arrays it needs ("Points" once, "T" per time step) straight from
# the OGS .vtu files (appended, base64, zlib), about 1/15 of each file. Same result as above.

# Read one data array of a .vtu file without reading the rest of the file
function read_vtu_array(file::String, name::String)
    open(file) do io
        header = String(read(io, 16_384))
        appended = findfirst("<AppendedData", header)
        appended === nothing && error("$file: no <AppendedData> in the first 16 kB")
        data_start = findnext('_', header, last(appended)) # data begins right after '_'

        offsets = [parse(Int, m.captures[1]) for m in eachmatch(r"<DataArray[^>]*offset=\"\s*(\d+)", header)]
        m = match(Regex("<DataArray[^>]*Name=\"$name\"[^>]*offset=\"\\s*(\\d+)"), header)
        m === nothing && error("$file: no array $name")
        offset = parse(Int, m.captures[1])
        next_offset = minimum(o for o in offsets if o > offset)

        seek(io, data_start + offset)
        text = String(read(io, next_offset - offset))

        # header: [number of blocks, block size, last block size, compressed size of each block] as UInt64
        nblocks = Int(reinterpret(UInt64, base64decode(text[1:32]))[1])
        header_length = 4 * cld(8 * (3 + nblocks), 3)
        compressed_sizes = Int.(reinterpret(UInt64, base64decode(text[1:header_length]))[4:end])
        compressed = base64decode(rstrip(text[header_length+1:end]))
        length(compressed) == sum(compressed_sizes) || error("$file: $name is truncated")

        bounds = cumsum([0; compressed_sizes])
        bytes = reduce(vcat, [transcode(ZlibDecompressor, compressed[bounds[i]+1:bounds[i+1]]) for i in 1:nblocks])
        return reinterpret(Float64, bytes)
    end
end

# Retry reads, for flaky network drives
function read_vtu_array(file::String, name::String, attempts::Int)
    for attempt in 1:attempts
        try
            return read_vtu_array(file, name)
        catch err
            attempt == attempts && rethrow()
            sleep(2)
        end
    end
end

function extraction_temperatures_over_time_fast(output_path::String, x::Float64, y::Float64, Δz::Vector{Tuple{Float64,Float64}}; tol_xy::Real=0.5, attempts::Int=3)
    vtu_files = filter(f -> endswith(f, "000.vtu"), readdir(output_path))

    points = reshape(read_vtu_array(joinpath(output_path, vtu_files[1]), "Points", attempts), 3, :)
    masks = [
        [abs(p[1] - x) < tol_xy && abs(p[2] - y) < tol_xy && zmin ≤ p[3] ≤ zmax for p in eachcol(points)]
        for (zmin, zmax) in Δz
    ]

    results = map(vtu_files) do vtu_file
        T_data = read_vtu_array(joinpath(output_path, vtu_file), "T", attempts)
        length(T_data) == size(points, 2) || error("$vtu_file: T has $(length(T_data)) values, mesh has $(size(points, 2)) points")
        T_means = [mean(T_data[mask]) for mask in masks]

        m = match(r"t_(\d+(?:\.\d+)?)\.vtu", vtu_file)
        Δyear = parse(Float64, m.captures[1]) / 365 / 24 / 60 / 60
        return vcat(T_means, Δyear)
    end

    return sort(results, by=x -> x[end])
end

# Read one inline binary data array (format="binary", zlib, UInt32 header) of a small .vtu file,
# e.g. the physical-group meshes written by msh2vtu. Pure Julia: no pyvista, so it is safe on
# Distributed workers (pyvista objects crash Python's garbage collector there).
function read_vtu_inline_array(file::String, name::String, T::Type)
    s = read(file, String)
    m = match(Regex("<DataArray[^>]*Name=\"$name\"[^>]*>\\s*([A-Za-z0-9+/=]+)\\s*</DataArray>"), s)
    m === nothing && error("$file: no inline array $name")
    text = m.captures[1]
    # header: [number of blocks, block size, last block size, compressed size of each block] as UInt32
    nblocks = Int(reinterpret(UInt32, base64decode(text[1:8])[1:4])[1])
    header_length = 4 * cld(4 * (3 + nblocks), 3)
    sizes = Int.(reinterpret(UInt32, base64decode(text[1:header_length]))[4:end])
    compressed = base64decode(text[header_length+1:end])
    length(compressed) == sum(sizes) || error("$file: $name is truncated")
    bounds = cumsum([0; sizes])
    bytes = reduce(vcat, [transcode(ZlibDecompressor, compressed[bounds[i]+1:bounds[i+1]]) for i in 1:nblocks])
    return collect(reinterpret(T, bytes))
end

# Node ids (1-based, into the bulk mesh) of a well-line mesh, e.g. ..._physical_group_Pump_line_3.vtu.
# OGS writes the output on the bulk mesh in the same node order, so these index its point arrays.
line_node_ids(line_mesh::String) = Int.(read_vtu_inline_array(line_mesh, "bulk_node_ids", UInt64)) .+ 1

"""
    well_series_fast(output_path, prod_ids, inj_ids; attempts=3)

Time series of one OGS run at the wells, from the output files `*_ts_<step>_t_<time>.vtu` in
`output_path`: `t` [s], `T_prod` [°C] (mean T on the production line), `p_prod`, `p_inj` [Pa]
(mean pressure on the production and injection lines). The means are over the nodes exactly on
the lines (`line_node_ids`), which have equal spacing, so they weight the well length uniformly.
"""
function well_series_fast(output_path::String, prod_ids::Vector{Int}, inj_ids::Vector{Int}; attempts::Int=3)
    pattern = r"_ts_\d+_t_(\d+(?:\.\d+)?)\.vtu$"
    files = filter(f -> occursin(pattern, f), readdir(output_path))
    isempty(files) && error("$output_path: no OGS output files")
    t = [parse(Float64, match(pattern, f).captures[1]) for f in files]
    order = sortperm(t)

    T_prod, p_prod, p_inj = Float64[], Float64[], Float64[]
    for f in files[order]
        file = joinpath(output_path, f)
        T = read_vtu_array(file, "T", attempts)
        p = read_vtu_array(file, "pressure", attempts)
        push!(T_prod, mean(T[prod_ids]))
        push!(p_prod, mean(p[prod_ids]))
        push!(p_inj, mean(p[inj_ids]))
    end
    return (t=t[order], T_prod=T_prod, p_prod=p_prod, p_inj=p_inj)
end


# x = 2_250.0
# y = 0.0
# Δz_bottom = (-1374.8, -1364.6)
# Δz_middle = (-1338.0, -1309.1)
# Δz_top = (-1265.4, -1240.2)
# Δz = [
#     Δz_bottom,
#     Δz_middle,
#     Δz_top
# ]

# output_path = "/home/perin/Documents/projects/work/code/thermoptiplan_new/output/Model_ML_IRZ/2026-04-09-17-57-13/sample-1"

# extraction_temperatures = Vector{Vector{Any}}()
# push!(extraction_temperatures, extraction_temperatures_over_time(output_path, x, y, Δz))

# flows = Vector{Vector{Real}}([[0.3, 0.3, 0.4]])


# function final_temperature(extraction_temperatures::Vector{Vector{<:Real}}, flows::Vector{<:Real})
#     return [[sum(v[1:3] .* flows), v[4]] for v in extraction_temperatures]
# end