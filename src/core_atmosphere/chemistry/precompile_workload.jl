#!/usr/bin/env julia
# -*- coding: utf-8 -*-
"""
precompile_workload.jl
========================

Usado pelo build_sysimage.jl (via `precompile_execution_file`). Gera CSVs
minusculos no formato Jphoto e roda o pipeline completo do
csv_to_jphoto_netcdf.jl sobre eles. Isso faz o PackageCompiler rastrear e
gravar no sysimage o codigo nativo ja compilado das FUNCOES REAIS do script
(nao so o carregamento dos pacotes) -- reduz ainda mais o tempo de
compilacao na primeira execucao "de verdade".

Nao precisa rodar isso manualmente -- e chamado automaticamente por
build_sysimage.jl.
"""

# Inclui o script principal SEM disparar main() (graças ao guard
# `if abspath(PROGRAM_FILE) == @__FILE__` no final do arquivo).
include(joinpath(@__DIR__, "csv_to_jphoto_netcdf.jl"))

function write_tiny_csv(path::AbstractString)
    header = ("nc,glat,glon,zt,zm,coszr,press, temp,dzp, rho, pp," *
               "rlongup, qv, sfc_albedo," *
               join(["jphoto($(i))" for i in 1:17], ","))
    open(path, "w") do io
        println(io, header)
        for nc in 1:3, lev in 1:4
            zt = 1000.0 * lev
            zm = zt - 250.0
            row = [nc, -10.0 + nc, 20.0 + nc, zt, zm, 0.5,
                   90000.0 - lev * 100, 290.0 - lev, 250.0, 1.0, 89000.0,
                   350.0, 0.005, 0.1]
            row = vcat(row, fill(1e-4, 17))
            println(io, join(row, ","))
        end
    end
end

mktempdir() do dir
    f1 = joinpath(dir, "warmup_00.csv")
    f2 = joinpath(dir, "warmup_01.csv")
    out = joinpath(dir, "warmup.nc")
    write_tiny_csv(f1)
    write_tiny_csv(f2)

    df1 = read_jphoto_csv(f1)
    df2 = read_jphoto_csv(f2)
    g1 = build_level_grid(df1)
    g2 = build_level_grid(df2)
    grid = concat_grids(g1, g2)

    glat, glon = grid.glat, grid.glon
    res_deg = estimate_grid_resolution(glat, glon)
    lat_edges, lat_centers, lon_edges, lon_centers = build_regular_grid(res_deg, 0.0, 360.0)
    n_lat, n_lon = length(lat_centers), length(lon_centers)

    target_height = compute_target_heights(grid.level_arrays["zm"])
    level_interp, jphoto_interp = vertical_interp_all(
        grid.level_arrays, grid.jphoto, grid.level_arrays["zm"], target_height
    )
    lat_idx, lon_idx = compute_grid_indices(glat, glon, lat_edges, lon_edges)

    grid_2d = Dict{String,Matrix{Float64}}()
    n_source_cells = zeros(Int, n_lat, n_lon)
    for name in CELL_ONLY_VARS
        mean_grid, cnt = bin_average_2d(grid.cell_arrays[name], lat_idx, lon_idx, n_lat, n_lon)
        grid_2d[name] = mean_grid
        n_source_cells = cnt
    end

    grid_level = Dict{String,Array{Float64,3}}()
    for name in LEVEL_VARS
        grid_level[name] = bin_average_levels(level_interp[name], lat_idx, lon_idx, n_lat, n_lon)
    end

    grid_jphoto = fill(NaN, length(target_height), n_lat, n_lon, N_JPHOTO)
    for j in 1:N_JPHOTO
        grid_jphoto[:, :, :, j] = bin_average_levels(jphoto_interp[:, :, j], lat_idx, lon_idx, n_lat, n_lon)
    end

    grid_2d, grid_level, grid_jphoto, fill_flag = fill_gaps_nearest(
        glat, glon, lat_centers, lon_centers, n_source_cells,
        grid.cell_arrays, level_interp, jphoto_interp,
        grid_2d, grid_level, grid_jphoto,
    )

    write_netcdf(
        out, lat_centers, lon_centers, target_height,
        grid_2d, grid_level, grid_jphoto, n_source_cells, fill_flag,
        res_deg, f1, f2,
    )
end

println("Aquecimento concluido.")
