#!/usr/bin/env julia
# -*- coding: utf-8 -*-
"""
csv_to_jphoto_netcdf.jl
=========================

Le dois arquivos CSV (Jphoto_00.csv e Jphoto_01.csv) produzidos por um modelo
atmosferico de malha nao-estruturada (tipo MPAS/MONAN) e gera um unico
arquivo NetCDF "jphoto.nc" com um MAPA GLOBAL REGULAR:

    dimensoes: level (altura fisica, metros), lat, lon

    variaveis 2D (lat, lon):      coszr, rlongup, sfc_albedo, n_source_cells, fill_flag
    variaveis 3D (level,lat,lon): zt, zm, press, temp, dzp, rho, pp, qv
    variavel 4D (level,lat,lon,reaction): jphoto  (17 reacoes fotoliticas)

Fluxo:
  1) Le os dois CSVs (cada linha = uma celula "nc" x um nivel vertical do
     modelo). As duas malhas sao tratadas como conjuntos de celulas
     GEOGRAFICAMENTE DISTINTOS (o indice "nc" se repete nos dois arquivos,
     mas nao representa o mesmo local), entao sao simplesmente concatenadas
     como uma unica nuvem de pontos (celula, nivel) antes do regrid.
  2) Estima automaticamente a resolucao da grade lat/lon a partir do
     espacamento tipico entre os centros das celulas da malha (distancia ao
     vizinho mais proximo, mediana).
  3) Constroi uma grade global regular (lat: -90..90, lon: conforme a
     convencao detectada nos dados -- 0..360 ou -180..180).
  4) Constroi um eixo vertical fisico comum (metros), a partir da altura
     media de cada nivel do modelo (media de "zm" entre todas as celulas), e
     interpola cada coluna (cada celula original) para esse eixo comum antes
     do regrid horizontal.
  5) Faz o regrid horizontal por MEDIA: todas as celulas cujo centro cai
     dentro do mesmo pixel da grade sao promediadas.
  6) Preenche os pixels que ficaram sem nenhuma celula-fonte (comum perto
     dos polos, onde os meridianos convergem e a grade regular fica
     super-amostrada em relacao a malha nativa) usando o vizinho mais
     proximo da malha original -- um "fill_flag(lat,lon)" marca quais
     pixels foram preenchidos assim (1) vs. calculados por media direta (0).
  7) Escreve o NetCDF final, sem buracos (_FillValue) no dominio coberto
     pela malha original.

Dependencias (Julia >= 1.9):
    import Pkg
    Pkg.add(["CSV", "DataFrames", "NCDatasets", "NearestNeighbors"])

PARALELISMO: o script usa Threads (multi-thread, memoria compartilhada).
Para ativar, inicie o Julia com varias threads:

    julia -t auto csv_to_jphoto_netcdf.jl --file1 Jphoto_00.csv --file2 Jphoto_01.csv --out jphoto.nc

    # ou defina a variavel de ambiente antes de chamar julia:
    export JULIA_NUM_THREADS=auto
    julia csv_to_jphoto_netcdf.jl --file1 Jphoto_00.csv --file2 Jphoto_01.csv --out jphoto.nc

Sem "-t auto" (ou um numero explicito de threads), o Julia roda com 1
thread por padrao e o script funciona normalmente, so que sem ganho de
paralelismo. O numero de threads efetivamente usado e impresso no inicio
da execucao.

Partes paralelizadas (cada uma opera sobre unidades de trabalho
independentes, sem necessidade de locks porque cada thread escreve em uma
fatia exclusiva dos arrays de saida):
  - leitura + organizacao dos dois CSVs (as duas tarefas rodam concorrentes)
  - interpolacao vertical (uma coluna/celula por thread)
  - regrid horizontal por media (um nivel vertical por thread, reaproveitado
    tanto para as 8 variaveis 3D quanto para as 17 reacoes do jphoto)
  - preenchimento dos buracos pelo vizinho mais proximo (um pixel vazio por
    thread)

Uso:
    julia csv_to_jphoto_netcdf.jl --file1 Jphoto_00.csv --file2 Jphoto_01.csv --out jphoto.nc

NOTA: este script foi traduzido a partir da versao Python equivalente. Nao
havia interpretador Julia disponivel no ambiente onde foi escrito, entao a
logica foi cuidadosamente espelhada mas nao pode ser executada/testada aqui
-- rode com seus dados reais e reporte qualquer erro de sintaxe/comportamento.
"""

using CSV
using DataFrames
using Statistics
using NearestNeighbors
using NCDatasets
using Base.Threads: nthreads, @threads, @spawn

const N_JPHOTO = 17

const CELL_ONLY_VARS = ["coszr", "rlongup", "sfc_albedo"]
const LEVEL_VARS = ["zt", "zm", "press", "temp", "dzp", "rho", "pp", "qv"]

const COLUMNS = vcat(
    ["nc", "glat", "glon", "zt", "zm", "coszr",
     "press", "temp", "dzp", "rho", "pp",
     "rlongup", "qv", "sfc_albedo"],
    ["jphoto$(i)" for i in 1:N_JPHOTO],
)

const UNITS = Dict(
    "zt" => "m", "zm" => "m", "coszr" => "1", "press" => "Pa", "temp" => "K",
    "dzp" => "m", "rho" => "kg m-3", "pp" => "Pa", "rlongup" => "W m-2",
    "qv" => "kg kg-1", "sfc_albedo" => "1", "jphoto" => "s-1",
    "lat" => "degrees_north", "lon" => "degrees_east", "level" => "m",
    "n_source_cells" => "1",
)

const LONG_NAMES = Dict(
    "zt" => "geometric height of layer top",
    "zm" => "geometric height of layer midpoint",
    "coszr" => "cosine of solar zenith angle",
    "press" => "pressure field",
    "temp" => "temperature field",
    "dzp" => "thickness of each layer",
    "rho" => "air density at layer midpoint",
    "pp" => "pressure at layer midpoint (soundings)",
    "rlongup" => "all-sky upwelling longwave flux at bottom-of-atmosphere",
    "qv" => "water vapor mixing ratio",
    "sfc_albedo" => "surface albedo",
    "jphoto" => "photolysis rate (reactions 1 to 17)",
    "lat" => "latitude",
    "lon" => "longitude",
    "level" => "physical height of vertical level (mean of layer midpoints)",
    "n_source_cells" => "number of native mesh cells averaged into this grid box",
)


# --------------------------------------------------------------------------
# Leitura dos CSVs e organizacao em colunas (celula x nivel)
# --------------------------------------------------------------------------
function read_jphoto_csv(path::AbstractString)
    first_line = open(path) do io
        readline(io)
    end
    first_field = strip(split(first_line, ",")[1])
    has_header = tryparse(Float64, first_field) === nothing

    df = if has_header
        CSV.read(path, DataFrame; header=1, stripwhitespace=true)
    else
        CSV.read(path, DataFrame; header=false)
    end

    if ncol(df) != length(COLUMNS)
        error("$path: esperava $(length(COLUMNS)) colunas, encontrei $(ncol(df))")
    end
    rename!(df, COLUMNS)
    return df
end


"""Reorganiza um DataFrame (linhas = celula x nivel) em arrays por celula:
1D (glat, glon, campos de superficie) e 2D (celula, nivel) para os campos
verticais + jphoto. Niveis ordenados por zt crescente."""
function build_level_grid(df::DataFrame)
    df_sorted = sort(df, [:nc, :zt]; alg=Base.Sort.MergeSort)
    transform!(groupby(df_sorted, :nc), :nc => (x -> collect(1:length(x))) => :level_idx)

    group_sizes = combine(groupby(df_sorted, :nc), nrow => :n)
    n_levels = maximum(group_sizes.n)
    if length(unique(group_sizes.n)) > 1
        println(
            "AVISO: numero de niveis verticais varia entre celulas " *
            "(min=$(minimum(group_sizes.n)), max=$(maximum(group_sizes.n))). " *
            "Niveis faltantes serao preenchidos com NaN."
        )
    end

    cell_ids = unique(df.nc)
    n_cells = length(cell_ids)
    cell_index = Dict(nc => i for (i, nc) in enumerate(cell_ids))

    glat = fill(NaN, n_cells)
    glon = fill(NaN, n_cells)
    cell_arrays = Dict{String,Vector{Float64}}(v => fill(NaN, n_cells) for v in CELL_ONLY_VARS)
    level_arrays = Dict{String,Matrix{Float64}}(v => fill(NaN, n_cells, n_levels) for v in LEVEL_VARS)
    jphoto = fill(NaN, n_cells, n_levels, N_JPHOTO)

    for sub in groupby(df_sorted, :nc)
        nc = sub.nc[1]
        ci = cell_index[nc]
        glat[ci] = Float64(sub.glat[1])
        glon[ci] = Float64(sub.glon[1])
        for v in CELL_ONLY_VARS
            cell_arrays[v][ci] = Float64(sub[1, Symbol(v)])
        end
        li = sub.level_idx
        for v in LEVEL_VARS
            level_arrays[v][ci, li] = Float64.(sub[!, Symbol(v)])
        end
        for j in 1:N_JPHOTO
            jphoto[ci, li, j] = Float64.(sub[!, Symbol("jphoto$(j)")])
        end
    end

    return (
        n_cells=n_cells, n_levels=n_levels, glat=glat, glon=glon,
        cell_arrays=cell_arrays, level_arrays=level_arrays, jphoto=jphoto,
    )
end


function pad_levels(arr::AbstractMatrix{Float64}, target::Int)
    n, cur = size(arr)
    cur == target && return arr
    padded = fill(NaN, n, target)
    padded[:, 1:cur] = arr
    return padded
end


function pad_levels3(arr::AbstractArray{Float64,3}, target::Int)
    n, cur, k = size(arr)
    cur == target && return arr
    padded = fill(NaN, n, target, k)
    padded[:, 1:cur, :] = arr
    return padded
end


"""Concatena as duas nuvens de celulas (arquivos distintos) ao longo da
dimensao de celulas, fazendo padding de niveis se necessario."""
function concat_grids(g1, g2)
    n_levels = max(g1.n_levels, g2.n_levels)

    glat = vcat(g1.glat, g2.glat)
    glon = vcat(g1.glon, g2.glon)
    cell_arrays = Dict{String,Vector{Float64}}(
        v => vcat(g1.cell_arrays[v], g2.cell_arrays[v]) for v in CELL_ONLY_VARS
    )
    level_arrays = Dict{String,Matrix{Float64}}(
        v => vcat(pad_levels(g1.level_arrays[v], n_levels),
                   pad_levels(g2.level_arrays[v], n_levels))
        for v in LEVEL_VARS
    )
    jphoto = vcat(pad_levels3(g1.jphoto, n_levels), pad_levels3(g2.jphoto, n_levels))

    return (
        n_cells=g1.n_cells + g2.n_cells, n_levels=n_levels,
        glat=glat, glon=glon, cell_arrays=cell_arrays,
        level_arrays=level_arrays, jphoto=jphoto,
    )
end


# --------------------------------------------------------------------------
# Estimativa de resolucao e construcao da grade regular
# --------------------------------------------------------------------------
function latlon_to_xyz(lat_deg::AbstractVector{<:Real}, lon_deg::AbstractVector{<:Real})
    lat_rad = deg2rad.(lat_deg)
    lon_rad = deg2rad.(lon_deg)
    x = cos.(lat_rad) .* cos.(lon_rad)
    y = cos.(lat_rad) .* sin.(lon_rad)
    z = sin.(lat_rad)
    # NearestNeighbors espera uma matriz (dimensoes x n_pontos)
    return permutedims(hcat(x, y, z))
end


"""Estima a resolucao (graus) da grade regular a partir da distancia
mediana ao vizinho mais proximo entre os centros das celulas da malha
nao-estruturada (distancia de grande circulo)."""
function estimate_grid_resolution(glat::Vector{Float64}, glon::Vector{Float64})
    pts = latlon_to_xyz(glat, glon)
    tree = KDTree(pts)
    idxs, dists = knn(tree, pts, 2, true)  # k=2: o proprio ponto + vizinho mais proximo
    nn_chord = [d[2] for d in dists]
    nn_angle_deg = [rad2deg(2 * asin(clamp(c / 2, -1.0, 1.0))) for c in nn_chord]
    return median(nn_angle_deg)
end


function build_regular_grid(res_deg::Float64, lon_min::Float64, lon_max::Float64)
    lat_edges = collect(-90.0:res_deg:(90.0 + res_deg / 2))
    lat_edges[end] = 90.0
    lat_centers = 0.5 .* (lat_edges[1:end-1] .+ lat_edges[2:end])

    lon_edges = collect(lon_min:res_deg:(lon_max + res_deg / 2))
    lon_edges[end] = lon_max
    lon_centers = 0.5 .* (lon_edges[1:end-1] .+ lon_edges[2:end])

    return lat_edges, lat_centers, lon_edges, lon_centers
end


# --------------------------------------------------------------------------
# Interpolacao vertical (para altura fisica comum, em metros)
# --------------------------------------------------------------------------
function compute_target_heights(zm::Matrix{Float64})
    n_cells, n_levels = size(zm)
    target = fill(NaN, n_levels)
    for lev in 1:n_levels
        col = @view zm[:, lev]
        valid = .!isnan.(col)
        if any(valid)
            target[lev] = mean(col[valid])
        end
    end
    return target
end


"""Interpolacao linear de xq a partir de (x,y), com x ordenado crescente.
Fora do intervalo [x[1], x[end]] retorna NaN (equivalente a np.interp com
left=NaN, right=NaN)."""
function interp_nan(xq::AbstractVector{Float64}, x::AbstractVector{Float64}, y::AbstractVector{Float64})
    n = length(x)
    out = fill(NaN, length(xq))
    n == 0 && return out
    if n == 1
        for (i, q) in enumerate(xq)
            if q == x[1]
                out[i] = y[1]
            end
        end
        return out
    end
    for (i, q) in enumerate(xq)
        (q < x[1] || q > x[end]) && continue
        j = searchsortedlast(x, q)
        if j == 0
            j = 1
        end
        if j >= n
            out[i] = y[n]
            continue
        end
        x0, x1 = x[j], x[j+1]
        y0, y1 = y[j], y[j+1]
        out[i] = x1 == x0 ? y0 : y0 + (q - x0) / (x1 - x0) * (y1 - y0)
    end
    return out
end


"""Interpola verticalmente todas as colunas (celulas) em paralelo. Cada
celula 'c' e independente das demais, entao o loop principal roda em
Threads.@threads. Os arrays de saida sao pre-alocados fora do loop (um
Vector de matrizes, nao um Dict) para evitar qualquer escrita concorrente
em uma mesma estrutura -- cada thread so escreve nas posicoes [c, :] de
arrays distintos, o que e seguro sem locks."""
function vertical_interp_all(level_arrays::Dict{String,Matrix{Float64}}, jphoto::Array{Float64,3},
                              source_height::Matrix{Float64}, target_height::Vector{Float64})
    n_cells = size(source_height, 1)
    n_lev_tgt = length(target_height)

    level_names = collect(keys(level_arrays))
    level_mats = [level_arrays[v] for v in level_names]
    n_vars = length(level_names)

    out_mats = [fill(NaN, n_cells, n_lev_tgt) for _ in 1:n_vars]
    out_jphoto = fill(NaN, n_cells, n_lev_tgt, N_JPHOTO)

    @threads for c in 1:n_cells
        h = @view source_height[c, :]
        valid = .!isnan.(h)
        count(valid) < 2 && continue
        h_valid = h[valid]
        order = sortperm(h_valid)
        h_sorted = h_valid[order]
        @views for k in 1:n_vars
            vals = level_mats[k][c, :][valid][order]
            out_mats[k][c, :] = interp_nan(target_height, h_sorted, vals)
        end
        @views for j in 1:N_JPHOTO
            vals = jphoto[c, :, j][valid][order]
            out_jphoto[c, :, j] = interp_nan(target_height, h_sorted, vals)
        end
    end

    out_level = Dict{String,Matrix{Float64}}(level_names[k] => out_mats[k] for k in 1:n_vars)
    return out_level, out_jphoto
end


# --------------------------------------------------------------------------
# Regrid horizontal (binning por media)
# --------------------------------------------------------------------------
function compute_grid_indices(glat::Vector{Float64}, glon::Vector{Float64},
                               lat_edges::Vector{Float64}, lon_edges::Vector{Float64})
    n_lat_bins = length(lat_edges) - 1
    n_lon_bins = length(lon_edges) - 1
    lat_idx = Vector{Int}(undef, length(glat))
    lon_idx = Vector{Int}(undef, length(glon))
    for i in eachindex(glat)
        lat_idx[i] = clamp(searchsortedlast(lat_edges, glat[i]), 1, n_lat_bins)
        lon_idx[i] = clamp(searchsortedlast(lon_edges, glon[i]), 1, n_lon_bins)
    end
    return lat_idx, lon_idx
end


function bin_average_2d(values::Vector{Float64}, lat_idx::Vector{Int}, lon_idx::Vector{Int},
                         n_lat::Int, n_lon::Int)
    sum_grid = zeros(Float64, n_lat, n_lon)
    count_grid = zeros(Int, n_lat, n_lon)
    for i in eachindex(values)
        v = values[i]
        if !isnan(v)
            sum_grid[lat_idx[i], lon_idx[i]] += v
            count_grid[lat_idx[i], lon_idx[i]] += 1
        end
    end
    mean_grid = fill(NaN, n_lat, n_lon)
    for j in 1:n_lon, i in 1:n_lat
        if count_grid[i, j] > 0
            mean_grid[i, j] = sum_grid[i, j] / count_grid[i, j]
        end
    end
    return mean_grid, count_grid
end


"""values_2d com shape (nCells, nLevels) -> retorna array (nLevels, n_lat, n_lon).
Cada nivel 'lev' e binado de forma independente, entao roda em paralelo:
cada thread acumula sum_grid/count_grid PROPRIOS (alocados dentro do loop,
um por iteracao) e so escreve em out[lev, :, :] -- uma fatia exclusiva por
thread, sem necessidade de locks."""
function bin_average_levels(values_2d::Matrix{Float64}, lat_idx::Vector{Int}, lon_idx::Vector{Int},
                             n_lat::Int, n_lon::Int)
    n_cells, n_lev = size(values_2d)
    out = fill(NaN, n_lev, n_lat, n_lon)
    @threads for lev in 1:n_lev
        sum_grid = zeros(Float64, n_lat, n_lon)
        count_grid = zeros(Int, n_lat, n_lon)
        for c in 1:n_cells
            v = values_2d[c, lev]
            if !isnan(v)
                sum_grid[lat_idx[c], lon_idx[c]] += v
                count_grid[lat_idx[c], lon_idx[c]] += 1
            end
        end
        for j in 1:n_lon, i in 1:n_lat
            if count_grid[i, j] > 0
                out[lev, i, j] = sum_grid[i, j] / count_grid[i, j]
            end
        end
    end
    return out
end


"""Preenche pixels da grade sem nenhuma celula-fonte (n_source_cells==0)
usando o vizinho mais proximo da malha nao-estruturada original
(equivalente a um preenchimento tipo Voronoi/nearest-neighbor). Pixels que
ja tinham >=1 celula-fonte permanecem com a media calculada antes.

Retorna os mesmos dicionarios/arrays atualizados, mais um array 2D
'fill_flag' (0 = media direta, 1 = preenchido por vizinho mais proximo)."""
function fill_gaps_nearest(glat::Vector{Float64}, glon::Vector{Float64},
                            lat_centers::Vector{Float64}, lon_centers::Vector{Float64},
                            n_source_cells::Matrix{Int},
                            cell_arrays::Dict{String,Vector{Float64}},
                            level_interp::Dict{String,Matrix{Float64}},
                            jphoto_interp::Array{Float64,3},
                            grid_2d::Dict{String,Matrix{Float64}},
                            grid_level::Dict{String,Array{Float64,3}},
                            grid_jphoto::Array{Float64,4})
    n_lat, n_lon = size(n_source_cells)
    fill_flag = zeros(Int, n_lat, n_lon)

    empty_positions = [(i, j) for i in 1:n_lat, j in 1:n_lon if n_source_cells[i, j] == 0]
    n_empty = length(empty_positions)
    if n_empty == 0
        return grid_2d, grid_level, grid_jphoto, fill_flag
    end
    for (i, j) in empty_positions
        fill_flag[i, j] = 1
    end

    tree = KDTree(latlon_to_xyz(glat, glon))
    lat_e = [lat_centers[i] for (i, j) in empty_positions]
    lon_e = [lon_centers[j] for (i, j) in empty_positions]
    idxs, _ = knn(tree, latlon_to_xyz(lat_e, lon_e), 1, true)
    nn_idx = [idx[1] for idx in idxs]

    # Cada posicao vazia (i,j) e independente das demais -- diferentes
    # threads escrevem em pixels (i,j) distintos dos mesmos arrays, o que
    # e seguro sem locks (nao ha duas iteracoes escrevendo no mesmo pixel).
    @threads for k in 1:n_empty
        i, j = empty_positions[k]
        c = nn_idx[k]
        for name in CELL_ONLY_VARS
            grid_2d[name][i, j] = cell_arrays[name][c]
        end
        for name in LEVEL_VARS
            grid_level[name][:, i, j] = level_interp[name][c, :]
        end
        grid_jphoto[:, i, j, :] = jphoto_interp[c, :, :]
    end

    return grid_2d, grid_level, grid_jphoto, fill_flag
end


# --------------------------------------------------------------------------
# Escrita do NetCDF
# --------------------------------------------------------------------------
function write_netcdf(out_path::AbstractString, lat_centers::Vector{Float64}, lon_centers::Vector{Float64},
                       target_height::Vector{Float64}, grid_2d::Dict{String,Matrix{Float64}},
                       grid_level::Dict{String,Array{Float64,3}}, grid_jphoto::Array{Float64,4},
                       n_source_cells::Matrix{Int}, fill_flag::Matrix{Int},
                       res_deg::Float64, file1_name::AbstractString, file2_name::AbstractString)
    fill_val = 9.9692099683868690e36

    ds = NCDataset(out_path, "c")
    try
        defDim(ds, "lat", length(lat_centers))
        defDim(ds, "lon", length(lon_centers))
        defDim(ds, "level", length(target_height))
        defDim(ds, "nJphotoReactions", N_JPHOTO)

        ds.attrib["description"] = (
            "Mapa global regular (lat, lon, altura fisica) obtido a partir de " *
            "'$(file1_name)' e '$(file2_name)' (malha nao-estruturada), via " *
            "interpolacao vertical para altura fisica comum, regrid horizontal " *
            "por media e preenchimento de buracos pelo vizinho mais proximo."
        )
        ds.attrib["history"] = "Gerado por csv_to_jphoto_netcdf.jl"
        ds.attrib["grid_resolution_degrees"] = res_deg
        ds.attrib["regrid_method"] = (
            "media dos centros de celula dentro de cada pixel da grade; " *
            "buracos preenchidos por vizinho mais proximo"
        )

        v = defVar(ds, "lat", Float64, ("lat",))
        v.attrib["units"] = UNITS["lat"]
        v.attrib["long_name"] = LONG_NAMES["lat"]
        v[:] = lat_centers

        v = defVar(ds, "lon", Float64, ("lon",))
        v.attrib["units"] = UNITS["lon"]
        v.attrib["long_name"] = LONG_NAMES["lon"]
        v[:] = lon_centers

        v = defVar(ds, "level", Float64, ("level",))
        v.attrib["units"] = UNITS["level"]
        v.attrib["long_name"] = LONG_NAMES["level"]
        v.attrib["positive"] = "up"
        v[:] = target_height

        v = defVar(ds, "n_source_cells", Int32, ("lat", "lon"))
        v.attrib["units"] = UNITS["n_source_cells"]
        v.attrib["long_name"] = LONG_NAMES["n_source_cells"]
        v[:, :] = Int32.(n_source_cells)

        v = defVar(ds, "fill_flag", Int32, ("lat", "lon"))
        v.attrib["long_name"] = (
            "0 = valor calculado por media direta de celulas da malha nativa; " *
            "1 = pixel sem celula nativa, preenchido pelo vizinho mais proximo " *
            "(nearest-neighbor) da malha original"
        )
        v[:, :] = Int32.(fill_flag)

        for name in CELL_ONLY_VARS
            v = defVar(ds, name, Float64, ("lat", "lon"); fillvalue=fill_val)
            v.attrib["units"] = UNITS[name]
            v.attrib["long_name"] = LONG_NAMES[name]
            data = grid_2d[name]
            v[:, :] = ifelse.(isnan.(data), fill_val, data)
        end

        for name in LEVEL_VARS
            v = defVar(ds, name, Float64, ("level", "lat", "lon"); fillvalue=fill_val)
            v.attrib["units"] = UNITS[name]
            v.attrib["long_name"] = LONG_NAMES[name]
            data = grid_level[name]
            v[:, :, :] = ifelse.(isnan.(data), fill_val, data)
        end

        v = defVar(ds, "jphoto", Float64, ("level", "lat", "lon", "nJphotoReactions"); fillvalue=fill_val)
        v.attrib["units"] = UNITS["jphoto"]
        v.attrib["long_name"] = LONG_NAMES["jphoto"]
        v.attrib["comment"] = "Indice 1 = jphoto(1) ... indice 17 = jphoto(17) no CSV original"
        v[:, :, :, :] = ifelse.(isnan.(grid_jphoto), fill_val, grid_jphoto)

        v = defVar(ds, "jphoto_reaction", Int32, ("nJphotoReactions",))
        v.attrib["long_name"] = "numero da reacao fotolitica (1 a 17)"
        v[:] = Int32.(collect(1:N_JPHOTO))
    finally
        close(ds)
    end
end


# --------------------------------------------------------------------------
# Linha de comando e main
# --------------------------------------------------------------------------
function parse_cli_args(args::Vector{String})
    opts = Dict{String,Any}(
        "file1" => "Jphoto_00.csv",
        "file2" => "Jphoto_01.csv",
        "out" => "jphoto.nc",
        "resolution" => nothing,
    )
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--file1"
            opts["file1"] = args[i+1]; i += 2
        elseif a == "--file2"
            opts["file2"] = args[i+1]; i += 2
        elseif a == "--out"
            opts["out"] = args[i+1]; i += 2
        elseif a == "--resolution"
            opts["resolution"] = parse(Float64, args[i+1]); i += 2
        else
            error("Argumento desconhecido: $a")
        end
    end
    return opts
end


function main()
    opts = parse_cli_args(ARGS)

    n_threads = nthreads()
    println("Threads disponiveis: $(n_threads)" * (n_threads == 1 ?
        " (rode com 'julia -t auto' ou defina JULIA_NUM_THREADS para paralelizar)" : ""))

    # Leitura + organizacao dos dois arquivos sao independentes -> roda em paralelo
    # NOTA: cada bloco @time abaixo tem rotulo e, a partir do Julia 1.8, imprime
    # tambem a fracao do tempo gasta em COMPILACAO (JIT) na primeira chamada de
    # cada funcao -- isso e essencial para diagnosticar overhead de startup vs.
    # tempo de execucao real.
    g1, g2 = @time "Leitura + organizacao dos 2 CSVs (paralelo)" begin
        t1 = @spawn begin
            println("Lendo $(opts["file1"]) ...")
            df = read_jphoto_csv(opts["file1"])
            println("  $(length(unique(df.nc))) celulas, $(nrow(df)) linhas (arquivo 1)")
            build_level_grid(df)
        end
        t2 = @spawn begin
            println("Lendo $(opts["file2"]) ...")
            df = read_jphoto_csv(opts["file2"])
            println("  $(length(unique(df.nc))) celulas, $(nrow(df)) linhas (arquivo 2)")
            build_level_grid(df)
        end
        fetch(t1), fetch(t2)
    end

    grid = @time "Concatenacao dos dois arquivos" concat_grids(g1, g2)
    println("  Total: $(grid.n_cells) celulas, $(grid.n_levels) niveis (indice de modelo)")

    glat, glon = grid.glat, grid.glon

    lon_min_data, lon_max_data = extrema(glon)
    lon_min, lon_max = lon_min_data < -1.0 ? (-180.0, 180.0) : (0.0, 360.0)

    local res_deg::Float64
    if opts["resolution"] !== nothing
        res_deg = opts["resolution"]
        println("Usando resolucao forcada: $(round(res_deg, digits=4)) graus")
    else
        res_deg = @time "Estimativa de resolucao (KDTree)" estimate_grid_resolution(glat, glon)
        println("  Resolucao estimada (mediana do vizinho mais proximo): $(round(res_deg, digits=4)) graus")
    end

    lat_edges, lat_centers, lon_edges, lon_centers = build_regular_grid(res_deg, lon_min, lon_max)
    n_lat, n_lon = length(lat_centers), length(lon_centers)
    println("  Grade global: $(n_lat) x $(n_lon) (lat x lon)")

    target_height = @time "Eixo vertical fisico comum" compute_target_heights(grid.level_arrays["zm"])
    println("  $(length(target_height)) niveis, de $(round(target_height[1], digits=1)) m a $(round(target_height[end], digits=1)) m")

    level_interp, jphoto_interp = @time "Interpolacao vertical (paralelo, por celula)" vertical_interp_all(
        grid.level_arrays, grid.jphoto, grid.level_arrays["zm"], target_height
    )

    lat_idx, lon_idx = @time "Indices de grade horizontal" compute_grid_indices(glat, glon, lat_edges, lon_edges)

    grid_2d = Dict{String,Matrix{Float64}}()
    n_source_cells = zeros(Int, n_lat, n_lon)
    @time "Regrid horizontal das variaveis 2D" for name in CELL_ONLY_VARS
        mean_grid, cnt = bin_average_2d(grid.cell_arrays[name], lat_idx, lon_idx, n_lat, n_lon)
        grid_2d[name] = mean_grid
        n_source_cells = cnt
    end

    grid_level = Dict{String,Array{Float64,3}}()
    @time "Regrid horizontal das 8 variaveis 3D (paralelo, por nivel)" for name in LEVEL_VARS
        grid_level[name] = bin_average_levels(level_interp[name], lat_idx, lon_idx, n_lat, n_lon)
    end

    grid_jphoto = fill(NaN, length(target_height), n_lat, n_lon, N_JPHOTO)
    @time "Regrid horizontal das 17 reacoes do jphoto (paralelo, por nivel)" for j in 1:N_JPHOTO
        grid_jphoto[:, :, :, j] = bin_average_levels(jphoto_interp[:, :, j], lat_idx, lon_idx, n_lat, n_lon)
    end

    n_empty = count(==(0), n_source_cells)
    pct = 100 * n_empty / (n_lat * n_lon)
    println(
        "  Pixels sem celula-fonte direta: $(n_empty) de $(n_lat * n_lon) " *
        "($(round(pct, digits=1))%) -- preenchendo com o vizinho mais proximo ..."
    )
    grid_2d, grid_level, grid_jphoto, fill_flag = @time "Preenchimento de buracos (paralelo)" fill_gaps_nearest(
        glat, glon, lat_centers, lon_centers, n_source_cells,
        grid.cell_arrays, level_interp, jphoto_interp,
        grid_2d, grid_level, grid_jphoto,
    )

    @time "Escrita do NetCDF" write_netcdf(
        opts["out"], lat_centers, lon_centers, target_height,
        grid_2d, grid_level, grid_jphoto, n_source_cells, fill_flag,
        res_deg, opts["file1"], opts["file2"],
    )
    println("Concluido.")
end


if abspath(PROGRAM_FILE) == @__FILE__
    # So roda automaticamente quando o arquivo e executado diretamente
    # (julia csv_to_jphoto_netcdf.jl ...). Quando este arquivo e incluido
    # por outro script (ex.: precompile_workload.jl, ou testes), main() NAO
    # roda sozinho -- assim as funcoes podem ser reaproveitadas/chamadas
    # manualmente sem disparar o pipeline completo com argumentos de linha
    # de comando reais.
    @time "TOTAL (dentro de main, sem contar 'using' dos pacotes no topo do arquivo)" main()
end
