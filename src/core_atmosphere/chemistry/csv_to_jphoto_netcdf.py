#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
csv_to_jphoto_netcdf.py
========================

Le dois arquivos CSV (Jphoto_00.csv e Jphoto_01.csv) produzidos por um modelo
atmosferico de malha nao-estruturada (tipo MPAS/MONAN) e gera um unico
arquivo NetCDF "jphoto.nc" com um MAPA GLOBAL REGULAR:

    dimensoes: level (altura fisica, metros), lat, lon

    variaveis 2D (lat, lon):      coszr, rlongup, sfc_albedo, n_source_cells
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

Requisitos:
    pip install pandas numpy scipy netCDF4

Uso:
    python csv_to_jphoto_netcdf.py \
        --file1 Jphoto_00.csv --file2 Jphoto_01.csv --out jphoto.nc
"""

import argparse
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

N_JPHOTO = 17

COLUMNS = (
    ["nc", "glat", "glon", "zt", "zm", "coszr",
     "press", "temp", "dzp", "rho", "pp",
     "rlongup", "qv", "sfc_albedo"]
    + [f"jphoto{i}" for i in range(1, N_JPHOTO + 1)]
)

CELL_ONLY_VARS = ["coszr", "rlongup", "sfc_albedo"]
LEVEL_VARS = ["zt", "zm", "press", "temp", "dzp", "rho", "pp", "qv"]

UNITS = {
    "zt": "m", "zm": "m", "coszr": "1", "press": "Pa", "temp": "K",
    "dzp": "m", "rho": "kg m-3", "pp": "Pa", "rlongup": "W m-2",
    "qv": "kg kg-1", "sfc_albedo": "1", "jphoto": "s-1",
    "lat": "degrees_north", "lon": "degrees_east", "level": "m",
    "n_source_cells": "1",
}

LONG_NAMES = {
    "zt": "geometric height of layer top",
    "zm": "geometric height of layer midpoint",
    "coszr": "cosine of solar zenith angle",
    "press": "pressure field",
    "temp": "temperature field",
    "dzp": "thickness of each layer",
    "rho": "air density at layer midpoint",
    "pp": "pressure at layer midpoint (soundings)",
    "rlongup": "all-sky upwelling longwave flux at bottom-of-atmosphere",
    "qv": "water vapor mixing ratio",
    "sfc_albedo": "surface albedo",
    "jphoto": "photolysis rate (reactions 1 to 17)",
    "lat": "latitude",
    "lon": "longitude",
    "level": "physical height of vertical level (mean of layer midpoints)",
    "n_source_cells": "number of native mesh cells averaged into this grid box",
}


# --------------------------------------------------------------------------
# Leitura dos CSVs e organizacao em colunas (celula x nivel)
# --------------------------------------------------------------------------
def read_jphoto_csv(path):
    with open(path, "r") as f:
        first_line = f.readline()
    first_field = first_line.strip().split(",")[0].strip()
    has_header = not first_field.lstrip("-").replace(".", "", 1).isdigit()

    df = pd.read_csv(
        path, header=0 if has_header else None, names=COLUMNS,
        skipinitialspace=True,
    )
    if len(df.columns) != len(COLUMNS):
        raise ValueError(
            f"{path}: esperava {len(COLUMNS)} colunas, encontrei {len(df.columns)}."
        )
    return df


def build_level_grid(df):
    """Reorganiza um DataFrame (linhas = celula x nivel) em arrays por
    celula: 1D (glat, glon, campos de superficie) e 2D (celula, nivel) para
    os campos verticais + jphoto. Niveis ordenados por zt crescente."""
    df_sorted = df.sort_values(["nc", "zt"], kind="mergesort").copy()
    df_sorted["level_idx"] = df_sorted.groupby("nc").cumcount()

    n_levels_per_cell = df_sorted.groupby("nc")["level_idx"].max() + 1
    n_levels = int(n_levels_per_cell.max())
    if n_levels_per_cell.nunique() > 1:
        print(
            "AVISO: numero de niveis verticais varia entre celulas "
            f"(min={n_levels_per_cell.min()}, max={n_levels_per_cell.max()}). "
            "Niveis faltantes serao preenchidos com NaN."
        )

    cell_ids = df["nc"].drop_duplicates().tolist()
    n_cells = len(cell_ids)
    cell_index = {nc: i for i, nc in enumerate(cell_ids)}

    glat = np.full(n_cells, np.nan)
    glon = np.full(n_cells, np.nan)
    cell_arrays = {v: np.full(n_cells, np.nan) for v in CELL_ONLY_VARS}
    level_arrays = {v: np.full((n_cells, n_levels), np.nan) for v in LEVEL_VARS}
    jphoto = np.full((n_cells, n_levels, N_JPHOTO), np.nan)

    for nc, sub in df_sorted.groupby("nc"):
        ci = cell_index[nc]
        glat[ci] = sub["glat"].iloc[0]
        glon[ci] = sub["glon"].iloc[0]
        for v in CELL_ONLY_VARS:
            cell_arrays[v][ci] = sub[v].iloc[0]
        li = sub["level_idx"].to_numpy()
        for v in LEVEL_VARS:
            level_arrays[v][ci, li] = sub[v].to_numpy()
        for j in range(N_JPHOTO):
            jphoto[ci, li, j] = sub[f"jphoto{j + 1}"].to_numpy()

    return {
        "n_cells": n_cells, "n_levels": n_levels,
        "glat": glat, "glon": glon,
        "cell_arrays": cell_arrays, "level_arrays": level_arrays,
        "jphoto": jphoto,
    }


def concat_grids(g1, g2):
    """Concatena as duas nuvens de celulas (arquivos distintos) ao longo da
    dimensao de celulas, fazendo padding de niveis se necessario."""
    n_levels = max(g1["n_levels"], g2["n_levels"])

    def pad(arr, target):
        if arr.shape[1] == target:
            return arr
        pad_width = [(0, 0)] * arr.ndim
        pad_width[1] = (0, target - arr.shape[1])
        return np.pad(arr, pad_width, mode="constant", constant_values=np.nan)

    glat = np.concatenate([g1["glat"], g2["glat"]])
    glon = np.concatenate([g1["glon"], g2["glon"]])
    cell_arrays = {
        v: np.concatenate([g1["cell_arrays"][v], g2["cell_arrays"][v]])
        for v in CELL_ONLY_VARS
    }
    level_arrays = {
        v: np.concatenate([pad(g1["level_arrays"][v], n_levels),
                            pad(g2["level_arrays"][v], n_levels)], axis=0)
        for v in LEVEL_VARS
    }
    jphoto = np.concatenate([pad(g1["jphoto"], n_levels),
                              pad(g2["jphoto"], n_levels)], axis=0)

    return {
        "n_cells": g1["n_cells"] + g2["n_cells"], "n_levels": n_levels,
        "glat": glat, "glon": glon,
        "cell_arrays": cell_arrays, "level_arrays": level_arrays,
        "jphoto": jphoto,
    }


# --------------------------------------------------------------------------
# Estimativa de resolucao e construcao da grade regular
# --------------------------------------------------------------------------
def estimate_grid_resolution(glat, glon):
    """Estima a resolucao (graus) da grade regular a partir da distancia
    mediana ao vizinho mais proximo entre os centros das celulas da malha
    nao-estruturada (distancia de grande circulo)."""
    pts = latlon_to_xyz(glat, glon)
    tree = cKDTree(pts)
    chord_dist, _ = tree.query(pts, k=2)
    nn_chord = chord_dist[:, 1]
    nn_angle_deg = np.degrees(2 * np.arcsin(np.clip(nn_chord / 2, -1, 1)))
    return float(np.median(nn_angle_deg))


def build_regular_grid(res_deg, lon_min, lon_max):
    lat_edges = np.arange(-90.0, 90.0 + res_deg / 2, res_deg)
    lat_edges[-1] = 90.0
    lat_centers = 0.5 * (lat_edges[:-1] + lat_edges[1:])

    lon_edges = np.arange(lon_min, lon_max + res_deg / 2, res_deg)
    lon_edges[-1] = lon_max
    lon_centers = 0.5 * (lon_edges[:-1] + lon_edges[1:])
    return lat_edges, lat_centers, lon_edges, lon_centers


def latlon_to_xyz(lat_deg, lon_deg):
    lat_rad = np.radians(lat_deg)
    lon_rad = np.radians(lon_deg)
    x = np.cos(lat_rad) * np.cos(lon_rad)
    y = np.cos(lat_rad) * np.sin(lon_rad)
    z = np.sin(lat_rad)
    return np.column_stack([x, y, z])


# --------------------------------------------------------------------------
# Interpolacao vertical (para altura fisica comum, em metros)
# --------------------------------------------------------------------------
def compute_target_heights(zm):
    return np.nanmean(zm, axis=0)


def vertical_interp_all(level_arrays, jphoto, source_height, target_height):
    n_cells = source_height.shape[0]
    n_lev_tgt = len(target_height)

    out_level = {v: np.full((n_cells, n_lev_tgt), np.nan) for v in level_arrays}
    out_jphoto = np.full((n_cells, n_lev_tgt, N_JPHOTO), np.nan)

    for c in range(n_cells):
        h = source_height[c]
        valid = ~np.isnan(h)
        if valid.sum() < 2:
            continue
        h_valid = h[valid]
        order = np.argsort(h_valid)
        h_sorted = h_valid[order]
        for v, arr in level_arrays.items():
            vals = arr[c][valid][order]
            out_level[v][c] = np.interp(
                target_height, h_sorted, vals, left=np.nan, right=np.nan
            )
        for j in range(N_JPHOTO):
            vals = jphoto[c, :, j][valid][order]
            out_jphoto[c, :, j] = np.interp(
                target_height, h_sorted, vals, left=np.nan, right=np.nan
            )
    return out_level, out_jphoto


# --------------------------------------------------------------------------
# Regrid horizontal (binning por media)
# --------------------------------------------------------------------------
def compute_grid_indices(glat, glon, lat_edges, lon_edges):
    lat_idx = np.clip(np.searchsorted(lat_edges, glat, side="right") - 1,
                       0, len(lat_edges) - 2)
    lon_idx = np.clip(np.searchsorted(lon_edges, glon, side="right") - 1,
                       0, len(lon_edges) - 2)
    return lat_idx, lon_idx


def bin_average_2d(values, lat_idx, lon_idx, n_lat, n_lon):
    size = n_lat * n_lon
    flat_idx = lat_idx * n_lon + lon_idx
    valid = ~np.isnan(values)
    sum_flat = np.bincount(flat_idx[valid], weights=values[valid], minlength=size)
    cnt_flat = np.bincount(flat_idx[valid], minlength=size)
    mean_flat = np.full(size, np.nan)
    nz = cnt_flat > 0
    mean_flat[nz] = sum_flat[nz] / cnt_flat[nz]
    return mean_flat.reshape(n_lat, n_lon), cnt_flat.reshape(n_lat, n_lon)


def bin_average_levels(values_2d, lat_idx, lon_idx, n_lat, n_lon):
    """values_2d shape (nCells, nLevels) -> retorna (nLevels, n_lat, n_lon)."""
    n_cells, n_lev = values_2d.shape
    size = n_lat * n_lon
    flat_idx = lat_idx * n_lon + lon_idx
    out = np.full((n_lev, n_lat, n_lon), np.nan)
    for lev in range(n_lev):
        vals = values_2d[:, lev]
        valid = ~np.isnan(vals)
        if not np.any(valid):
            continue
        sum_flat = np.bincount(flat_idx[valid], weights=vals[valid], minlength=size)
        cnt_flat = np.bincount(flat_idx[valid], minlength=size)
        mean_flat = np.full(size, np.nan)
        nz = cnt_flat > 0
        mean_flat[nz] = sum_flat[nz] / cnt_flat[nz]
        out[lev] = mean_flat.reshape(n_lat, n_lon)
    return out


def fill_gaps_nearest(glat, glon, lat_centers, lon_centers, n_source_cells,
                       cell_arrays, level_interp, jphoto_interp,
                       grid_2d, grid_level, grid_jphoto):
    """Preenche pixels da grade sem nenhuma celula-fonte (n_source_cells==0)
    usando o vizinho mais proximo da malha nao-estruturada original
    (equivalente a um preenchimento tipo Voronoi/nearest-neighbor). Pixels
    que ja tinham >=1 celula-fonte permanecem com a media calculada antes.

    Retorna os mesmos dicionarios/arrays, atualizados in-place, mais um
    array 2D 'fill_flag' (0 = media direta, 1 = preenchido por vizinho mais
    proximo, pois nenhuma celula da malha caiu nesse pixel).
    """
    n_lat, n_lon = n_source_cells.shape
    fill_flag = np.zeros((n_lat, n_lon), dtype=np.int32)

    empty_mask = n_source_cells == 0
    n_empty = int(empty_mask.sum())
    if n_empty == 0:
        return grid_2d, grid_level, grid_jphoto, fill_flag

    fill_flag[empty_mask] = 1
    lat_idx_e, lon_idx_e = np.where(empty_mask)

    tree = cKDTree(latlon_to_xyz(glat, glon))
    pts_empty = latlon_to_xyz(lat_centers[lat_idx_e], lon_centers[lon_idx_e])
    _, nn_idx = tree.query(pts_empty, k=1)

    for name in CELL_ONLY_VARS:
        grid_2d[name][lat_idx_e, lon_idx_e] = cell_arrays[name][nn_idx]

    for name in LEVEL_VARS:
        # level_interp[name] shape (nCells, nLev) -> (nLev, n_empty)
        grid_level[name][:, lat_idx_e, lon_idx_e] = level_interp[name][nn_idx, :].T

    # jphoto_interp shape (nCells, nLev, 17) -> (nLev, n_empty, 17)
    grid_jphoto[:, lat_idx_e, lon_idx_e, :] = np.transpose(
        jphoto_interp[nn_idx, :, :], (1, 0, 2)
    )

    return grid_2d, grid_level, grid_jphoto, fill_flag


# --------------------------------------------------------------------------
# Escrita do NetCDF
# --------------------------------------------------------------------------
def write_netcdf(out_path, lat_centers, lon_centers, target_height,
                  grid_2d, grid_level, grid_jphoto, n_source_cells, fill_flag,
                  res_deg, file1_name, file2_name):
    try:
        from netCDF4 import Dataset
    except ImportError:
        sys.exit(
            "ERRO: a biblioteca 'netCDF4' nao esta instalada.\n"
            "Instale com:  pip install netCDF4"
        )

    fill = 9.9692099683868690e36

    ds = Dataset(out_path, "w", format="NETCDF4")
    try:
        ds.createDimension("lat", len(lat_centers))
        ds.createDimension("lon", len(lon_centers))
        ds.createDimension("level", len(target_height))
        ds.createDimension("nJphotoReactions", N_JPHOTO)

        ds.description = (
            "Mapa global regular (lat, lon, altura fisica) obtido a partir "
            f"de '{file1_name}' e '{file2_name}' (malha nao-estruturada), "
            "via interpolacao vertical para altura fisica comum e regrid "
            "horizontal por media."
        )
        ds.history = "Gerado por csv_to_jphoto_netcdf.py"
        ds.grid_resolution_degrees = res_deg
        ds.regrid_method = "media dos centros de celula dentro de cada pixel da grade"

        v = ds.createVariable("lat", "f8", ("lat",))
        v.units = UNITS["lat"]; v.long_name = LONG_NAMES["lat"]
        v[:] = lat_centers

        v = ds.createVariable("lon", "f8", ("lon",))
        v.units = UNITS["lon"]; v.long_name = LONG_NAMES["lon"]
        v[:] = lon_centers

        v = ds.createVariable("level", "f8", ("level",))
        v.units = UNITS["level"]; v.long_name = LONG_NAMES["level"]
        v.positive = "up"
        v[:] = target_height

        v = ds.createVariable("n_source_cells", "i4", ("lat", "lon"))
        v.units = UNITS["n_source_cells"]
        v.long_name = LONG_NAMES["n_source_cells"]
        v[:, :] = n_source_cells

        v = ds.createVariable("fill_flag", "i4", ("lat", "lon"))
        v.long_name = (
            "0 = valor calculado por media direta de celulas da malha "
            "nativa; 1 = pixel sem celula nativa, preenchido pelo vizinho "
            "mais proximo (nearest-neighbor) da malha original"
        )
        v[:, :] = fill_flag

        for name in CELL_ONLY_VARS:
            var = ds.createVariable(name, "f8", ("lat", "lon"), fill_value=fill)
            var.units = UNITS[name]; var.long_name = LONG_NAMES[name]
            data = grid_2d[name]
            var[:, :] = np.ascontiguousarray(
                np.where(np.isnan(data), fill, data), dtype=np.float64
            )

        for name in LEVEL_VARS:
            var = ds.createVariable(
                name, "f8", ("level", "lat", "lon"), fill_value=fill
            )
            var.units = UNITS[name]; var.long_name = LONG_NAMES[name]
            data = grid_level[name]
            var[:, :, :] = np.ascontiguousarray(
                np.where(np.isnan(data), fill, data), dtype=np.float64
            )

        var = ds.createVariable(
            "jphoto", "f8", ("level", "lat", "lon", "nJphotoReactions"),
            fill_value=fill,
        )
        var.units = UNITS["jphoto"]; var.long_name = LONG_NAMES["jphoto"]
        var.comment = "Indice 0 = jphoto(1) ... indice 16 = jphoto(17) no CSV original"
        var[:, :, :, :] = np.ascontiguousarray(
            np.where(np.isnan(grid_jphoto), fill, grid_jphoto), dtype=np.float64
        )

        rv = ds.createVariable("jphoto_reaction", "i4", ("nJphotoReactions",))
        rv.long_name = "numero da reacao fotolitica (1 a 17)"
        rv[:] = np.arange(1, N_JPHOTO + 1)
    finally:
        ds.close()


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(
        description="Gera mapa global (lat, lon, level) em NetCDF a partir de Jphoto_00.csv/Jphoto_01.csv"
    )
    ap.add_argument("--file1", default="Jphoto_00.csv")
    ap.add_argument("--file2", default="Jphoto_01.csv")
    ap.add_argument("--out", default="jphoto.nc")
    ap.add_argument("--resolution", type=float, default=None,
                     help="Forca uma resolucao de grade (graus) em vez de estimar automaticamente")
    args = ap.parse_args()

    print(f"Lendo {args.file1} ...")
    df1 = read_jphoto_csv(args.file1)
    print(f"  {df1['nc'].nunique()} celulas, {len(df1)} linhas")

    print(f"Lendo {args.file2} ...")
    df2 = read_jphoto_csv(args.file2)
    print(f"  {df2['nc'].nunique()} celulas, {len(df2)} linhas")

    print("Organizando niveis verticais ...")
    g1 = build_level_grid(df1)
    g2 = build_level_grid(df2)
    grid = concat_grids(g1, g2)
    print(f"  Total: {grid['n_cells']} celulas, {grid['n_levels']} niveis (indice de modelo)")

    glat, glon = grid["glat"], grid["glon"]

    lon_min, lon_max = float(np.nanmin(glon)), float(np.nanmax(glon))
    if lon_min < -1.0:
        lon_min, lon_max = -180.0, 180.0
    else:
        lon_min, lon_max = 0.0, 360.0

    if args.resolution is not None:
        res_deg = args.resolution
        print(f"Usando resolucao forcada: {res_deg:.4f} graus")
    else:
        print("Estimando resolucao da grade a partir do espacamento entre celulas ...")
        res_deg = estimate_grid_resolution(glat, glon)
        print(f"  Resolucao estimada (mediana do vizinho mais proximo): {res_deg:.4f} graus")

    lat_edges, lat_centers, lon_edges, lon_centers = build_regular_grid(
        res_deg, lon_min, lon_max
    )
    n_lat, n_lon = len(lat_centers), len(lon_centers)
    print(f"  Grade global: {n_lat} x {n_lon} (lat x lon)")

    print("Calculando eixo vertical fisico comum (altura media por nivel) ...")
    target_height = compute_target_heights(grid["level_arrays"]["zm"])
    print(f"  {len(target_height)} niveis, de {target_height[0]:.1f} m a {target_height[-1]:.1f} m")

    print("Interpolando cada coluna para o eixo de altura comum ...")
    level_interp, jphoto_interp = vertical_interp_all(
        grid["level_arrays"], grid["jphoto"], grid["level_arrays"]["zm"], target_height
    )

    print("Calculando indices de grade horizontal ...")
    lat_idx, lon_idx = compute_grid_indices(glat, glon, lat_edges, lon_edges)

    print("Regrid horizontal (media) das variaveis 2D ...")
    grid_2d = {}
    for name in CELL_ONLY_VARS:
        grid_2d[name], n_source_cells = bin_average_2d(
            grid["cell_arrays"][name], lat_idx, lon_idx, n_lat, n_lon
        )

    print("Regrid horizontal (media) das variaveis 3D ...")
    grid_level = {}
    for name in LEVEL_VARS:
        grid_level[name] = bin_average_levels(
            level_interp[name], lat_idx, lon_idx, n_lat, n_lon
        )

    print("Regrid horizontal (media) do jphoto (17 reacoes) ...")
    grid_jphoto = np.full((len(target_height), n_lat, n_lon, N_JPHOTO), np.nan)
    for j in range(N_JPHOTO):
        grid_jphoto[:, :, :, j] = bin_average_levels(
            jphoto_interp[:, :, j], lat_idx, lon_idx, n_lat, n_lon
        )

    n_empty = int((n_source_cells == 0).sum())
    print(
        f"  Pixels sem celula-fonte direta: {n_empty} de {n_lat * n_lon} "
        f"({100 * n_empty / (n_lat * n_lon):.1f}%) -- preenchendo com o vizinho mais proximo ..."
    )
    grid_2d, grid_level, grid_jphoto, fill_flag = fill_gaps_nearest(
        glat, glon, lat_centers, lon_centers, n_source_cells,
        grid["cell_arrays"], level_interp, jphoto_interp,
        grid_2d, grid_level, grid_jphoto,
    )

    print(f"Escrevendo {args.out} ...")
    write_netcdf(
        args.out, lat_centers, lon_centers, target_height,
        grid_2d, grid_level, grid_jphoto, n_source_cells, fill_flag,
        res_deg, args.file1, args.file2,
    )
    print("Concluido.")


if __name__ == "__main__":
    main()
