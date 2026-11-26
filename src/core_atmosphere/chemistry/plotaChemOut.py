#!/usr/bin/env python3
"""
plot_chem_out.py

Plota, INTERATIVAMENTE NA TELA (plt.show(), não salva arquivo), uma variável
química e um nível vertical de um arquivo chem_out_AAAAMMDDHHMMSS.nc gerado
por mod_chem_output.f90 (grade regular lon/lat/lev, uma variável por espécie).

Uso:
    python plot_chem_out.py chem_out_20220714003000.nc
    python plot_chem_out.py            # pede o nome do arquivo interativamente

Requer: netCDF4, numpy, matplotlib, cartopy
"""

import sys
import numpy as np
import netCDF4 as nc
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# Variáveis do arquivo que NÃO são espécies químicas (não oferecer para plotar)
NAO_ESPECIES = {'lon', 'lat', 'lev', 'ncells_per_box'}


def escolhe_arquivo():
    if len(sys.argv) > 1:
        return sys.argv[1]
    return input("Digite o caminho do arquivo chem_out_*.nc: ").strip()


def lista_especies(ds):
    return sorted(v for v in ds.variables.keys() if v not in NAO_ESPECIES)


def imprime_niveis(nlev):
    niveis = np.arange(1, nlev + 1)
    print("=" * 60)
    print("NÍVEIS DISPONÍVEIS:")
    print("=" * 60)
    print(f"  Total de {nlev} níveis: {niveis}")
    print(f"  Intervalo: 1 a {nlev}")
    print("=" * 60)


def imprime_especies(especies):
    print("=" * 60)
    print("VARIÁVEIS (ESPÉCIES) DISPONÍVEIS:")
    print("=" * 60)
    for i, v in enumerate(especies, start=1):
        print(f"  {v}", end="   ")
        if i % 8 == 0:
            print()
    print()
    print("=" * 60)


def plota(ds, nome_var, nivel_1based):
    """Plota nome_var no nível nivel_1based (1..nlev) e mostra na tela."""

    lon = ds.variables['lon'][:]
    lat = ds.variables['lat'][:]
    var = ds.variables[nome_var]

    # var tem shape (lev, lat, lon) do jeito que o netCDF4/Python enxerga
    # (arquivo foi escrito em ordem Fortran (lon, lat, lev); numpy/netCDF4
    # leem em C-order, então a ordem aparece invertida aqui).
    dados = var[nivel_1based - 1, :, :]   # (lat, lon) -> já na forma certa p/ pcolormesh

    # trata _FillValue como NaN para não colorir as caixas vazias
    fill_value = getattr(var, '_FillValue', None)
    if fill_value is not None:
        dados = np.ma.masked_equal(dados, fill_value)

    units = getattr(var, 'units', '')
    valid_date = getattr(ds, 'valid_date', '')

    fig = plt.figure(figsize=(10, 6))
    ax = plt.axes(projection=ccrs.PlateCarree())
    ax.set_extent([lon.min(), lon.max(), lat.min(), lat.max()], crs=ccrs.PlateCarree())

    ax.add_feature(cfeature.COASTLINE, linewidth=0.8)
    ax.add_feature(cfeature.BORDERS, linewidth=0.5)
    ax.gridlines(draw_labels=True, linewidth=0.3, alpha=0.5)

    im = ax.pcolormesh(lon, lat, dados,
                        cmap='viridis',
                        transform=ccrs.PlateCarree(),
                        shading='auto')

    cbar = fig.colorbar(im, ax=ax, orientation='vertical', pad=0.05, shrink=0.85)
    cbar.set_label(units if units else nome_var)

    titulo = f"{nome_var} — nível {nivel_1based}"
    if valid_date:
        titulo += f" — {valid_date}"
    ax.set_title(titulo)

    plt.tight_layout()
    plt.show()   # <- janela interativa; não salva nada em disco


def main():
    caminho = escolhe_arquivo()

    with nc.Dataset(caminho, 'r') as ds:

        especies = lista_especies(ds)
        nlev = ds.dimensions['lev'].size

        imprime_especies(especies)
        imprime_niveis(nlev)

        nome_var = input("Digite o nome da variável que deseja plotar: ").strip()
        while nome_var not in especies:
            print(f"'{nome_var}' não encontrada no arquivo.")
            nome_var = input("Digite o nome da variável que deseja plotar: ").strip()

        while True:
            try:
                nivel = int(input(f"Digite o nível (1 a {nlev}): ").strip())
                if 1 <= nivel <= nlev:
                    break
                print(f"Nível fora do intervalo (1 a {nlev}).")
            except ValueError:
                print("Digite um número inteiro válido.")

        print(f"Plotando {nome_var} no nível {nivel}...")
        plota(ds, nome_var, nivel)


if __name__ == '__main__':
    main()
