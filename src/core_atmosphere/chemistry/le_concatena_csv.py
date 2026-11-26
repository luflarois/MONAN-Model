import pandas as pd
import numpy as np
import xarray as xr
from datetime import datetime
import re
import os
from scipy.interpolate import griddata
import warnings
warnings.filterwarnings('ignore')

def ler_arquivo_jphoto(nome_arquivo):
    """
    Lê um arquivo CSV com dados Jphoto.
    """
    print(f"\nLendo arquivo: {nome_arquivo}")
    df = pd.read_csv(nome_arquivo)
    
    # Remover espaços em branco dos nomes das colunas
    df.columns = df.columns.str.strip()
    
    # Garantir que nc seja inteiro
    df['nc'] = df['nc'].astype(int)
    
    # Converter longitude para 0-360
    if 'glon' in df.columns:
        df['glon'] = df['glon'] % 360
    
    print(f"  Shape: {df.shape}")
    print(f"  Células únicas: {df['nc'].nunique()}")
    
    return df

def extrair_niveis_verticais(df):
    """
    Extrai os níveis verticais (zt) para cada célula.
    """
    # Para cada nc, pegar todos os zt
    niveis_por_cell = {}
    max_niveis = 0
    min_zt = float('inf')
    max_zt = -float('inf')
    
    for nc in df['nc'].unique():
        zt_values = df[df['nc'] == nc]['zt'].sort_values().values
        niveis_por_cell[nc] = zt_values
        max_niveis = max(max_niveis, len(zt_values))
        if len(zt_values) > 0:
            min_zt = min(min_zt, zt_values.min())
            max_zt = max(max_zt, zt_values.max())
    
    print(f"  Número máximo de níveis: {max_niveis}")
    print(f"  Range de zt: {min_zt:.1f} a {max_zt:.1f} m")
    
    # Usar os níveis da primeira célula que tem max_niveis
    niveis_ref = None
    for nc, zt in niveis_por_cell.items():
        if len(zt) == max_niveis:
            niveis_ref = zt
            print(f"  Usando níveis da célula {nc} como referência")
            break
    
    if niveis_ref is None:
        # Se nenhuma célula tem max_niveis, criar níveis uniformes
        niveis_ref = np.linspace(min_zt, max_zt, max_niveis)
        print(f"  Criando níveis uniformes: {max_niveis} níveis")
    
    return niveis_ref

def interpolar_2d(df, coluna, lats, lons, metodo='linear'):
    """
    Interpola dados 2D (lat, lon) para grade regular.
    """
    # Preparar dados
    df_2d = df.groupby('nc').first().reset_index()
    df_2d = df_2d[['glat', 'glon', coluna]]
    df_2d = df_2d.dropna(subset=[coluna])
    
    if len(df_2d) == 0:
        return None
    
    # Pontos conhecidos
    pontos = np.column_stack((df_2d['glat'], df_2d['glon']))
    valores = df_2d[coluna].values
    
    # Criar grade
    lon_grid, lat_grid = np.meshgrid(lons, lats)
    pontos_grade = np.column_stack((lat_grid.ravel(), lon_grid.ravel()))
    
    # Interpolar
    try:
        resultado = griddata(pontos, valores, pontos_grade, method=metodo, fill_value=np.nan)
        resultado = resultado.reshape(len(lats), len(lons))
        return resultado
    except:
        try:
            resultado = griddata(pontos, valores, pontos_grade, method='nearest', fill_value=np.nan)
            resultado = resultado.reshape(len(lats), len(lons))
            return resultado
        except:
            return None

def interpolar_3d_otimizado(df, coluna, lats, lons, niveis_ref, usar_todos_niveis=False):
    """
    Interpola dados 3D (lat, lon, lev) usando abordagem por níveis.
    """
    print(f"  Interpolando {coluna}...")
    
    n_lat = len(lats)
    n_lon = len(lons)
    
    # Se tiver muitos níveis, pular alguns para acelerar
    niveis_para_usar = niveis_ref
    if not usar_todos_niveis and len(niveis_ref) > 30:
        # Usar apenas 30 níveis uniformemente espaçados
        indices = np.linspace(0, len(niveis_ref)-1, 30, dtype=int)
        niveis_para_usar = niveis_ref[indices]
        print(f"    Usando {len(niveis_para_usar)} de {len(niveis_ref)} níveis (otimização)")
    
    n_lev = len(niveis_para_usar)
    resultado = np.full((n_lev, n_lat, n_lon), np.nan, dtype=np.float32)
    
    # Para cada nível vertical
    for k, zt_ref in enumerate(niveis_para_usar):
        # Encontrar valores neste nível para cada célula
        dados_nivel = []
        for nc in df['nc'].unique():
            df_nc = df[df['nc'] == nc].sort_values('zt')
            
            if len(df_nc) == 0:
                continue
            
            # Encontrar nível mais próximo
            zt_values = df_nc['zt'].values
            idx = np.argmin(np.abs(zt_values - zt_ref))
            
            if idx < len(df_nc):
                val = df_nc[coluna].iloc[idx]
                if not pd.isna(val):
                    lat = df_nc['glat'].iloc[0]
                    lon = df_nc['glon'].iloc[0] % 360
                    dados_nivel.append([lat, lon, val])
        
        if len(dados_nivel) == 0:
            continue
        
        dados_nivel = np.array(dados_nivel)
        pontos = dados_nivel[:, :2]
        valores = dados_nivel[:, 2]
        
        # Interpolar para grade 2D
        try:
            lon_grid, lat_grid = np.meshgrid(lons, lats)
            pontos_grade = np.column_stack((lat_grid.ravel(), lon_grid.ravel()))
            
            resultado_nivel = griddata(pontos, valores, pontos_grade, method='linear', fill_value=np.nan)
            resultado_nivel = resultado_nivel.reshape(len(lats), len(lons))
            resultado[k, :, :] = resultado_nivel
        except:
            try:
                resultado_nivel = griddata(pontos, valores, pontos_grade, method='nearest', fill_value=np.nan)
                resultado_nivel = resultado_nivel.reshape(len(lats), len(lons))
                resultado[k, :, :] = resultado_nivel
            except:
                pass
        
        # Progresso
        if (k + 1) % 5 == 0 or k == n_lev - 1:
            print(f"    Nível {k+1}/{n_lev} concluído")
    
    # Se usamos menos níveis, interpolar verticalmente para preencher todos
    if not usar_todos_niveis and len(niveis_para_usar) < len(niveis_ref):
        print(f"    Interpolando verticalmente para {len(niveis_ref)} níveis...")
        resultado_completo = np.full((len(niveis_ref), n_lat, n_lon), np.nan, dtype=np.float32)
        
        # Interpolação linear vertical
        for i in range(n_lat):
            for j in range(n_lon):
                valores_nivel = resultado[:, i, j]
                if np.any(~np.isnan(valores_nivel)):
                    try:
                        from scipy.interpolate import interp1d
                        f = interp1d(niveis_para_usar, valores_nivel, 
                                   kind='linear', bounds_error=False, fill_value=np.nan)
                        resultado_completo[:, i, j] = f(niveis_ref)
                    except:
                        resultado_completo[:, i, j] = valores_nivel[0]
        
        return resultado_completo
    
    return resultado

def criar_netcdf_grade_3d(df1, df2, nome_saida='jphoto.nc', 
                          res_lat=2.0, res_lon=2.0,
                          usar_todos_niveis=False,
                          processar_todos_jphoto=True):
    """
    Cria um arquivo NetCDF com grade regular 3D.
    """
    print("\n" + "="*70)
    print("CRIANDO NETCDF EM GRADE REGULAR 3D")
    print("="*70)
    
    # Encontrar colunas jphoto
    colunas_jphoto = [col for col in df1.columns if col.startswith('jphoto')]
    
    # Ordenar numericamente
    def extrair_numero(col):
        match = re.search(r'jphoto\((\d+)\)', col)
        return int(match.group(1)) if match else 0
    
    colunas_jphoto.sort(key=extrair_numero)
    n_reacoes = len(colunas_jphoto)
    
    print(f"\nReações fotolíticas: {n_reacoes}")
    
    # Combinar DataFrames
    print("\nCombinando DataFrames...")
    df_combinado = pd.concat([df1, df2], ignore_index=True)
    df_combinado = df_combinado.drop_duplicates(subset=['nc', 'zt'], keep='first')
    df_combinado = df_combinado.sort_values(['nc', 'zt']).reset_index(drop=True)
    
    # Garantir longitude 0-360
    df_combinado['glon'] = df_combinado['glon'] % 360
    
    print(f"  Total de linhas: {len(df_combinado):,}")
    print(f"  Células únicas: {df_combinado['nc'].nunique():,}")
    
    # Extrair níveis verticais
    print("\nExtraindo níveis verticais...")
    niveis_ref = extrair_niveis_verticais(df_combinado)
    n_niveis = len(niveis_ref)
    print(f"  Níveis verticais: {n_niveis}")
    
    # Definir grade com longitudes 0-360
    lat_min, lat_max = df_combinado['glat'].min(), df_combinado['glat'].max()
    
    # Adicionar margem
    lat_min = max(-90, lat_min - 0.5)
    lat_max = min(90, lat_max + 0.5)
    
    # Criar grades com valores únicos
    lats = np.arange(lat_min, lat_max + res_lat, res_lat)
    lons = np.arange(0, 360, res_lon)  # 0 a 360
    
    # Garantir que não tenha duplicatas
    lats = np.unique(lats)
    lons = np.unique(lons)
    
    n_lat = len(lats)
    n_lon = len(lons)
    
    print(f"\nGrade regular:")
    print(f"  Latitudes: {n_lat} pontos ({lats[0]:.1f} a {lats[-1]:.1f})")
    print(f"  Longitudes: {n_lon} pontos ({lons[0]:.1f} a {lons[-1]:.1f})")
    print(f"  Níveis: {n_niveis}")
    print(f"  Total de pontos: {n_lat * n_lon * n_niveis:,}")
    
    # Criar dataset
    print("\nCriando dataset xarray...")
    ds = xr.Dataset()
    
    # Coordenadas (lat, lon, lev)
    ds = ds.assign_coords({
        'lat': lats,
        'lon': lons,
        'lev': niveis_ref
    })
    
    # Adicionar atributos das coordenadas
    ds['lat'].attrs['units'] = 'degrees_north'
    ds['lat'].attrs['long_name'] = 'Latitude'
    ds['lon'].attrs['units'] = 'degrees_east'
    ds['lon'].attrs['long_name'] = 'Longitude'
    ds['lon'].attrs['valid_range'] = '0 to 360'
    ds['lev'].attrs['units'] = 'm'
    ds['lev'].attrs['long_name'] = 'Height (zt)'
    ds['lev'].attrs['positive'] = 'up'
    
    # Interpolar campos escalares (2D)
    print("\nInterpolando campos escalares (2D)...")
    campos_escalares = ['coszr', 'rlongup', 'sfc_albedo']
    
    for col in campos_escalares:
        if col in df_combinado.columns:
            print(f"  Processando {col}...")
            resultado = interpolar_2d(df_combinado, col, lats, lons)
            
            if resultado is not None:
                ds[col] = (('lat', 'lon'), resultado)
                ds[col].attrs['long_name'] = col
                validos = np.sum(~np.isnan(resultado))
                print(f"    Adicionado {col}: {validos:,} pontos válidos")
            else:
                print(f"    Falha ao interpolar {col}")
    
    # Interpolar campos verticais (3D)
    print("\nInterpolando campos verticais (3D)...")
    campos_verticais = ['zt', 'zm', 'press', 'temp', 'dzp', 'rho', 'pp', 'qv']
    
    # Processar campos prioritários
    campos_prioritarios = ['temp', 'press', 'zt']
    
    for col in campos_prioritarios:
        if col in df_combinado.columns:
            resultado = interpolar_3d_otimizado(df_combinado, col, lats, lons, niveis_ref, usar_todos_niveis)
            
            if resultado is not None:
                ds[col] = (('lev', 'lat', 'lon'), resultado)
                ds[col].attrs['long_name'] = col
                if col == 'zt':
                    ds[col].attrs['units'] = 'm'
                elif col == 'press':
                    ds[col].attrs['units'] = 'Pa'
                elif col == 'temp':
                    ds[col].attrs['units'] = 'K'
                validos = np.sum(~np.isnan(resultado))
                print(f"  Adicionado {col}: {validos:,} pontos válidos")
    
    # Processar outros campos verticais
    for col in campos_verticais:
        if col in df_combinado.columns and col not in campos_prioritarios:
            resultado = interpolar_3d_otimizado(df_combinado, col, lats, lons, niveis_ref, usar_todos_niveis)
            
            if resultado is not None:
                ds[col] = (('lev', 'lat', 'lon'), resultado)
                ds[col].attrs['long_name'] = col
                if col == 'zm':
                    ds[col].attrs['units'] = 'm'
                elif col == 'dzp':
                    ds[col].attrs['units'] = 'm'
                elif col == 'rho':
                    ds[col].attrs['units'] = 'kg/m3'
                elif col == 'pp':
                    ds[col].attrs['units'] = 'Pa'
                elif col == 'qv':
                    ds[col].attrs['units'] = 'kg/kg'
                validos = np.sum(~np.isnan(resultado))
                print(f"  Adicionado {col}: {validos:,} pontos válidos")
    
    # Interpolar TODOS os campos jphoto (17 reações)
    print(f"\nInterpolando TODOS os {n_reacoes} campos jphoto...")
    
    # Determinar quantas reações processar
    if processar_todos_jphoto:
        colunas_jphoto_processar = colunas_jphoto  # Todas as 17
        print(f"  Processando todas as {len(colunas_jphoto_processar)} reações")
    else:
        # Opcional: processar apenas algumas para teste
        n_para_processar = min(5, n_reacoes)
        colunas_jphoto_processar = colunas_jphoto[:n_para_processar]
        print(f"  Processando apenas {n_para_processar} reações (modo teste)")
    
    for jphoto in colunas_jphoto_processar:
        if jphoto in df_combinado.columns:
            print(f"\n  Processando {jphoto} ({colunas_jphoto.index(jphoto)+1}/{n_reacoes})...")
            resultado = interpolar_3d_otimizado(df_combinado, jphoto, lats, lons, niveis_ref, usar_todos_niveis)
            
            if resultado is not None:
                ds[jphoto] = (('lev', 'lat', 'lon'), resultado)
                idx = colunas_jphoto.index(jphoto) + 1
                ds[jphoto].attrs['long_name'] = f'Photolysis rate for reaction {idx}'
                ds[jphoto].attrs['units'] = 's^-1'
                validos = np.sum(~np.isnan(resultado))
                print(f"    ✅ Adicionado {jphoto}: {validos:,} pontos válidos")
            else:
                print(f"    ❌ Falha ao interpolar {jphoto}")
    
    # Adicionar atributos globais
    ds.attrs['title'] = 'Jphoto data on regular 3D grid'
    ds.attrs['description'] = 'Combined data from Jphoto_00.csv and Jphoto_01.csv interpolated to regular grid'
    ds.attrs['creation_date'] = datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    ds.attrs['n_reacoes_fotoliticas'] = n_reacoes
    ds.attrs['n_niveis_verticais'] = n_niveis
    ds.attrs['n_lat'] = n_lat
    ds.attrs['n_lon'] = n_lon
    ds.attrs['source_files'] = 'Jphoto_00.csv, Jphoto_01.csv'
    ds.attrs['interpolation_method'] = 'linear'
    ds.attrs['grid_resolution'] = f'{res_lat}x{res_lon} degrees'
    ds.attrs['all_jphoto_processed'] = str(processar_todos_jphoto)
    
    # Salvar arquivo
    print(f"\nSalvando arquivo NetCDF: {nome_saida}")
    
    # Configurar compressão
    encoding = {}
    for var in ds.data_vars:
        if 'lev' in ds[var].dims:
            encoding[var] = {'zlib': True, 'complevel': 4, 'dtype': 'float32', '_FillValue': np.nan}
        else:
            encoding[var] = {'zlib': True, 'complevel': 4, 'dtype': 'float32', '_FillValue': np.nan}
    
    ds.to_netcdf(nome_saida, encoding=encoding)
    
    # Estatísticas
    tamanho = os.path.getsize(nome_saida) / (1024 * 1024)
    print(f"\n✅ Arquivo NetCDF criado com sucesso!")
    print(f"  Tamanho: {tamanho:.2f} MB")
    print(f"  Dimensões: {dict(ds.dims)}")
    print(f"  Variáveis: {len(ds.data_vars)}")
    print(f"  Reações fotolíticas processadas: {len([v for v in ds.data_vars if v.startswith('jphoto')])}/{n_reacoes}")
    
    return ds

def main():
    """
    Função principal.
    """
    print("="*70)
    print("PROCESSADOR JPHOTO - TODAS AS 17 REAÇÕES")
    print("="*70)
    
    try:
        # Ler arquivos
        print("\n" + "-"*70)
        print("LENDO ARQUIVOS")
        print("-"*70)
        
        df1 = ler_arquivo_jphoto('Jphoto_00.csv')
        df2 = ler_arquivo_jphoto('Jphoto_01.csv')
        
        # Verificar overlap
        nc1 = set(df1['nc'].unique())
        nc2 = set(df2['nc'].unique())
        
        print(f"\nEstatísticas:")
        print(f"  Arquivo 1: {df1.shape[0]:,} linhas, {len(nc1):,} células")
        print(f"  Arquivo 2: {df2.shape[0]:,} linhas, {len(nc2):,} células")
        print(f"  Células em comum: {len(nc1 & nc2):,}")
        print(f"  Total células: {len(nc1 | nc2):,}")
        
        # Verificar níveis por célula
        niveis_cell1 = df1.groupby('nc').size()
        niveis_cell2 = df2.groupby('nc').size()
        print(f"\nNíveis por célula:")
        print(f"  Arquivo 1: min={niveis_cell1.min()}, max={niveis_cell1.max()}, mean={niveis_cell1.mean():.1f}")
        print(f"  Arquivo 2: min={niveis_cell2.min()}, max={niveis_cell2.max()}, mean={niveis_cell2.mean():.1f}")
        
        # Criar NetCDF em grade 3D com TODAS as 17 reações
        # processar_todos_jphoto=True para processar todas as 17 reações
        # usar_todos_niveis=False para acelerar (usa ~30 níveis e interpola)
        ds = criar_netcdf_grade_3d(df1, df2, 
                                   res_lat=2.0, res_lon=2.0,
                                   usar_todos_niveis=False,
                                   processar_todos_jphoto=True)  # <-- PROCESSAR TODAS AS 17
        
        print("\n" + "="*70)
        print("✅ PROCESSAMENTO CONCLUÍDO COM SUCESSO!")
        print("="*70)
        
        print("\nRESUMO FINAL:")
        print(f"  Arquivo: jphoto.nc")
        print(f"  Tamanho: {os.path.getsize('jphoto.nc') / (1024*1024):.2f} MB")
        print(f"  Dimensões: lat={len(ds.lat)}, lon={len(ds.lon)}, lev={len(ds.lev)}")
        print(f"  Variáveis totais: {len(ds.data_vars)}")
        print(f"  Reações jphoto: {len([v for v in ds.data_vars if v.startswith('jphoto')])}")
        
        print("\nPARA PLOTAR UMA REAÇÃO ESPECÍFICA:")
        print("  import xarray as xr")
        print("  import matplotlib.pyplot as plt")
        print("  ds = xr.open_dataset('jphoto.nc')")
        print("  ds['jphoto(5)'].isel(lev=0).plot()  # Reação 5")
        print("  plt.show()")
        
    except FileNotFoundError as e:
        print(f"\n❌ Erro: {e}")
        print("Verifique se os arquivos Jphoto_00.csv e Jphoto_01.csv existem.")
    except Exception as e:
        print(f"\n❌ Erro durante o processamento: {e}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    main()