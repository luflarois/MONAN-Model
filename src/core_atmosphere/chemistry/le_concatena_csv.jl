using DataFrames, CSV, NetCDF, Dates, Printf, Statistics

function extrair_numero(nome_coluna)
    # Extrai o número do nome da coluna no formato "jphoto(X)"
    m = match(r"jphoto\((\d+)\)", nome_coluna)
    if m !== nothing
        return parse(Int, m.captures[1])
    else
        return nothing
    end
end

function identificar_colunas(df)
    # Identifica quais colunas existem no DataFrame
    nomes = names(df)
    
    # Limpa os nomes das colunas (remove espaços extras)
    nomes_limpos = [strip(nome) for nome in nomes]
    
    # Procura por colunas de célula (nc, cell_id, CellID, cell, etc.)
    col_cell = nothing
    for (i, nome) in enumerate(nomes_limpos)
        if nome == "nc" || nome == "cell" || nome == "cell_id" || nome == "CellID"
            col_cell = nomes[i]  # Usa o nome original
            break
        end
    end
    
    # Procura por colunas de nível (zt, zm, level, Level, nivel, etc.)
    col_nivel = nothing
    for (i, nome) in enumerate(nomes_limpos)
        if nome == "zt" || nome == "zm" || nome == "level" || nome == "Level" || nome == "nivel"
            col_nivel = nomes[i]  # Usa o nome original
            break
        end
    end
    
    # Procura por colunas jphoto
    col_jphoto = [col for col in nomes if occursin(r"jphoto", col)]
    
    return col_cell, col_nivel, col_jphoto
end

function criar_netcdf_jphoto(df, arquivo_prefixo, col_cell, col_nivel)
    println("\n" * repeat("=", 60))
    println("CRIANDO ARQUIVO NETCDF")
    println(repeat("=", 60))
    
    # Verifica as colunas que começam com "jphoto"
    colunas_jphoto = [col for col in names(df) if startswith(col, "jphoto")]
    
    if isempty(colunas_jphoto)
        error("Nenhuma coluna jphoto encontrada no DataFrame")
    end
    
    println("\nColunas jphoto encontradas: ", length(colunas_jphoto))
    
    # Extrai os números das colunas
    numeros = Int[]
    for col in colunas_jphoto
        num = extrair_numero(col)
        if num !== nothing
            push!(numeros, num)
        else
            @warn "Não foi possível extrair número de $col, ignorando"
        end
    end
    
    if isempty(numeros)
        error("Nenhum número válido extraído das colunas jphoto")
    end
    
    # Ordena os números
    sort!(numeros)
    n_jphoto = length(numeros)
    println("Número de espécies fotoquímicas: $n_jphoto")
    
    # Obtém os níveis
    niveis = unique(df[!, Symbol(col_nivel)])
    sort!(niveis)
    n_niveis = length(niveis)
    println("Número de níveis: $n_niveis")
    
    # Obtém as células únicas
    celulas = unique(df[!, Symbol(col_cell)])
    sort!(celulas)
    n_celulas = length(celulas)
    println("Número de células: $n_celulas")
    
    # Cria o arquivo NetCDF com timestamp para evitar conflitos
    timestamp = Dates.format(now(), "yyyymmdd_HHMMSS")
    nome_arquivo = "$(arquivo_prefixo)_jphoto_$timestamp.nc"
    
    # Usa caminho absoluto no diretório atual
    nome_arquivo = joinpath(pwd(), nome_arquivo)
    println("\nCriando arquivo: $nome_arquivo")
    
    # Verifica se o diretório existe e tem permissão de escrita
    dir_path = dirname(nome_arquivo)
    if !isdir(dir_path)
        println("  Criando diretório: $dir_path")
        mkpath(dir_path)
    end
    
    # Verifica permissão de escrita
    if !iswritable(dir_path)
        error("Sem permissão de escrita no diretório: $dir_path")
    end
    
    # Remove arquivo se existir
    if isfile(nome_arquivo)
        println("  Arquivo existente encontrado, removendo...")
        rm(nome_arquivo)
    end
    
    # Cria o arquivo NetCDF usando a API de baixo nível
    println("  Criando estrutura NetCDF...")
    
    try
        # Abre o arquivo em modo de criação
        NetCDF.open(nome_arquivo, "c") do nc
            # Define as dimensões
            dim_cell = defDim(nc, "cell", n_celulas)
            dim_level = defDim(nc, "level", n_niveis)
            dim_jphoto = defDim(nc, "jphoto_idx", n_jphoto)
            
            # Cria variáveis de coordenada
            var_cell = defVar(nc, "cell", Float64, (dim_cell,))
            var_level = defVar(nc, "level", Float64, (dim_level,))
            var_jphoto = defVar(nc, "jphoto_idx", Float64, (dim_jphoto,))
            
            # Adiciona atributos às variáveis de coordenada
            putAtt(var_cell, "long_name", "Índice da célula")
            putAtt(var_cell, "units", "1")
            putAtt(var_level, "long_name", "Índice do nível")
            putAtt(var_level, "units", "1")
            putAtt(var_jphoto, "long_name", "Índice da espécie fotoquímica")
            putAtt(var_jphoto, "units", "1")
            
            # Define a variável principal
            var_jphoto_data = defVar(nc, "jphoto", Float32, (dim_cell, dim_level, dim_jphoto))
            
            # Adiciona atributos à variável principal
            putAtt(var_jphoto_data, "long_name", "Taxas de fotólise Jphoto")
            putAtt(var_jphoto_data, "units", "s^-1")
            putAtt(var_jphoto_data, "description", "Taxas de fotólise para cada espécie fotoquímica")
            putAtt(var_jphoto_data, "_FillValue", NaN32)
            
            # Adiciona atributos globais
            putAtt(nc, NC_GLOBAL, "description", "Taxas de fotólise Jphoto")
            putAtt(nc, NC_GLOBAL, "global_units", "s^-1")
            putAtt(nc, NC_GLOBAL, "creation_date", string(now()))
            putAtt(nc, NC_GLOBAL, "source", "MONAN-Model Chemistry")
            putAtt(nc, NC_GLOBAL, "n_cells", n_celulas)
            putAtt(nc, NC_GLOBAL, "n_levels", n_niveis)
            putAtt(nc, NC_GLOBAL, "n_jphoto", n_jphoto)
            putAtt(nc, NC_GLOBAL, "Conventions", "CF-1.6")
            
            # Escreve os valores das variáveis de coordenada
            var_cell[:] = collect(Float64, 1:n_celulas)
            var_level[:] = collect(Float64, 1:n_niveis)
            var_jphoto[:] = collect(Float64, 1:n_jphoto)
            
            # Prepara os dados
            println("\nPreenchendo dados (isso pode levar alguns minutos)...")
            dados_jphoto = zeros(Float32, n_celulas, n_niveis, n_jphoto)
            
            # Preenche os dados
            células_processadas = 0
            for (i, cell) in enumerate(celulas)
                if i % 100 == 0
                    println("  Processando célula $i de $n_celulas...")
                end
                for (j, nivel) in enumerate(niveis)
                    # Filtra o DataFrame para esta célula e nível
                    mask = (df[!, Symbol(col_cell)] .== cell) .& (df[!, Symbol(col_nivel)] .== nivel)
                    if any(mask)
                        linha = df[mask, :]
                        for (k, num) in enumerate(numeros)
                            col_name = "jphoto($num)"
                            if hasproperty(linha, Symbol(col_name))
                                valor = linha[1, Symbol(col_name)]
                                # Verifica se o valor é válido
                                if !ismissing(valor) && !isnan(valor) && isfinite(valor)
                                    dados_jphoto[i, j, k] = Float32(valor)
                                else
                                    dados_jphoto[i, j, k] = NaN32
                                end
                            else
                                dados_jphoto[i, j, k] = NaN32
                            end
                        end
                        células_processadas += 1
                    else
                        dados_jphoto[i, j, :] .= NaN32
                    end
                end
            end
            println("  Células com dados: $células_processadas")
            
            # Escreve os dados
            println("\nEscrevendo dados no NetCDF...")
            var_jphoto_data[:, :, :] = dados_jphoto
        end
        
        println("\n✅ Arquivo NetCDF criado com sucesso: $nome_arquivo")
        println("   Dimensões: $n_celulas células x $n_niveis níveis x $n_jphoto espécies")
        println("   Tamanho total: $(n_celulas * n_niveis * n_jphoto) elementos")
        
        # Verifica o tamanho do arquivo
        if isfile(nome_arquivo)
            tamanho_mb = round(filesize(nome_arquivo) / 1024^2, digits=2)
            println("   Tamanho do arquivo: $tamanho_mb MB")
        end
        
    catch e
        println("  ❌ Erro ao criar NetCDF: $e")
        # Tenta criar um arquivo simples para teste
        println("  Tentando criar arquivo de teste...")
        try
            open("teste_netcdf.txt", "w") do f
                write(f, "Teste de escrita")
            end
            println("  ✅ Arquivo de teste criado com sucesso")
            rm("teste_netcdf.txt")
        catch e2
            println("  ❌ Erro ao criar arquivo de teste: $e2")
        end
        rethrow(e)
    end
    
    return nome_arquivo
end

function processar_arquivos()
    println(repeat("=", 60))
    println("PROCESSADOR DE DADOS JPHOTO EM JULIA")
    println(repeat("=", 60))
    
    # Lista de arquivos
    arquivos = ["Jphoto_00.csv", "Jphoto_01.csv"]
    dfs = DataFrame[]
    stats = []
    colunas_info = nothing
    
    println("\n" * repeat("-", 40))
    println("LENDO ARQUIVOS CSV")
    println(repeat("-", 40))
    
    for arquivo in arquivos
        println("\nLendo arquivo: $arquivo")
        df = CSV.read(arquivo, DataFrame)
        push!(dfs, df)
        
        # Identifica colunas neste DataFrame
        col_cell, col_nivel, col_jphoto = identificar_colunas(df)
        
        # Mostra todas as colunas para debug
        println("  Todas as colunas: $(join(names(df), ", "))")
        println("  Colunas encontradas:")
        println("    Coluna de célula (nc): $(col_cell !== nothing ? col_cell : "NÃO ENCONTRADA")")
        println("    Coluna de nível (zt/zm): $(col_nivel !== nothing ? col_nivel : "NÃO ENCONTRADA")")
        println("    Colunas jphoto: $(length(col_jphoto))")
        
        # Estatísticas básicas
        n_linhas = nrow(df)
        n_colunas = ncol(df)
        
        if col_cell !== nothing
            n_celulas = length(unique(df[!, Symbol(col_cell)]))
        else
            n_celulas = 0
        end
        
        if col_nivel !== nothing
            n_niveis = length(unique(df[!, Symbol(col_nivel)]))
            niveis = unique(df[!, Symbol(col_nivel)])
        else
            n_niveis = 0
            niveis = []
        end
        
        push!(stats, (arquivo, n_linhas, n_colunas, n_celulas, n_niveis))
        
        println("  Shape: $n_linhas x $n_colunas")
        if col_cell !== nothing
            println("  Células únicas (nc): $n_celulas")
        end
        if col_nivel !== nothing && !isempty(niveis)
            println("  Níveis únicos: $n_niveis")
            println("    min=$(minimum(niveis)), max=$(maximum(niveis))")
            println("    mean=$(mean(niveis))")
        end
        println("  Colunas jphoto: $(length(col_jphoto))")
        
        # Salva as informações de colunas se for o primeiro arquivo
        if colunas_info === nothing && col_cell !== nothing && col_nivel !== nothing
            colunas_info = (col_cell, col_nivel)
        end
    end
    
    # Se não encontrou automaticamente, tenta usar nc e zt (padrão)
    if colunas_info === nothing
        println("\n⚠️  Não foi possível identificar automaticamente as colunas.")
        println("   Verificando colunas disponíveis...")
        
        # Lista todas as colunas do primeiro arquivo
        colunas_disponiveis = names(dfs[1])
        println("   Colunas disponíveis: $(join(colunas_disponiveis, ", "))")
        
        # Tenta encontrar nc e zt manualmente (ignorando espaços)
        col_cell = nothing
        col_nivel = nothing
        
        for col in colunas_disponiveis
            col_limpo = strip(col)
            if col_limpo == "nc"
                col_cell = col
            elseif col_limpo == "zt"
                col_nivel = col
            end
        end
        
        if col_cell !== nothing && col_nivel !== nothing
            println("   ✅ Encontradas manualmente: '$col_cell' e '$col_nivel'")
            colunas_info = (col_cell, col_nivel)
        else
            # Se ainda não encontrou, tenta com os nomes exatos
            if "nc" in colunas_disponiveis
                col_cell = "nc"
            end
            if "zt" in colunas_disponiveis
                col_nivel = "zt"
            end
            
            if col_cell !== nothing && col_nivel !== nothing
                println("   ✅ Usando colunas: '$col_cell' e '$col_nivel'")
                colunas_info = (col_cell, col_nivel)
            else
                error("""
                Colunas 'nc' e 'zt' não encontradas.
                Colunas disponíveis: $(join(colunas_disponiveis, ", "))
                """)
            end
        end
    end
    
    col_cell, col_nivel = colunas_info
    
    println("\n" * repeat("=", 60))
    println("COLUNAS UTILIZADAS:")
    println(repeat("=", 60))
    println("  Célula: '$col_cell'")
    println("  Nível: '$col_nivel'")
    
    # Exibe estatísticas comparativas
    println("\n" * repeat("=", 60))
    println("ESTATÍSTICAS:")
    println(repeat("=", 60))
    for (i, (arquivo, n_linhas, n_colunas, n_celulas, n_niveis)) in enumerate(stats)
        println("  Arquivo $i ($arquivo):")
        println("    Linhas: $n_linhas")
        println("    Colunas: $n_colunas")
        println("    Células: $n_celulas")
        println("    Níveis: $n_niveis")
    end
    
    # Verifica células em comum
    celulas1 = unique(dfs[1][!, Symbol(col_cell)])
    celulas2 = unique(dfs[2][!, Symbol(col_cell)])
    celulas_comuns = intersect(celulas1, celulas2)
    total_celulas = union(celulas1, celulas2)
    
    println("\nCÉLULAS:")
    println("  Arquivo 1: $(length(celulas1))")
    println("  Arquivo 2: $(length(celulas2))")
    println("  Em comum: $(length(celulas_comuns))")
    println("  Total: $(length(total_celulas))")
    
    # Concatena os DataFrames
    println("\n" * repeat("-", 40))
    println("CONCATENANDO DATAFRAMES")
    println(repeat("-", 40))
    
    df_combined = vcat(dfs...)
    println("DataFrame combinado: $(nrow(df_combined)) linhas x $(ncol(df_combined)) colunas")
    
    # Cria o arquivo NetCDF
    arquivo_prefixo = "combined"
    criar_netcdf_jphoto(df_combined, arquivo_prefixo, col_cell, col_nivel)
end

# Executa o processamento
try
    processar_arquivos()
catch e
    println("\n❌ Erro durante o processamento: $e")
    println("Detalhes:")
    showerror(stderr, e, catch_backtrace())
end