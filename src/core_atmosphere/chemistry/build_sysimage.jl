#!/usr/bin/env julia
# -*- coding: utf-8 -*-
"""
build_sysimage.jl
==================

Roda ISSO UMA VEZ (leva alguns minutos) para gerar um "sysimage" -- uma
imagem pre-compilada do Julia com CSV, DataFrames, NCDatasets e
NearestNeighbors ja embutidos e ja JIT-compilados. Depois disso, chamar o
script principal com esse sysimage elimina quase todo o overhead de
compilacao que provavelmente esta dominando os 13s que voce mediu (dados de
~2900 celulas sao pouquissimo trabalho numerico -- o tempo quase certamente
esta indo para compilar CSV.jl/DataFrames.jl/NCDatasets.jl do zero a cada
execucao, nao para o calculo em si).

Uso (uma vez):
    julia --project=. build_sysimage.jl

Depois, todo run do script principal fica assim (nota o --sysimage):
    julia --sysimage jphoto_sysimage.so -t auto csv_to_jphoto_netcdf.jl \
        --file1 Jphoto_00.csv --file2 Jphoto_01.csv --out jphoto.nc

Se o "--sysimage" nao for usado, o script principal roda normalmente, so
que sem esse ganho.
"""

import Pkg

for pkg in ["PackageCompiler", "CSV", "DataFrames", "NCDatasets", "NearestNeighbors"]
    if Base.find_package(pkg) === nothing
        println("Instalando $(pkg) ...")
        Pkg.add(pkg)
    end
end

using PackageCompiler

println("Compilando sysimage (isso pode levar alguns minutos, mas so precisa rodar uma vez) ...")

create_sysimage(
    ["CSV", "DataFrames", "NCDatasets", "NearestNeighbors"];
    sysimage_path = "jphoto_sysimage.so",
    precompile_execution_file = isfile("precompile_workload.jl") ? "precompile_workload.jl" : nothing,
)

println("Pronto: jphoto_sysimage.so gerado.")
println("Rode o script principal assim:")
println("  julia --sysimage jphoto_sysimage.so -t auto csv_to_jphoto_netcdf.jl --file1 Jphoto_00.csv --file2 Jphoto_01.csv --out jphoto.nc")
