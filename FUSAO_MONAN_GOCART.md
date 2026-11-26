# MONAN + química BRAMS/SPACK + aerossóis GOCART-2G + emissões FINN/RELACS

Ramo `monan-gocart-v2` — 2026-10-29.

## Princípio

* **Base: o MONAN** (`monan-chem`, com a química BRAMS/SPACK). Física, dinâmica, framework, init e
  build continuam sendo os do MONAN.
* O **GOCART-2G (aerossóis)** e o **Plume Rise Model** do `PACE-DAAQ/gocartMPAS` (`feature/plumerise`,
  e02b18c0) entram na pasta `src/core_atmosphere/chemistry`.
* Fora da química, cada trecho do gocartMPAS está dentro de um bloco

  ```fortran
  #ifdef DO_GOCART2G
     ... acoplamento GOCART-2G ...
  #else
     ... código original do MONAN ...
  #endif
  ```

  e foi verificado automaticamente: **sem `GOCART2G=true`, cada arquivo pré-processado é idêntico
  ao do MONAN**; com `GOCART2G=true`, é idêntico à versão acoplada. Os Makefiles seguem o mesmo
  princípio com `ifeq "$(GOCART2G)" "true"`.
* As duas químicas funcionam simultaneamente: BRAMS (gases: NO2, O3, …) e GOCART-2G (aerossóis).

## Como compilar

```bash
# MONAN + química BRAMS (idêntico ao MONAN fora da química)
make gfortran CORE=init_atmosphere
make gfortran CORE=atmosphere

# MONAN + química BRAMS + GOCART-2G + leitura de emissões (CAMS, FINN, RELACS) [+ Plume Rise]
make gfortran CORE=init_atmosphere GOCART2G=true PRM=true
make gfortran CORE=atmosphere      GOCART2G=true PRM=true
```

* `PRM=true` exige `GOCART2G=true`.
* A química BRAMS é ligada em tempo de execução por `config_chemistry` (`&chemistry`).
* O build por CMake continua sem química (como no MONAN).

## Namelist

Um único registro `&chemistry`: sem GOCART contém `config_chemistry`; com `GOCART2G=true` contém
`config_chemistry` **e** as opções `config_gocart2G_*`. O conjunto `config_physics_suite='MPAS-GOCART2G'`,
`config_mynn_mixchems`, `config_ntiedtke_ctrchems`, `config_ntiedtke_scavchems` e `&plumerisemodel`
só existem com `GOCART2G=true`.

## Emissões FINN/RELACS (gases) para a química BRAMS

As rotinas enviadas (`interp_biob_relacs`) estão em
`mpas_chemistry_init_gocart2G_emissions.F90` (init) e `mpas_chemistry_gocart2G_emissions_update.F90`
(rodada), com os campos nos Registries de emissões:

1. `init_atmosphere`, com `config_gocart2G_BIOBemis = true` (namelist do init), lê o FINN (stream
   `biob_relacs_emissions`) e grava `no2_biob_em`, `no_biob_em`,
   `ch4_biob_em`, `eth_biob_em`, `alka_biob_em`, `alke_biob_em`, `bio_biob_em`, `aro_biob_em`,
   `hcho_biob_em`, `ald_biob_em`, `ket_biob_em`, `ora1_biob_em`, `ora2_biob_em`
   (var_struct `biob_emissions`, molecules cm⁻² s⁻¹) no arquivo init;
2. o `atmosphere` lê `biob_emissions` do arquivo init e, a cada alarme de queimadas do GOCART
   (`config_gocart2G_biobemis_interval`, `&chemistry`), relê o stream `biob_relacs_emissions` e
   interpola no tempo (junto com as emissões de aerossóis do FINN);
3. a química BRAMS acessa os campos por

   ```fortran
   use monan_chemistry_vars   ! nbiob_relacs, biob_relacs_names(:), biob_relacs_em(:)%em(:), biob_relacs_available
   if (biob_relacs_available) then
      ! biob_relacs_em(1)%em(iCell) = emissão de NO2 (biob_relacs_names(1) = 'no2 ') etc.
   end if
   ```

   Os ponteiros são associados no início de `chemistry_driver` (`get_biob_relacs_emissions`). Sem
   `GOCART2G=true` os campos não existem, `biob_relacs_available = .false.` e o log diz isso no 1º passo.
   **Os campos ficam só acessíveis: ainda não são aplicados como fonte às espécies BRAMS.**

Exemplos de `streams.init_atmosphere` e `streams.atmosphere` com todos os streams de emissões (CAMS,
FINN, RELACS, PRM) estão em `src/core_atmosphere/chemistry/streams_exemplo/`.

## O que mudou dentro da química

* Pasta `chemistry/` do gocartMPAS completa (GOCART-2G, PRM, Registries, init) + as 5 rotinas FINN/RELACS.
* `chemistry/Makefile` unificado: alvo `all` (GOCART-2G/PRM → `libchem.a`, só com `GOCART2G=true`) e
  alvo `brams` (BRAMS/SPACK → `libchem_brams.a`, sempre). O `clean` do GOCART apagava `*.f90` (fontes do
  BRAMS!) — agora só apaga os `.f90` gerados a partir de `.F90`.
* `chemistry/utils_c/Makefile`: Sparse 1.3 (C K&R) compilado com `-std=gnu89` (necessário com GCC ≥ 14,
  inclusive no MONAN original).
* `mpas_chemistry_gocart2G_interface.F90`: `xice_threshold` calculado a partir de `config_frac_seaice`
  (mesma regra de `mpas_atmphys_initialize_real`), em vez de vir de `mpas_atmphys_vars`. Assim não foi
  preciso reorganizar `mpas_atmphys_vars`/Noah-MP como o gocartMPAS fez.
* `mpas_chemistry_gocart2G_forMPASphysics.F90`: número de espécies GOCART tirado do grupo `gocart2G`
  (o GOCART usava `num_scalars - moist - number`, que no MONAN inclui NO2/O3 e cnvcf/buoyx e faria o
  modelo abortar com `MPAS_LOG_CRIT`). Mesma correção no bloco GOCART de `mpas_atmphys_todynamics.F`.
* `&chemistry` único (o GOCART também tinha um registro `chemistry`; dois geram sub-rotinas duplicadas).
* Registry (química BRAMS, incondicional): `tend_no2`/`tend_o3` em `scalars_tend` e `lbc_no2`/`lbc_o3`
  logo após `lbc_qv`. A dinâmica e as fronteiras usam os índices de `scalars` posição a posição; antes
  disso, com `config_chemistry=.true.`, NO2/O3 recebiam tendências/contornos de outras espécies.
  `name_in_code` de no2/o3 passou de `index_no2` para `no2` (gerava `index_index_no2`).
* Correções de XML do GOCART: aspas em `mp_gocart2G_in` e em `tend_qsoapa`.

## O que entra fora da química (só com `GOCART2G=true`)

| Onde | O quê |
|---|---|
| `Registry.xml` (core e init) | pacote `mp_gocart2G_in`, opções de física, streams/estruturas GOCART, `lbc_cnvcf`/`lbc_buoyx` (alinhamento das LBCs com GF-MONAN) |
| `mpas_atm_core.F` | init/finalize GOCART e PRM; no passo: PRM → emissões → física → **química BRAMS** → dinâmica (com os sub-passos de cold start do MONAN) → química GOCART |
| `mpas_atm_time_integration.F` | `block_structs` para a microfísica |
| física (`mpas_atmphys_*`) | suíte `MPAS-GOCART2G`, Thompson acoplado (`mp_thompson_gocart2G`), mistura de aerossóis no MYNN, transporte/remoção convectiva no Tiedtke, AOPs no RRTMG, fluxos de precipitação, porosidade do solo |
| `physics_mmm`, `physics_wrf` | idem nos esquemas; arquivos novos `cu_ntiedtke_ctrans*.F*` |
| `init_atmosphere` (`cases`, `core_interface`, `static`) | etapa de inicialização GOCART/PRM (climatologias, emissões, LBCs) |

## O que ficou de fora do gocartMPAS

Mudanças que não são da química/acoplamento: CMake, framework (MUSICA, correções de streams do
MPAS develop), `core_test`, `Externals.cfg` (o MONAN mantém `physics_mmm` no repositório) e a
separação `mpas_atmphys_vars`/`mpas_atmphys_vars_noahmp`.

Também **não** foi aplicada a correção do MPAS 8.4.2 que troca `lbc_ni`/`lbc_nr` (fora da química).
Fica o registro: o mapeamento das LBCs é posicional e, no MONAN, `lbc_nr` vem antes de `lbc_ni`.

## Verificação feita

* **Identidade com o MONAN sem GOCART:** os 29 arquivos fora da química foram pré-processados em 5
  combinações de defines. Sem `DO_GOCART2G` são idênticos ao MONAN; a única exceção é o
  `Registry.xml` do core, que difere só nas entradas NO2/O3 da química BRAMS (`tend_no2`, `tend_o3`,
  `lbc_no2`/`lbc_o3` reposicionadas e `name_in_code`). Com `DO_GOCART2G` são idênticos à versão acoplada.
* Registries processados nas duas configurações: `scalars`, `scalars_tend` e `lbc_scalars` com a mesma
  ordem de grupos (moist, chem, number, convection[, gocart2G]); FINN/RELACS só com `GOCART2G=true`;
  um único `&chemistry`.
* Compilação (gfortran 14.2, MPICH 4.2.3, PnetCDF 1.14, NetCDF-C 4.9.3, NetCDF-Fortran 4.6.2):

  | | atmosphere_model | init_atmosphere_model |
  |---|---|---|
  | sem GOCART (`make gfortran CORE=…`) | ok | ok |
  | `GOCART2G=true PRM=true` | ok (BRAMS, GOCART-2G, PRM, leitura FINN/RELACS) | ok (inicialização GOCART + FINN/RELACS) |

* Teste de fumaça: o namelist padrão sem GOCART não tem nenhuma opção GOCART; com `config_chemistry = true`
  o pacote `chemistry` é ativado nas duas versões; com GOCART, `config_chemistry` e `config_gocart2G_*`
  são lidos do mesmo `&chemistry`. A execução para ao procurar a malha.
* **Não houve rodada com malha e dados reais** — é o próximo passo.
