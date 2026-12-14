# Relatório da Fase 1 — Limpeza e Integração dos Positivos (`y = 1`)

## 1. Resumo por Fonte

| Fonte | Registros brutos | Válidos após limpeza | Excluídos | Sequências únicas na fonte |
| :--- | ---: | ---: | ---: | ---: |
| `dbaasp` | 123 | 123 | 0 | 123 |
| `albert` | 293 | 252 | 41 | 115 |
| `uniprot` | 36 | 28 | 8 | 20 |
| **Total integrado** | **452** | **403** | **49** | **188** |

## 2. Motivos de Exclusão (Auditoria)

| Fonte | Motivo | Quantidade |
| :--- | :--- | ---: |
| `albert` | `missing_sequence` | 32 |
| `albert` | `grupo_b_fusion_placeholder_or_chemical_linker` | 4 |
| `albert` | `grupo_b_non_canonical_amino_acid` | 3 |
| `albert` | `grupo_b_cyclic_without_sequence` | 1 |
| `albert` | `grupo_b_non_peptide_iupac_molecule` | 1 |
| `uniprot` | `grupo_b_dendrimer_or_conjugate` | 4 |
| `uniprot` | `grupo_b_fusion_placeholder_or_chemical_linker` | 2 |
| `uniprot` | `grupo_b_non_canonical_amino_acid` | 2 |

## 3. Recuperações do Grupo A (Modificações/Rótulos Removidos)

- Total de registros válidos que passaram por limpeza do Grupo A: **46** registros.
- Total de sequências únicas que tiveram ao menos uma modificação do Grupo A: **27**.

## 4. Distribuição de Comprimentos (Base Única Consolidada)

- Total de peptídeos positivos únicos (`y = 1`): **188**
- Comprimento mínimo: **4 aa**
- Mediana: **19.5 aa**
- Média: **21.57 aa**
- Comprimento máximo: **74 aa**

## 5. Sobreposição entre Fontes (Sequências Únicas)

- `albert|dbaasp`: **58** peptídeos
- `dbaasp`: **58** peptídeos
- `albert`: **52** peptídeos
- `uniprot`: **13** peptídeos
- `albert|dbaasp|uniprot`: **5** peptídeos
- `dbaasp|uniprot`: **2** peptídeos
