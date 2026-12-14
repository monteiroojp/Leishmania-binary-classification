# Relatório da Fase 2 — Controle de Homologia (`y = 1`)

## 1. Critério Aplicado
- Identidade global (`matches / max(len_a, len_b)`) >= **70%**
- OU contenção exata de substring com comprimento mínimo >= **6 aa**
- Método de agrupamento: componentes conexos sobre o grafo de similaridade (sem descarte de sequências).

## 2. Estatísticas Gerais dos Grupos
- Total de peptídeos positivos: **188**
- Total de grupos de homologia (`homology_group`): **89**
- Grupos com 2+ membros (famílias/análogos): **28**
- Grupos unitários (singletons): **61**
- Maior grupo: **18 peptídeos** (9.6% dos positivos)
- Total de ligações registradas em `homology_edges.csv`: **227**

## 3. Maiores Famílias Identificadas (Top 10)

| Grupo | Tamanho | Faixa de tamanho (aa) | Exemplos de nomes / IDs |
| :--- | ---: | :--- | :--- |
| `POS_HOM_001` | 18 | 10–34 | Dermaseptin S4 (1-10)AMD[M4K]; Dermaseptin-S1 (1-12); Dermaseptin S4 (5-16) |
| `POS_HOM_002` | 11 | 18–20 | Temp-SHd; Phylloseptin-7, PS-7; Amphibian |
| `POS_HOM_003` | 9 | 24–32 | Amphibian; Ocellatin-PT1; Ocellatin-PT2 |
| `POS_HOM_004` | 8 | 11–13 | Temporin-1Sa (3-13)[S3K]; Temporin-1Sa [S3K,V6K]; Temporin-1Sa [S3K,V6K,F13L] |
| `POS_HOM_005` | 8 | 14–41 | Mammals; Mammals; Mammals |
| `POS_HOM_006` | 6 | 9–27 | Engineered; Engineered; Engineered |
| `POS_HOM_007` | 6 | 11–15 | Cecropin A (1-7) + Melittin (5-9); Cecropin A (2-8) + Melittin (6-9), CM5, CM11; |
| `POS_HOM_008` | 6 | 23–23 | Syn-enterocin 15; Syn-safencin 77; Syn-safencin 82 |
| `POS_HOM_009` | 5 | 21–33 | Dermaseptin-H10, DRS-H10; Dermaseptin-1, DPh-1, DShypo 01, Dermaseptin-H4, DMS4; |
| `POS_HOM_010` | 4 | 9–19 | Defensin MGD1 (25-33) peptide B; Defensin MGD1(25-33) peptide D; Defensin MGD1 ( |
