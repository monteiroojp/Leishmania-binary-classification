# Memória Viva do Projeto (`leishBinaryClassifier`)

**Última atualização:** 2026-12-14  
**Fase atual:** Fase 2 concluída → Próxima etapa: **Fase 3 — Construção da Classe Negativa (`y = 0`)**

---

## 1. Visão Geral do Plano (Fases 1 a 9)
1. **Fase 1 — Auditoria, Integração e Limpeza dos Positivos (`y = 1`):** **[CONCLUÍDA]** via `src/phase1_clean_positives.py`.
2. **Fase 2 — Controle de Homologia:** **[CONCLUÍDA]** via `src/phase2_homology_grouping.py`.
3. **Fase 3 — Construção da Classe Negativa (`y = 0`):** **[PRÓXIMA]** obter peptídeos negativos biologicamente válidos (ex.: UniProt/Swiss-Prot sem anotação antimicrobiana/antiparasitária + eventuais negativos experimentais), aplicando amostragem pareada por tamanho (*length-matched sampling*), controle de homologia cruzada e checagem estatística (KS test).
4. **Fase 4 — Análise Exploratória Pós-Integração (EDA):** verificar alinhamento de tamanhos e diferenças entre fontes e classes.
5. **Fase 5 — Engenharia de Atributos:** calcular descritores composicionais e físico-químicos no projeto + testar embeddings de Protein Language Models (ex.: ESM-2).
6. **Fase 6 — Particionamento e Pipeline:** Hold-out cego + `StratifiedGroupKFold`, com normalização/seleção apenas dentro dos folds de treino.
7. **Fase 7 — Modelagem e Otimização:** Baseline (Regressão Logística), teste de sanidade por tamanho (AUC esperado ~ 0.50), modelos tabulares (RF, XGBoost, LightGBM, CatBoost, SVM) e modelos sobre embeddings.
8. **Fase 8 — Avaliação e Interpretabilidade:** MCC, ROC-AUC, PR-AUC, F1, SHAP/Permutation Importance e análise de erros por fonte/tamanho.
9. **Fase 9 — Empacotamento e Reprodutibilidade:** organização final de diretórios, pipeline serializado e documentação.

---

## 2. Entregáveis Gerados até Agora
- **Fase 1:**
  - `src/phase1_clean_positives.py`
  - `data/interim/positives_cleaned_records.csv` (403 registros válidos pré-deduplicação)
  - `data/interim/positives_excluded_records.csv` (49 registros excluídos com motivo explícito)
  - `data/processed/positives_unique.csv` (**188 peptídeos positivos únicos**, `y = 1`, `4–74` aa, mediana `19.5` aa)
  - `reports/phase1_cleaning_report.md`
- **Fase 2:**
  - `src/phase2_homology_grouping.py`
  - `data/interim/homology_edges.csv` (227 ligações por identidade ≥ 70% ou contenção exata ≥ 6 aa)
  - `data/processed/positives_with_groups.csv` (188 positivos com `homology_group` e `homology_group_size`: **89 grupos**, 28 famílias com 2+ membros, maior família `POS_HOM_001` com 18 peptídeos)
  - `reports/phase2_homology_report.md`

---

## 3. Registro de Decisões

| Tópico | Decisão | Status | Justificativa |
| :--- | :--- | :--- | :--- |
| **Tópico 1 — Grupo A (Modificações terminais e rótulos)** | **Recuperar** removendo `-NH2`, `Ac-`, `Propionyl-`, etc., rótulos `(R9)`/`(Tat)` e espaços entre blocos | **Decidido** | Preserva sequências válidas de 20 aminoácidos canônicos; flag mantida em metadados de auditoria. |
| **Tópico 1 — Grupo B (Não-lineares, placeholders, AA não-canônicos)** | **Excluir** e documentar como escopo do modelo (peptídeos lineares AA20) | **Decidido** | Prática padrão em ML de bioinformática baseada em sequência; evita ruído e memorização de tokens raros. |
| **Tópico 2: Colunas pré-calculadas (`Albert`)** | **Ignorar** e recalcular todas as propriedades físico-químicas no código do projeto | **Decidido** | Evita erros/inconsistências de origem e garante mesma régua para positivos e negativos. |
| **Tópico 3a: Outliers de tamanho de cadeia** | **Não cortar** por comprimento | **Decidido** | Datasets já são pequenos; preservar toda a faixa (`4` a `74` aa). |
| **Tópico 3b: Corte por `IC50` (`Albert`)** | **Manter todos** inicialmente sem corte por `IC50` | **Decidido** | Preserva volume de dados; reavaliar após análise de erros do modelo. |
| **Tópico 4 / Fase 2: Controle de homologia** | **Manter** análogos e agrupar por identidade global ≥ 70% OU contenção exata ≥ 6 aa (`StratifiedGroupKFold`) | **Decidido** | Evita *data leakage* sem perder dados; auditado em `homology_edges.csv` sem pontes espúrias entre famílias distintas. |

---

## 4. Glossário Mínimo (Biologia traduzida para ML)
- **Peptídeo e Aminoácidos Canônicos (AA20):** String formada pelo alfabeto fixo de **20 letras padrão** (`A, C, D, E, F, G, H, I, K, L, M, N, P, Q, R, S, T, V, W, Y`).
- **Modificações nas pontas (`Ac-`, `-NH2`, `Propionyl-`, etc.):** Tampas químicas nas extremidades da sequência; removidas para leitura uniforme pelos extratores.
- **Aminoácidos não canônicos (`Aib`, `Phol`, `Vol`, `AnthrylAla`):** Letras fora do alfabeto de 20.
- **Dendrímero (`(KKYRYHLKPF)2K-NH2`):** Estrutura ramificada em árvore/Y (não linear).
- **Placeholders (`[Linker]-[Fc Domain IgG1]`):** Rótulos indicando proteína omitida.
- **Identidade global e contenção:** Fração de letras coincidentes no alinhamento global (`matches / max_len`) e verificação de sub-sequências exatas (≥ 6 aa) para impedir que pedaços cortados de um mesmo peptídeo vazem entre treino e teste.
