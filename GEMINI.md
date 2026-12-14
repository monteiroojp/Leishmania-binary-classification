# Contexto e Regras do Projeto — Classificador Binário Anti-Leishmania

Este arquivo é carregado automaticamente pelo `agy` sempre que uma aba é aberta dentro deste diretório.

## 1. Objetivo do Projeto
- Construir um modelo de **Machine Learning supervisionado de classificação binária** para prever se um peptídeo possui ação contra **Leishmania** (`y = 1`) ou não (`y = 0`).
- Bases iniciais disponíveis em `dbs/`: apenas exemplos **positivos** (`leish_db_dbaasp.csv`, `leish_db_Albert.xlsx`, `leish_db_Uniprot.xlsx`), além do resumo `agrupamentoPeptideos.csv`.
- A classe negativa (`y = 0`) será construída posteriormente com pareamento de tamanho (mesma distribuição de quantidade de aminoácidos dos positivos).

## 2. Regras de Trabalho e Comunicação
- **Escopo de arquivos:** olhar e manipular **apenas** arquivos dentro de `/home/monteiroojp/Documents/Iniciação científica/leishBinaryClassifier/`.
- **Conhecimento de biologia do usuário é nulo:** toda modificação, filtro ou termo biológico precisa ser traduzido para linguagem simples e **justificado do ponto de vista prático/matemático para o modelo de ML** (sem jargões soltos).
- **Estilo colaborativo:** discutir decisões passo a passo antes de implementar scripts definitivos; explicar métricas e métodos desconhecidos sempre que solicitado.
- **Persistência de contexto:** sempre que uma decisão nova for tomada ou uma fase avançar, atualizar `docs/PROJECT_CONTEXT.md` (e este `GEMINI.md`, se houver mudança de regra/decisão).

## 3. Decisões Já Fechadas (Não Reabrir sem Pedir)
- **Tópico 1 — Grupo A (Modificações terminais e rótulos recuperáveis):** **Recuperar** removendo prefixos/sufixos nas pontas (`-NH2`, `Ac-`, `Propionyl-`, `Aminoheptanoyl-`, `Aminobutyryl-`), apagando rótulos entre parênteses (`(R9)`, `(Tat)`) e unindo blocos separados por espaço, preservando apenas a cadeia linear dos 20 aminoácidos canônicos.
- **Tópico 1 — Grupo B (Incompatíveis com sequência linear AA20):** **Excluir** (molécula IUPAC, `"Cyclic"` sem sequência, fusões com placeholders `[Linker]`/`[Cry3Aa Endotoxin]`, dendrímeros ramificados/conjugados e aminoácidos não-canônicos como `Aib`/`Phol`/`Vol`/`AnthrylAla`).
- **Tópico 2 (Colunas pré-calculadas):** Ignorar as propriedades físico-químicas pré-calculadas de `leish_db_Albert.xlsx`. Todas as features serão calculadas **dentro do próprio projeto**.
- **Tópico 3 — Tamanho de cadeia:** **Não** fazer corte de outliers baseado no comprimento (`4` a `74` aa preservados).
- **Tópico 3 — IC50 (`leish_db_Albert.xlsx`):** **Manter todas** as amostras inicialmente sem aplicar corte por `IC50` (reavaliar apenas após avaliação do modelo).
- **Tópico 4 / Fase 2 — Controle de Homologia:** **Não** descartar análogos parecidos. Agrupar por **identidade global (Needleman-Wunsch) ≥ 70% OU contenção exata de substring (≥ 6 aa)** na coluna `homology_group` para uso no `StratifiedGroupKFold`.

## 4. Estado Atual
- **Fase 1 concluída:** `src/phase1_clean_positives.py` → `data/processed/positives_unique.csv` (**188 positivos únicos**, `4` a `74` aa, mediana `19.5` aa).
- **Fase 2 concluída:** `src/phase2_homology_grouping.py` → `data/processed/positives_with_groups.csv` (**89 grupos de homologia**, 28 famílias com 2+ membros, maior grupo `POS_HOM_001` com 18 peptídeos / 9.6%).
- **Próximo passo:** **Fase 3 — Construção da Classe Negativa (`y = 0`) com pareamento de tamanho**.

## 5. Memória Detalhada
Consulte `docs/PROJECT_CONTEXT.md` para o plano completo (Fases 1 a 9), inventário detalhado de `dbs/`, glossário e histórico atualizado do projeto.
