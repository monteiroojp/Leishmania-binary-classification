"""Fase 2: Controle de Homologia sobre os positivos únicos (y = 1).

Agrupa peptídeos similares por identidade global (Needleman-Wunsch) >= 70%
OU contenção exata de substring (com comprimento mínimo >= 6 aa), sem
descartar nenhuma amostra. A coluna `homology_group` será usada na validação
cruzada agrupada (StratifiedGroupKFold) para evitar vazamento entre treino e teste.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
INTERIM_DIR = PROJECT_ROOT / "data" / "interim"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
REPORTS_DIR = PROJECT_ROOT / "reports"

IDENTITY_THRESHOLD = 0.70
MIN_SUBSTRING_LEN = 6


def needleman_wunsch_matches(seq_a: str, seq_b: str) -> tuple[int, int]:
    """Alinhamento global exato (match=+2, mismatch=-1, gap=-1).

    Retorna (n_matches, alignment_length).
    """
    la, lb = len(seq_a), len(seq_b)
    dp_score = np.zeros((la + 1, lb + 1), dtype=np.int32)
    dp_matches = np.zeros((la + 1, lb + 1), dtype=np.int32)
    dp_alen = np.zeros((la + 1, lb + 1), dtype=np.int32)

    for i in range(1, la + 1):
        dp_score[i, 0] = -i
        dp_alen[i, 0] = i
    for j in range(1, lb + 1):
        dp_score[0, j] = -j
        dp_alen[0, j] = j

    for i in range(1, la + 1):
        ca = seq_a[i - 1]
        for j in range(1, lb + 1):
            is_match = 1 if ca == seq_b[j - 1] else 0
            s_diag = dp_score[i - 1, j - 1] + (2 if is_match else -1)
            s_up = dp_score[i - 1, j] - 1
            s_left = dp_score[i, j - 1] - 1

            if s_diag >= s_up and s_diag >= s_left:
                dp_score[i, j] = s_diag
                dp_matches[i, j] = dp_matches[i - 1, j - 1] + is_match
                dp_alen[i, j] = dp_alen[i - 1, j - 1] + 1
            elif s_up >= s_left:
                dp_score[i, j] = s_up
                dp_matches[i, j] = dp_matches[i - 1, j]
                dp_alen[i, j] = dp_alen[i - 1, j] + 1
            else:
                dp_score[i, j] = s_left
                dp_matches[i, j] = dp_matches[i, j - 1]
                dp_alen[i, j] = dp_alen[i, j - 1] + 1

    return int(dp_matches[la, lb]), int(dp_alen[la, lb])


def main() -> None:
    df = pd.read_csv(PROCESSED_DIR / "positives_unique.csv")
    seqs = df["sequence"].tolist()
    ids = df["peptide_id"].tolist()
    n = len(seqs)

    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x: int, y: int) -> None:
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[ry] = rx

    edges: list[dict[str, object]] = []
    for i in range(n):
        si = seqs[i]
        for j in range(i + 1, n):
            sj = seqs[j]
            matches, alen = needleman_wunsch_matches(si, sj)
            id_global = matches / max(len(si), len(sj))
            is_sub = min(len(si), len(sj)) >= MIN_SUBSTRING_LEN and ((si in sj) or (sj in si))

            if id_global >= IDENTITY_THRESHOLD or is_sub:
                union(i, j)
                if id_global >= IDENTITY_THRESHOLD and is_sub:
                    reason = "identity>=0.70_and_substring"
                elif id_global >= IDENTITY_THRESHOLD:
                    reason = "identity>=0.70"
                else:
                    reason = "substring_containment"
                edges.append(
                    {
                        "peptide_id_1": ids[i],
                        "peptide_id_2": ids[j],
                        "len_1": len(si),
                        "len_2": len(sj),
                        "matches": matches,
                        "alignment_len": alen,
                        "global_identity": round(id_global, 4),
                        "is_substring": is_sub,
                        "link_reason": reason,
                    }
                )

    raw_clusters: dict[int, list[int]] = defaultdict(list)
    for idx in range(n):
        raw_clusters[find(idx)].append(idx)

    # Ordenação determinística: maior tamanho primeiro, desempate pelo menor peptide_id
    ordered_clusters = sorted(
        raw_clusters.values(),
        key=lambda members: (-len(members), ids[min(members)]),
    )

    group_labels = [""] * n
    group_sizes = [0] * n
    for g_idx, members in enumerate(ordered_clusters, start=1):
        label = f"POS_HOM_{g_idx:03d}"
        size = len(members)
        for m in members:
            group_labels[m] = label
            group_sizes[m] = size

    out_df = df.copy()
    out_df["homology_group"] = group_labels
    out_df["homology_group_size"] = group_sizes

    edges_df = pd.DataFrame(edges)
    out_df.to_csv(PROCESSED_DIR / "positives_with_groups.csv", index=False)
    edges_df.to_csv(INTERIM_DIR / "homology_edges.csv", index=False)

    multi_clusters = [c for c in ordered_clusters if len(c) > 1]
    singletons = len(ordered_clusters) - len(multi_clusters)
    largest_size = len(ordered_clusters[0]) if ordered_clusters else 0

    lines = [
        "# Relatório da Fase 2 — Controle de Homologia (`y = 1`)",
        "",
        "## 1. Critério Aplicado",
        f"- Identidade global (`matches / max(len_a, len_b)`) >= **{IDENTITY_THRESHOLD:.0%}**",
        f"- OU contenção exata de substring com comprimento mínimo >= **{MIN_SUBSTRING_LEN} aa**",
        "- Método de agrupamento: componentes conexos sobre o grafo de similaridade (sem descarte de sequências).",
        "",
        "## 2. Estatísticas Gerais dos Grupos",
        f"- Total de peptídeos positivos: **{n}**",
        f"- Total de grupos de homologia (`homology_group`): **{len(ordered_clusters)}**",
        f"- Grupos com 2+ membros (famílias/análogos): **{len(multi_clusters)}**",
        f"- Grupos unitários (singletons): **{singletons}**",
        f"- Maior grupo: **{largest_size} peptídeos** ({largest_size / n:.1%} dos positivos)",
        f"- Total de ligações registradas em `homology_edges.csv`: **{len(edges_df)}**",
        "",
        "## 3. Maiores Famílias Identificadas (Top 10)",
        "",
        "| Grupo | Tamanho | Faixa de tamanho (aa) | Exemplos de nomes / IDs |",
        "| :--- | ---: | :--- | :--- |",
    ]

    for g_idx, members in enumerate(multi_clusters[:10], start=1):
        sub = out_df.iloc[members]
        len_range = f"{int(sub["length"].min())}–{int(sub["length"].max())}"
        sample_names = [
            str(x).split("|")[0].strip()
            for x in sub["names"].dropna().head(3).tolist()
        ]
        preview = "; ".join(sample_names) if sample_names else ", ".join(sub["peptide_id"].head(3))
        lines.append(f"| `POS_HOM_{g_idx:03d}` | {len(members)} | {len_range} | {preview[:80]} |")

    report_text = "\n".join(lines) + "\n"
    (REPORTS_DIR / "phase2_homology_report.md").write_text(report_text, encoding="utf-8")
    print(report_text)


if __name__ == "__main__":
    main()
