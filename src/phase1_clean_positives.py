"""Fase 1: Auditoria, limpeza, padronização e integração dos dados positivos (y = 1).

Lê exclusivamente os datasets em `dbs/`, aplica as regras definidas no projeto:
- Recupera modificações terminais/rótulos do Grupo A (-NH2, Ac-, Propionyl-, etc.).
- Exclui casos incompatíveis do Grupo B (não-peptídeos, placeholders, dendrímeros,
  aminoácidos não-canônicos) registrando tudo em tabela de auditoria.
- Ignora propriedades físico-químicas pré-calculadas (Tópico 2).
- Não aplica corte por tamanho de cadeia nem por IC50 (Tópico 3).
- Deduplica apenas por sequência exata após limpeza, preservando rastreabilidade.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DBS_DIR = PROJECT_ROOT / "dbs"
INTERIM_DIR = PROJECT_ROOT / "data" / "interim"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
REPORTS_DIR = PROJECT_ROOT / "reports"

AA20_REGEX = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
N_TERM_CAPS = ("Ac-", "Propionyl-", "Aminoheptanoyl-", "Aminobutyryl-")
KNOWN_LABEL_TAG_REGEX = re.compile(r"\s*\((?:R9|Tat)\)$")


def clean_sequence(raw_value: Any) -> tuple[str | None, list[str], str | None]:
    """Padroniza uma sequência peptídica bruta segundo as regras da Fase 1.

    Retorna (clean_seq, modifications_applied, exclusion_reason).
    Se exclusion_reason não for None, clean_seq será None.
    """
    if pd.isna(raw_value):
        return None, [], "missing_sequence"

    text = str(raw_value).strip()
    if not text:
        return None, [], "missing_sequence"

    if text.lower() == "cyclic":
        return None, [], "grupo_b_cyclic_without_sequence"

    if "[" in text or "]" in text:
        if text.startswith("[(2S)"):
            return None, [], "grupo_b_non_peptide_iupac_molecule"
        return None, [], "grupo_b_fusion_placeholder_or_chemical_linker"

    if "Aib" in text or "AnthrylAla" in text or "Phol" in text or "Vol" in text:
        return None, [], "grupo_b_non_canonical_amino_acid"

    if "GVL1" in text or ")2K" in text:
        return None, [], "grupo_b_dendrimer_or_conjugate"

    mods: list[str] = []
    seq = text

    if seq.endswith("-NH2"):
        seq = seq[:-4]
        mods.append("C-term:-NH2")

    for cap in N_TERM_CAPS:
        if seq.startswith(cap):
            seq = seq[len(cap) :]
            mods.append(f"N-term:{cap[:-1]}")
            break

    if KNOWN_LABEL_TAG_REGEX.search(seq):
        seq = KNOWN_LABEL_TAG_REGEX.sub("", seq)
        mods.append("removed_parenthetical_tag")

    if " " in seq:
        seq = seq.replace(" ", "")
        mods.append("joined_internal_whitespace")

    seq = seq.upper()

    if not AA20_REGEX.fullmatch(seq):
        return None, mods, "grupo_b_non_canonical_or_invalid_chars"

    return seq, mods, None


def _join_unique(values: pd.Series) -> str:
    items = [str(v).strip() for v in values.dropna() if str(v).strip()]
    seen: list[str] = []
    for item in items:
        if item not in seen:
            seen.append(item)
    return " | ".join(seen)


def load_dbaasp() -> pd.DataFrame:
    df = pd.read_csv(DBS_DIR / "leish_db_dbaasp.csv")
    records = []
    for idx, row in df.iterrows():
        records.append(
            {
                "source": "dbaasp",
                "source_row": idx + 2,
                "original_id": str(row["id"]),
                "original_name": row.get("names_merged"),
                "raw_sequence": row.get("sequence"),
                "specie": row.get("matched_species"),
                "stage": None,
                "ic50": None,
                "url_source": None,
                "year": None,
                "notes": f"n_records_merged={row.get("n_records_merged")}; synthesis={row.get("synthesisType")}",
            }
        )
    return pd.DataFrame(records)


def load_albert() -> pd.DataFrame:
    df = pd.read_excel(DBS_DIR / "leish_db_Albert.xlsx", sheet_name="Hoja2")
    records = []
    for idx, row in df.iterrows():
        records.append(
            {
                "source": "albert",
                "source_row": idx + 2,
                "original_id": f"albert_row_{idx + 2}",
                "original_name": row.get("Group"),
                "raw_sequence": row.get("Sequence"),
                "specie": row.get("Specie"),
                "stage": row.get("Stage"),
                "ic50": pd.to_numeric(row.get("IC50"), errors="coerce"),
                "url_source": row.get("Url_source"),
                "year": row.get("Year"),
                "notes": None,
            }
        )
    return pd.DataFrame(records)


def load_uniprot() -> pd.DataFrame:
    df = pd.read_excel(DBS_DIR / "leish_db_Uniprot.xlsx", sheet_name="Banco de Peptídeos")
    records = []
    for idx, row in df.iterrows():
        records.append(
            {
                "source": "uniprot",
                "source_row": idx + 2,
                "original_id": str(row["ID"]),
                "original_name": row.get("Nome do Peptídeo"),
                "raw_sequence": row.get("Sequência de Aminoácidos (1 letra)"),
                "specie": row.get("Leishmania Alvo"),
                "stage": None,
                "ic50": None,
                "url_source": row.get("Link UniProt / Fonte"),
                "year": None,
                "notes": row.get("Observações / Modificações"),
            }
        )
    return pd.DataFrame(records)


def build_report(
    raw_df: pd.DataFrame,
    cleaned_df: pd.DataFrame,
    excluded_df: pd.DataFrame,
    unique_df: pd.DataFrame,
) -> str:
    lines: list[str] = [
        "# Relatório da Fase 1 — Limpeza e Integração dos Positivos (`y = 1`)",
        "",
        "## 1. Resumo por Fonte",
        "",
        "| Fonte | Registros brutos | Válidos após limpeza | Excluídos | Sequências únicas na fonte |",
        "| :--- | ---: | ---: | ---: | ---: |",
    ]

    for src in ["dbaasp", "albert", "uniprot"]:
        n_raw = int((raw_df["source"] == src).sum())
        sub_clean = cleaned_df[cleaned_df["source"] == src]
        n_valid = int(len(sub_clean))
        n_excl = int((excluded_df["source"] == src).sum())
        n_uniq = int(sub_clean["clean_sequence"].nunique())
        lines.append(f"| `{src}` | {n_raw} | {n_valid} | {n_excl} | {n_uniq} |")

    lines.extend(
        [
            f"| **Total integrado** | **{len(raw_df)}** | **{len(cleaned_df)}** | **{len(excluded_df)}** | **{len(unique_df)}** |",
            "",
            "## 2. Motivos de Exclusão (Auditoria)",
            "",
            "| Fonte | Motivo | Quantidade |",
            "| :--- | :--- | ---: |",
        ]
    )

    excl_counts = (
        excluded_df.groupby(["source", "exclusion_reason"], dropna=False)
        .size()
        .reset_index(name="count")
        .sort_values(["source", "count"], ascending=[True, False])
    )
    for _, r in excl_counts.iterrows():
        lines.append(f"| `{r["source"]}` | `{r["exclusion_reason"]}` | {int(r["count"])} |")

    lines.extend(
        [
            "",
            "## 3. Recuperações do Grupo A (Modificações/Rótulos Removidos)",
            "",
            f"- Total de registros válidos que passaram por limpeza do Grupo A: **{int(cleaned_df["terminal_mod_removed"].sum())}** registros.",
            f"- Total de sequências únicas que tiveram ao menos uma modificação do Grupo A: **{int(unique_df["terminal_mod_observed"].sum())}**.",
            "",
            "## 4. Distribuição de Comprimentos (Base Única Consolidada)",
            "",
            f"- Total de peptídeos positivos únicos (`y = 1`): **{len(unique_df)}**",
            f"- Comprimento mínimo: **{int(unique_df["length"].min())} aa**",
            f"- Mediana: **{float(unique_df["length"].median()):.1f} aa**",
            f"- Média: **{float(unique_df["length"].mean()):.2f} aa**",
            f"- Comprimento máximo: **{int(unique_df["length"].max())} aa**",
            "",
            "## 5. Sobreposição entre Fontes (Sequências Únicas)",
            "",
        ]
    )

    src_counts = unique_df["sources"].value_counts()
    for src_combo, cnt in src_counts.items():
        lines.append(f"- `{src_combo}`: **{int(cnt)}** peptídeos")

    return "\n".join(lines) + "\n"


def main() -> None:
    INTERIM_DIR.mkdir(parents=True, exist_ok=True)
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)

    frames = [df.dropna(axis=1, how="all") for df in (load_dbaasp(), load_albert(), load_uniprot())]
    raw_df = pd.concat(frames, ignore_index=True)
    for col in ("stage", "ic50", "url_source", "year", "notes"):
        if col not in raw_df.columns:
            raw_df[col] = None

    cleaned_rows: list[dict[str, Any]] = []
    excluded_rows: list[dict[str, Any]] = []

    for _, row in raw_df.iterrows():
        seq, mods, excl_reason = clean_sequence(row["raw_sequence"])
        record = row.to_dict()
        if excl_reason is not None:
            record["exclusion_reason"] = excl_reason
            excluded_rows.append(record)
        else:
            assert seq is not None
            record["clean_sequence"] = seq
            record["length"] = len(seq)
            record["terminal_mod_removed"] = len(mods) > 0
            record["mod_details"] = ";".join(mods) if mods else ""
            cleaned_rows.append(record)

    cleaned_df = pd.DataFrame(cleaned_rows)
    excluded_df = pd.DataFrame(excluded_rows)

    # Deduplicação por sequência exata após limpeza, preservando metadados
    grouped_rows: list[dict[str, Any]] = []
    for seq, grp in cleaned_df.groupby("clean_sequence", sort=True):
        sources_sorted = sorted(grp["source"].unique().tolist())
        ic50_vals = grp["ic50"].dropna()
        grouped_rows.append(
            {
                "sequence": seq,
                "length": len(seq),
                "y": 1,
                "sources": "|".join(sources_sorted),
                "n_sources": len(sources_sorted),
                "n_records": len(grp),
                "original_ids": _join_unique(grp["source"] + ":" + grp["original_id"].astype(str)),
                "names": _join_unique(grp["original_name"]),
                "terminal_mod_observed": bool(grp["terminal_mod_removed"].any()),
                "mod_details": _join_unique(grp["mod_details"].replace("", pd.NA)),
                "ic50_min": float(ic50_vals.min()) if len(ic50_vals) else None,
                "ic50_median": float(ic50_vals.median()) if len(ic50_vals) else None,
                "ic50_max": float(ic50_vals.max()) if len(ic50_vals) else None,
                "target_species": _join_unique(grp["specie"]),
                "notes": _join_unique(grp["notes"]),
            }
        )

    unique_df = (
        pd.DataFrame(grouped_rows)
        .sort_values(["length", "sequence"], kind="mergesort")
        .reset_index(drop=True)
    )
    unique_df.insert(0, "peptide_id", [f"LEISH_POS_{i + 1:04d}" for i in range(len(unique_df))])

    cleaned_df.to_csv(INTERIM_DIR / "positives_cleaned_records.csv", index=False)
    excluded_df.to_csv(INTERIM_DIR / "positives_excluded_records.csv", index=False)
    unique_df.to_csv(PROCESSED_DIR / "positives_unique.csv", index=False)

    report_text = build_report(raw_df, cleaned_df, excluded_df, unique_df)
    (REPORTS_DIR / "phase1_cleaning_report.md").write_text(report_text, encoding="utf-8")

    print(report_text)


if __name__ == "__main__":
    main()
