#!/usr/bin/env python3
"""Build the reproducible search-screening record for the minimal isogenic benchmark."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/processed/isogenic_egfr_tki_mvp"
QUERY = (
    "EGFR[Title/Abstract] AND (Ba/F3[Title/Abstract] OR BaF3[Title/Abstract]) "
    "AND (afatinib[Title/Abstract] OR osimertinib[Title/Abstract])"
)
DATABASE_FULL_TEXT = {
    "27240419": ("include_primary", "BANNO_2016_CAS"),
    "29285266": ("include_primary", "MASUZAWA_2017_ONCOTARGET"),
    "37425047": ("include_primary", "SHI_2023_APSB"),
    "40940797": ("include_primary", "OIKI_2025_CELLS"),
    "35304574": ("exclude_primary_endpoint", "MANO_2022_MCT"),
}


def main() -> None:
    search = json.loads((DATA / "pubmed_search_2026-07-22_q1.json").read_text())
    summary = json.loads((DATA / "pubmed_search_union_summary_2026-07-22.json").read_text())[
        "result"
    ]
    ids = search["esearchresult"]["idlist"]
    rows: list[dict[str, object]] = []
    for pmid in ids:
        record = summary[pmid]
        decision, programme = DATABASE_FULL_TEXT.get(
            pmid, ("exclude_title_abstract", "")
        )
        rows.append(
            {
                "record_id": f"PMID{pmid}",
                "source": "PubMed",
                "retrieval_route": "database_query",
                "query_date": "2026-07-22",
                "query": QUERY,
                "title": record.get("title", ""),
                "publication_date": record.get("pubdate", ""),
                "decision": decision,
                "programme_id": programme,
                "exclusion_reason": (
                    "Title/abstract did not indicate exact Ba/F3 viability IC50 for the "
                    "prespecified uncommon variants and primary drug pair"
                    if decision == "exclude_title_abstract"
                    else (
                        "Pooled-barcode competitive-growth endpoint was not individual "
                        "Ba/F3 cell-viability IC50"
                        if decision.startswith("exclude_primary")
                        else ""
                    )
                ),
            }
        )

    rows.extend(
        [
            {
                "record_id": "PMID32820077",
                "source": "publisher/citation chaining",
                "retrieval_route": "backward_forward_citation",
                "query_date": "2026-07-22",
                "query": "Citation chaining from included and near-eligible reports",
                "title": "Preclinical characterization of atypical EGFR variants",
                "publication_date": "2020",
                "decision": "exclude_primary_system",
                "programme_id": "COS7_2020_MCT",
                "exclusion_reason": "COS7 phosphorylation IC50 was not Ba/F3 viability IC50",
            },
            {
                "record_id": "MUSIB_2022_PP01.11",
                "source": "retained conference archive",
                "retrieval_route": "grey_literature",
                "query_date": "2026-07-22",
                "query": "Known post-lock furmonertinib programme",
                "title": (
                    "PP01.11 Furmonertinib is an Oral, Irreversible, Highly Brain-Penetrant "
                    "Pan-EGFR Inhibitor with Activity Against Classical and Atypical EGFR Mutations"
                ),
                "publication_date": "2023-03",
                "decision": "include_secondary",
                "programme_id": "MUSIB_2022_IASLC_POSTER",
                "exclusion_reason": (
                    "Primary afatinib-osimertinib pair absent; retained for the post-lock "
                    "furmonertinib challenge"
                ),
            },
        ]
    )
    screening = pd.DataFrame(rows)
    screening.to_csv(DATA / "search_screening_records.csv", index=False)

    database = screening[screening.retrieval_route.eq("database_query")]
    assessed = screening[~screening.decision.eq("exclude_title_abstract")]
    flow = pd.DataFrame(
        [
            ("PubMed records identified", len(database)),
            ("Title/abstract exclusions", int(database.decision.eq("exclude_title_abstract").sum())),
            ("Database full texts assessed", int(database.decision.ne("exclude_title_abstract").sum())),
            ("Additional citation-chaining reports assessed", 1),
            ("Grey-literature programmes assessed", 1),
            ("Primary peer-reviewed programmes included", int(assessed.decision.eq("include_primary").sum())),
            ("Secondary poster programmes retained", int(assessed.decision.eq("include_secondary").sum())),
            ("Full-text reports excluded from primary release", int(assessed.decision.str.startswith("exclude_primary").sum())),
        ],
        columns=["stage", "n_records"],
    )
    flow.to_csv(DATA / "search_flow.csv", index=False)
    print(flow.to_string(index=False))


if __name__ == "__main__":
    main()
