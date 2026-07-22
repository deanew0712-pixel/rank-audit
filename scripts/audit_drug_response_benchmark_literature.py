from __future__ import annotations

import argparse
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import requests


ROOT = Path(__file__).resolve().parents[1]
EUROPE_PMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPE_PMC_FULLTEXT = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML"
QUERY = (
    'TITLE_ABS:"drug response prediction" AND '
    '(GDSC OR PRISM OR CCLE OR CTRP) AND '
    'FIRST_PDATE:[2019-01-01 TO 2026-07-22] AND OPEN_ACCESS:Y'
)

TERM_FAMILIES = {
    "drug_identity_baseline": [
        r"drug[- ]only baseline",
        r"drug identity baseline",
        r"mean drug response",
        r"average (?:response|sensitivity) (?:for|of) each drug",
        r"per[- ]drug mean",
        r"na[iï]ve drug baseline",
    ],
    "whole_model_holdout": [
        r"leave[- ]one[- ]cell[- ]line[- ]out",
        r"leave[- ]cell[- ]line[- ]out",
        r"unseen cell lines",
        r"cell[- ]line[- ]wise split",
        r"grouped (?:cross[- ]validation|split).{0,40}cell line",
    ],
    "cross_dataset_validation": [
        r"cross[- ]dataset",
        r"cross[- ]study",
        r"external validation",
        r"trained on (?:the )?GDSC.{0,80}(?:tested|evaluated|validated) on (?:the )?(?:CCLE|CTRP|PRISM)",
        r"trained on (?:the )?(?:CCLE|CTRP|PRISM).{0,80}(?:tested|evaluated|validated) on (?:the )?GDSC",
    ],
}


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def xml_to_text(xml_text: str) -> str:
    root = ET.fromstring(xml_text)
    return " ".join(part.strip() for part in root.itertext() if part.strip())


def detect_term_families(text: str) -> dict[str, Any]:
    normalized = re.sub(r"\s+", " ", text).lower()
    output: dict[str, Any] = {}
    for family, patterns in TERM_FAMILIES.items():
        matches = []
        for pattern in patterns:
            match = re.search(pattern, normalized, flags=re.IGNORECASE)
            if match:
                start = max(0, match.start() - 90)
                end = min(len(normalized), match.end() + 130)
                matches.append(normalized[start:end])
        output[f"{family}_term_detected"] = bool(matches)
        output[f"{family}_context"] = " | ".join(matches[:2])
    return output


def search_records(page_size: int) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    response = requests.get(
        EUROPE_PMC_SEARCH,
        params={"query": QUERY, "format": "json", "pageSize": page_size, "resultType": "core"},
        timeout=60,
    )
    response.raise_for_status()
    payload = response.json()
    return payload.get("resultList", {}).get("result", []), {
        "request_url": response.url,
        "hit_count": int(payload.get("hitCount", 0)),
    }


def audit_record(record: dict[str, Any], session: requests.Session) -> dict[str, Any]:
    pmcid = str(record.get("pmcid") or "")
    row: dict[str, Any] = {
        "title": record.get("title"),
        "journal": record.get("journalTitle"),
        "publication_year": record.get("pubYear"),
        "doi": record.get("doi"),
        "pmid": record.get("pmid"),
        "pmcid": pmcid,
        "cited_by_count": record.get("citedByCount"),
        "fulltext_retrieved": False,
        "fulltext_sha256": "",
        "audit_status": "no_pmc_fulltext_identifier",
    }
    if not pmcid:
        row.update(detect_term_families(""))
        return row
    response = session.get(EUROPE_PMC_FULLTEXT.format(pmcid=pmcid), timeout=60)
    if response.status_code != 200:
        row["audit_status"] = f"fulltext_http_{response.status_code}"
        row.update(detect_term_families(""))
        return row
    try:
        fulltext = xml_to_text(response.text)
    except ET.ParseError:
        row["audit_status"] = "fulltext_xml_parse_error"
        row.update(detect_term_families(""))
        return row
    row["fulltext_retrieved"] = True
    row["fulltext_sha256"] = sha256_text(response.text)
    row["audit_status"] = "machine_term_audit_complete"
    row.update(detect_term_families(fulltext))
    return row


def main() -> None:
    parser = argparse.ArgumentParser(description="Run a reproducible open-full-text benchmark terminology audit.")
    parser.add_argument("--page-size", type=int, default=30)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "reports/bib_methodology_audit/literature_method_audit",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    records, search_metadata = search_records(args.page_size)
    with requests.Session() as session:
        rows = [audit_record(record, session) for record in records]
    audit = pd.DataFrame(rows)
    audit.to_csv(args.out_dir / "open_fulltext_method_term_audit.csv", index=False)

    retrieved = audit.loc[audit["fulltext_retrieved"]].copy()
    summary = {
        "audit_date_utc": datetime.now(timezone.utc).isoformat(),
        "database": "Europe PMC REST API",
        "query": QUERY,
        "search_metadata": search_metadata,
        "records_returned": len(audit),
        "open_fulltexts_retrieved": int(audit["fulltext_retrieved"].sum()),
        "term_detection_counts": {
            family: int(retrieved[f"{family}_term_detected"].sum())
            for family in TERM_FAMILIES
        },
        "interpretation_boundary": (
            "This is a single-reviewer, machine-assisted terminology audit of retrievable open full text. "
            "Failure to detect a term is not evidence that the method was absent."
        ),
        "term_patterns": TERM_FAMILIES,
    }
    (args.out_dir / "literature_audit_manifest.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    report = [
        "# Targeted Open-Full-Text Methodology Audit",
        "",
        f"Database: Europe PMC. Fixed query returned {len(audit)} records; {summary['open_fulltexts_retrieved']} machine-readable open full texts were retrieved.",
        "",
        "This is a scoping terminology audit, not a systematic review or a validated prevalence estimate. A negative term search is recorded only as non-detection in the retrieved text.",
        "",
        "## Detection counts",
        "",
    ]
    for family, count in summary["term_detection_counts"].items():
        report.append(f"- {family}: {count}/{summary['open_fulltexts_retrieved']} retrieved full texts")
    (args.out_dir / "literature_method_audit_report.md").write_text(
        "\n".join(report) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
