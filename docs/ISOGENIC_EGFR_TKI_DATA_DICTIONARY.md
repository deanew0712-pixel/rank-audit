# Isogenic EGFR-TKI benchmark data dictionary

## Programme table

| Field | Required | Meaning |
|---|---|---|
| `programme_id` | yes | Stable release-independent programme identifier |
| `citation_id` | yes | DOI, PMID, conference identifier or local source identifier |
| `first_public_date` | yes | Earliest verifiable public date |
| `split` | yes | `development` or `validation` under the frozen date rule |
| `system` | yes | Experimental cellular system; primary release requires `Ba/F3` |
| `laboratory` | when known | Laboratory or coordinated experimental group |
| `sponsor` | when known | Academic, commercial, mixed or undisclosed |
| `independence_status` | yes | `independent`, `possibly_overlapping`, `same_programme`, `unclear` |
| `overlap_note` | yes | Basis for the independence decision |
| `assay_readout` | yes | Viability method such as MTT or CellTiter-Glo |
| `exposure_hours` | when reported | Drug exposure duration |
| `il3_condition` | when reported | IL-3 withdrawal or supplementation condition |
| `constructs_stated_total` | when identifiable | Total EGFR constructs stated as tested |
| `constructs_exact_values` | yes | Constructs with exact extractable primary endpoint values |
| `complete_inventory_available` | yes | Whether all tested constructs can be enumerated |
| `selective_reporting_risk` | yes | `low`, `some_concern`, `high`, `unclear` |
| `evidence_tier` | yes | Peer-reviewed table/data, peer-reviewed figure, preprint, poster |
| `source_url` | yes | Stable public URL or local source path |
| `source_hash` | when local | SHA-256 of retained source |

## Observation table

| Field | Required | Meaning |
|---|---|---|
| `programme_id` | yes | Foreign key to programme table |
| `source_variant` | yes | Variant string as reported |
| `variant_normalized` | yes | Normalized protein-level variant label |
| `source_drug` | yes | Drug name as reported |
| `drug_normalized` | yes | Normalized generic drug name |
| `endpoint` | yes | Primary release requires `cell_viability_IC50` |
| `value_original` | yes | Exact reported numerical value |
| `unit_original` | yes | Reported unit |
| `ic50_nm` | yes | Value converted to nM |
| `censoring` | yes | `none`, `left`, `right` or `interval` |
| `anchor_type` | yes | `none`, `L858R`, `WT` or other explicit anchor |
| `source_locator` | yes | Table, figure, supplement, page and row/panel |
| `extraction_method` | yes | `reported_table`, `reported_text`, `supplement_data`, `digitized_figure` |
| `verification_status` | yes | `single_checked` or `double_checked` |
| `notes` | no | Assay-specific qualification |

## Search and exclusion log

Every screened record receives `record_id`, query/source, decision, exclusion reason, full-text availability, system, endpoint, exact-value availability, and duplicate-programme status. This log is part of every release, including records with no usable observations.

`search_screening_records.csv` contains the complete database-query result and post-database additions. Its additional fields are `retrieval_route`, `query_date`, exact `query`, title, publication date and linked programme identifier. `search_flow.csv` reports the number of records at identification, title/abstract exclusion, full-text assessment and final inclusion stages. The raw PubMed ESearch response is retained as JSON.

## Derived strong-baseline tables

`isogenic_temporal_replication.csv` reports paired programme and laboratory-cluster counts separately for the frozen development and validation periods. `isogenic_drug_identity_control.csv` reports uncommon-variant and L858R log10 osimertinib-to-afatinib ratios within the same programme, their difference, the ratio of drug ratios and whether the observed drug order differs from L858R.
