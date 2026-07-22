# RANK-AUDIT for sparse mutation-specific drug ranking: cross-screen diagnostics, versioned falsification and an isogenic EGFR-TKI benchmark

Niu Niu1*, Fang Wei2#, Yan Wang2#, Hu Liu3*, Bin Wu4*

1 Department of Medical Oncology, National Cancer Center/National Clinical Research Center for Cancer/Cancer Hospital & Shenzhen Hospital, Chinese Academy of Medical Sciences and Peking Union Medical College, Shenzhen 518116, Guangdong Province, China  
2 Department of Medical Oncology, National Cancer Center/National Clinical Research Center for Cancer/Cancer Hospital, Chinese Academy of Medical Sciences and Peking Union Medical College, Beijing 100021, China  
3 Department of Medical Oncology, The Third People's Hospital of Shenzhen, Shenzhen, Guangdong Province, China; The Second Affiliated Hospital of Southern University of Science and Technology, Shenzhen 518116, Guangdong Province, China  
4 Department of Pulmonary and Critical Care Medicine, South China Hospital, Medical School, Shenzhen University, Shenzhen 518116, Guangdong Province, China

Fang Wei and Yan Wang contributed equally to this work.

*Corresponding authors: Bin Wu (wblytte@126.com), Hu Liu (drliuhu@126.com), Niu Niu (niuniu@cicams-sz.org.cn)

Corresponding-author telephone: +86-755-66618168 (institutional switchboard).  
Article type: Problem solving protocol

## Abstract

Complex drug-response predictors may not outperform mean baselines, but sparse within-model drug ranking poses a distinct estimand. We developed RANK-AUDIT, a staged audit workflow, and applied it to a frozen evidence-prior drug response index (EPDRI) for EGFR tyrosine kinase inhibitors. In GDSC2, EPDRI achieved mean within-model Spearman 0.784 (95% model-bootstrap interval 0.670-0.881), while leave-one-model-out drug identity achieved 0.780 (0.700-0.860); the paired difference was 0.004 (-0.116 to 0.107). In PRISM, EPDRI achieved 0.342 (0.135-0.550), compared with 0.713 (0.500-0.888) for drug identity; the difference was -0.370 (-0.607 to -0.111). Cross-screen transport was imprecise and portability was not established. A class-by-drug model showed no increment in GDSC2 but a non-replicated +0.101 increment in PRISM. A post-lock Ba/F3 programme contradicted the frozen furmonertinib-osimertinib order in all 13 constructs and triggered quarantine. A Ba/F3 benchmark covered paired L861Q and S768I afatinib-osimertinib edges in four and three programmes. Paired L858R anchors were available in three of four programmes, including only one of two validation programmes. That validation programme showed an L858R-versus-uncommon order reversal but shared authors and institutional affiliations with a development programme, precluding laboratory-independent validation. The benchmark therefore demonstrates the required baseline test rather than replicated genotype specificity. RANK-AUDIT extends strong-baseline evaluation to sparse within-model ranking through transport diagnostics, programme-level isogenic controls and versioned falsification.

Keywords: drug-response prediction; benchmarking; pharmacogenomics; EGFR; reproducibility; external validation; falsifiability

## 1. Introduction

Large pharmacogenomic screens have enabled computational models that map molecular profiles and drug representations to response measurements. GDSC, CCLE, CTRP and PRISM are now standard resources for model development and comparison [1-4]. Their scale, however, does not guarantee that a benchmark isolates the biological signal named in a model's claim. Drug identity, cell-line identity, tissue composition, concentration design and assay-specific response estimation can each produce predictable structure before genotype-specific information is used [5-8].

This distinction is especially important when a model ranks several drugs within each biological model. If one compound tends to produce lower IC50 or AUC values throughout a screen, a model can achieve a high within-model Spearman correlation by learning a nearly global drug order. Such performance may be operationally useful, but it is not evidence that the model has learned mutation-by-drug specificity. DrEval recently demonstrated at broad scale that drug-response models can fail to outperform predictors based on average drug and cell effects [6]. That result concerns cross-cell response prediction. The present problem is narrower but not redundant: the estimand is the ordering of drugs within a held-out model, the biological subgroup is sparse, and a strong rank baseline may itself change with the drug panel or screening platform. Recent evaluations have likewise emphasized application-aligned splits and cross-dataset generalization [7-9].

Sparse molecular subgroups amplify the problem. Uncommon EGFR mutations, including P-loop and alphaC-helix compressing (PACC) alterations, are represented by few cell models and often only one model for a named variant [10]. Evidence-informed priors can encode clinically and structurally motivated rankings under this scarcity, but they may draw on the same literature that informs curated actionability databases. They also age after their evidence freeze. A convincing validation therefore requires more than comparison with a tied or categorical baseline: it requires an empirical drug-identity control, model-level independence, transport across screens and a mechanism for retaining post-lock contradictions.

We constructed a five-module, one-command workflow and applied it to EPDRI, a frozen class-drug prior for EGFR TKI ranking. EPDRI served as an audited case rather than a presumed superior method. Relative to broad response-prediction audits, the intended contributions are extension to within-model ranking, direct transport of rank baselines between screens, versioned retention of post-lock contradictions, and a programme-level isogenic control set that demonstrates how the strong-baseline rule applies to sparse genotype evidence. We call this staged workflow RANK-AUDIT. No patient outcome was accessed for feature selection, fitting, stopping or significance testing.

## 2. Materials and Methods

### 2.1 Audit design

The workflow comprised five modules (Figure 1): label and identity audit; strong baseline comparison and cross-screen transport; genotype-by-drug increment testing; optional structural-feature escalation; and programme-level evidence lifecycle management. The original GDSC2 and PRISM analyses were completed under the protocol frozen on 20 July 2026 and were not subsequently modified. On 22 July, transport, categorical interaction, ESM capacity, literature terminology and isogenic-resource analyses were added as a post-result methodological layer prompted by peer critique. Before each added computation, its algorithm was frozen and all outcomes were committed for reporting; none is represented as preregistered before the original response results. Feasibility gates determined whether an analysis could run, not whether a biological claim was validated. Negative and non-replicated results were retained without score updates.

The unit of outer validation was a complete biological cell model. Rows from a held-out model could not enter training means, preprocessing, hyperparameter selection or feature fitting. The 31-patient institutional outcome file used in an earlier clinical case series was not read by any script in this audit.

### 2.2 Public response data and identity quality control

GDSC2 dose-response data from the 27 October 2023 release were linked to Cell Model Passports mutation summaries. Four available EGFR TKIs were retained: afatinib, erlotinib, gefitinib and osimertinib. Duplicate model-drug labels were excluded, and mutation classification was completed before score calculation.

PRISM Repurposing secondary-screen curve parameters from the 19Q4 version 4 release were obtained from the official Broad Institute Figshare record [4]. Afatinib, dacomitinib, erlotinib, gefitinib and osimertinib were available. Models failing STR profiling were excluded before response inspection. The MTS010 technical redo preference and curve-selection rule were likewise fixed before response inspection. These rules used screen identity, cell-line identity and curve-fit quality, not potency magnitude or drug-rank outcome. PC3 was excluded before response inspection because cross-resource identity and tissue labels were ambiguous.

The primary frozen-prior analysis included models assigned to PACC, classical-like, T790M-like or exon-20-insertion-like classes. Unknown classes were retained in the label audit but not assigned a class score. The external-ranking feasibility gate required at least five models, three TKIs and 15 model-drug observations. The cross-screen gate required at least five matched models and three matched TKIs.

### 2.3 Audited case model and reference comparator

EPDRI class-drug scores were read from the frozen `configs/priors.yaml` release generated on 15 June 2026. No GDSC2, PRISM or post-lock furmonertinib value was used to change a score. Higher EPDRI scores represented a preferred TKI ranking.

Exact-variant OncoKB actionability was included as a reference comparator [11]. OncoKB is a categorical clinical actionability resource rather than a quantitative potency model; extensive ties were expected, and the analysis was not interpreted as showing that EPDRI superseded OncoKB's intended use.

### 2.4 Drug-identity baselines

The within-screen drug-identity baseline estimated each drug's empirical mean response utility from all classifiable models except the held-out model. Utility was negative LN(IC50) for GDSC2 and negative AUC for PRISM. The term drug identity is used deliberately: this baseline may capture general pharmacological activity, concentration ranges, assay design and curve-fitting behaviour. It is not assumed to estimate intrinsic potency.

For cross-screen transport, the mean utility of each of four common TKIs was learned entirely in the other screen. If the target biological model also appeared in the source screen, that model was removed before the source drug mean was calculated. The resulting order was applied without recalibration to each target model. This analysis distinguished a portable drug ordering from a screen-internal ordering.

### 2.5 Genotype-specific incremental models

Drug-only and drug-plus-genotype models were evaluated separately in each screen. Outcomes were centred within biological model to remove model-wide sensitivity offsets. Drug-only models used one-hot drug identity. Incremental models added mutation-class-by-drug interactions. Ridge regularization was selected within every outer training set by grouped inner cross-validation over alpha values 0.01 to 1000. Unseen class-drug interactions in an outer fold were encoded as zero while retaining the drug main effect.

The primary contrast was the model-wise Spearman difference between drug-plus-genotype and drug-only prediction. Because the number of models was small, intervals were used to describe compatibility with the observed benchmark; non-detection was not interpreted as equivalence.

### 2.6 Frozen protein and drug representations

The canonical EGFR sequence was obtained from UniProt P00533. ESM-2 encoded residues 688-1022 in evaluation mode without fine-tuning [12]. Wild-type and mutant representations were differenced, and three prespecified norms summarized global, mutation-site and local-neighbourhood perturbation. Complex deletions and delins were not approximated as substitutions. Drug structures were frozen from PRISM metadata, and eight RDKit descriptors represented molecular weight, logP, topological polar surface area, hydrogen-bond donors and acceptors, rotatable bonds, fraction sp3 and ring count [13].

The initial checkpoint was `esm2_t6_8M_UR50D`; `esm2_t12_35M_UR50D` was specified as a 4.375-fold parameter-capacity sensitivity analysis using the identical sequence window, three fitted summaries and nested complete-model holdout. The larger checkpoint did not add independent biological models and was not treated as a power analysis. A 650M checkpoint was not used to support a stronger negative claim because five outer models cannot distinguish checkpoint quality from sampling variation; conclusions were restricted to the tested frozen implementations. Variant-only features are constant across drugs within one model and were therefore treated as a non-identifiability control. Predictive use required variant-by-drug interactions.

Boltz-2 was reserved as an auxiliary structural feature [14]. Failure of the ESM gate was not interpreted as proof that structural information is absent. Escalation stopped because only five substitution-only outer models were evaluable; bypassing the gate would still leave five outer observations and no credible incremental test for another feature family. No Boltz affinity value was generated or inspected.

### 2.7 Post-lock falsification and versioning

A post-lock conference-poster programme provided paired furmonertinib and osimertinib Ba/F3 IC50 measurements [27]. The frozen prior was not changed. Because all constructs shared one experimental programme, they were not treated as independent studies and no binomial or sign-test p value was calculated.

A coherent directional conflict triggered a registered falsification event. The affected comparison was placed in quarantine for prospective superiority language. The version policy preserves the evaluated release, records the challenge and requires an independently evaluated successor before a conflict can be labelled resolved. A prospective e-process protocol was also frozen, with an independent experimental programme as the sequential unit and a fixed betting score defined before any future eligible programme is inspected. Because the current poster was already known, no validated e-process result is claimed.

### 2.8 Minimal isogenic benchmark

A separate extraction protocol was frozen on 22 July 2026 before systematic numerical entry beyond the known poster programme. The primary scope was exact Ba/F3 cell-viability IC50 for G719S, S768I or L861Q with afatinib and osimertinib. Systems, endpoints and variant subtypes were not pooled. An experimental programme, rather than a construct row, was the evidence unit. Reports through 2020 formed the development set and reports from 2021 onward the validation set. Edges required at least three programmes; no random-effects variance was estimated. Raw drug direction was not considered genotype specific until compared with paired L858R, WT or exon-19-deletion values from the same programme. A post-result correction formalized that control without overwriting the frozen parent protocol [23-26].

PubMed was searched on 22 July 2026 with `EGFR[Title/Abstract] AND (Ba/F3[Title/Abstract] OR BaF3[Title/Abstract]) AND (afatinib[Title/Abstract] OR osimertinib[Title/Abstract])`, without a date restriction. A single reviewer screened all returned titles and abstracts, assessed candidate full texts, chained references from included and near-eligible reports and added the known poster from the retained grey-literature archive [27]. The release records every screening decision, exact source locator, construct inventory, sponsorship and laboratory overlap. Because drug names and Ba/F3 were required in titles or abstracts, eligible experiments reported only in figures, tables or non-PubMed sources could have been missed; citation chaining reduced but did not remove this sensitivity limitation.

### 2.9 Targeted open-full-text methodology audit

To place the case study in methodological context, Europe PMC was queried on 22 July 2026 for open-access articles published from 2019 through the audit date with the title or abstract phrase “drug response prediction” and at least one of GDSC, PRISM, CCLE or CTRP. The first 30 records returned by the fixed query were retrieved as machine-readable full text. Prespecified regular expressions searched for explicit drug-identity/mean-drug baselines, whole-cell-model holdout and cross-dataset validation terminology. This was a single-reviewer, machine-assisted scoping audit, not a systematic review or prevalence estimate. Failure to detect a term was not classified as confirmed methodological absence.

### 2.10 Statistical analysis

The primary endpoint was mean within-model Spearman rank correlation. Secondary metrics included NDCG at three, reciprocal rank, top-one credit with tie handling and pairwise concordance. Confidence intervals were generated from 5,000 bootstrap resamples of complete biological models. Paired effects were summarized as mean model-wise differences with bootstrap intervals. Prespecified exact two-sided sign-flip p values were retained as secondary descriptors. With 10 paired models, the minimum attainable two-sided p value was 0.001953; this discreteness was considered when interpreting the OncoKB comparison. No subgroup hypothesis test was performed for the three uncommon/PACC GDSC2 models.

## 3. Results

### 3.1 Label audit established feasibility but sparse genotype coverage

Cell Model Passports contained 27 EGFR-mutant models. GDSC2 supplied 84 unique observations across 21 EGFR-mutant models and four TKIs. Ten classifiable models, contributing 40 observations, entered the frozen-prior comparison. Three models represented the major uncommon variants G719S, S768I and L861Q. Each was retained as an individual coverage example; their number and heterogeneous tissue backgrounds did not support subgroup inference.

PRISM supplied 40 observations across eight classifiable EGFR-mutant models and five TKIs. Seven models and four TKIs overlapped GDSC2, producing 28 matched model-drug observations. Thus, all feasibility gates passed, but the uncommon-variant gate was understood as minimal coverage rather than inferential adequacy.

### 3.2 A drug-identity baseline reproduced GDSC2 ranking and exceeded EPDRI in PRISM

In GDSC2, EPDRI achieved a mean within-model Spearman correlation of 0.784 (95% model-bootstrap interval 0.670-0.881). The drug-identity baseline achieved 0.780 (0.700-0.860), giving a paired difference of 0.004 (-0.116 to 0.107; exact sign-flip p=0.938). The interval is compatible with advantages in either direction and does not establish equivalence.

Exact-variant OncoKB achieved 0.155 (-0.026 to 0.387). The EPDRI-OncoKB paired difference was 0.629 (0.440-0.788; exact p=0.001953). This p value was the smallest attainable two-sided value with 10 pairs and accompanied a tie-limited comparison to a resource not designed for quantitative potency ranking.

In PRISM, EPDRI achieved 0.342 (0.135-0.550), while drug identity achieved 0.713 (0.500-0.888). The paired difference was -0.370 (-0.607 to -0.111; exact p=0.039). These observations show that the frozen prior did not provide a stable increment over a strong empirical drug control in the available screens. They do not exclude a moderate genotype effect in a larger and more diverse benchmark.

### 3.3 Portability of the drug-identity ranking was not established

Across the four common TKIs, the within-screen drug-identity baseline achieved 0.780 in GDSC2. When its ordering was learned in PRISM, the point estimate in GDSC2 was 0.500 (0.160-0.800); the cross-minus-within difference was -0.281 (-0.660 to 0.060). In PRISM restricted to the same four TKIs, the within-screen estimate was 0.425 and the GDSC2-derived estimate was 0.375; the difference was -0.047 (-0.550 to 0.500). Both difference intervals included zero. The point estimates consistently favoured within-screen fitting, but the data were also compatible with no transport loss.

The seven model-wise GDSC2-PRISM correlations across the same four drugs were 1.00, -0.40, 0.00, 1.00, 0.80, 0.40 and 0.80 (mean 0.514; Figure 3A). Two models therefore had zero or negative agreement while two had complete agreement. With four ranks per model and a model-bootstrap interval for the mean of 0.114-0.857, cross-screen consistency was imprecisely estimated; no reliability coefficient or performance ceiling was derived from it.

Panel composition also mattered. The five-drug PRISM baseline was 0.713, whereas restriction to the four-drug transport panel after removing dacomitinib yielded 0.425. In a post-result leave-one-drug diagnostic, four-drug means ranged from 0.425 to 0.875 depending on the omitted TKI. Thus, neither the transport contrasts nor the panel sensitivity identify intrinsic potency; they show that portability and panel invariance cannot be assumed.

### 3.4 Genotype-specific increment was not reproducible

In complete-model holdout, adding class-by-drug interactions to a drug-only ridge model produced no Spearman increment in GDSC2: both methods averaged 0.780, and no outer model improved. In PRISM, the interaction model averaged 0.813 compared with 0.713 for drug only, a mean increment of 0.101 (0.025-0.188), with improvement in five of eight models. This within-PRISM contrast shows that genotype information was learnable there even though the frozen literature prior underperformed drug identity. Because the learned increment was absent in GDSC2, it remains platform-sensitive and unreplicated rather than confirmatory genotype signal.

The original frozen ESM-2 8M-by-drug interaction was evaluable in five substitution-only GDSC2 models. It achieved mean Spearman 0.720 (0.520-0.880), compared with 0.680 (0.520-0.880) for drug identity and 0.767 (0.577-0.919) for EPDRI. It improved over drug identity in one of five outer models and failed the escalation gate. The 35M sensitivity produced the same rank metrics because all 20 within-model drug ranks were identical, not because the continuous predictions were copied: their mean absolute 8M-35M difference was 0.286 (maximum 0.811). Ridge alpha was 100 in four folds for both checkpoints and 100 versus 1000 in the fifth. The tested three-norm summaries and regularized four-drug task therefore did not translate capacity into a different ordering; this does not imply that ESM embeddings lack information.

### 3.5 Post-lock evidence produced a coherent local falsification event

Thirteen mutation constructs from one post-lock Ba/F3 programme were evaluable under the frozen class rules [27]. Furmonertinib had lower IC50 than osimertinib in all 13 constructs, with a median 3.91-fold lower IC50 (range 2.20-6.46). The frozen class prior preferred furmonertinib in zero comparisons and therefore had 0/13 directional concordance.

This result was registered as a coherent conflict within one experimental programme. It was not assigned an inferential p value, interpreted as 13 independent studies or used as clinical efficacy evidence. The affected comparison entered quarantine, while the frozen prior and all reported validation remained unchanged. The audit thereby demonstrated detection and localization of prior ageing; validation of an updated prior remains future work.

### 3.6 The minimal isogenic benchmark passed its own drug-identity control only locally

The reproducible search returned 65 PubMed records; 60 were excluded at title/abstract screening and five full texts were assessed. Citation chaining added one full text and the retained archive added one poster; four peer-reviewed programmes entered the primary release, one poster was secondary and two reports failed the endpoint or system criteria [23-27]. Paired L861Q and S768I were covered by four and three programmes, corresponding to three and two laboratory clusters. G719S did not meet the three-programme paired-drug gate.

Absolute IC50 was programme dependent: L861Q-afatinib spanned 0.2-3.6 nM (18-fold), and assay readout, exposure, construct expression and IL-3 conditions varied or were incompletely reported. Afatinib is an irreversible ErbB-family blocker, whereas osimertinib is mutant selective; a global drug order in IL-3-withdrawn Ba/F3 proliferation is therefore biologically plausible and cannot be labelled clinical preference [28].

The raw afatinib-lower direction occurred in two of two development and two of two validation L861Q programmes, and in one of one development and two of two validation S768I programmes. A paired L858R anchor was available in three of the four L861Q programmes: both development programmes and one of two validation programmes. Shi 2023 did not report paired L858R values, so the control could not be applied there. L858R had the same order in both development programmes, meaning those results did not exceed drug identity (Figure 3B). In Oiki 2025, afatinib and osimertinib IC50 values were 0.39 and 0.20 nM for L858R, 0.20 and 4.50 nM for L861Q, and 1.50 and 68.0 nM for S768I, yielding programme-internal ratio-of-ratios of 43.9 and 88.4 (Figure 3C). This single validation-programme reversal shows that a genotype-by-drug contrast is identifiable, but it is not replicated evidence of mutation-specific superiority. Oiki 2025 and development-set Banno 2016 share four authors and Kindai University affiliations; the calendar split therefore provided temporal separation without laboratory separation, and the only order reversal lacked laboratory-independent validation. No exact paired Ba/F3 WT or exon-19-deletion anchor was available in the qualifying programmes.

### 3.7 Open-full-text terminology suggested uneven baseline reporting

The Europe PMC query identified 164 records and returned the first 30 eligible open-access full texts for the fixed audit. Drug-identity or mean-drug baseline terminology was detected in one of 30 full texts, whole-model holdout terminology in 12 and cross-dataset validation terminology in 20. The sole explicit drug-mean hit was a critical evaluation that warned that apparently good performance can arise from predicting each drug's average response across training cell lines [6]. Because this was a term audit, the remaining 29 records were classified only as non-detections, not as confirmed absence of an equivalent analysis.

## 4. Discussion

### 4.1 Extending strong-baseline audits to sparse within-model ranking

DrEval established the broad importance of drug- and cell-mean controls for cross-cell response prediction [6]. Our baseline result should therefore be read as an extension, not a rediscovery offered as the headline novelty. In sparse within-model ranking, EPDRI's GDSC2 correlation of approximately 0.78 was reproduced without mutation information, and the baseline exceeded EPDRI in PRISM. A mutation-specific ranking claim is consequently unidentified unless it improves on the drug order already present in the tested panel.

The cross-screen analysis adds a qualification not supplied by a within-screen baseline alone. Transport point estimates were lower, but wide intervals included no loss; direct rank portability was therefore not established rather than disproved. The seven raw model estimates and the PRISM panel diagnostic show that a screen-internal drug mean may combine pharmacology with concentration selection, assay technology, curve fitting and panel composition. This mechanism is plausible but not numerically separable here. The baseline should be called an empirical drug-identity effect, not intrinsic potency.

### 4.2 Non-detection is not equivalence

The available sample sizes were 10 classifiable GDSC2 models, eight PRISM models and five ESM-evaluable substitution models. These data cannot exclude a moderate genotype-specific effect. The categorical interaction's improvement in PRISM but not GDSC2 is also diagnostically important: genotype information can be learnable within a screen while a frozen literature prior encodes the wrong pattern for that screen. The comparison is learned versus frozen, not genotype versus no genotype. We therefore avoid both positive overstatement and an evidence-of-absence conclusion.

The three major uncommon cell-line variants are particularly limited. One model each for G719S, S768I and L861Q cannot estimate a PACC subgroup effect, and genotype is confounded with lineage. The minimal isogenic benchmark applies the same strong-baseline rule to itself. L858R anchoring was possible in three of four L861Q programmes and only one of two validation programmes. The raw drug direction reproduced across the calendar split, but two development programmes shared that order with L858R. Only Oiki 2025 showed an uncommon-versus-L858R order reversal; Oiki and development-set Banno share four authors and Kindai University affiliations. The split therefore tests later calendar time, not independent laboratory transport. This is one identifiable, unreplicated genotype-by-drug contrast rather than a stable mutation-specific treatment order.

### 4.3 Evidence locks enable audit but impose temporal cost

Evidence locking protects an evaluation from silent outcome-driven tuning, but every lock creates a dated model. The furmonertinib comparison demonstrates this cost unusually clearly: a single post-lock programme produced a consistent direction opposite to the frozen prior. The correct response is neither to hide the result nor immediately overwrite the score. A versioned system should retain the conflict, quarantine the affected claim, review independent evidence and evaluate a successor release prospectively.

This distinction defines auditable falsifiability. The present work validates detection and localization of a conflict; it does not validate the successor-update mechanism or the newly specified e-process. The latter uses programmes, not constructs, as sequential increments and must be deposited with a persistent timestamp before the next eligible programme is inspected. A new prior version starts a new monitor rather than erasing evidence against the old one.

### 4.4 Implications for drug-response benchmarking

Recent methodological work has called for application-aligned split designs, simple baselines and cross-dataset generalization [6-9,15-19]. RANK-AUDIT converts those principles into an executable gate sequence for sparse mutation-specific ranking. After source values are manually curated and verified, one command executes label audit, drug identity, complete-model increment tests, transport, ESM sensitivity, falsification logging, isogenic summaries, figures and document generation. It does not automate literature judgement or numerical extraction. At minimum, a study should report a tied null, drug identity, whole-model holdout, an explicit genotype increment, a separated transport test and a rule for retaining failed gates.

OncoKB-like actionability should not be used as the only baseline for quantitative response. Its categories answer a different clinical evidence question and create ties in a small drug panel. Conversely, a drug-only baseline should not be presented as biological truth. The value of the audit lies in placing each comparator inside its intended estimand.

### 4.5 Limitations

The case study is restricted to EGFR-mutant models and four or five TKIs. Four-drug Spearman values are coarse, and model-bootstrap intervals condition on a small, non-random panel. GDSC2 LN(IC50) and PRISM AUC are not interchangeable. Mutation classes omit expression, copy number, co-mutations and lineage. ESM analyses covered substitutions and compressed embeddings into three norms; identical 8M and 35M ranks therefore constrain only those implementations. The isogenic release contains few programmes; one validation programme lacked L858R anchoring, and the only observed order reversal came from a programme sharing authors and institutional affiliations with a development programme. Publication bias remains unidentified, while the title/abstract-limited PubMed query may separately have missed eligible experiments whose drugs or Ba/F3 system appeared only in full text, figures, tables or non-PubMed sources. Assay chemistry, exposure, receptor expression and IL-3 conditions are incompletely harmonized. The furmonertinib poster cannot establish clinical comparative efficacy. The 30-full-text terminology audit is not a systematic prevalence review.

## 5. Conclusions

In this EGFR TKI case study, high within-model ranking performance was reproducible by drug identity, while genotype-specific increments differed between screens. Cross-screen portability and panel invariance were not established. The isogenic release reproduced a raw drug direction across a calendar split, but L858R anchoring covered only one of two validation programmes. The sole observed reversal came from a programme sharing authors and institutional affiliations with development evidence. The resulting control demonstration is stronger than a mutation-specific efficacy claim. Mutation-specific quantitative increment remains unresolved rather than absent.

## Data Availability

GDSC2, Cell Model Passports and PRISM are public resources [20-22]. Source release identifiers and cryptographic hashes are included in the manifests. The versioned isogenic release contains programme metadata, exact observations, the complete 65-record screening table, search flow, laboratory-overlap flags, source locators and analysis code. The poster remains non-peer-reviewed evidence [27]. The complete versioned archive is supplied as a peer-review file.

## Code Availability

All scripts, frozen configurations, tests and run commands accompany the submission package. After manual literature screening, extraction and verification, `run_bib_rank_audit_pipeline.py` executes the computational workflow from curated inputs through numerical tables, isogenic summaries, figures and submission documents.

## Ethics Statement

This methodological audit used public cell-line pharmacology data and did not use identifiable human participant information or patient outcomes. Institutional ethics approval and consent were therefore not applicable to this analysis.

## Funding

This work was supported by the Guangdong Provincial Medical Science and Technology Research Fund [General Program, grant number b2025845].

## Acknowledgements

Generative artificial intelligence tools were used for language editing, code assistance and document preparation. All analysis scripts include unit or end-to-end tests, and numerical outputs, source data, citations and final claims were independently checked by the authors, who take full responsibility for the work.

## Competing Interests

The authors declare no relevant financial or non-financial competing interests.

## Author Contributions

Niu Niu conceived and designed the project, obtained funding, supervised the study, and reviewed and finalized the manuscript. Fang Wei drafted the initial manuscript. Yan Wang reviewed the manuscript and provided critical intellectual input. Bin Wu and Hu Liu contributed to algorithm development, audit design, data analysis and interpretation. All authors reviewed and approved the final manuscript and agreed to be accountable for the integrity and accuracy of the work.

## Author Biographies

Niu Niu is a medical oncologist whose work focuses on thoracic oncology, evidence synthesis and clinically interpretable computational methods for precision treatment selection.

Fang Wei is a medical oncologist whose work focuses on thoracic oncology and evidence synthesis for precision treatment selection.

Yan Wang is a medical oncologist with interests in critical appraisal, translational lung-cancer research and the interpretation of molecular evidence in therapeutic decision making.

Hu Liu is a medical oncologist who contributed to computational audit design, nested-validation interpretation and reproducible evaluation of molecularly informed treatment strategies.

Bin Wu is a pulmonary and critical care physician whose methodological work includes computational pharmacogenomics, algorithm evaluation, evidence integration and clinically grounded validation of precision-oncology models.

## Key Points

- Cross-screen rank-transport point estimates were lower but imprecise; portability and panel invariance of drug identity were not established.
- Versioned falsification retained a coherent post-lock conflict without silently rewriting the evaluated prior.
- A Ba/F3 benchmark applied an L858R drug-identity anchor and found one unreplicated order reversal.
- A drug-identity baseline reproduced high GDSC2 ranking without mutation information; genotype increment differed between screens.
- RANK-AUDIT provides an executable sequence of label, baseline, increment, transport, isogenic and falsification checks.

## References

1. Iorio F, Knijnenburg TA, Vis DJ, et al. A landscape of pharmacogenomic interactions in cancer. Cell. 2016;166:740-754. doi:10.1016/j.cell.2016.06.017.
2. Barretina J, Caponigro G, Stransky N, et al. The Cancer Cell Line Encyclopedia enables predictive modelling of anticancer drug sensitivity. Nature. 2012;483:603-607. doi:10.1038/nature11003.
3. Rees MG, Seashore-Ludlow B, Cheah JH, et al. Correlating chemical sensitivity and basal gene expression reveals mechanism of action. Nature Chemical Biology. 2016;12:109-116. doi:10.1038/nchembio.1986.
4. Corsello SM, Nagari RT, Spangler RD, et al. Discovering the anti-cancer potential of non-oncology drugs by systematic viability profiling. Nature Cancer. 2020;1:235-248. doi:10.1038/s43018-019-0018-6.
5. Haibe-Kains B, El-Hachem N, Birkbak NJ, et al. Inconsistency in large pharmacogenomic studies. Nature. 2013;504:389-393. doi:10.1038/nature12831.
6. Bernett J, Iversen P, Picciani M, et al. Critical evaluation of drug response prediction models with DrEval. Nature Communications. 2026;17:4238. doi:10.1038/s41467-026-72903-w.
7. Codice F, Pancotti C, Rollo C, et al. The specification game: rethinking the evaluation of drug response prediction for precision oncology. Journal of Cheminformatics. 2025. doi:10.1186/s13321-025-00972-y.
8. Kurilov R, Haibe-Kains B, Brors B. Assessment of modelling strategies for drug response prediction in cell lines and xenografts. Scientific Reports. 2020;10:2849. doi:10.1038/s41598-020-59656-2.
9. Tran NK, Klau GW. Drug response prediction: a critical systematic review of current datasets and methods. Pattern Recognition Letters. 2026;199:21-26. doi:10.1016/j.patrec.2025.10.016.
10. Robichaux JP, Le X, Vijayan RSK, et al. Structure-based classification predicts drug response in EGFR-mutant NSCLC. Nature. 2021;597:732-737. doi:10.1038/s41586-021-03898-1.
11. Chakravarty D, Gao J, Phillips SM, et al. OncoKB: a precision oncology knowledge base. JCO Precision Oncology. 2017;1:1-16. doi:10.1200/PO.17.00011.
12. Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science. 2023;379:1123-1130. doi:10.1126/science.ade2574.
13. Landrum G. RDKit: open-source cheminformatics software. https://www.rdkit.org/.
14. Passaro S, Corso G, Wohlwend J, et al. Boltz-2: towards accurate and efficient binding affinity prediction. bioRxiv. 2025. doi:10.1101/2025.06.14.659707.
15. Sada Del Real K, Swamy VS, Arcagni J, et al. Foundation models and deep learning for cancer drug response prediction: a framework for data, metrics, and validation. Briefings in Bioinformatics. 2026;27(3):bbag225. doi:10.1093/bib/bbag225.
16. Partin A, Vasanthakumari P, Narykov O, et al. Benchmarking community drug response prediction models: datasets, models, tools, and metrics for cross-dataset generalization analysis. Briefings in Bioinformatics. 2026;27(1):bbaf667. doi:10.1093/bib/bbaf667.
17. Herbert WG, Chia N, Jensen PA, Walther-Antonio MRS. Monotherapy cancer drug-blind response prediction is limited to intraclass generalization. PLOS Computational Biology. 2026;22(4):e1013232. doi:10.1371/journal.pcbi.1013232.
18. Kuenzi BM, Park J, Fong SH, et al. Predicting drug response and synergy using a deep learning model of human cancer cells. Cancer Cell. 2020;38:672-684.e6. doi:10.1016/j.ccell.2020.09.014.
19. Wang Q, Pan Y, Zhou M, et al. scDrugMap: benchmarking large foundation models for drug response prediction. Nature Communications. 2026;17:730. Published online 11 December 2025. doi:10.1038/s41467-025-67481-2.
20. Genomics of Drug Sensitivity in Cancer. GDSC2 fitted dose response, release 27 October 2023. https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx (22 July 2026, date last accessed).
21. Cell Model Passports. Mutation summary, release 16 March 2026. https://cog.sanger.ac.uk/cmp/download/mutations_summary_20260316.zip (22 July 2026, date last accessed).
22. Broad DepMap, Corsello S, Kocak M, Golub T. PRISM Repurposing 19Q4 Dataset, version 4. Figshare. 2019. doi:10.6084/m9.figshare.9393293.v4.
23. Banno E, Togashi Y, Nakamura Y, et al. Sensitivities to various epidermal growth factor receptor-tyrosine kinase inhibitors of uncommon epidermal growth factor receptor mutations L861Q and S768I. Cancer Science. 2016;107:1134-1140. doi:10.1111/cas.12980.
24. Masuzawa K, Yasuda H, Hamamoto J, et al. Characterization of the efficacies of osimertinib and nazartinib against cells expressing clinically relevant epidermal growth factor receptor mutations. Oncotarget. 2017;8:105479-105491. doi:10.18632/oncotarget.22297.
25. Shi C, Zhang C, Fu Z, et al. Antitumor activity of aumolertinib, a third-generation EGFR tyrosine kinase inhibitor, in non-small-cell lung cancer harboring uncommon EGFR mutations. Acta Pharmaceutica Sinica B. 2023;13:2613-2627. doi:10.1016/j.apsb.2023.03.007.
26. Oiki H, Suda K, Hamada A, et al. Efficacy of conventional and novel tyrosine kinase inhibitors for uncommon EGFR mutations: an in vitro study. Cells. 2025;14:1386. doi:10.3390/cells14171386.
27. Musib L, Kowanetz M, Li Q, et al. PP01.11 Furmonertinib is an oral, irreversible, highly brain-penetrant pan-EGFR inhibitor with activity against classical and atypical EGFR mutations. Journal of Thoracic Oncology. 2023;18(3 Suppl):e14-e15. doi:10.1016/j.jtho.2022.09.037.
28. Solca F, Dahl G, Zoephel A, et al. Target binding properties and cellular activity of afatinib (BIBW 2992), an irreversible ErbB family blocker. Journal of Pharmacology and Experimental Therapeutics. 2012;343:342-350. doi:10.1124/jpet.112.197756.

## Figure Legends

**Figure 1. RANK-AUDIT workflow for sparse mutation-specific drug ranking.** Label and identity quality control precede strong drug-identity baselines, genotype-specific increment testing, optional structural escalation and programme-level evidence lifecycle management. Coverage gates determine whether an analysis can run; increment, portability and falsification gates determine the scope of interpretation. The clinical patient cohort was not an input.

Alt text: Five linked modules show label audit, strong baselines, genotype-by-drug increment testing, frozen structural-feature escalation and an evidence lifecycle containing isogenic programmes and versioned conflicts. Interpretation gates cover coverage, increment, cross-screen portability and post-lock falsification.

**Figure 2. Results of the EGFR TKI benchmark audit.** (A) Mean within-model Spearman correlation for frozen EPDRI and the leave-one-model-out drug-identity baseline in the complete GDSC2 and PRISM panels. Error bars are 95% biological-model bootstrap intervals. (B) Within-screen versus cross-screen drug-identity ranking across four common TKIs; the same biological model was excluded from the source screen when present. (C) Increment in mean Spearman correlation from adding class-by-drug interactions to drug-only ridge models under complete-model holdout. (D) Paired Ba/F3 IC50 ratios in one post-lock furmonertinib programme [27]. All 13 ratios exceeded one, whereas the frozen prior agreed with the observed drug direction in 0/13 comparisons. Constructs are not treated as independent studies.

Alt text: Four panels compare the frozen evidence-prior drug response index (EPDRI) with drug identity in GDSC2 and PRISM, show lower but imprecise cross-screen transport point estimates, show class-by-drug increments of zero in GDSC2 and 0.10 in PRISM, and plot 13 osimertinib-to-furmonertinib half-maximal inhibitory concentration ratios above one with frozen-prior concordance of zero of 13.

**Figure 3. Cross-screen instability and the isogenic drug-identity control.** (A) Individual model-wise GDSC2-PRISM Spearman correlations across four common TKIs. (B) Programme-level log10 osimertinib-to-afatinib IC50 ratios for L858R, L861Q and S768I; values above zero favour lower afatinib IC50. Circles and squares denote development and validation programmes. Banno 2016 and Oiki 2025 share four authors and Kindai University affiliations, so these symbols do not imply laboratory-independent replication. Shi 2023 lacked paired L858R values. (C) Uncommon-variant minus L858R log10 drug-ratio contrasts within the same programme. Positive values indicate a shift toward afatinib relative to L858R. No pooled-effect model is fitted.

Alt text: Seven cross-screen correlations range from minus 0.4 to 1.0. Programme-level drug ratios show afatinib-lower ordering for L858R, L861Q and S768I in development, while the Oiki validation programme reverses the L858R order but not the uncommon-variant orders. Within-programme uncommon-minus-L858R contrasts are plotted around a zero reference.
