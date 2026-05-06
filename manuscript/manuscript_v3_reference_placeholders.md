# Ferroptosis-linked redox remodeling defines therapy-associated cell-state architecture in chronic myeloid leukemia

## Abstract

**Background:** Tyrosine kinase inhibitors (TKIs) have reshaped chronic myeloid leukemia (CML) care, but residual disease persistence and heterogeneous response indicate that BCR::ABL1 inhibition does not fully capture therapy-associated cell-state remodeling. Ferroptosis/redox biology links iron handling, lipid peroxidation, antioxidant buffering, mitochondrial metabolism, and stress adaptation, yet its organization across CML treatment states and primitive fractions remains incompletely defined.

**Methods:** We performed a biology-constrained, multi-cohort transcriptomic analysis of public CML datasets. Bulk treatment-axis cohorts were used to derive and project a 75-gene ferroptosis/redox composite index and six curated module scores. Regulatory and metabolic program coupling was evaluated using selected MSigDB Hallmark programs, de-overlapped gene-set scoring, and group-adjusted residual correlation testing. GSE236233 was analyzed through patient-paired fraction-level pseudo-bulk scoring and transferred cell-state composition. Baseline response relevance was stress-tested in GSE14671 and GSE2535 using univariable CFVI analysis and compact machine-learning models with permutation/null testing and bootstrap uncertainty. CMap/LINCS was used as a bounded perturbational connectivity layer.

**Results:** The dominant signal was therapy-associated ferroptosis/redox remodeling rather than robust baseline response prediction. Bulk cohorts showed CFVI and module-level shifts across diagnosis and TKI-exposed states, with 
2 CFVI-level contrasts and 10 module-level contrasts passing FDR≤0.05 in the locked Figure 1 analysis.
This remodeling was embedded in broader regulatory, metabolic, and stress-response programs; group-adjusted coupling retained support for a substantial fraction of de-overlapped program-module pairs. In GSE236233, patient-paired Lin−/CD34+ and Lin−/CD34+/CD38− fractions showed consistent pseudo-bulk ferroptosis/redox score shifts, alongside enrichment of primitive BApos-like cell-state proportions in the CD34+/CD38− fraction. CFVI alone did not robustly separate response groups, and ML support remained limited after permutation/null testing. CMap/LINCS provided class-level perturbational support for diagnosis-reversal and TKI-mimicry signatures.

**Conclusions:** Ferroptosis/redox biology in CML is best interpreted as a therapy-associated transcriptional architecture, not a clinically deployable predictor. The evidence supports a multi-layer model in which treatment-axis remodeling, regulatory-program coupling, primitive-fraction organization, bounded response relevance, and perturbational connectivity converge on ferroptosis/redox state architecture. Prospective and mechanistic validation is required before predictive or therapeutic translation.

**Keywords:** chronic myeloid leukemia; ferroptosis; redox metabolism; tyrosine kinase inhibitor; primitive fraction; CMap/LINCS; machine learning

## Introduction

Tyrosine kinase inhibitors have transformed CML from a frequently fatal leukemia into a disease that can often be chronically controlled [REF:CML_TKI_OUTCOMES]. Yet molecular control does not equal biological eradication. Residual disease, incomplete treatment-free remission, and variable response depth all point to cell-state programs that are not fully explained by BCR::ABL1 inhibition alone [REF:CML_RESIDUAL_DISEASE_TFR_LSC]. A single-score biomarker framing would be too narrow for this biology. The more relevant question is whether ferroptosis/redox biology defines a therapy-associated architecture across disease state, treatment exposure, regulatory programs, primitive fractions, and perturbational signatures.

Ferroptosis/redox biology is a plausible axis for this question because it sits at the intersection of iron handling, lipid peroxide stress, antioxidant compensation, mitochondrial activity, glutathione/NADPH buffering, and adaptive survival [REF:FERROPTOSIS_CORE_BIOLOGY]. These processes are not isolated in CML. TKI exposure changes proliferation, mitochondrial metabolism, oxidative stress, and survival signaling, while primitive compartments may retain state programs that support persistence [REF:REDOX_MITOCHONDRIA_TKI_STRESS; REF:CML_RESIDUAL_DISEASE_TFR_LSC]. A credible analysis therefore needs to test architecture, not just enrichment.

A second problem is response prediction. Treatment-associated remodeling does not automatically imply baseline response discrimination. Many biomarker studies collapse these concepts and then overclaim weak predictors [REF:BIOMARKER_ML_OVERCLAIM_CAUTION]. We therefore separated the analysis into distinct evidence layers: bulk treatment-axis remodeling, regulatory-program coupling, patient-paired primitive fraction architecture, bounded response relevance with null-tested ML, and perturbational connectivity. This design allowed strong claims where the evidence was strong and forced restraint where the evidence was exploratory.

Here, we show that ferroptosis-linked redox transcriptional remodeling in CML is best framed as a therapy-associated cell-state architecture. The analysis supports coordinated treatment-axis remodeling, regulatory/metabolic embedding, primitive fraction-level organization, limited baseline response predictiveness, and class-level perturbational coherence. It does not establish a deployable clinical classifier, validation of leukemia stem-cell identity, drug validation, or therapeutic repurposing.

## Methods

### Study design and datasets

This was a retrospective, public-dataset, multi-cohort transcriptomic study. All cohorts were analyzed within their own dataset and platform context rather than merged into a single cross-platform matrix. GSE279135 was used as the discovery bulk treatment-axis cohort, including controls, CML at diagnosis, and CML after 12 months of TKI exposure [REF:DATASET_GSE279135]. GSE33075 was used as an independent short-term treatment-axis cohort, including controls, CML at diagnosis, and CML after 1 month of imatinib [REF:DATASET_GSE33075].

GSE236233 was used as the primary single-cell/fraction-level architecture cohort [REF:DATASET_GSE236233]. The analysis focused on patient-paired Lin−/CD34+ and Lin−/CD34+/CD38− fractions and used pseudo-bulk summaries at sample/fraction level. GSE218184 and GSE138883 were retained only as supportive primitive biology resources where applicable [REF:DATASET_GSE218184; REF:DATASET_GSE138883]. Baseline response relevance was evaluated in GSE14671 and GSE2535 [REF:DATASET_GSE14671; REF:DATASET_GSE2535]. These response cohorts were treated as exploratory because of endpoint heterogeneity, public-metadata constraints, and modest sample size.

### Expression preprocessing and score standardization

Expression matrices were processed within cohort-specific workflows. Gene identifiers were harmonized to gene symbols, duplicate mappings were collapsed according to predefined project rules, and low-information features were removed where required. Scores were standardized within cohort. External projections were interpreted by within-cohort directionality, not by absolute cross-platform score comparability.

### Ferroptosis/redox modules and CFVI

Six curated ferroptosis/redox modules were used: FRG driver, FRG suppressor, iron metabolism, antioxidant/GPX4 axis, lipid peroxidation, and GSH/NADPH axis [REF:FERROPTOSIS_GENE_RESOURCES]. Module provenance was audited before manuscript rewriting and retained as Supplementary Table S3. CFVI_v1 was derived as a PCA-based 75-gene ferroptosis/redox composite index in the discovery treatment-axis cohort. External cohorts were projected using available genes and cohort-wise standardization. CFVI was treated as a transcriptomic state score, not as a locked clinical assay.

### Bulk treatment-axis remodeling

Bulk CFVI and module scores were compared across locked disease/treatment contrasts. In GSE279135, the principal contrasts were diagnosis versus control and 12-month TKI versus diagnosis. In GSE33075, the principal contrasts were diagnosis versus control and 1-month imatinib versus diagnosis. Non-parametric group comparisons and Benjamini-Hochberg FDR correction were used where appropriate. Locked Figure 1 source tables, provided in Supplementary Table S4, contained 
4 CFVI-level contrast rows and 24 module-level contrast rows.

### Regulatory/metabolic/stress program architecture

Selected MSigDB Hallmark programs were scored to test whether ferroptosis/redox remodeling was embedded in broader transcriptional programs [REF:MSIGDB_HALLMARK]. The selected programs represented proliferation, cell-cycle activity, mTORC1 signaling, unfolded-protein response, oxidative phosphorylation, fatty acid metabolism, glycolysis, ROS biology, IL6/JAK/STAT3 signaling, and TNFα/NFκB signaling. Program remodeling was assessed across the same locked treatment-axis contrasts.

For program-module coupling, direct ferroptosis/redox module genes were removed from the corresponding Hallmark program gene sets before correlation. Program and module scores were then residualized for locked disease/treatment group. Group-adjusted residual correlations were interpreted as de-overlapped transcriptional coupling, not causal regulation.

### Single-cell/fraction-level pseudo-bulk analysis

GSE236233 archives were manually inspected, extracted, and parsed into matrix, gene, cell, and metadata files. Each sample was read independently. Pseudo-bulk expression profiles were generated at sample/fraction level, and ferroptosis/redox scores were computed for Lin−/CD34+ and Lin−/CD34+/CD38− fractions. Patient-paired comparisons were prioritized to avoid inflated per-cell inference [REF:SINGLE_CELL_PSEUDOBULK_METHODS].

Transferred cell-state annotations and BApos-like primitive flags were summarized at sample level. These annotations were treated as supportive cell-state labels, not as experimental validation of leukemia stem-cell identity.

### Response analysis and ML robustness

Baseline response relevance was evaluated in GSE14671 and GSE2535. CFVI-related scores were compared between responders and non-responders within each cohort. For ML analyses, non-response was treated as the positive class. Logistic regression, elastic net, and XGBoost were tested using compact biology-constrained feature sets rather than high-dimensional genome-wide predictors.

Models were evaluated using within-cohort repeated cross-validation and cross-cohort transfer. Label-permutation nulls and bootstrap uncertainty intervals were used to stress-test apparent model performance [REF:ML_PERMUTATION_BOOTSTRAP_PRAUC]. ML outputs were interpreted as exploratory feature-prioritization evidence and not a clinically deployable predictor.

### CMap/LINCS perturbational connectivity

Differential signatures representing diagnosis versus control, 12-month TKI versus diagnosis, and 1-month imatinib versus diagnosis were converted into CLUE query inputs [REF:CMAP_LINCS_CLUE_L1000]. Individual CMap/LINCS queries were run using top-ranked non-overlapping query genes. GCT outputs were parsed using a top-k reduction strategy, summarized at perturbagen level, and then synthesized into strict class-level connectivity tables. Generic cytotoxic or weakly interpretable classes were excluded or demoted before main-figure construction.

CMap/LINCS was interpreted strictly as perturbational connectivity. It was not treated as drug validation, therapeutic repurposing evidence, causal mechanism, or clinical treatment guidance.

### Statistical analysis and reproducibility

Analyses were performed in R using numbered project scripts. Benjamini-Hochberg correction was used where multiple-testing control was required. Outputs were exported as CSV tables and figure files in PNG/PDF formats. Before submission, scripts, processed sharable tables, final figures, session information, and a rebuild README should be deposited in a GitHub/Zenodo reproducibility package.

## Results

### Therapy-associated ferroptosis/redox remodeling defines the bulk backbone

The strongest evidence layer was the bulk treatment-axis analysis. In GSE279135, CML diagnosis samples were displaced from controls, whereas 12-month TKI-exposed samples shifted away from the diagnostic state. GSE33075 provided a short-term treatment-axis validation layer, showing that directional remodeling was detectable after 1 month of imatinib. These analyses establish ferroptosis/redox remodeling as a treatment-associated state feature rather than a platform-specific artifact.

The locked Figure 1 analysis contained 4 CFVI-level contrasts, of which 2 passed FDR≤0.05. Module-level testing contained 24 contrast-module rows, with 10 passing FDR≤0.05 and 13 passing FDR≤0.10. The affected modules included ferroptosis driver/suppressor components, iron metabolism, antioxidant/GPX4 biology, lipid peroxidation, and GSH/NADPH buffering (Figure 1).

### Ferroptosis/redox remodeling is embedded in regulatory and metabolic program architecture

We next tested whether the ferroptosis/redox signal behaved as an isolated module effect or as part of a broader transcriptional state architecture. Selected Hallmark programs showed treatment-axis remodeling across proliferation, cell-cycle, mitochondrial, metabolic, inflammatory, oxidative-stress, and proteostatic programs.

After removing direct module-gene overlap and residualizing scores for locked group labels (full results in Supplementary Table S5), 120 curated program-module pairs were evaluated. The group-adjusted analysis retained 80 strong group-adjusted couplings, 5 nominal group-adjusted couplings, 4 raw-only/state-driven possible pairs, and 31 weak or unsupported pairs. This stress test supports coordinated program-module architecture rather than simple shared-gene or disease-state confounding (Figure 2).

### Patient-paired primitive fractions show ferroptosis/redox pseudo-bulk remodeling

GSE236233 was analyzed using patient-paired fraction-level pseudo-bulk scoring, with full pseudo-bulk and transferred-label outputs planned for Supplementary Table S6. The Figure 3 score panel included 8 paired patients and 5 ferroptosis/redox score panels. Across Lin−/CD34+ and Lin−/CD34+/CD38− fractions, paired trajectories supported fraction-level shifts in CFVI-like and module-level ferroptosis/redox scores.

The BApos-like analysis included 8 paired patients, and the transferred-label heatmap summarized 10 cell-state labels. BApos-like proportions were enriched in the CD34+/CD38− fraction, supporting primitive-fraction organization. This layer supports fraction-level architecture, not validation of leukemia stem-cell identity or response prediction (Figure 3).

### Response relevance is bounded and ML support remains limited after null testing

Because treatment-associated remodeling does not automatically imply baseline response prediction, response relevance was tested separately. CFVI alone did not robustly separate responders from non-responders in the baseline response cohorts (GSE14671: P=0.154; GSE2535: P=0.074).

Compact ML models were then evaluated against permutation/null distributions, with full observed metrics, bootstrap intervals, and null summaries planned for Supplementary Table S10. The Figure 4 null-support matrix contained 24 AUROC/AUPRC model-context rows, with 1 strict null-pass row, 1 relaxed-only row, and 22 unsupported rows. Thus, only a small minority of model-contexts survived the null-support gate. Ferroptosis/redox features may carry bounded response-relevant information, but the present evidence does not support clinical prediction or deployment (Figure 4).

### CMap/LINCS supports perturbational coherence of treatment-remodeling signatures

CMap/LINCS analysis was used to test whether diagnosis-reversal and TKI-mimicry signatures showed perturbational coherence [REF:CMAP_LINCS_CLUE_L1000]. Strict pruning retained 7 mechanistic classes across 21 per-query evidence rows, with full query and class-pruning outputs planned for Supplementary Table S11: ABL/SRC–TKI-related, redox/ferroptosis/iron, mitochondrial OXPHOS, proteasome/proteostasis, PI3K–AKT–mTOR, MAPK–MEK–RAF–ERK, and JAK–STAT.

These perturbational classes support the biological coherence of the treatment-remodeling architecture. The evidence is class-level and hypothesis-generating and does not constitute drug validation. It does not validate individual compounds, nominate a repurposing candidate, or justify a treatment recommendation (Figure 5).

### Integrated model

Together, the five evidence layers support a distributed ferroptosis/redox architecture in CML. Bulk cohorts define the treatment-axis backbone; regulatory analyses show embedding in broader metabolic and stress programs; single-cell pseudo-bulk analysis localizes the architecture to primitive fractions; response analyses bound its predictive relevance; and CMap/LINCS provides orthogonal perturbational support. This model is stronger than the old single-index biomarker framing because it explains why therapy-associated remodeling is robust while baseline response prediction remains modest and conditional.

## Discussion

This study supports a revised interpretation of ferroptosis/redox biology in CML. The central finding is not a single response biomarker. It is a therapy-associated transcriptional architecture that is remodeled across TKI exposure, embedded in regulatory and metabolic programs, visible at primitive fraction level, weakly response-informative at baseline, and perturbationally coherent at class level.

The treatment-axis result is the backbone of the manuscript. Across independent bulk cohorts, ferroptosis/redox scores shifted with diagnosis and TKI exposure. This supports disease- and therapy-state remodeling rather than a narrow biomarker claim. The distinction matters: a biological architecture can be central to treatment adaptation without being sufficient for baseline response prediction.

The regulatory-program analysis strengthens this architecture model. De-overlapped and group-adjusted coupling reduces the risk that the observed associations are merely shared-gene artifacts or group-label confounding. These analyses support coordinated transcriptional coupling among ferroptosis/redox modules and proliferation, metabolism, oxidative stress, inflammatory signaling, and proteostasis programs. They do not prove causal regulation.

The single-cell/fraction analysis adds a compartment-level layer. The use of patient-paired pseudo-bulk avoids inflated per-cell inference, which would be a serious methodological flaw. The GSE236233 data support ferroptosis/redox remodeling in primitive fractions and enrichment of BApos-like cell-state proportions in the CD34+/CD38− compartment. This should be framed as primitive-fraction architecture, not validation of leukemia stem-cell identity.

The response analysis is intentionally conservative. CFVI alone was not a robust baseline discriminator, and ML support was limited after permutation/null testing. That negative boundary improves the credibility of the paper. Overstating response prediction would turn a strong architecture paper into a weak biomarker paper.

CMap/LINCS provides an orthogonal support layer. The recurrence of redox/ferroptosis/iron, kinase-signaling, proteostasis, mitochondrial OXPHOS, and TKI-related perturbational classes is consistent with the treatment-remodeling model. However, CMap/LINCS is not drug validation, not therapeutic repurposing evidence, and not a causal assay.

Several limitations must be kept explicit. The study is retrospective and based on public datasets with platform, cohort, and endpoint heterogeneity. Scores were interpreted within cohort, not as directly comparable absolute quantities across platforms. Response cohorts were modest and endpoint definitions were heterogeneous. Single-cell analyses used pseudo-bulk fraction-level summaries and transferred annotations. CMap/LINCS provides class-level connectivity only. No prospective response cohort, wet-lab ferroptosis assay, primitive CML perturbation model, or clinical validation assay was included.

Future work should test this architecture prospectively and experimentally. Priority experiments include ferroptosis/redox perturbation assays in CML models, primitive-fraction validation, TKI plus redox-stress designs, and harmonized prospective response cohorts. Only after those steps would low-dimensional assay development or clinical prediction be justified.

In conclusion, ferroptosis-linked redox remodeling in CML is best interpreted as a therapy-associated cell-state architecture. It is treatment-responsive, regulatory-program-coupled, visible at primitive fraction level, and perturbationally coherent, while baseline response prediction remains bounded and exploratory. This architecture provides a stronger foundation for mechanistic validation than a single-score response biomarker claim.

## Figure legends

**Figure 1. Therapy-associated ferroptosis/redox remodeling in chronic myeloid leukemia.**

(a) CFVI/CFVI-like scores in GSE279135 across controls, CML at diagnosis, and CML after 12 months of TKI treatment. Scores are standardized within cohort; pairwise Wilcoxon P values are shown for the main disease and treatment contrasts. (b) CFVI/CFVI-like scores in GSE33075 across controls, CML at diagnosis, and CML after 1 month of imatinib. This cohort is interpreted for within-cohort directionality rather than absolute cross-cohort score comparability. (c) Module-level ferroptosis/redox remodeling across locked treatment-axis contrasts. Tiles show median module-score shifts, and symbols denote Benjamini-Hochberg FDR tiers.

**Figure 2. Regulatory-program architecture accompanying ferroptosis/redox remodeling in CML.**

(a) Curated MSigDB Hallmark program-score remodeling across locked treatment-axis contrasts in GSE279135 and GSE33075. Point size denotes −log10 Wilcoxon P value, fill denotes median score shift, and point shape denotes evidence tier. (b) Group-adjusted coupling between curated regulatory/metabolic programs and ferroptosis/redox modules. Direct module genes were removed from program scores before correlation, and both program and module scores were residualized for locked disease/treatment group. These analyses support coordinated transcriptional coupling, not formal transcription-factor activity or causal regulation.

**Figure 3. Single-cell fraction architecture of ferroptosis/redox remodeling in primitive CML compartments.**

(a) Patient-paired pseudo-bulk ferroptosis/redox scores in GSE236233 comparing Lin−/CD34+ and Lin−/CD34+/CD38− fractions. Lines connect paired fractions from the same patient. No per-cell statistical testing was used. (b) Paired primitive BApos-like cell-state proportions across the same fractions. (c) Mean transferred cell-state composition by fraction, summarized at sample level. These analyses support fraction-level primitive architecture but do not constitute experimental validation of LSC identity or response prediction.

**Figure 4. Bounded response relevance and machine-learning robustness.**

(a) Baseline CFVI-related scores in GSE14671 and GSE2535, stratified by responder/non-responder status. Wilcoxon P values are shown within each cohort. (b) Compact AUROC/AUPRC summary of ML robustness after label-permutation testing. Non-response was treated as the positive class. Tile color indicates strict, relaxed, or absent support against the permutation/null distribution. ML results are exploratory and intended for feature prioritization, not clinical prediction.

**Figure 5. Perturbational connectivity supports ferroptosis/redox treatment-remodeling architecture.**

(a) Strictly pruned CMap/LINCS class-level connectivity analysis of diagnosis-reversal, 12-month TKI-mimicry, and 1-month imatinib-mimicry signatures. Dot size indicates the number of directionally relevant compounds within each retained class, and fill denotes the strongest absolute connectivity score observed for that class within each query. (b) Known mechanism-of-action annotation depth for retained classes. This panel reflects annotation depth, not evidence strength. CMap/LINCS results provide perturbational connectivity only and do not constitute drug validation, therapeutic repurposing evidence, or therapeutic guidance.

## Supplementary material

The supplementary package will be locked before DOCX conversion and will include the following planned items:

- **Supplementary Table S1.** Cohort metadata, sample counts, platform/group labels, and dataset accession summary.
- **Supplementary Table S2.** CFVI derivation, gene loadings, explained variance, and projection coverage.
- **Supplementary Table S3.** Ferroptosis/redox module provenance table.
- **Supplementary Table S4.** Bulk CFVI and module-level contrast statistics for GSE279135 and GSE33075.
- **Supplementary Table S5.** Regulatory-program annotation, gene usage, treatment-axis results, and group-adjusted coupling.
- **Supplementary Table S6.** GSE236233 pseudo-bulk scores, paired statistics, transferred labels, and BApos-like proportions.
- **Supplementary Table S7.** GSE218184 supportive primitive pseudo-bulk and sensitivity/outlier audit.
- **Supplementary Table S8.** GSE138883 supportive primitive-compartment summary, if retained.
- **Supplementary Table S9.** Response cohort label harmonization and CFVI univariable response statistics.
- **Supplementary Table S10.** ML observed metrics, bootstrap CIs, permutation summaries, and PR-AUC/prevalence context.
- **Supplementary Table S11.** CMap/LINCS query inputs, parser summaries, selected classes, and class-pruning rationale.
- **Supplementary Table S12.** Top selected CMap compounds/classes for supplementary reference only, not main drug claims.
- **Supplementary Figure S1.** Bulk QC and score-distribution diagnostics, if retained.
- **Supplementary Figure S2.** Raw versus group-adjusted regulatory coupling robustness.
- **Supplementary Figure S3.** GSE236233 exploratory response-overlay panel, only if mentioned in final text.
- **Supplementary Figure S4.** ML null-distribution and robustness diagnostics.

Final supplementary numbering will be checked against the uploaded submission package before journal submission.
## Data and code availability

All datasets analyzed in this study are public and will be cited through their GEO accessions and associated source publications where available [REF:GEO_DATABASE]. Project scripts, non-restricted processed tables, final figure-generation code, session information, and a reproducibility README will be deposited before submission.

**Repository placeholder:** [GITHUB_URL_PENDING]

**Archive/DOI placeholder:** [ZENODO_DOI_PENDING]

Raw public data acquisition steps will be clearly separated from processed project outputs. The final repository will also include a script index mapping each numbered analysis script to its corresponding tables and figures [REF:REPRODUCIBILITY_GITHUB_ZENODO].
## Author contributions

[TO BE COMPLETED.]

## Funding

[TO BE COMPLETED.]

## Conflict of interest

[TO BE COMPLETED.]

## References

[REFERENCE LIST TO BE INSERTED AFTER FINAL REFERENCE MANAGER PASS]

Required reference groups to resolve before submission:

- [REF:CML_TKI_OUTCOMES]
- [REF:CML_RESIDUAL_DISEASE_TFR_LSC]
- [REF:FERROPTOSIS_CORE_BIOLOGY]
- [REF:REDOX_MITOCHONDRIA_TKI_STRESS]
- [REF:BIOMARKER_ML_OVERCLAIM_CAUTION]
- [REF:DATASET_GSE279135]
- [REF:DATASET_GSE33075]
- [REF:DATASET_GSE236233]
- [REF:DATASET_GSE218184]
- [REF:DATASET_GSE14671]
- [REF:DATASET_GSE2535]
- [REF:DATASET_GSE138883]
- [REF:FERROPTOSIS_GENE_RESOURCES]
- [REF:MSIGDB_HALLMARK]
- [REF:SINGLE_CELL_PSEUDOBULK_METHODS]
- [REF:ML_PERMUTATION_BOOTSTRAP_PRAUC]
- [REF:CMAP_LINCS_CLUE_L1000]
- [REF:GEO_DATABASE]
- [REF:REPRODUCIBILITY_GITHUB_ZENODO]
